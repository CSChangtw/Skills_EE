#!/usr/bin/env python3
"""
transformer.py — 中壓配電／UPS 前端變壓器分析

子指令：
  rating      額定電流、效率曲線與最高效率點、電壓調整率、諧波降額（IEEE C57.110 / UL K-factor）、
              低壓側短路電流（IEC 60909 簡化）、年損失電能與總擁有成本（TOC）
  thermal     油浸式熱點溫度動態模型（IEC 60076-7 差分方程）、相對老化率、壽命損失、允許負載
  dga         油中氣體分析：Duval 三角形 1（IEC 60599:2022 Annex B 邊界）、IEC 60599 三比值、CO2/CO、
              產氣速率（多筆紀錄）
  insulation  絕緣電阻 PI／DAR、tanδ、繞組電阻相間差、變壓比偏差（現場試驗判讀）
  parallel    並聯運轉負載分配與環流（%阻抗不同、變壓比不同）
  demo / selftest

依據：IEC 60076-1（變比容差）、IEC 60076-5（短路耐受 2 s）、IEC 60076-7:2018（油浸式負載指引）、
      IEC 60599:2022（DGA 判讀）、IEC 60909-0（短路電流）、IEEE C57.110（非正弦負載降額）、
      IEEE C57.91（老化加速係數）、UL 1561（K-factor）

用法：
  python transformer.py rating --kva 1500 --v1 22800 --v2 380 --uk 6 --p0 1800 --pk 13500 \
      --load-kva 1200 --pf 0.95 --harm 5=0.2 7=0.12 11=0.07 13=0.05 --pec 0.08 --sk-mva 500 --xr-src 10 --icu 65
  python transformer.py thermal --kva 2000 --profile load.csv --preset ONAN --theta-a 30 --plot th.png
  python transformer.py dga --h2 120 --ch4 80 --c2h6 30 --c2h4 95 --c2h2 3 --co 400 --co2 2800
  python transformer.py insulation --ir1 2500 --ir10 7800 --tand 0.35 --rw 0.512 0.515 0.548 --ratio 59.8 60.0 60.2 --ratio-nom 60
  python transformer.py parallel --kva 1500 1000 --uk 6 5.5 --load-kva 2200 --ratio-diff 0.5
"""
from __future__ import annotations
import argparse
import csv
import json
import math
import sys

SQ3 = math.sqrt(3)


# ============================================================================
# 1. 額定、效率、調整率、諧波降額、短路、TOC
# ============================================================================
def harmonic_factors(spec):
    """spec：{h: Ih/I1}（含或不含 1）。回傳 FHL（= UL K-factor 正規化結果）、THDi、Irms/I1。"""
    s = {1: 1.0}
    s.update({int(h): float(v) for h, v in spec.items() if int(h) != 1})
    sum_i2 = sum(v ** 2 for v in s.values())
    sum_i2h2 = sum((v ** 2) * h ** 2 for h, v in s.items())
    fhl = sum_i2h2 / sum_i2
    thd = math.sqrt(sum(v ** 2 for h, v in s.items() if h != 1)) * 100
    return {"FHL": fhl, "K_factor": fhl, "THDi_pct": thd, "Irms_over_I1": math.sqrt(sum_i2),
            "triplen_over_I1": math.sqrt(sum(v ** 2 for h, v in s.items() if h % 3 == 0))}


def c57110_derate(fhl, pec_r, pec_type="dry", fhl_str=None, posl_r=0.0):
    """IEEE C57.110：最大允許負載電流（pu of rated）。
    乾式：Imax = sqrt(PLL-R / (1 + FHL·PEC-R))，PLL-R = 1 + PEC-R（以 I²R 為基準之 pu）。
    油浸式（簡化）：計入其他雜散損失 POSL 以 FHL-STR（預設以 FHL^0.8 近似；請以試驗資料覆寫）。"""
    if pec_type == "dry":
        pll = 1 + pec_r
        return math.sqrt(pll / (1 + fhl * pec_r))
    fstr = fhl_str if fhl_str is not None else fhl ** 0.8
    pll = 1 + pec_r + posl_r
    return math.sqrt(pll / (1 + fhl * pec_r + fstr * posl_r))


def rating(kva, v1, v2, uk, p0, pk, load_kva=None, pf=0.9, harm=None, pec=None, pec_type="dry",
           sk_mva=None, xr_src=10.0, c=1.05, cable_r=0.0, cable_x=0.0, icu_ka=None,
           kwh_price=None, years=20, rate=0.03, price=None, load_profile=None, vector="Dyn11"):
    S = kva * 1e3
    I1 = S / (SQ3 * v1); I2 = S / (SQ3 * v2)
    ur = pk / S * 100
    ux = math.sqrt(max(uk ** 2 - ur ** 2, 0))
    R = {"I1_A": I1, "I2_A": I2, "ur_pct": ur, "ux_pct": ux, "X_R": ux / ur if ur else float("inf"), "notes": []}
    if pk < 1e-3 * S or p0 < 1e-4 * S:
        R["notes"].append(f"p0／pk 僅 {p0:g}／{pk:g} W，相對 {kva:g} kVA 過小：請確認是否誤以 kW 輸入（單位為 W）")
    # 效率曲線
    cosphi = pf
    curve = []
    for K in (0.25, 0.5, 0.75, 1.0):
        eta = K * S * cosphi / (K * S * cosphi + p0 + K ** 2 * pk) * 100
        curve.append((K, eta))
    R["efficiency_curve"] = curve
    R["K_max_eff"] = math.sqrt(p0 / pk)
    # 電壓調整率（IEC 60076-1 附錄近似式）
    sinphi = math.sqrt(1 - cosphi ** 2)
    Kload = (load_kva / kva) if load_kva else 1.0
    a = Kload * (ur * cosphi + ux * sinphi)
    b = Kload * (ux * cosphi - ur * sinphi)
    R["regulation_pct"] = a + b ** 2 / 200
    R["load_K"] = Kload
    if load_kva:
        R["efficiency_at_load"] = Kload * S * cosphi / (Kload * S * cosphi + p0 + Kload ** 2 * pk) * 100
        if Kload > 1:
            R["notes"].append(f"負載 {Kload*100:.0f}% 超過額定")
        elif Kload > 0.8:
            R["notes"].append(f"負載率 {Kload*100:.0f}%：餘裕不足 20%，建議檢討擴容或以 thermal 評估熱點溫度")
    # 諧波降額
    if harm:
        hf = harmonic_factors(harm)
        R["harmonics"] = hf
        if pec is not None:
            imax = c57110_derate(hf["FHL"], pec, pec_type)
            R["harmonics"]["Imax_pu"] = imax
            R["harmonics"]["derated_kva"] = imax * kva
            if load_kva and load_kva > imax * kva:
                R["notes"].append(f"諧波降額後容量 {imax*kva:.0f} kVA 低於負載 → 需加大或選 K 級變壓器")
        k_std = next((k for k in (1, 4, 9, 13, 20, 30, 40, 50) if k >= hf["K_factor"]), 50)
        R["harmonics"]["K_rating_suggest"] = k_std
        if "yn" in vector.lower() and hf["triplen_over_I1"] > 0.15:
            R["notes"].append("三的倍數次諧波高：Dyn 變壓器之三角繞組有環流，二次中性線須加大")
    # 短路（IEC 60909 簡化：最大短路，電壓係數 c）
    if sk_mva:
        Un = v2
        Zq = c * v1 ** 2 / (sk_mva * 1e6) * (v2 / v1) ** 2     # 換算至二次側
        Rq = Zq / math.sqrt(1 + xr_src ** 2); Xq = Rq * xr_src
        ZT = uk / 100 * v2 ** 2 / S
        RT = pk * v2 ** 2 / S ** 2
        XT = math.sqrt(max(ZT ** 2 - RT ** 2, 0))
        xT = XT / (v2 ** 2 / S)
        KT = 0.95 * 1.1 / (1 + 0.6 * xT)    # IEC 60909-0 變壓器阻抗修正係數（cmax=1.1）
        Rk = Rq + KT * RT + cable_r; Xk = Xq + KT * XT + cable_x
        Zk = math.hypot(Rk, Xk)
        Ik = 1.1 * Un / (SQ3 * Zk)
        kappa = 1.02 + 0.98 * math.exp(-3 * Rk / Xk)
        ip = kappa * math.sqrt(2) * Ik
        R["short_circuit"] = {"Ik3_kA": Ik / 1e3, "ip_kA": ip / 1e3, "kappa": kappa, "R_X": Rk / Xk,
                              "Z_source_mohm": Zq * 1e3, "Z_T_mohm": ZT * 1e3, "K_T": KT,
                              "Ik_infinite_bus_kA": 1.1 * Un / (SQ3 * KT * ZT) / 1e3,
                              "thermal_withstand_s": 2.0}
        if icu_ka:
            R["short_circuit"]["breaker_ok"] = icu_ka * 1e3 >= Ik
            if icu_ka * 1e3 < Ik:
                R["notes"].append(f"低壓斷路器 Icu {icu_ka} kA 小於預期短路電流 {Ik/1e3:.1f} kA")
        R["notes"].append("變壓器須能承受二次端短路 2 s（IEC 60076-5）；上游保護應於此時間內清除故障")
    # 損失電能與 TOC
    if kwh_price:
        if load_profile:
            e_load = sum(K ** 2 * pk * h for K, h in load_profile) / 1e3
            hours = sum(h for _, h in load_profile)
            e_load *= 8760 / hours
        else:
            e_load = Kload ** 2 * pk * 8760 / 1e3
        e_nl = p0 * 8760 / 1e3
        pv = sum(1 / (1 + rate) ** n for n in range(1, years + 1))
        A = kwh_price * 8760 * pv / 1e3   # 每 W 無載損之現值
        B = A * (e_load / (pk * 8760 / 1e3)) if pk else 0
        R["losses"] = {"E_noload_kWh_yr": e_nl, "E_load_kWh_yr": e_load, "cost_yr": (e_nl + e_load) * kwh_price,
                       "A_per_W": A, "B_per_W": B, "PV_factor": pv}
        if price:
            R["losses"]["TOC"] = price + A * p0 + B * pk
    return R


def rating_report(R, kva):
    L = [f"=== 變壓器額定評估（{kva:g} kVA）===",
         f"一次額定電流 {R['I1_A']:.1f} A，二次額定電流 {R['I2_A']:.1f} A；ur = {R['ur_pct']:.2f}%，ux = {R['ux_pct']:.2f}%，X/R = {R['X_R']:.1f}",
         "效率（設定功因）：" + "，".join(f"{K*100:.0f}% 負載 {e:.2f}%" for K, e in R["efficiency_curve"]) +
         f"；最高效率發生於 {R['K_max_eff']*100:.0f}% 負載",
         f"電壓調整率（負載 {R['load_K']*100:.0f}%）：{R['regulation_pct']:.2f}%"]
    if "efficiency_at_load" in R:
        L.append(f"實際負載效率：{R['efficiency_at_load']:.2f}%")
    if "harmonics" in R:
        h = R["harmonics"]
        L.append(f"負載電流 THDi {h['THDi_pct']:.1f}%，FHL（≈K-factor）{h['FHL']:.2f} → 建議 K-{h['K_rating_suggest']} 級"
                 + (f"；C57.110 最大允許電流 {h['Imax_pu']:.3f} pu（降額容量 {h['derated_kva']:.0f} kVA）" if "Imax_pu" in h else ""))
    if "short_circuit" in R:
        s = R["short_circuit"]
        L.append(f"低壓側三相短路 Ik'' = {s['Ik3_kA']:.1f} kA，峰值 ip = {s['ip_kA']:.1f} kA（κ = {s['kappa']:.2f}，R/X = {s['R_X']:.3f}）；"
                 f"一次側為無限大電源時之上限 {s['Ik_infinite_bus_kA']:.1f} kA（同 c、KT）")
    if "losses" in R:
        x = R["losses"]
        L.append(f"年損失電能：無載 {x['E_noload_kWh_yr']:.0f} kWh、負載 {x['E_load_kWh_yr']:.0f} kWh，年電費 {x['cost_yr']:.0f}；"
                 f"評估係數 A = {x['A_per_W']:.1f}/W、B = {x['B_per_W']:.1f}/W" + (f"；TOC = {x['TOC']:.0f}" if "TOC" in x else ""))
    if R["notes"]:
        L += ["--- 注意事項 ---"] + [f"• {n}" for n in R["notes"]]
    return "\n".join(L)


# ============================================================================
# 2. 熱模型（IEC 60076-7:2018 差分方程）與老化
# ============================================================================
PRESETS = {
    # 中大型 ONAN（> 1 MVA）建議值：IEC 60076-7 Annex E（引自 SP Energy Networks 技術說明）
    "ONAN": dict(x=0.8, y=1.3, R=6.0, tau_o=210, tau_w=10, k11=0.5, k21=2.0, k22=2.0, d_or=52.0, d_hr=26.0),
    # 配電變壓器 ONAN：常用建議值（y=1.6、k11=1、k21=1、k22=2、τo=180、τw=4）；溫升請以試驗報告覆寫
    "ONAN-dist": dict(x=0.8, y=1.6, R=5.0, tau_o=180, tau_w=4, k11=1.0, k21=1.0, k22=2.0, d_or=55.0, d_hr=23.0),
}
# IEC 60076-7 負載限值（配電變壓器／中型電力變壓器）：(電流 pu, 熱點 °C, 頂油 °C)
LIMITS_7 = {
    "dist": {"normal": (1.5, 120, 105), "long_emergency": (1.8, 140, 115), "short_emergency": (2.0, None, None)},
    "medium": {"normal": (1.5, 120, 105), "long_emergency": (1.5, 140, 115), "short_emergency": (1.8, 160, 115)},
}


def aging_rate(theta_h, upgraded=False):
    if upgraded:   # 熱升級紙（IEC 60076-7 / IEEE C57.91 FAA，參考 110 °C）
        return math.exp(15000 / (110 + 273) - 15000 / (theta_h + 273))
    return 2 ** ((theta_h - 98) / 6)   # 一般牛皮紙，參考 98 °C


def thermal_sim(profile, p, theta_a0=None, dt_min=1.0, upgraded=False):
    """profile：[(t_min, K, theta_a)]，K 為負載電流 pu。回傳時間序列與統計。"""
    x, y, Rr = p["x"], p["y"], p["R"]
    to, tw = p["tau_o"], p["tau_w"]
    k11, k21, k22 = p["k11"], p["k21"], p["k22"]
    dor, dhr = p["d_or"], p["d_hr"]
    t_end = profile[-1][0]
    # 初始穩態（第一筆負載）
    K0, ta0 = profile[0][1], profile[0][2]
    th_o = ta0 + dor * ((1 + K0 ** 2 * Rr) / (1 + Rr)) ** x
    dh1 = k21 * dhr * K0 ** y
    dh2 = (k21 - 1) * dhr * K0 ** y
    out = []
    lol = 0.0
    j = 0
    t = 0.0
    while t <= t_end + 1e-9:
        while j + 1 < len(profile) and profile[j + 1][0] <= t:
            j += 1
        K, ta = profile[j][1], profile[j][2]
        th_o += dt_min / (k11 * to) * (dor * ((1 + K ** 2 * Rr) / (1 + Rr)) ** x - (th_o - ta))
        dh1 += dt_min / (k22 * tw) * (k21 * dhr * K ** y - dh1)
        dh2 += dt_min / (to / k22) * ((k21 - 1) * dhr * K ** y - dh2)
        th_h = th_o + dh1 - dh2
        V = aging_rate(th_h, upgraded)
        lol += V * dt_min
        out.append((t, K, ta, th_o, th_h, V))
        t += dt_min
    T = t_end if t_end > 0 else dt_min
    return {"series": out, "theta_o_max": max(o[3] for o in out), "theta_h_max": max(o[4] for o in out),
            "V_mean": lol / (len(out) * dt_min), "LOL_min": lol, "LOL_days_per_day": lol / (T) if T else 0,
            "duration_min": T}


def steady_hotspot(K, ta, p):
    return ta + p["d_or"] * ((1 + K ** 2 * p["R"]) / (1 + p["R"])) ** p["x"] + p["d_hr"] * K ** p["y"]


def max_steady_load(ta, p, th_lim=120, to_lim=105, V_target=None, upgraded=False):
    """在環境溫度 ta 下，熱點 ≤ th_lim 且頂油 ≤ to_lim（或老化率 ≤ V_target）之最大連續負載 pu。"""
    lo, hi = 0.0, 3.0
    for _ in range(60):
        K = (lo + hi) / 2
        th = steady_hotspot(K, ta, p)
        tob = ta + p["d_or"] * ((1 + K ** 2 * p["R"]) / (1 + p["R"])) ** p["x"]
        ok = th <= th_lim and tob <= to_lim
        if V_target is not None:
            ok = ok and aging_rate(th, upgraded) <= V_target
        lo, hi = (K, hi) if ok else (lo, K)
    return lo


def load_profile_csv(path, kva=None):
    """CSV 欄位：t_min（或 hour）, K 或 load_kva, theta_a。"""
    prof = []
    with open(path, encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            t = float(r.get("t_min") or float(r.get("hour", 0)) * 60)
            K = float(r["K"]) if r.get("K") else float(r["load_kva"]) / kva
            prof.append((t, K, float(r.get("theta_a", 30))))
    prof.sort()
    return prof


# ============================================================================
# 3. 油中氣體分析（DGA）
# ============================================================================
def duval1(ch4, c2h4, c2h2):
    """Duval 三角形 1，邊界依 IEC 60599:2022 Annex B（PD 98% CH4；D1 13% C2H2、23% C2H4；
    D2 23–40% C2H4、13–29% C2H2；T1 4% C2H2、20% C2H4；T2 20–50% C2H4；T3 50% C2H4、15% C2H2）。"""
    s = ch4 + c2h4 + c2h2
    if s <= 0:
        return None, (0, 0, 0)
    a, b, cc = ch4 / s * 100, c2h4 / s * 100, c2h2 / s * 100
    if a >= 98:
        z = "PD"
    elif cc < 4 and b < 20:
        z = "T1"
    elif cc < 4 and b < 50:
        z = "T2"
    elif cc < 15 and b >= 50:
        z = "T3"
    elif cc >= 13 and b < 23:
        z = "D1"
    elif (cc >= 13 and 23 <= b < 40) or (cc >= 29 and b >= 40):
        z = "D2"
    else:
        z = "DT"
    return z, (a, b, cc)


ZONE_DESC = {"PD": "部分放電（電暈型）", "D1": "低能量放電（火花）", "D2": "高能量放電（電弧）",
             "T1": "熱故障 < 300 °C", "T2": "熱故障 300–700 °C", "T3": "熱故障 > 700 °C",
             "DT": "熱與電混合故障"}
ZONE_SEVERITY = {"D2": "高（可能導致變壓器損毀，儘速停電檢查）", "T3": "高（金屬過熱、碳化，儘速檢查）",
                 "D1": "中（加密取樣，檢查分接頭與接點）", "DT": "中", "T2": "中（追蹤產氣速率）",
                 "T1": "低～中（常見於過載或油道阻塞）", "PD": "低～中（追蹤 H2 產氣速率）"}


def iec_ratio(h2, ch4, c2h6, c2h4, c2h2):
    """IEC 60599 三比值法（C2H2/C2H4、CH4/H2、C2H4/C2H6）。NS＝不具意義。"""
    def r(a, b):
        return a / b if b > 0 else float("inf")
    r1, r2, r3 = r(c2h2, c2h4), r(ch4, h2), r(c2h4, c2h6)
    rules = [("PD", lambda: r2 < 0.1 and r3 < 0.2),
             ("D1", lambda: r1 > 1 and 0.1 <= r2 <= 0.5 and r3 > 1),
             ("D2", lambda: 0.6 <= r1 <= 2.5 and 0.1 <= r2 <= 1 and r3 > 2),
             ("T1", lambda: r2 > 1 and r3 < 1 and r1 < 0.1 + 1e9),
             ("T2", lambda: r1 < 0.1 and r2 > 1 and 1 <= r3 <= 4),
             ("T3", lambda: r1 < 0.2 and r2 > 1 and r3 > 4)]
    hit = [z for z, f in rules if f()]
    return {"C2H2/C2H4": r1, "CH4/H2": r2, "C2H4/C2H6": r3, "diagnosis": hit or ["無對應（比值落於表外）"]}


def dga(g, limits=None, history=None):
    """g：dict(H2, CH4, C2H6, C2H4, C2H2, CO, CO2[, O2, N2])，ppm（µL/L）。"""
    F = []
    zone, pct = duval1(g.get("CH4", 0), g.get("C2H4", 0), g.get("C2H2", 0))
    ratio = iec_ratio(g.get("H2", 0), g.get("CH4", 0), g.get("C2H6", 0), g.get("C2H4", 0), g.get("C2H2", 0))
    R = {"duval_zone": zone, "duval_pct": {"CH4": pct[0], "C2H4": pct[1], "C2H2": pct[2]}, "iec_ratio": ratio}
    tdcg = sum(g.get(k, 0) for k in ("H2", "CH4", "C2H6", "C2H4", "C2H2", "CO"))
    R["TDCG_ppm"] = tdcg
    if g.get("CO", 0) > 0 and "CO2" in g:
        rc = g["CO2"] / g["CO"]
        R["CO2/CO"] = rc
        if rc < 3:
            F.append(("WARN", f"CO2/CO = {rc:.1f} < 3", "故障可能涉及絕緣紙（電或熱）", "比對 CO 產氣速率；檢查呋喃（2-FAL）"))
        elif rc > 10:
            F.append(("INFO", f"CO2/CO = {rc:.1f} > 10", "絕緣紙輕度過熱或油氧化（亦可能為大氣 CO2 滲入）", "追蹤趨勢"))
    # 超限判定（使用者提供典型值；未提供則僅做分類並提醒）
    exceed = []
    if limits:
        exceed = [k for k, v in limits.items() if g.get(k, 0) > v]
        R["exceed_typical"] = exceed
    if exceed:
        F.append(("WARN", "超過典型值：" + "、".join(f"{k} {g.get(k, 0):g} ppm（> {limits[k]:g}）" for k in exceed),
                  "具活躍或累積之故障跡象", "依產氣速率決定取樣週期；以 Duval 分類判斷故障型態"))
    if limits and not exceed:
        F.append(("OK", "各氣體均低於所設典型值", "—", "依例行週期取樣"))
    else:
        F.append(("WARN" if zone in ("D2", "T3") or exceed else "INFO",
                  f"Duval 三角形 1：{zone}（{ZONE_DESC.get(zone, '')}）；CH4 {pct[0]:.1f}%、C2H4 {pct[1]:.1f}%、C2H2 {pct[2]:.1f}%",
                  f"嚴重度：{ZONE_SEVERITY.get(zone, '—')}",
                  "Duval 僅作分類、不判定是否異常；須先確認濃度或產氣速率超過典型值" + ("" if limits else "（未提供 --limits）")))
    F.append(("INFO", "IEC 60599 比值：" + "、".join(f"{k} {v:.2f}" for k, v in ratio.items() if k != "diagnosis") +
              f" → {'/'.join(ratio['diagnosis'])}", "—", "比值法與 Duval 結果不一致時，以 Duval 為主並參考趨勢"))
    if g.get("C2H2", 0) > 0 and zone not in ("D1", "D2"):
        F.append(("WARN", f"檢出乙炔 C2H2 {g['C2H2']} ppm", "放電或 > 700 °C 熱點；OLTC 油室滲漏亦可能",
                  "確認 OLTC 是否與主油箱隔離；縮短取樣週期"))
    # 產氣速率
    if history and len(history) >= 2:
        (d0, g0), (d1, g1) = history[-2], history[-1]
        days = max((d1 - d0), 1e-6)
        rate = {k: (g1.get(k, 0) - g0.get(k, 0)) / days for k in g1 if k in g0}
        R["rate_ppm_per_day"] = rate
        top = sorted(rate.items(), key=lambda kv: -kv[1])[:3]
        F.append(("INFO", "產氣速率（最近兩筆）：" + "、".join(f"{k} {v:+.2f} ppm/day" for k, v in top), "—",
                  "速率持續上升代表活躍故障，依 IEC 60599／IEEE C57.104 之速率典型值判讀"))
    R["findings"] = [{"level": a, "item": b, "possible_causes": c, "checks": d} for a, b, c, d in F]
    return R


# ============================================================================
# 4. 現場試驗判讀（常用參考值，依合約與原廠資料調整）
# ============================================================================
def insulation(ir1=None, ir10=None, ir15s=None, ir60s=None, tand=None, temp=None, rw=None, ratio=None, ratio_nom=None):
    F = []
    R = {}
    if ir1 and ir10:
        pi = ir10 / ir1
        R["PI"] = pi
        lvl = "FAIL" if pi < 1.0 else ("WARN" if pi < 1.25 else "OK")
        F.append((lvl, f"極化指數 PI = {pi:.2f}", "受潮、髒污或絕緣劣化" if lvl != "OK" else "—",
                  "常用參考：< 1.0 不良、1.0–1.25 可疑、> 1.25 可接受（油浸式；大型油紙絕緣 PI 可能偏低，以趨勢為準）"))
    if ir15s and ir60s:
        dar = ir60s / ir15s
        R["DAR"] = dar
        F.append(("OK" if dar >= 1.25 else "WARN", f"介電吸收比 DAR = {dar:.2f}", "—", "常用參考 ≥ 1.25"))
    if tand is not None:
        R["tand_pct"] = tand
        F.append(("OK" if tand <= 0.5 else ("WARN" if tand <= 1.0 else "FAIL"), f"tanδ = {tand:.2f}%"
                  + (f"（{temp} °C，請換算至 20 °C 比較）" if temp else ""), "油或紙受潮、老化" if tand > 0.5 else "—",
                  "新品油紙絕緣常見 ≤ 0.5%；以出廠值與歷次趨勢比較為主"))
    if rw:
        avg = sum(rw) / len(rw)
        dev = (max(rw) - min(rw)) / avg * 100
        R["Rw_unbalance_pct"] = dev
        F.append(("OK" if dev <= 2 else "WARN", f"繞組電阻相間差 {dev:.2f}%（" + " / ".join(f"{x:g}" for x in rw) + "）",
                  "接點鬆脫、分接頭接觸不良、導體斷股" if dev > 2 else "—",
                  "常用經驗值 > 2% 需調查；同溫度下與出廠值比較；各分接位置皆量測"))
    if ratio and ratio_nom:
        devs = [(r - ratio_nom) / ratio_nom * 100 for r in ratio]
        R["ratio_dev_pct"] = devs
        bad = max(abs(d) for d in devs) > 0.5
        F.append(("WARN" if bad else "OK", "變壓比偏差 " + " / ".join(f"{d:+.2f}%" for d in devs),
                  "匝間短路、分接頭位置錯誤" if bad else "—", "IEC 60076-1 主分接容差 ±0.5%（或 uk 之 1/10，取小者）"))
    R["findings"] = [{"level": a, "item": b, "possible_causes": c, "checks": d} for a, b, c, d in F]
    return R


# ============================================================================
# 5. 並聯運轉
# ============================================================================
def parallel(kvas, uks, load_kva, ratio_diff_pct=0.0):
    w = [s / u for s, u in zip(kvas, uks)]
    share = [load_kva * x / sum(w) for x in w]
    R = {"share_kva": share, "loading_pct": [s / k * 100 for s, k in zip(share, kvas)]}
    # 環流（兩台，變比差）：Ic/I1N ≈ Δu% / (uk1 + uk2·S1/S2)
    if len(kvas) == 2 and ratio_diff_pct:
        ic = ratio_diff_pct / (uks[0] + uks[1] * kvas[0] / kvas[1])
        R["circulating_pu_of_T1"] = ic
    max_load = min(k * sum(w) / x for k, x in zip(kvas, w))
    R["max_total_kva_without_overload"] = max_load
    notes = []
    if max(uks) / min(uks) > 1.1:
        notes.append("%阻抗差超過 10%：負載分配不均，低阻抗者先過載（IEC 60076-8 建議並聯條件：相同向量群、變比、%阻抗相近）")
    if max(kvas) / min(kvas) > 3:
        notes.append("容量比大於 3:1，不建議並聯")
    R["notes"] = notes
    return R


# ============================================================================
# 6. 示範與自我測試
# ============================================================================
def demo_profile():
    """資料中心 UPS 前端變壓器 24 h 負載與環境溫度（含 2 h 緊急 1.3 pu）。"""
    prof = []
    for h in range(0, 25):
        K = 0.75 + 0.1 * math.sin(math.pi * (h - 8) / 12)
        if 14 <= h < 16:
            K = 1.3
        ta = 28 + 5 * math.sin(math.pi * (h - 9) / 12)
        prof.append((h * 60.0, K, ta))
    return prof


def selftest():
    ok = True

    def chk(n, c):
        nonlocal ok
        ok &= bool(c)
        print(f"[{'PASS' if c else 'FAIL'}] {n}")
    chk("Duval：純 CH4 → PD", duval1(100, 1, 0)[0] == "PD")
    chk("Duval：CH4 60/C2H4 38/C2H2 2 → T2", duval1(60, 38, 2)[0] == "T2")
    chk("Duval：C2H4 70/C2H2 5 → T3", duval1(25, 70, 5)[0] == "T3")
    chk("Duval：C2H2 40/C2H4 10 → D1", duval1(50, 10, 40)[0] == "D1")
    chk("Duval：C2H2 30/C2H4 30 → D2", duval1(40, 30, 30)[0] == "D2")
    chk("Duval：Reinhausen 範例（CH4 1313、C2H4 616、C2H2 2908）→ D1 或 D2", duval1(1313, 616, 2908)[0] in ("D1", "D2"))
    chk("老化率 98 °C = 1、104 °C = 2", abs(aging_rate(98) - 1) < 1e-9 and abs(aging_rate(104) - 2) < 1e-9)
    chk("熱升級紙 110 °C = 1", abs(aging_rate(110, True) - 1) < 1e-9)
    p = PRESETS["ONAN"]
    th = steady_hotspot(1.0, 20, p)
    chk("額定負載 20 °C 熱點 = 20+52+26 = 98 °C", abs(th - 98) < 1e-9)
    sim = thermal_sim([(0, 1.0, 20), (6000, 1.0, 20)], p)
    chk("動態模型穩態收斂至 98 °C", abs(sim["series"][-1][4] - 98) < 0.2)
    hf = harmonic_factors({5: 0.2, 7: 0.14})
    chk("FHL = (1+25·0.04+49·0.0196)/(1+0.04+0.0196)", abs(hf["FHL"] - (1 + 1.0 + 0.9604) / 1.0596) < 1e-9)
    chk("無諧波時 C57.110 降額 = 1.0", abs(c57110_derate(1.0, 0.1) - 1.0) < 1e-12)
    r = rating(1000, 22800, 380, 6, 1500, 11000, sk_mva=None)
    chk("1000 kVA 380 V 二次電流 1519 A", abs(r["I2_A"] - 1519.3) < 0.5)
    r2 = rating(1000, 22800, 380, 6, 1500, 11000, sk_mva=1e6)
    chk("無限大電源時短路電流 ≈ 1.1·KT·I2/uk 量級", 20 < r2["short_circuit"]["Ik3_kA"] < 30)
    pr = parallel([1000, 1000], [6, 5], 1800)
    chk("並聯：低阻抗者分擔較多", pr["share_kva"][1] > pr["share_kva"][0])
    print("自我測試：" + ("全部通過" if ok else "有失敗項目"))
    return ok


def _kvf(items):
    out = {}
    for it in items or []:
        k, v = it.split("="); out[k] = float(v)
    return out


def fmt(F):
    return "\n".join(f"[{f['level']}] {f['item']}" + (f"\n    可能原因：{f['possible_causes']}" if f['possible_causes'] != '—' else "")
                     + (f"\n    建議：{f['checks']}" if f['checks'] != '—' else "") for f in F)


def main():
    ap = argparse.ArgumentParser(description="中壓配電變壓器分析")
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("rating")
    for k, hlp in (("kva", "額定容量 kVA"), ("v1", "一次側線電壓 V"), ("v2", "二次側線電壓 V"), ("uk", "短路阻抗 %"),
                   ("p0", "無載損 W（非 kW）"), ("pk", "負載損（額定、參考溫度）W（非 kW）")):
        a.add_argument(f"--{k}", type=float, required=True, help=hlp)
    a.add_argument("--load-kva", type=float); a.add_argument("--pf", type=float, default=0.9)
    a.add_argument("--harm", nargs="*", help="h=Ih/I1，例 5=0.2 7=0.12"); a.add_argument("--pec", type=float, help="PEC-R（pu）")
    a.add_argument("--type", choices=["dry", "oil"], default="dry")
    a.add_argument("--sk-mva", type=float, help="一次側系統短路容量 MVA"); a.add_argument("--xr-src", type=float, default=10)
    a.add_argument("--cable-r", type=float, default=0.0, help="二次側電纜電阻 Ω"); a.add_argument("--cable-x", type=float, default=0.0)
    a.add_argument("--icu", type=float, help="低壓斷路器 Icu kA")
    a.add_argument("--kwh", type=float, help="電價／kWh"); a.add_argument("--years", type=int, default=20)
    a.add_argument("--rate", type=float, default=0.03); a.add_argument("--price", type=float)
    a.add_argument("--vector", default="Dyn11"); a.add_argument("--json")
    t = sub.add_parser("thermal")
    t.add_argument("--kva", type=float); t.add_argument("--profile"); t.add_argument("--K", type=float)
    t.add_argument("--theta-a", type=float, default=30); t.add_argument("--hours", type=float, default=24)
    t.add_argument("--preset", choices=list(PRESETS), default="ONAN")
    t.add_argument("--set", nargs="*", help="覆寫參數，例 d_or=55 d_hr=23 R=7")
    t.add_argument("--class", dest="cls", choices=["dist", "medium"], default="medium")
    t.add_argument("--upgraded", action="store_true", help="熱升級絕緣紙"); t.add_argument("--plot"); t.add_argument("--json")
    d = sub.add_parser("dga")
    for k in ("h2", "ch4", "c2h6", "c2h4", "c2h2", "co", "co2"):
        d.add_argument(f"--{k}", type=float, default=0.0)
    d.add_argument("--history", help="CSV：day,H2,CH4,C2H6,C2H4,C2H2,CO,CO2（取最後兩筆算速率，並以最後一筆判讀）")
    d.add_argument("--limits", nargs="*", help="典型值上限，例 H2=100 C2H2=2（依 IEC 60599／IEEE C57.104 與油樣條件）")
    d.add_argument("--json")
    i = sub.add_parser("insulation")
    for k in ("ir1", "ir10", "ir15s", "ir60s", "tand", "temp", "ratio-nom"):
        i.add_argument(f"--{k}", type=float)
    i.add_argument("--rw", type=float, nargs="*"); i.add_argument("--ratio", type=float, nargs="*")
    pa = sub.add_parser("parallel")
    pa.add_argument("--kva", type=float, nargs="+", required=True); pa.add_argument("--uk", type=float, nargs="+", required=True)
    pa.add_argument("--load-kva", type=float, required=True); pa.add_argument("--ratio-diff", type=float, default=0.0)
    sub.add_parser("demo"); sub.add_parser("selftest")
    x = ap.parse_args()

    if x.cmd == "selftest":
        sys.exit(0 if selftest() else 1)
    if x.cmd == "rating":
        R = rating(x.kva, x.v1, x.v2, x.uk, x.p0, x.pk, x.load_kva, x.pf, _kvf(x.harm) or None, x.pec, x.type,
                   x.sk_mva, x.xr_src, 1.05, x.cable_r, x.cable_x, x.icu, x.kwh, x.years, x.rate, x.price, vector=x.vector)
        print(rating_report(R, x.kva))
        if x.json:
            json.dump(R, open(x.json, "w", encoding="utf-8"), ensure_ascii=False, indent=2)
    elif x.cmd == "thermal":
        p = dict(PRESETS[x.preset]); p.update(_kvf(x.set))
        prof = load_profile_csv(x.profile, x.kva) if x.profile else [(0, x.K or 1.0, x.theta_a), (x.hours * 60, x.K or 1.0, x.theta_a)]
        S = thermal_sim(prof, p, upgraded=x.upgraded)
        lim = LIMITS_7[x.cls]["normal"]
        kmax = max_steady_load(x.theta_a, p, lim[1], lim[2], upgraded=x.upgraded)
        kv1 = max_steady_load(x.theta_a, p, 200, 200, V_target=1.0, upgraded=x.upgraded)
        print(f"=== 熱點溫度與老化（{x.preset}，{'熱升級紙' if x.upgraded else '一般牛皮紙'}）===")
        print(f"最高頂油 {S['theta_o_max']:.1f} °C，最高熱點 {S['theta_h_max']:.1f} °C；平均老化率 V = {S['V_mean']:.2f}；"
              f"壽命損失 {S['LOL_min']/60:.1f} h（{S['duration_min']/60:.1f} h 期間，相當於 {S['LOL_days_per_day']:.2f} 天/天）")
        print(f"環境 {x.theta_a} °C 下：連續負載上限（熱點 {lim[1]} °C、頂油 {lim[2]} °C）= {kmax:.2f} pu；老化率 V ≤ 1 之連續負載 = {kv1:.2f} pu")
        if S["theta_h_max"] > lim[1]:
            print(f"[WARN] 熱點超過一般循環負載限值 {lim[1]} °C（IEC 60076-7）")
        if x.plot:
            plot_thermal(S, x.plot)
        if x.json:
            json.dump({k: v for k, v in S.items() if k != "series"}, open(x.json, "w"), indent=2)
    elif x.cmd == "dga":
        g = {"H2": x.h2, "CH4": x.ch4, "C2H6": x.c2h6, "C2H4": x.c2h4, "C2H2": x.c2h2, "CO": x.co, "CO2": x.co2}
        hist = None
        if x.history:
            hist = []
            with open(x.history, encoding="utf-8-sig") as fh:
                for r in csv.DictReader(fh):
                    hist.append((float(r["day"]), {k: float(v) for k, v in r.items() if k != "day" and v}))
            g = hist[-1][1]
        R = dga(g, _kvf(x.limits) or None, hist)
        print("=== 油中氣體分析（DGA）===")
        print("ppm：" + "、".join(f"{k} {v:g}" for k, v in g.items()) + f"；TDCG {R['TDCG_ppm']:.0f}")
        print(fmt(R["findings"]))
        if x.json:
            json.dump(R, open(x.json, "w", encoding="utf-8"), ensure_ascii=False, indent=2, default=str)
    elif x.cmd == "insulation":
        R = insulation(x.ir1, x.ir10, x.ir15s, x.ir60s, x.tand, x.temp, x.rw, x.ratio, getattr(x, "ratio_nom"))
        print("=== 現場試驗判讀 ===\n" + fmt(R["findings"]))
    elif x.cmd == "parallel":
        R = parallel(x.kva, x.uk, x.load_kva, x.ratio_diff)
        print("=== 並聯運轉 ===")
        for k, (s, l) in enumerate(zip(R["share_kva"], R["loading_pct"]), 1):
            print(f"T{k}：分擔 {s:.0f} kVA（負載率 {l:.1f}%）")
        print(f"不過載之最大總負載 {R['max_total_kva_without_overload']:.0f} kVA（額定總和 {sum(x.kva):.0f} kVA）")
        if "circulating_pu_of_T1" in R:
            print(f"變比差 {x.ratio_diff}% 造成之環流 ≈ {R['circulating_pu_of_T1']*100:.1f}% × T1 額定電流")
        for n in R["notes"]:
            print("• " + n)
    elif x.cmd == "demo":
        print(rating_report(rating(1500, 22800, 380, 6, 1800, 13500, 1250, 0.95, {5: 0.18, 7: 0.10, 11: 0.06, 13: 0.04, 3: 0.08},
                                   0.08, "dry", 500, 10, 1.05, 0, 0, 50, 4.0, 20, 0.03, 2.2e6), 1500))
        p = PRESETS["ONAN"]
        S = thermal_sim(demo_profile(), p)
        print(f"\n=== 熱模型示範（ONAN，24 h，含 14–16 時 1.3 pu）===\n最高熱點 {S['theta_h_max']:.1f} °C，"
              f"壽命損失 {S['LOL_min']/60:.1f} h／24 h（老化率平均 {S['V_mean']:.2f}）")
        plot_thermal(S, "transformer_thermal_demo.png")
        R = dga({"H2": 180, "CH4": 95, "C2H6": 40, "C2H4": 160, "C2H2": 4, "CO": 520, "CO2": 1300}, {"H2": 100, "C2H4": 50, "C2H2": 2})
        print("\n=== DGA 示範 ===\n" + fmt(R["findings"]))


def plot_thermal(S, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    s = S["series"]
    t = [o[0] / 60 for o in s]
    fig, ax = plt.subplots(2, 1, figsize=(9, 5.5), sharex=True)
    ax[0].plot(t, [o[4] for o in s], color="#d1495b", label="hot-spot")
    ax[0].plot(t, [o[3] for o in s], color="#edae49", label="top-oil")
    ax[0].plot(t, [o[2] for o in s], color="#888", lw=0.8, label="ambient")
    ax[0].axhline(120, color="k", ls="--", lw=0.6); ax[0].axhline(98, color="k", ls=":", lw=0.6)
    ax[0].set_ylabel("°C"); ax[0].legend(frameon=False, fontsize=8, ncol=3)
    a2 = ax[1]; a2.plot(t, [o[1] for o in s], color="#3b7dd8", label="load K [pu]"); a2.set_ylabel("K [pu]")
    a3 = a2.twinx(); a3.semilogy(t, [o[5] for o in s], color="#2a9d8f", lw=0.9, label="ageing V"); a3.set_ylabel("V")
    a2.set_xlabel("time [h]")
    for a in ax:
        a.grid(alpha=0.25)
    fig.tight_layout(); fig.savefig(path, dpi=130); plt.close(fig)


def _run_cli():
    """輸入錯誤（檔案、欄位、參數範圍）以一行訊息結束，不顯示程式追蹤。"""
    try:
        main()
    except (ValueError, KeyError, FileNotFoundError) as e:
        print(f"錯誤：{e}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    _run_cli()
