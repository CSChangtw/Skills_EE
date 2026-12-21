#!/usr/bin/env python3
"""
hvdc.py — 資料中心高壓直流（HVDC）配電分析、評估與除錯：240／336／380 VDC 與 800 VDC（±400 V）

子指令：
  arch      供電鏈效率比較：傳統 AC UPS、240/336/380 VDC 整流系統、800 VDC（SST 或整流）——
            各級效率連乘、配電線損、年損失電能、電費、冷卻耗電、碳排
  cable     直流饋線／匯流排線徑：電流、迴路電阻（溫度修正）、壓降、線損，依壓降上限選最小標稱截面；
            並比較 54 VDC、415 VAC、240/380/800 VDC 在同一壓降準則下所需銅量
  fault     直流短路電流：電池、電容器組（DC bus／整流器輸出電容）、限流整流器之部分電流疊加；
            數值解等效電路，得峰值 ip、達峰時間 tp、準穩態 Ik、上升／衰減時間常數、I²t、故障迴路 L/R，
            並與斷路器 DC 遮斷容量及額定時間常數比對
  arc       直流電弧閃絡入射能量（NFPA 70E Annex D 最大功率法）、電弧閃絡邊界、箱體倍率
  holdup    DC bus 電容：斷電保持時間、AI 機櫃脈動負載（功率擺動）緩衝、負載步階之 dV/dt
  imd       不接地（IT）直流系統絕緣：以「不平衡電橋」兩次量測求正、負極對地絕緣電阻，判定劣化極性
  log       DC bus 錄波 CSV 除錯：漣波 Vpp／RMS、欠壓／過壓事件、負載步階壓降與恢復時間、
            正負極對地電壓不對稱（絕緣劣化趨勢）
  demo / selftest

依據與預設（詳見 references/hvdc.md）：
  • 短路計算採 IEC 61660-1 之部分電流疊加與標準近似函數 i1/i2 觀念；各分支以 R-L(-C) 等效電路數值求解，
    不使用標準圖表查值。鉛酸電池「最大短路」以充飽之開路電壓與製造商內阻；鋰電池以製造商短路電流或內阻
  • 電弧能量：NFPA 70E Annex D 最大功率法 Iarc = 0.5·Ibf、IE = 0.01·Vsys·Iarc·Tarc/D²（cal/cm²，D 以 cm），
    屬保守上限；箱體內可乘倍率（文獻建議至多約 3）
  • 架構效率之預設級效率為示意值，交付時須以製造商型錄或實測值覆寫（--config）
  • 碳排係數預設 0.466 kg CO2e/kWh（經濟部能源署 114 年度產業電力排碳係數），請依盤查年度覆寫
  • 線徑僅以壓降與線損選取；載流量、短路耐受、敷設方式須另依「用戶用電設備裝置規則」或 IEC 60364-5-52 檢核

用法範例：
  python hvdc.py arch --load-kw 1000 --length 60 --drop 1
  python hvdc.py cable --p-kw 200 --v 800 --length 50 --drop 1
  python hvdc.py fault --battery 864,0.08,20e-6 --cap 0.02,0.002,2e-6,864 --rect 1200,0.002 --rf 0.003 --lf 5e-6 --plot sc.png
  python hvdc.py arc --v 800 --ibf 20000 --t 0.05 --d 45.72 --box 3
  python hvdc.py holdup --p-kw 1000 --t-ms 10 --v1 800 --v2 700
  python hvdc.py imd --u 800 --v1 395 --v2 210 --ra 100e3 --rb 2e6
  python hvdc.py log --data bus.csv --vnom 800 --plot bus.png
"""
from __future__ import annotations
import argparse
import csv
import json
import math
import sys

CO2_DEFAULT = 0.466          # kg CO2e/kWh，經濟部能源署 114 年度產業電力排碳係數
HOURS = 8760.0

# 導體電阻率（20 °C）與溫度係數：IEC 60028 退火銅、IEC 60889 硬抽鋁
MATERIAL = {
    "cu": {"rho20": 1.7241e-8, "alpha": 0.00393, "density": 8890.0},
    "al": {"rho20": 2.8264e-8, "alpha": 0.00403, "density": 2703.0},
}
STD_MM2 = [1.5, 2.5, 4, 6, 10, 16, 25, 35, 50, 70, 95, 120, 150, 185, 240, 300, 400, 500, 630]


def rho(material="cu", temp_c=70.0):
    m = MATERIAL[material]
    return m["rho20"] * (1 + m["alpha"] * (temp_c - 20.0))


# ============================================================================
# 1. 供電鏈效率比較
# ============================================================================
# 示意預設值：僅供架構比較之起點，交付時須以型錄／實測覆寫
DEFAULT_ARCH = {
    "AC UPS 415 VAC": {"v": 415.0, "kind": "ac3", "pf": 0.95,
                       "stages": [["MV/LV transformer", 0.990], ["double-conversion UPS", 0.960],
                                  ["PDU", 0.995], ["server PSU AC→54 V", 0.945]]},
    "HVDC 240 VDC": {"v": 240.0, "kind": "dc",
                     "stages": [["MV/LV transformer", 0.990], ["HVDC rectifier", 0.965],
                                ["server PSU DC→54 V", 0.960]]},
    "HVDC 380 VDC": {"v": 380.0, "kind": "dc",
                     "stages": [["MV/LV transformer", 0.990], ["HVDC rectifier", 0.970],
                                ["server PSU DC→54 V", 0.965]]},
    "800 VDC (SST)": {"v": 800.0, "kind": "dc",
                      "stages": [["SST MV AC→800 VDC", 0.980], ["rack DC/DC 800→54 V", 0.975]]},
}


def dist_loss_kw(p_kw, v, kind, length_m, area_mm2, material="cu", temp_c=70.0, pf=1.0, parallel=1):
    """配電段線損（kW）。dc：兩線迴路；ac3：三相三線（忽略電抗與中性線）。"""
    if not length_m or not area_mm2:
        return 0.0, 0.0
    r1 = rho(material, temp_c) * length_m / (area_mm2 * 1e-6) / parallel     # 單根導體電阻
    if kind == "dc":
        i = p_kw * 1e3 / v
        return 2 * i * i * r1 / 1e3, i
    i = p_kw * 1e3 / (math.sqrt(3) * v * pf)
    return 3 * i * i * r1 / 1e3, i


def dist_by_drop(p_kw, v, kind, length_m, drop_pct, material="cu", temp_c=70.0, pf=1.0):
    """各架構依同一壓降準則選線：回傳 (線損 kW, 電流 A, 每導體截面 mm², 銅量 kg)。
    DC 兩線：線損比例 = ΔV/V；AC 三相（僅電阻）：線損比例 = (ΔV/V)/pf²。"""
    m = MATERIAL[material]
    r_spec = rho(material, temp_c)
    d = drop_pct / 100
    p = p_kw * 1e3
    if kind == "dc":
        i = p / v
        a = r_spec * 2 * length_m * p / (d * v * v)
        return p_kw * d, i, a * 1e6, m["density"] * a * length_m * 2
    i = p / (math.sqrt(3) * v * pf)
    a = r_spec * length_m * p / (d * v * v)
    return p_kw * d / (pf * pf), i, a * 1e6, m["density"] * a * length_m * 3


def arch_compare(load_kw, archs=None, length_m=0.0, area_mm2=0.0, material="cu", temp_c=70.0,
                 kwh_price=4.0, cop=4.0, co2=CO2_DEFAULT, parallel=1, drop_pct=None):
    """load_kw：IT 端（54 V 母線後）負載。由負載端往上游反推各級輸入功率。
    配電段二擇一：drop_pct（各架構依同一壓降選線，較符合實務）或 area_mm2（同一導體截面，比較線損）。"""
    archs = archs or DEFAULT_ARCH
    rows = []
    for name, a in archs.items():
        stages = a["stages"]
        # 配電段位於「最後一級轉換器」之前（例：UPS／整流器輸出到機櫃 PSU 輸入）
        p = load_kw
        detail = []
        p = p / stages[-1][1]
        detail.append((stages[-1][0], stages[-1][1]))
        a_mm2 = cu_kg = None
        if drop_pct and length_m:
            dl, i_dist, a_mm2, cu_kg = dist_by_drop(p, a["v"], a["kind"], length_m, drop_pct, material, temp_c, a.get("pf", 1.0))
        else:
            dl, i_dist = dist_loss_kw(p, a["v"], a["kind"], length_m, area_mm2, material, temp_c, a.get("pf", 1.0), parallel)
        p += dl
        for st in reversed(stages[:-1]):
            p = p / st[1]
            detail.insert(0, (st[0], st[1]))
        loss = p - load_kw
        eff = load_kw / p
        e_loss_mwh = loss * HOURS / 1e3
        e_cool_mwh = e_loss_mwh / cop if cop else 0.0
        rows.append({
            "arch": name, "v_dist": a["v"], "kind": a["kind"], "stages": detail, "n_conv": len(stages),
            "cond_mm2": None if a_mm2 is None else round(a_mm2, 1), "copper_kg": None if cu_kg is None else round(cu_kg, 1),
            "i_dist_a": round(i_dist, 1), "dist_loss_kw": round(dl, 2), "input_kw": round(p, 2),
            "eff_pct": round(eff * 100, 2), "loss_kw": round(loss, 2),
            "loss_mwh_y": round(e_loss_mwh, 1), "cooling_mwh_y": round(e_cool_mwh, 1),
            "cost_kntd_y": round((e_loss_mwh + e_cool_mwh) * 1e3 * kwh_price / 1e3, 1),
            "co2_t_y": round((e_loss_mwh + e_cool_mwh) * co2, 1),
        })
    base = rows[0]
    for r in rows:
        r["save_vs_first_mwh_y"] = round(base["loss_mwh_y"] + base["cooling_mwh_y"] - r["loss_mwh_y"] - r["cooling_mwh_y"], 1) + 0.0
    return rows


def arch_report(rows, load_kw, length_m, area_mm2, kwh_price, co2, drop_pct=None):
    dist = (f"配電段 {length_m:g} m、各架構依壓降 {drop_pct:g}% 選線" if drop_pct and length_m
            else (f"配電段 {length_m:g} m、同一截面 {area_mm2:g} mm²（每極）" if length_m else "未計配電段"))
    out = [f"IT 負載 {load_kw:g} kW；{dist}；電價 {kwh_price:g} 元/kWh；碳排 {co2:g} kg/kWh",
           "",
           f"{'架構':<18}{'轉換級':>6}{'配電電流A':>10}{'線損kW':>8}{'總效率%':>9}{'損失kW':>8}{'損失+冷卻MWh/y':>15}{'費用千元/y':>11}{'碳排t/y':>8}{'較首列節省MWh/y':>16}"]
    for r in rows:
        out.append(f"{r['arch']:<18}{r['n_conv']:>6}{r['i_dist_a']:>10.0f}{r['dist_loss_kw']:>8.2f}{r['eff_pct']:>9.2f}{r['loss_kw']:>8.1f}"
                   f"{r['loss_mwh_y'] + r['cooling_mwh_y']:>15.1f}{r['cost_kntd_y']:>11.0f}{r['co2_t_y']:>8.1f}{r['save_vs_first_mwh_y']:>16.1f}")
    if rows and rows[0].get("copper_kg") is not None:
        out.append("")
        out.append("配電導體（僅電阻計，載流量另檢核）：" + "；".join(f"{r['arch']} 每導體 {r['cond_mm2']:,.0f} mm²、銅 {r['copper_kg']:,.0f} kg" for r in rows))
    out.append("")
    for r in rows:
        out.append(f"  {r['arch']}：" + " × ".join(f"{n} {e*100:.1f}%" for n, e in r["stages"]))
    out.append("注意：級效率為示意值，結論須以製造商於實際負載率之效率資料覆寫（--config）後再下。")
    return "\n".join(out)


# ============================================================================
# 2. 線徑與銅量
# ============================================================================
def cable_size(p_kw, v, length_m, drop_pct, material="cu", temp_c=70.0, parallel=1, bipolar=False):
    """直流兩線迴路。bipolar=True 表 ±V/2 系統，正負兩導體對地各半，負載跨接 ±（中性點不載流之平衡情形）。"""
    i = p_kw * 1e3 / v
    r_spec = rho(material, temp_c)
    need = r_spec * 2 * length_m * i / (drop_pct / 100 * v) / parallel * 1e6   # mm²
    pick = next((s for s in STD_MM2 if s >= need), None)
    res = {"i_a": round(i, 1), "need_mm2": round(need, 2), "pick_mm2": pick, "parallel": parallel,
           "material": material, "temp_c": temp_c, "bipolar": bipolar}
    if pick:
        r_loop = r_spec * 2 * length_m / (pick * 1e-6) / parallel
        res.update({"r_loop_mohm": round(r_loop * 1e3, 3), "drop_v": round(i * r_loop, 2),
                    "drop_pct": round(i * r_loop / v * 100, 3), "loss_kw": round(i * i * r_loop / 1e3, 3),
                    "loss_pct": round(i * i * r_loop / (p_kw * 1e3) * 100, 3)})
    else:
        res["note"] = "超出 630 mm² 標稱截面，請增加並聯數（--parallel）或改用匯流排（busway）"
    return res


def copper_compare(p_kw, length_m, drop_pct, material="cu", temp_c=70.0, pf=0.95):
    """同一壓降百分比準則下，各配電電壓所需導體截面與總質量（僅電阻，忽略電抗、中性線、載流量）。"""
    m = MATERIAL[material]
    r_spec = rho(material, temp_c)
    p = p_kw * 1e3
    d = drop_pct / 100
    rows = []
    for name, v, kind in [("54 VDC", 54.0, "dc"), ("415 VAC 3φ", 415.0, "ac3"), ("240 VDC", 240.0, "dc"),
                          ("380 VDC", 380.0, "dc"), ("800 VDC", 800.0, "dc")]:
        if kind == "dc":
            a = r_spec * 2 * length_m * p / (d * v * v)          # m²
            n_cond = 2
            i = p / v
        else:
            # 線電壓壓降 ≈ √3·I·R·cosφ，I = P/(√3·V·cosφ) → ΔV/V = P·R/V²
            a = r_spec * length_m * p / (d * v * v)
            n_cond = 3
            i = p / (math.sqrt(3) * v * pf)
        mass = m["density"] * a * length_m * n_cond
        rows.append({"system": name, "i_a": round(i, 1), "area_mm2_per_cond": round(a * 1e6, 1),
                     "conductors": n_cond, "mass_kg": round(mass, 1)})
    ref = next(r for r in rows if r["system"] == "415 VAC 3φ")["mass_kg"]
    for r in rows:
        r["mass_vs_415vac"] = round(r["mass_kg"] / ref, 3)
    return rows


# ============================================================================
# 3. 直流短路電流
# ============================================================================
def parse_triplet(s, n):
    vals = [float(x) for x in s.split(",")]
    if len(vals) != n:
        raise ValueError(f"需要 {n} 個以逗號分隔之數值：{s}")
    return vals


def dc_fault(batteries=(), caps=(), rects=(), rf=1e-3, lf=1e-6, t_end=0.05, t_clear=0.01):
    """
    batteries：[(E, R, L)]；caps：[(C, R, L, V0)]；rects：[(I_lim, t_rise)]（限流整流器視為電流源，
    以一階上升至限流值，忽略故障前負載電流）。各分支串聯至共同母線，母線經 Rf、Lf 至故障點。
    回傳時間序列與特徵值。
    """
    import numpy as np
    from scipy.integrate import solve_ivp
    LMIN = 1e-9
    nb, nc = len(batteries), len(caps)
    Lb = [max(b[2], LMIN) for b in batteries]
    Lc = [max(c[2], LMIN) for c in caps]
    Lf = max(lf, LMIN)

    def ir(t):
        return sum(I * (1 - math.exp(-t / max(tr, 1e-9))) for I, tr in rects)

    def dir_(t):
        return sum(I / max(tr, 1e-9) * math.exp(-t / max(tr, 1e-9)) for I, tr in rects)

    def node_v(t, y):
        ib = y[:nb]; ic = y[nb:nb + nc]; vc = y[nb + nc:nb + 2 * nc]; i_f = y[-1]
        num = dir_(t) + rf * i_f / Lf
        den = 1 / Lf
        for k, (E, R, _) in enumerate(batteries):
            num += (E - R * ib[k]) / Lb[k]; den += 1 / Lb[k]
        for k, (C, R, _, _) in enumerate(caps):
            num += (vc[k] - R * ic[k]) / Lc[k]; den += 1 / Lc[k]
        return num / den

    def f(t, y):
        v = node_v(t, y)
        d = np.zeros_like(y)
        for k, (E, R, _) in enumerate(batteries):
            d[k] = (E - R * y[k] - v) / Lb[k]
        for k, (C, R, _, _) in enumerate(caps):
            d[nb + k] = (y[nb + nc + k] - R * y[nb + k] - v) / Lc[k]
            d[nb + nc + k] = -y[nb + k] / C
        d[-1] = (v - rf * y[-1]) / Lf
        return d

    y0 = np.zeros(nb + 2 * nc + 1)
    for k, c in enumerate(caps):
        y0[nb + nc + k] = c[3]
    taus = [lb / max(b[1] + rf, 1e-9) for lb, b in zip(Lb, batteries)] + \
           [lc / max(c[1] + rf, 1e-9) for lc, c in zip(Lc, caps)] + [Lf / max(rf, 1e-9)]
    taus += [c[0] * (c[1] + rf) for c in caps]
    taus += [tr for _, tr in rects]
    max_step = max(min(t for t in taus if t > 0) / 20, 1e-8)
    t_eval = np.unique(np.concatenate([np.linspace(0, min(t_end, 50 * min(taus)), 4000), np.linspace(0, t_end, 4000)]))
    sol = solve_ivp(f, (0, t_end), y0, method="LSODA", t_eval=t_eval, max_step=max_step, rtol=1e-7, atol=1e-6)
    t = sol.t
    i_f = sol.y[-1]
    parts = {}
    for k in range(nb):
        parts[f"battery{k+1}"] = sol.y[k]
    for k in range(nc):
        parts[f"cap{k+1}"] = sol.y[nb + k]
    if rects:
        parts["rectifier"] = np.array([ir(x) for x in t])
    kp = int(np.argmax(i_f))
    ip, tp = float(i_f[kp]), float(t[kp])
    ik = float(i_f[-1])
    # 上升時間常數：近似函數 i1 = ip(1−e^{−t/τ1})/(1−e^{−tp/τ1})，以達 ip·0.632 之時間估計
    k63 = int(np.argmax(i_f >= 0.632 * ip)) if ip > 0 else 0
    tau1 = float(t[k63])
    # 衰減時間常數：峰值後降至 Ik + (ip−Ik)/e 之時間
    tau2 = None
    if ip > ik * 1.02 and kp < len(t) - 2:
        target = ik + (ip - ik) / math.e
        after = np.where(i_f[kp:] <= target)[0]
        if len(after):
            tau2 = float(t[kp + after[0]] - tp)
    didt = float(np.max(np.diff(i_f) / np.diff(t)))
    m = t <= t_clear
    i2t = float(np.trapezoid(i_f[m] ** 2, t[m])) if hasattr(np, "trapezoid") else float(np.trapz(i_f[m] ** 2, t[m]))
    # 故障迴路時間常數（以電池分支＋共同路徑；DC 斷路器以此與型錄額定時間常數比對）
    loop_tau = None
    if batteries:
        Rb = 1 / sum(1 / b[1] for b in batteries) if all(b[1] > 0 for b in batteries) else 0
        Lbp = 1 / sum(1 / l for l in Lb)
        loop_tau = (Lbp + Lf) / max(Rb + rf, 1e-12)
    at_peak = {k: round(float(v[kp]), 1) for k, v in parts.items()}
    res = {"ip_a": round(ip, 1), "tp_ms": round(tp * 1e3, 4), "ik_a": round(ik, 1),
           "tau1_ms": round(tau1 * 1e3, 4), "tau2_ms": None if tau2 is None else round(tau2 * 1e3, 3),
           "didt_max_a_per_us": round(didt / 1e6, 2), "i2t_a2s": round(i2t, 1), "t_clear_ms": t_clear * 1e3,
           "loop_tau_ms": None if loop_tau is None else round(loop_tau * 1e3, 3),
           "contrib_at_peak_a": at_peak, "ik_contrib_a": {k: round(float(v[-1]), 1) for k, v in parts.items()}}
    return res, (t, i_f, parts)


def fault_check(res, icu_ka=None, tau_rated_ms=None, fuse_i2t=None):
    fs = []
    if icu_ka:
        worst = max(res["ip_a"], res["ik_a"]) / 1e3
        lvl = "FAIL" if res["ik_a"] / 1e3 > icu_ka else ("WARN" if worst > icu_ka else "OK")
        fs.append({"level": lvl, "item": "斷路器 DC 遮斷容量",
                   "msg": f"準穩態 Ik {res['ik_a']/1e3:.2f} kA、峰值 ip {res['ip_a']/1e3:.2f} kA；Icu(DC) {icu_ka:g} kA"
                          + ("；峰值超過 Icu，需確認斷路器之限流特性與製造商 DC 短路試驗條件" if lvl == "WARN" else "")})
    if tau_rated_ms and res["loop_tau_ms"] is not None:
        lvl = "FAIL" if res["loop_tau_ms"] > tau_rated_ms else "OK"
        fs.append({"level": lvl, "item": "故障迴路時間常數 L/R",
                   "msg": f"計算 {res['loop_tau_ms']:.2f} ms；斷路器型錄額定時間常數 {tau_rated_ms:g} ms"
                          + ("；超過時遮斷能力須降額或改選" if lvl == "FAIL" else "")})
    if fuse_i2t:
        lvl = "WARN" if res["i2t_a2s"] < fuse_i2t else "OK"
        fs.append({"level": lvl, "item": "熔絲 I²t",
                   "msg": f"{res['t_clear_ms']:g} ms 內故障 I²t {res['i2t_a2s']:.3g} A²s；熔絲熔斷 I²t {fuse_i2t:.3g} A²s"
                          + ("；故障能量不足以在設定時間內熔斷，選擇性或清除時間需重新檢討" if lvl == "WARN" else "")})
    if res["didt_max_a_per_us"] > 100:
        fs.append({"level": "WARN", "item": "電流上升率",
                   "msg": f"最大 di/dt {res['didt_max_a_per_us']:.0f} A/µs，電容器組貢獻主導；機械式斷路器尚未動作前峰值即出現，"
                          "需評估固態斷路器、預充／限流電抗或電容器分段保護"})
    return fs


def plot_fault(t, i_f, parts, res, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for a, tmax, ttl in ((ax[0], max(res["tp_ms"] * 6e-3, 2e-4), "first ms (peak)"), (ax[1], t[-1], "full window")):
        m = t <= tmax
        a.plot(t[m] * 1e3, i_f[m] / 1e3, lw=2, color="#1f3b73", label="fault current")
        for k, v in parts.items():
            a.plot(t[m] * 1e3, v[m] / 1e3, lw=1, alpha=.8, label=k)
        a.set_xlabel("t [ms]"); a.set_ylabel("kA"); a.set_title(ttl, fontsize=10); a.grid(alpha=.25)
    ax[0].axvline(res["tp_ms"], color="#d9480f", ls=":", lw=1)
    ax[0].annotate(f"ip {res['ip_a']/1e3:.2f} kA @ {res['tp_ms']:.3f} ms", (res["tp_ms"], res["ip_a"] / 1e3),
                   xytext=(6, -14), textcoords="offset points", fontsize=8, color="#d9480f")
    ax[1].legend(frameon=False, fontsize=8)
    fig.suptitle(f"DC short circuit: ip={res['ip_a']/1e3:.2f} kA, Ik={res['ik_a']/1e3:.2f} kA, L/R={res['loop_tau_ms']} ms", fontsize=10)
    fig.tight_layout(); fig.savefig(path, dpi=130); plt.close(fig)


# ============================================================================
# 4. 直流電弧閃絡（最大功率法）
# ============================================================================
def dc_arc(v, ibf, t_arc, d_cm=45.72, box=1.0, threshold=1.2):
    iarc = 0.5 * ibf
    ie = 0.01 * v * iarc * t_arc / d_cm ** 2 * box             # cal/cm²
    afb_cm = math.sqrt(0.01 * v * iarc * t_arc * box / threshold)
    p_arc = 0.25 * v * ibf                                     # 最大電弧功率 V²/(4R)
    return {"iarc_a": round(iarc, 1), "ie_cal_cm2": round(ie, 2), "ie_j_cm2": round(ie * 4.184, 2),
            "afb_cm": round(afb_cm, 1), "p_arc_max_kw": round(p_arc / 1e3, 1), "d_cm": d_cm, "box": box,
            "t_arc_s": t_arc}


# ============================================================================
# 5. DC bus 電容：保持時間、脈動負載、負載步階
# ============================================================================
def holdup(p_w, t_s, v1, v2):
    return 2 * p_w * t_s / (v1 * v1 - v2 * v2)


def pulse_buffer(dp_w, f_hz, v, dv):
    """方波功率擺動 ±ΔP/2、頻率 f：半週期內需由電容吸放之能量 ΔE = (ΔP/2)·(1/(2f))；ΔE ≈ C·V·ΔV。"""
    de = dp_w / 2 / (2 * f_hz)
    return de / (v * dv), de


# ============================================================================
# 6. 絕緣電阻（不平衡電橋法）
# ============================================================================
def par(a, b):
    if a is None or math.isinf(a):
        return b
    if b is None or math.isinf(b):
        return a
    return a * b / (a + b)


def imd_bridge(u, v1, v2, ra, rb=math.inf):
    """
    u：極間電壓；v1：正極對地電壓（狀態 1）；v2：於正極與地之間並接已知電阻 Ra 後之正極對地電壓（狀態 2）；
    rb：系統原有之平衡（放電）電阻，每極對地各一只（無則 inf）。
    回傳正、負極對地絕緣電阻 Rp、Rn（Ω）。
    """
    if not (0 < v1 < u and 0 < v2 < v1):
        raise ValueError("需 0 < V2 < V1 < U（並接 Ra 後正極對地電壓應下降）")
    x = v1 / (u - v1)          # Rp'/Rn'
    y = v2 / (u - v2)          # (Rp'||Ra)/Rn'
    rp_eff = ra * (x / y - 1)
    rn_eff = rp_eff / x

    def strip(r_eff):
        if math.isinf(rb):
            return r_eff
        g = 1 / r_eff - 1 / rb
        return math.inf if g <= 0 else 1 / g
    return strip(rp_eff), strip(rn_eff)


def imd_report(u, rp, rn, alarm_ohm_per_v=100.0):
    riso = par(rp, rn)
    thr = alarm_ohm_per_v * u
    fs = []
    lvl = "FAIL" if riso < thr else ("WARN" if riso < 5 * thr else "OK")
    weak = "正極" if rp < rn else "負極"
    ratio = max(rp, rn) / min(rp, rn) if min(rp, rn) > 0 else math.inf
    fs.append({"level": lvl, "item": "系統絕緣電阻",
               "msg": f"Rp {fmt_r(rp)}、Rn {fmt_r(rn)}、並聯 {fmt_r(riso)}（{riso/u:.0f} Ω/V）；警報設定 {fmt_r(thr)}（{alarm_ohm_per_v:g} Ω/V）"})
    if ratio > 3:
        fs.append({"level": "WARN" if lvl == "OK" else lvl, "item": "劣化極性",
                   "msg": f"{weak}對地絕緣較低（兩極比 {ratio:.1f}）。依序斷開該極各分路，觀察正負極對地電壓是否回復對稱以定位"})
    v_pos_pe = u * par(rp, math.inf) / (rp + rn) if not math.isinf(rp + rn) else u / 2
    return fs, {"rp_ohm": rp, "rn_ohm": rn, "riso_ohm": riso, "ohm_per_v": riso / u,
                "v_pos_pe_expected": round(v_pos_pe, 1), "v_neg_pe_expected": round(u - v_pos_pe, 1)}


def fmt_r(r):
    if math.isinf(r):
        return "∞"
    for k, s in ((1e6, "MΩ"), (1e3, "kΩ")):
        if r >= k:
            return f"{r/k:.3g} {s}"
    return f"{r:.3g} Ω"


# ============================================================================
# 7. DC bus 錄波 CSV 分析
# ============================================================================
def load_csv(path):
    import numpy as np
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rd = csv.DictReader(fh)
        cols = {k.strip().lower(): [] for k in rd.fieldnames}
        keys = {k: k.strip().lower() for k in rd.fieldnames}
        for row in rd:
            for k, v in row.items():
                try:
                    cols[keys[k]].append(float(v))
                except (TypeError, ValueError):
                    cols[keys[k]].append(float("nan"))
    return {k: np.array(v) for k, v in cols.items()}


def pick(cols, names):
    for n in names:
        if n in cols:
            return cols[n]
    return None


def merge_events(t, mask, min_gap):
    ev = []
    idx = __import__("numpy").where(mask)[0]
    if len(idx) == 0:
        return ev
    s = p = idx[0]
    for k in idx[1:]:
        if t[k] - t[p] > min_gap:
            ev.append((s, p)); s = k
        p = k
    ev.append((s, p))
    return ev


def analyze_log(cols, vnom=None, sag_pct=10.0, swell_pct=10.0, win_s=0.02, istep=None, band_pct=1.0,
                ripple_lim_pct=1.0, t_ignore_before=0.0):
    import numpy as np
    t = pick(cols, ["t", "time", "time_s"])
    v = pick(cols, ["v", "vbus", "v_bus", "voltage"])
    if t is None or v is None:
        raise ValueError("CSV 需含時間欄（t／time）與母線電壓欄（v／vbus）")
    i = pick(cols, ["i", "ibus", "i_bus", "current"])
    vp = pick(cols, ["v_pos_pe", "vp_pe", "v+pe"])
    vn = pick(cols, ["v_neg_pe", "vn_pe", "v-pe"])
    keep = t >= t_ignore_before
    t, v = t[keep], v[keep]
    i = i[keep] if i is not None else None
    vp = vp[keep] if vp is not None else None
    vn = vn[keep] if vn is not None else None
    dt = float(np.median(np.diff(t)))
    vnom = vnom or float(np.median(v))
    fs = []
    summary = {"fs_hz": round(1 / dt, 1), "duration_s": round(float(t[-1] - t[0]), 4), "vnom": vnom,
               "v_mean": round(float(np.mean(v)), 2), "v_min": round(float(np.min(v)), 2), "v_max": round(float(np.max(v)), 2)}
    # 漣波：以視窗計 Vpp，取中位數（排除暫態視窗影響）
    n = max(int(win_s / dt), 4)
    vpp = [float(np.ptp(v[k:k + n])) for k in range(0, len(v) - n, n)]
    rms = [float(np.std(v[k:k + n])) for k in range(0, len(v) - n, n)]
    if vpp:
        r_pp = float(np.median(vpp)); r_rms = float(np.median(rms))
        summary.update({"ripple_vpp": round(r_pp, 3), "ripple_rms": round(r_rms, 3),
                        "ripple_pct": round(r_pp / vnom * 100, 3)})
        lvl = "WARN" if r_pp / vnom * 100 > ripple_lim_pct else "OK"
        fs.append({"level": lvl, "item": "母線漣波",
                   "msg": f"Vpp 中位數 {r_pp:.2f} V（{r_pp/vnom*100:.2f}%）、RMS {r_rms:.2f} V；判定上限 {ripple_lim_pct:g}%"
                          + ("。檢查整流模組均流、輸出電容 ESR 老化、單模組故障或 PFC 異常" if lvl == "WARN" else "")})
        # 主要漣波頻率
        vv = v - np.mean(v)
        spec = np.abs(np.fft.rfft(vv * np.hanning(len(vv))))
        fr = np.fft.rfftfreq(len(vv), dt)
        m = fr > 5
        if m.any():
            summary["ripple_f_hz"] = round(float(fr[m][np.argmax(spec[m])]), 1)
    # 欠壓／過壓事件
    for name, mask, lvl_ in (("欠壓", v < vnom * (1 - sag_pct / 100), "FAIL"), ("過壓", v > vnom * (1 + swell_pct / 100), "FAIL")):
        for s, e in merge_events(t, mask, 2 * dt):
            ext = float(np.min(v[s:e + 1])) if name == "欠壓" else float(np.max(v[s:e + 1]))
            fs.append({"level": lvl_, "item": f"母線{name}",
                       "msg": f"t = {t[s]:.4f}–{t[e]:.4f} s（{(t[e]-t[s])*1e3:.1f} ms），極值 {ext:.1f} V（{(ext/vnom-1)*100:+.1f}%）"})
    # 負載步階
    steps = []
    if i is not None:
        ni = max(int(0.002 / dt), 1)
        di = i[ni:] - i[:-ni]
        thr = istep or max(0.2 * float(np.ptp(i)), 1e-9)
        cand = np.where(np.abs(di) >= thr)[0]
        last = -1e9
        for k in cand:
            if t[k] - last < 0.05:
                continue
            last = t[k]
            k0 = k + ni
            w = (t >= t[k0]) & (t <= t[k0] + 0.05)
            pre = float(np.median(v[max(k - int(0.01 / dt), 0):k + 1]))
            seg_v = v[w]; seg_t = t[w]
            if len(seg_v) < 3:
                continue
            up = di[k] > 0
            ext = float(np.min(seg_v)) if up else float(np.max(seg_v))
            post = float(np.median(v[(t > t[k0] + 0.05) & (t < t[k0] + 0.08)])) if np.any((t > t[k0] + 0.05) & (t < t[k0] + 0.08)) else pre
            out = np.where(np.abs(seg_v - post) > band_pct / 100 * vnom)[0]
            rec = float(seg_t[out[-1]] - seg_t[0]) if len(out) else 0.0
            steps.append({"t": round(float(t[k0]), 4), "di_a": round(float(di[k]), 1), "dv_v": round(ext - pre, 2),
                          "dv_pct": round((ext - pre) / vnom * 100, 2), "recovery_ms": round(rec * 1e3, 2)})
        for s_ in steps:
            lvl = "WARN" if abs(s_["dv_pct"]) > 5 or s_["recovery_ms"] > 20 else "OK"
            fs.append({"level": lvl, "item": "負載步階響應",
                       "msg": f"t = {s_['t']} s，ΔI {s_['di_a']:+.0f} A → ΔV {s_['dv_v']:+.1f} V（{s_['dv_pct']:+.2f}%），"
                              f"恢復至 ±{band_pct:g}% 需 {s_['recovery_ms']:.1f} ms"
                              + ("。壓降或恢復過大：檢查整流器電壓迴路頻寬、DC bus 電容量、線路電感（L·di/dt）" if lvl == "WARN" else "")})
    # 絕緣（正負極對地）不對稱
    if vp is not None and vn is not None:
        asym = (vp - vn) / np.maximum(np.abs(vp) + np.abs(vn), 1e-9)
        a_end = float(np.median(asym[-max(len(asym) // 10, 1):]))
        a_beg = float(np.median(asym[:max(len(asym) // 10, 1)]))
        summary.update({"pe_asym_start": round(a_beg, 3), "pe_asym_end": round(a_end, 3)})
        lvl = "WARN" if abs(a_end) > 0.2 else "OK"
        weak = "正極" if a_end < 0 else "負極"
        fs.append({"level": lvl, "item": "對地電壓不對稱",
                   "msg": f"(V+pe − V−pe)/(|V+pe|+|V−pe|) 由 {a_beg:+.2f} 變為 {a_end:+.2f}"
                          + (f"；{weak}對地電壓偏低，表示{weak}對地絕緣下降。以 imd 子指令（並接已知電阻）量化" if lvl == "WARN" else "")})
    return summary, steps, fs


def plot_log(cols, summary, steps, path, vnom):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    t = pick(cols, ["t", "time", "time_s"]); v = pick(cols, ["v", "vbus", "v_bus", "voltage"])
    i = pick(cols, ["i", "ibus", "i_bus", "current"])
    vp = pick(cols, ["v_pos_pe", "vp_pe", "v+pe"]); vn = pick(cols, ["v_neg_pe", "vn_pe", "v-pe"])
    rows = 1 + (i is not None) + (vp is not None)
    fig, ax = plt.subplots(rows, 1, figsize=(11, 2.6 * rows), sharex=True)
    ax = ax if rows > 1 else [ax]
    ax[0].plot(t, v, lw=.7, color="#1f3b73"); ax[0].axhline(vnom, color="k", lw=.6, ls=":")
    ax[0].set_ylabel("V bus [V]"); ax[0].grid(alpha=.25)
    ax[0].set_title(f"DC bus: ripple {summary.get('ripple_vpp', 0):.2f} Vpp, min {summary['v_min']} V, max {summary['v_max']} V", fontsize=10)
    for s in steps:
        ax[0].axvline(s["t"], color="#d9480f", lw=.6, ls="--")
    r = 1
    if i is not None:
        ax[r].plot(t, i, lw=.7, color="#0b7a5c"); ax[r].set_ylabel("I [A]"); ax[r].grid(alpha=.25); r += 1
    if vp is not None:
        ax[r].plot(t, vp, lw=.7, label="V+ to PE"); ax[r].plot(t, vn, lw=.7, label="V− to PE")
        ax[r].set_ylabel("V [V]"); ax[r].legend(frameon=False, fontsize=8); ax[r].grid(alpha=.25)
    ax[-1].set_xlabel("t [s]")
    fig.tight_layout(); fig.savefig(path, dpi=130); plt.close(fig)


def demo_log(path, seed=1):
    """合成 800 VDC 母線：300 Hz 漣波、負載 30%→100% 步階（AI 訓練負載擺動）、一次 4 ms 欠壓、負極對地絕緣漸降。"""
    import numpy as np
    rng = np.random.default_rng(seed)
    fs = 20000.0
    t = np.arange(0, 1.0, 1 / fs)
    i = np.where((t > 0.30) & (t < 0.62), 1250.0, 375.0)
    v = 800 + 1.2 * np.sin(2 * np.pi * 300 * t) + rng.normal(0, 0.15, t.size)
    for t0, dI in ((0.30, 875.0), (0.62, -875.0)):
        m = t >= t0
        tau = 0.003
        v[m] += -dI * 0.012 * np.exp(-(t[m] - t0) / tau) * np.cos(2 * np.pi * 120 * (t[m] - t0))
    sag = (t > 0.80) & (t < 0.804)
    v[sag] -= 110
    asym = np.linspace(0.0, 0.45, t.size)                 # 負極絕緣下降 → V−pe 變小
    vp = 400 * (1 + asym) + rng.normal(0, 0.3, t.size)
    vn = v - vp
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["t", "v", "i", "v_pos_pe", "v_neg_pe"])
        for row in zip(t, v, i, vp, vn):
            w.writerow([f"{row[0]:.6f}", f"{row[1]:.3f}", f"{row[2]:.1f}", f"{row[3]:.2f}", f"{row[4]:.2f}"])
    return path


# ============================================================================
# 共用輸出
# ============================================================================
def print_findings(fs):
    for f in fs:
        print(f"[{f['level']:<4}] {f['item']}：{f['msg']}")


def dump(obj, path):
    if path:
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(obj, fh, ensure_ascii=False, indent=2, default=lambda o: None if (isinstance(o, float) and math.isinf(o)) else str(o))


# ============================================================================
# 自我測試
# ============================================================================
def selftest():
    ok = True

    def chk(n, c):
        nonlocal ok
        ok &= bool(c)
        print(f"[{'PASS' if c else 'FAIL'}] {n}")

    # 線徑：200 kW、800 V、50 m、1% → I = 250 A；需求截面 = ρ·2L·I/(ΔV)
    c = cable_size(200, 800, 50, 1.0, "cu", 20.0)
    need = 1.7241e-8 * 100 * 250 / 8 * 1e6
    chk(f"線徑：800 VDC 200 kW 50 m 1% 壓降 需 {need:.1f} mm²", abs(c["need_mm2"] - need) < 0.05 and c["pick_mm2"] == 70)
    cc = {r["system"]: r for r in copper_compare(1000, 50, 1.0)}
    chk("同壓降準則：800 VDC 銅量為 400 VDC 級之 (380/800)² 倍",
        abs(cc["800 VDC"]["mass_kg"] / cc["380 VDC"]["mass_kg"] - (380 / 800) ** 2) < 1e-3)
    chk("同壓降準則：54 VDC 銅量遠大於 415 VAC（> 30 倍）", cc["54 VDC"]["mass_vs_415vac"] > 30)
    # 架構：無配電段時效率 = 級效率連乘
    rows = {r["arch"]: r for r in arch_compare(1000)}
    chk("架構效率 = 各級連乘（800 VDC：0.98×0.975）", abs(rows["800 VDC (SST)"]["eff_pct"] - 98.0 * 0.975) < 0.01)
    rd = {r["arch"]: r for r in arch_compare(1000, length_m=60, drop_pct=1.0)}
    chk("同壓降選線：DC 架構配電線損 = 1% 之上游功率", abs(rd["800 VDC (SST)"]["dist_loss_kw"] - 1000 / 0.975 * 0.01) < 0.01)
    chk("同壓降選線：800 VDC 銅量 < 415 VAC 銅量", rd["800 VDC (SST)"]["copper_kg"] < rd["AC UPS 415 VAC"]["copper_kg"])
    # 保持時間
    C = holdup(1e6, 0.01, 800, 700)
    chk("保持時間：1 MW、10 ms、800→700 V → C = 2Pt/(V1²−V2²) = 0.1333 F", abs(C - 2e4 / 150000) < 1e-9)
    Cp, de = pulse_buffer(700e3, 1.0, 800, 8)
    chk("脈動緩衝：ΔP 700 kW、1 Hz、ΔV 8 V → ΔE = 350 kW×0.5 s = 175 kJ、C = 27.34 F", abs(de - 175000) < 1e-6 and abs(Cp - 175000 / 6400) < 1e-9)
    # 電弧：最大功率法
    a = dc_arc(800, 20000, 0.1, 45.72)
    chk("電弧：800 V、20 kA、0.1 s、45.72 cm → IE = 0.01·V·0.5Ibf·T/D² = 3.83 cal/cm²",
        abs(a["ie_cal_cm2"] - 0.01 * 800 * 10000 * 0.1 / 45.72 ** 2) < 0.01)
    chk("電弧閃絡邊界處能量 = 1.2 cal/cm²", abs(dc_arc(800, 20000, 0.1, a["afb_cm"])["ie_cal_cm2"] - 1.2) < 0.01)
    # 絕緣電橋：設定 Rp=200 kΩ、Rn=2 MΩ、Rb=4 MΩ、Ra=100 kΩ，正演算 V1、V2 後反解
    U, Rp, Rn, Rb, Ra = 800.0, 200e3, 2e6, 4e6, 100e3
    rp1, rn1 = par(Rp, Rb), par(Rn, Rb)
    V1 = U * rp1 / (rp1 + rn1); rp2 = par(rp1, Ra); V2 = U * rp2 / (rp2 + rn1)
    ep, en = imd_bridge(U, V1, V2, Ra, Rb)
    chk("絕緣電橋：反解 Rp、Rn 誤差 < 0.1%", abs(ep / Rp - 1) < 1e-3 and abs(en / Rn - 1) < 1e-3)
    fs, _ = imd_report(U, ep, en, 100)
    chk("絕緣電橋：判定正極劣化", any("正極" in f["msg"] for f in fs))
    # 短路：純電池 R-L → Ik = E/(R+Rf)、τ = (L+Lf)/(R+Rf)
    r, _ = dc_fault(batteries=[(800, 0.05, 50e-6)], rf=0.01, lf=10e-6, t_end=0.02)
    chk(f"短路：電池 RL 迴路 Ik = E/(R+Rf) = 13333 A（得 {r['ik_a']:.0f}）", abs(r["ik_a"] - 800 / 0.06) / (800 / 0.06) < 0.01)
    chk(f"短路：L/R = 1.0 ms（得 {r['loop_tau_ms']}）、63% 上升時間 ≈ τ（得 {r['tau1_ms']:.3f} ms）",
        abs(r["loop_tau_ms"] - 1.0) < 1e-6 and abs(r["tau1_ms"] - 1.0) < 0.05)
    # 短路：電容器 RLC 過阻尼放電，與解析解 i = V0/(L(s1−s2))·(e^{s1 t} − e^{s2 t}) 比對
    C0, R0, L0, V0 = 0.01, 0.004, 2e-9, 800.0
    r2, _ = dc_fault(caps=[(C0, 0.002, 1e-9, V0)], rf=0.002, lf=1e-9, t_end=0.002)
    al, w0 = R0 / (2 * L0), 1 / math.sqrt(L0 * C0)
    s1, s2 = -al + math.sqrt(al * al - w0 * w0), -al - math.sqrt(al * al - w0 * w0)
    tpk = math.log(s2 / s1) / (s1 - s2)
    ipk = V0 / (L0 * (s1 - s2)) * (math.exp(s1 * tpk) - math.exp(s2 * tpk))
    chk(f"短路：電容 RLC 放電峰值與解析解 {ipk/1e3:.1f} kA 相符（得 {r2['ip_a']/1e3:.1f} kA）", abs(r2["ip_a"] / ipk - 1) < 0.005)
    chk(f"短路：達峰時間與解析解 {tpk*1e6:.2f} µs 相符（得 {r2['tp_ms']*1e3:.2f} µs）", abs(r2["tp_ms"] * 1e-3 / tpk - 1) < 0.03)
    chk(f"短路：電容衰減時間常數 ≈ R·C = 40 µs（得 {r2['tau2_ms']*1e3:.1f} µs）", abs(r2["tau2_ms"] * 1e3 - 40) < 2)
    # 短路：限流整流器 → 準穩態等於限流值
    r3, _ = dc_fault(rects=[(1500, 0.001)], rf=0.01, lf=1e-6, t_end=0.02)
    chk(f"短路：限流整流器 Ik = 1500 A（得 {r3['ik_a']:.0f}）", abs(r3["ik_a"] - 1500) < 2)
    # 錄波分析
    import tempfile, os
    p = os.path.join(tempfile.mkdtemp(), "bus.csv")
    demo_log(p)
    s, st, fs = analyze_log(load_csv(p), vnom=800)
    chk(f"錄波：漣波頻率 300 Hz（得 {s.get('ripple_f_hz')}）", abs(s.get("ripple_f_hz", 0) - 300) < 3)
    chk("錄波：偵測 0.80 s 欠壓事件", any(f["item"] == "母線欠壓" and "0.80" in f["msg"] for f in fs))
    chk(f"錄波：偵測 2 次負載步階（得 {len(st)}）", len(st) == 2)
    chk("錄波：判定負極對地絕緣下降", any(f["item"] == "對地電壓不對稱" and "負極" in f["msg"] and f["level"] == "WARN" for f in fs))
    print("自我測試：" + ("全部通過" if ok else "有失敗項目"))
    return ok


# ============================================================================
# CLI
# ============================================================================
def main():
    ap = argparse.ArgumentParser(description="資料中心高壓直流（HVDC）配電分析")
    sub = ap.add_subparsers(dest="cmd", required=True)

    a = sub.add_parser("arch", help="供電鏈效率比較")
    a.add_argument("--load-kw", type=float, help="IT 端負載 kW（--template 時免填）")
    a.add_argument("--length", type=float, default=0.0, help="配電段長度 m（單程）")
    a.add_argument("--area", type=float, default=0.0, help="配電段每極（每相）截面 mm²（同一導體比較）")
    a.add_argument("--drop", type=float, help="各架構依此壓降 % 分別選線（建議；與 --area 二擇一）")
    a.add_argument("--parallel", type=int, default=1); a.add_argument("--material", default="cu", choices=["cu", "al"])
    a.add_argument("--temp", type=float, default=70.0, help="導體溫度 °C")
    a.add_argument("--kwh", type=float, default=4.0, help="電價 元/kWh"); a.add_argument("--cop", type=float, default=4.0)
    a.add_argument("--co2", type=float, default=CO2_DEFAULT)
    a.add_argument("--config", help="JSON：覆寫或新增架構，格式同 DEFAULT_ARCH")
    a.add_argument("--template", action="store_true", help="印出預設架構 JSON 範本")
    a.add_argument("--json")

    c = sub.add_parser("cable", help="直流饋線線徑與銅量比較")
    c.add_argument("--p-kw", type=float, required=True); c.add_argument("--v", type=float, required=True)
    c.add_argument("--length", type=float, required=True, help="單程長度 m"); c.add_argument("--drop", type=float, default=1.0, help="壓降上限 %")
    c.add_argument("--material", default="cu", choices=["cu", "al"]); c.add_argument("--temp", type=float, default=70.0)
    c.add_argument("--parallel", type=int, default=1); c.add_argument("--bipolar", action="store_true", help="±V/2 系統")
    c.add_argument("--compare", action="store_true", help="同時比較 54 VDC／415 VAC／240／380／800 VDC 銅量")
    c.add_argument("--json")

    f = sub.add_parser("fault", help="直流短路電流")
    f.add_argument("--battery", action="append", default=[], help="E,R,L（V、Ω、H）；可重複")
    f.add_argument("--battery-isc", action="append", default=[], help="E,Isc,L：以製造商短路電流推得 R = E/Isc")
    f.add_argument("--cap", action="append", default=[], help="C,R,L,V0（F、Ω、H、V）；可重複")
    f.add_argument("--rect", action="append", default=[], help="I_lim,t_rise（A、s）；限流整流器")
    f.add_argument("--rf", type=float, default=1e-3, help="母線至故障點電阻 Ω（含電纜來回與接觸）")
    f.add_argument("--lf", type=float, default=1e-6, help="母線至故障點電感 H")
    f.add_argument("--t-end", type=float, default=0.05); f.add_argument("--t-clear", type=float, default=0.01)
    f.add_argument("--icu", type=float, help="斷路器 DC 遮斷容量 kA"); f.add_argument("--tau-rated", type=float, help="斷路器型錄額定時間常數 ms")
    f.add_argument("--fuse-i2t", type=float, help="熔絲熔斷 I²t A²s")
    f.add_argument("--plot"); f.add_argument("--json")

    r = sub.add_parser("arc", help="直流電弧閃絡入射能量")
    r.add_argument("--v", type=float, required=True); r.add_argument("--ibf", type=float, required=True, help="金屬性短路電流 A（可用 fault 之 Ik）")
    r.add_argument("--t", type=float, required=True, help="電弧持續（保護清除）時間 s")
    r.add_argument("--d", type=float, default=45.72, help="工作距離 cm（預設 18 in）")
    r.add_argument("--box", type=float, default=1.0, help="箱體倍率（開放空間 1；箱體內文獻建議至多約 3）")
    r.add_argument("--json")

    h = sub.add_parser("holdup", help="DC bus 電容：保持時間／脈動負載")
    h.add_argument("--p-kw", type=float, help="保持時間計算之負載 kW"); h.add_argument("--t-ms", type=float, help="保持時間 ms")
    h.add_argument("--v1", type=float, help="起始電壓 V"); h.add_argument("--v2", type=float, help="最低容許電壓 V")
    h.add_argument("--swing-kw", type=float, help="脈動負載功率擺動 ΔP kW（峰對峰）"); h.add_argument("--freq", type=float, help="擺動頻率 Hz")
    h.add_argument("--v", type=float, help="母線電壓 V"); h.add_argument("--dv", type=float, help="容許電壓擺動 V（峰對峰）")
    h.add_argument("--step-a", type=float, help="負載步階電流 A"); h.add_argument("--c", type=float, help="既有電容 F（計算 dV/dt）")

    m = sub.add_parser("imd", help="不平衡電橋法求兩極絕緣電阻")
    m.add_argument("--u", type=float, required=True, help="極間電壓 V"); m.add_argument("--v1", type=float, required=True, help="正極對地電壓（狀態 1）")
    m.add_argument("--v2", type=float, required=True, help="正極對地電壓（並接 Ra 後）"); m.add_argument("--ra", type=float, required=True, help="已知電阻 Ω")
    m.add_argument("--rb", type=float, default=math.inf, help="每極對地平衡電阻 Ω（無則省略）")
    m.add_argument("--alarm", type=float, default=100.0, help="警報門檻 Ω/V（工程常用值，依業主規範覆寫）")
    m.add_argument("--json")

    g = sub.add_parser("log", help="DC bus 錄波分析")
    g.add_argument("--data", required=True); g.add_argument("--vnom", type=float)
    g.add_argument("--sag", type=float, default=10.0); g.add_argument("--swell", type=float, default=10.0)
    g.add_argument("--ripple-lim", type=float, default=1.0, help="漣波判定上限 %Vnom")
    g.add_argument("--istep", type=float, help="負載步階判定 A（預設為電流範圍 20%）")
    g.add_argument("--band", type=float, default=1.0, help="恢復帶寬 %Vnom")
    g.add_argument("--t-ignore-before", type=float, default=0.0)
    g.add_argument("--plot"); g.add_argument("--json")

    sub.add_parser("demo"); sub.add_parser("selftest")
    A = ap.parse_args()

    if A.cmd == "selftest":
        sys.exit(0 if selftest() else 1)

    if A.cmd == "arch":
        if A.template:
            print(json.dumps(DEFAULT_ARCH, ensure_ascii=False, indent=2)); return
        if A.load_kw is None:
            ap.error("arch 需要 --load-kw")
        archs = dict(DEFAULT_ARCH)
        if A.config:
            with open(A.config, encoding="utf-8") as fh:
                archs.update(json.load(fh))
        else:
            print("（未提供 --config，使用示意級效率；請以型錄或實測值覆寫）")
        rows = arch_compare(A.load_kw, archs, A.length, A.area, A.material, A.temp, A.kwh, A.cop, A.co2, A.parallel, A.drop)
        print(arch_report(rows, A.load_kw, A.length, A.area, A.kwh, A.co2, A.drop)); dump(rows, A.json)

    elif A.cmd == "cable":
        res = cable_size(A.p_kw, A.v, A.length, A.drop, A.material, A.temp, A.parallel, A.bipolar)
        sys_txt = f"±{A.v/2:g} V（極間 {A.v:g} V）" if A.bipolar else f"{A.v:g} V"
        print(f"{A.p_kw:g} kW、{sys_txt}、單程 {A.length:g} m、壓降上限 {A.drop:g}%、{A.material.upper()} {A.temp:g} °C、並聯 {A.parallel}")
        print(f"  電流 {res['i_a']} A；所需截面 {res['need_mm2']} mm² → 選 {res.get('pick_mm2')} mm²")
        if res.get("pick_mm2"):
            print(f"  迴路電阻 {res['r_loop_mohm']} mΩ；壓降 {res['drop_v']} V（{res['drop_pct']}%）；線損 {res['loss_kw']} kW（{res['loss_pct']}%）")
        else:
            print("  " + res["note"])
        print("  ※ 僅依壓降選取；載流量、短路耐受（fault 子指令之 I²t）與敷設方式須另行檢核")
        out = {"cable": res}
        if A.compare:
            rows = copper_compare(A.p_kw, A.length, A.drop, A.material, A.temp)
            print(f"\n同一壓降準則（{A.drop:g}%）之導體需求（僅電阻；AC 忽略電抗與中性線）")
            print(f"{'系統':<12}{'電流A':>9}{'每導體mm²':>11}{'導體數':>7}{'總質量kg':>10}{'對415VAC':>10}")
            for r_ in rows:
                print(f"{r_['system']:<12}{r_['i_a']:>9.0f}{r_['area_mm2_per_cond']:>11.1f}{r_['conductors']:>7}{r_['mass_kg']:>10.1f}{r_['mass_vs_415vac']:>10.3f}")
            out["copper"] = rows
        dump(out, A.json)

    elif A.cmd == "fault":
        bats = [tuple(parse_triplet(s, 3)) for s in A.battery]
        for s in A.battery_isc:
            E, isc, L = parse_triplet(s, 3); bats.append((E, E / isc, L))
        caps = [tuple(parse_triplet(s, 4)) for s in A.cap]
        rects = [tuple(parse_triplet(s, 2)) for s in A.rect]
        if not (bats or caps or rects):
            ap.error("至少需指定一個電源分支（--battery／--battery-isc／--cap／--rect）")
        res, (t, i_f, parts) = dc_fault(bats, caps, rects, A.rf, A.lf, A.t_end, A.t_clear)
        print(f"峰值 ip {res['ip_a']/1e3:.3f} kA @ tp {res['tp_ms']:.4f} ms；準穩態 Ik {res['ik_a']/1e3:.3f} kA（t = {A.t_end*1e3:g} ms）")
        print(f"上升 τ1 ≈ {res['tau1_ms']:.4f} ms；衰減 τ2 ≈ {res['tau2_ms']} ms；故障迴路 L/R {res['loop_tau_ms']} ms；"
              f"最大 di/dt {res['didt_max_a_per_us']} A/µs；I²t（{A.t_clear*1e3:g} ms）{res['i2t_a2s']:.4g} A²s")
        print("峰值時各分支貢獻（A）：" + "、".join(f"{k} {v:,.0f}" for k, v in res["contrib_at_peak_a"].items()))
        print("準穩態各分支貢獻（A）：" + "、".join(f"{k} {v:,.0f}" for k, v in res["ik_contrib_a"].items()))
        fs = fault_check(res, A.icu, A.tau_rated, A.fuse_i2t)
        print_findings(fs)
        if A.plot:
            plot_fault(t, i_f, parts, res, A.plot)
        dump({"result": res, "findings": fs}, A.json)

    elif A.cmd == "arc":
        res = dc_arc(A.v, A.ibf, A.t, A.d, A.box)
        print(f"最大功率法（NFPA 70E Annex D）：Iarc = 0.5·Ibf = {res['iarc_a']:,.0f} A；最大電弧功率 {res['p_arc_max_kw']:,.0f} kW")
        print(f"工作距離 {A.d:g} cm、持續 {A.t:g} s、箱體倍率 {A.box:g} → 入射能量 {res['ie_cal_cm2']} cal/cm²（{res['ie_j_cm2']} J/cm²）")
        print(f"電弧閃絡邊界（1.2 cal/cm²）{res['afb_cm']:.0f} cm；PPE 弧額定值須 ≥ {math.ceil(res['ie_cal_cm2'])} cal/cm²")
        print("※ 最大功率法為保守上限；持續時間取保護裝置實際清除時間；電池系統另需考慮電池內阻使 Ibf 下降")
        dump(res, A.json)

    elif A.cmd == "holdup":
        done = False
        if A.p_kw and A.t_ms and A.v1 and A.v2:
            C = holdup(A.p_kw * 1e3, A.t_ms / 1e3, A.v1, A.v2)
            print(f"保持時間：{A.p_kw:g} kW、{A.t_ms:g} ms、{A.v1:g}→{A.v2:g} V → C = 2Pt/(V1²−V2²) = {C*1e3:.2f} mF"
                  f"（儲能 {0.5*C*(A.v1**2-A.v2**2)/1e3:.1f} kJ 可用）"); done = True
        if A.swing_kw and A.freq and A.v and A.dv:
            C, de = pulse_buffer(A.swing_kw * 1e3, A.freq, A.v, A.dv)
            print(f"脈動負載：ΔP {A.swing_kw:g} kW、{A.freq:g} Hz、母線 {A.v:g} V、容許擺動 {A.dv:g} V（峰對峰）→ 半週期能量 {de/1e3:.1f} kJ、"
                  f"C ≈ {C:.3g} F。電容量過大時改以電池／超級電容經 DC/DC 緩衝，或由整流器功率斜率限制分擔"); done = True
        if A.step_a and A.c:
            print(f"負載步階：ΔI {A.step_a:g} A、C {A.c*1e3:g} mF → 控制迴路反應前 dV/dt = ΔI/C = {A.step_a/A.c/1e3:.2f} V/ms"); done = True
        if not done:
            ap.error("請提供（--p-kw --t-ms --v1 --v2）或（--swing-kw --freq --v --dv）或（--step-a --c）")

    elif A.cmd == "imd":
        rp, rn = imd_bridge(A.u, A.v1, A.v2, A.ra, A.rb)
        fs, res = imd_report(A.u, rp, rn, A.alarm)
        print_findings(fs); dump({"result": res, "findings": fs}, A.json)

    elif A.cmd == "log":
        cols = load_csv(A.data)
        summary, steps, fs = analyze_log(cols, A.vnom, A.sag, A.swell, istep=A.istep, band_pct=A.band,
                                         ripple_lim_pct=A.ripple_lim, t_ignore_before=A.t_ignore_before)
        print("摘要：" + "、".join(f"{k}={v}" for k, v in summary.items()))
        print_findings(fs)
        if A.plot:
            plot_log(cols, summary, steps, A.plot, summary["vnom"])
        dump({"summary": summary, "steps": steps, "findings": fs}, A.json)

    elif A.cmd == "demo":
        print("=== arch：1 MW IT 負載、配電段 60 m、各架構依 1% 壓降選線 ===")
        print(arch_report(arch_compare(1000, length_m=60, drop_pct=1.0), 1000, 60, 0, 4.0, CO2_DEFAULT, 1.0))
        print("\n=== fault：800 VDC 母線（鋰電池＋DC bus 電容＋限流整流器）===")
        res, (t, i_f, parts) = dc_fault([(864, 0.08, 20e-6)], [(0.02, 0.002, 2e-6, 864)], [(1200, 0.002)], 0.003, 5e-6)
        print(json.dumps({k: res[k] for k in ("ip_a", "tp_ms", "ik_a", "loop_tau_ms", "didt_max_a_per_us")}, ensure_ascii=False))
        print_findings(fault_check(res, icu_ka=20, tau_rated_ms=15))
        plot_fault(t, i_f, parts, res, "hvdc_fault_demo.png")
        print("\n=== log：合成 800 VDC 母線錄波 ===")
        p = demo_log("hvdc_bus_demo.csv")
        cols = load_csv(p)
        s, st, fs = analyze_log(cols, 800)
        print_findings(fs)
        plot_log(cols, s, st, "hvdc_bus_demo.png", 800)
        print("輸出：hvdc_fault_demo.png、hvdc_bus_demo.csv、hvdc_bus_demo.png")


def _run_cli():
    """輸入錯誤（檔案、欄位、參數範圍）以一行訊息結束，不顯示程式追蹤。"""
    try:
        main()
    except (ValueError, KeyError, FileNotFoundError) as e:
        print(f"錯誤：{e}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    _run_cli()
