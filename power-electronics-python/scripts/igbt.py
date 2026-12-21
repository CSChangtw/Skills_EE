#!/usr/bin/env python3
"""
igbt.py — UPS 反流器／整流器 IGBT 功率模組分析：損失、接面溫度、功率循環壽命、健康監測

子指令：
  loss      逐點數值積分（一個基本週期）計算 2 階、3 階 NPC、3 階 T 型（TNPC）橋臂各元件之導通與切換損失；
            熱網路（Foster Zth、殼－散熱器、散熱器）求平均接面溫度與基本週期之 ΔTj 漣波；電壓利用率與突波檢核
  life      功率循環壽命：基本頻率熱循環＋任務曲線（負載／環境溫度時序）之雨流計數（ASTM E1049）＋Miner 累積
  health    VCE(on)／VF／Rth 量測趨勢 → 劣化百分比與壽終判定
  demo / selftest

模型與依據：
  • 損失：E_sw(I,V,Tj) = E(I)·(V/Vref)^Kv·[1 + TC·(Tj − Tref)]；E(I) 由資料表曲線點內插或 Eref·(I/Iref)^Ki；
    導通 v = V0 + r·i。預設 Kv、Ki、TC 為常見近似值，建議以實際資料表擬合覆寫。
  • 壽命：Semikron Danfoss AN 21-001 功率循環模型
      Nf = A0·A1^β·ΔTj^(−β)·ΔTj^α·exp(Ea/(kB·Tjm))·(C + ton^γ)/(C + 2^γ)·k_thickness，β = exp(−(ΔTj − T0)/λ)
    係數：有底板模組 A0 2.9e9、A1 60、T0 40 K、λ 17 K、α −4.3、Ea 4.5e−20 J、C 1、γ −0.75；
          無底板 C 0.38、γ −0.7；燒結晶片 A0 2.05e11、T0 38 K、Ea 2.54e−20 J、C 1.44、γ −1.21
    適用：ΔTj 30–120 K、ton 0.04–60 s、Tjm 32–127 °C；Nf 對應 15 % 失效機率（B15）；
    壽終判定：VCE／VF、Rth 或 ΔT 任一上升 20 %。
  • 本模組不內建任何特定型號之資料表數值；demo 參數為示意值。

用法：
  python igbt.py loss --config inv.json [--plot loss.png]
  python igbt.py loss --template > inv.json        （產生設定範本後依資料表填入）
  python igbt.py life --config inv.json --profile mission.csv
  python igbt.py health --data vce.csv   # VCE 須於相同電流與溫度下量測
"""
from __future__ import annotations
import argparse
import csv
import json
import math
import sys

SQ2 = math.sqrt(2)
KB = 1.38e-23

LIFE_MODELS = {   # Semikron Danfoss AN 21-001
    "baseplate": dict(A0=2.9e9, A1=60, T0=40, lam=17, alpha=-4.3, Ea=4.5e-20, C=1.0, gamma=-0.75),
    "no-baseplate": dict(A0=2.9e9, A1=60, T0=40, lam=17, alpha=-4.3, Ea=4.5e-20, C=0.38, gamma=-0.7),
    "sintered": dict(A0=2.05e11, A1=60, T0=38, lam=17, alpha=-4.3, Ea=2.54e-20, C=1.44, gamma=-1.21),
}
K_THICK = {"igbt<=1200V": 1.0, "igbt1700V": 0.65, "cal-diode": 0.65, "rectifier": 0.5, "sic<=1200V": 0.33}

TEMPLATE = {
    "_說明": "所有元件參數請依實際模組資料表填入（Tj 取設計最高運轉溫度之曲線）；以下為示意值，非任何特定型號",
    "topology": "TNPC", "vdc": 800, "v_ll_out": 400, "f_out": 60, "fsw": 16000,
    "s_kva": 100, "pf": 1.0, "load_pu": 1.0, "ta": 35, "legs_per_heatsink": 3,
    "rth_ha": 0.03, "tau_ha_s": 300, "life_model": "baseplate", "k_thickness": "igbt<=1200V",
    "ls_nH": 30, "di_dt_A_per_us": 3000,
    "devices": {
        "outer": {"vces": 1200,
                  "igbt": {"v0": 0.85, "r": 0.0028, "eon": [[0, 0], [200, 9.0], [400, 22.0], [600, 38.0]],
                           "eoff": [[0, 0], [200, 13.0], [400, 25.0], [600, 37.0]], "vref": 600, "tref": 150,
                           "kv": 1.3, "tc": 0.003},
                  "diode": {"v0": 0.95, "r": 0.0022, "erec": [[0, 0], [200, 8.0], [400, 13.0], [600, 16.0]],
                            "vref": 600, "tref": 150, "kv": 0.6, "tc": 0.006},
                  "rth_jc_igbt": [[0.012, 0.002], [0.040, 0.02], [0.030, 0.1], [0.008, 1.0]],
                  "rth_jc_diode": [[0.020, 0.002], [0.060, 0.02], [0.045, 0.1], [0.012, 1.0]],
                  "rth_ch": 0.018},
        "middle": {"vces": 650,
                   "igbt": {"v0": 0.75, "r": 0.0020, "eon": [[0, 0], [200, 2.5], [400, 6.0], [600, 11.0]],
                            "eoff": [[0, 0], [200, 4.0], [400, 8.5], [600, 13.0]], "vref": 400, "tref": 150,
                            "kv": 1.2, "tc": 0.003},
                   "diode": {"v0": 0.90, "r": 0.0020, "erec": [[0, 0], [200, 2.0], [400, 3.6], [600, 4.8]],
                             "vref": 400, "tref": 150, "kv": 0.6, "tc": 0.006},
                   "rth_jc_igbt": [[0.015, 0.002], [0.050, 0.02], [0.035, 0.1], [0.010, 1.0]],
                   "rth_jc_diode": [[0.025, 0.002], [0.070, 0.02], [0.050, 0.1], [0.015, 1.0]],
                   "rth_ch": 0.020}},
}


# ============================================================================
# 1. 元件模型
# ============================================================================
def e_curve(p, key, I, V, Tj):
    """切換能量（J）。曲線點單位 mJ；E(I) 線性內插，超出範圍以最後一段外插。"""
    pts = p.get(key)
    I = abs(I)
    if isinstance(pts, list):
        pts = sorted(pts)
        if I <= pts[0][0]:
            e = pts[0][1]
        else:
            e = None
            for (i1, e1), (i2, e2) in zip(pts, pts[1:]):
                if I <= i2:
                    e = e1 + (e2 - e1) * (I - i1) / (i2 - i1)
                    break
            if e is None:
                (i1, e1), (i2, e2) = pts[-2], pts[-1]
                e = e2 + (e2 - e1) * (I - i2) / (i2 - i1)
    else:
        e = p[key + "_ref"] * (I / p["iref"]) ** p.get("ki", 1.0)
    return max(e, 0.0) * 1e-3 * (V / p["vref"]) ** p.get("kv", 1.0) * (1 + p.get("tc", 0.0) * (Tj - p.get("tref", Tj)))


def v_cond(p, i):
    return p["v0"] + p["r"] * abs(i)


# ============================================================================
# 2. 橋臂損失（數值積分）
# ============================================================================
def leg_losses(cfg, Tj=None, npts=720):
    """回傳 {元件名: {cond, sw, total, series(瞬時損失 list)}}（每橋臂）。"""
    topo = cfg["topology"].upper()
    vdc, fsw = cfg["vdc"], cfg["fsw"]
    vph = cfg["v_ll_out"] / math.sqrt(3)
    M = SQ2 * vph / (vdc / 2)
    S = cfg["s_kva"] * 1e3 * cfg.get("load_pu", 1.0)
    Ipk = SQ2 * S / (3 * vph)
    phi = math.acos(max(-1, min(1, abs(cfg["pf"])))) * (1 if cfg["pf"] >= 0 else -1)
    if cfg["pf"] < 0:      # 整流（PFC）模式：功率反向，電流與電壓反相
        phi = math.pi - math.acos(min(1, abs(cfg["pf"])))
    devs = cfg["devices"]
    Tj = Tj or {}
    names = {"2L": ["T1", "D1"], "NPC": ["T1", "T2", "D1", "D2", "D5"], "TNPC": ["T1", "D1", "T2", "D3"]}[topo]
    res = {n: {"cond": 0.0, "sw": 0.0, "series": [0.0] * npts} for n in names}

    def grp(n):
        if topo == "2L":
            return devs.get("outer") or devs["default"]
        if topo == "NPC":
            return devs.get({"T1": "outer", "D1": "outer", "T2": "inner", "D2": "inner", "D5": "clamp"}[n]) or devs.get("outer") or devs["default"]
        return devs["outer"] if n in ("T1", "D1") else devs["middle"]

    def add(n, kind, power, k):
        if n not in res:
            return
        res[n][kind] += power / npts
        res[n]["series"][k] += power

    for k in range(npts):
        th = 2 * math.pi * k / npts
        m = M * math.sin(th)
        i = Ipk * math.sin(th - phi)
        ai = abs(i)
        if topo == "2L":
            d = (1 + m) / 2
            g = grp("T1")
            tj_t, tj_d = Tj.get("T1", 125), Tj.get("D1", 125)
            if i > 0:   # 上臂 IGBT 導通 d、切換；下臂二極體恢復（對稱計入 D1 之 i<0 區間）
                add("T1", "cond", d * v_cond(g["igbt"], i) * ai, k)
                add("T1", "sw", fsw * (e_curve(g["igbt"], "eon", ai, vdc, tj_t) + e_curve(g["igbt"], "eoff", ai, vdc, tj_t)), k)
            else:
                add("D1", "cond", d * v_cond(g["diode"], i) * ai, k)
                add("D1", "sw", fsw * e_curve(g["diode"], "erec", ai, vdc, tj_d), k)
            continue
        vs = vdc / 2
        if topo == "NPC":
            # 只計上半部元件（T1、T2、D1、D2、D5），下半部對稱
            go, gi, gc = grp("T1"), grp("T2"), grp("D5")
            if m >= 0:
                d = m
                if i > 0:
                    add("T1", "cond", d * v_cond(go["igbt"], i) * ai, k)
                    add("T2", "cond", v_cond(gi["igbt"], i) * ai, k)          # T2 全程導通
                    add("D5", "cond", (1 - d) * v_cond(gc["diode"], i) * ai, k)
                    add("T1", "sw", fsw * (e_curve(go["igbt"], "eon", ai, vs, Tj.get("T1", 125)) + e_curve(go["igbt"], "eoff", ai, vs, Tj.get("T1", 125))), k)
                    add("D5", "sw", fsw * e_curve(gc["diode"], "erec", ai, vs, Tj.get("D5", 125)), k)
                else:
                    add("D1", "cond", d * v_cond(go["diode"], i) * ai, k)
                    add("D2", "cond", d * v_cond(gi["diode"], i) * ai, k)
                    add("D1", "sw", fsw * e_curve(go["diode"], "erec", ai, vs, Tj.get("D1", 125)), k)
            else:
                d = -m
                if i > 0:
                    add("T2", "cond", (1 - d) * v_cond(gi["igbt"], i) * ai, k)   # 經 D5–T2 回中性點
                    add("D5", "cond", (1 - d) * v_cond(gc["diode"], i) * ai, k)
                    add("T2", "sw", fsw * (e_curve(gi["igbt"], "eon", ai, vs, Tj.get("T2", 125)) + e_curve(gi["igbt"], "eoff", ai, vs, Tj.get("T2", 125))), k)
                # i<0 且 m<0：T4/T3 導通（下半部），上半部無損失
            continue
        # TNPC：T1/D1 外側（Vdc 額定），T2/T3 中間背對背（以 T2＝i>0 路徑 IGBT、D3＝i>0 路徑二極體）
        go, gm = grp("T1"), grp("T2")
        if m >= 0:
            d = m
            if i > 0:
                add("T1", "cond", d * v_cond(go["igbt"], i) * ai, k)
                add("T2", "cond", (1 - d) * v_cond(gm["igbt"], i) * ai, k)
                add("D3", "cond", (1 - d) * v_cond(gm["diode"], i) * ai, k)
                add("T1", "sw", fsw * (e_curve(go["igbt"], "eon", ai, vs, Tj.get("T1", 125)) + e_curve(go["igbt"], "eoff", ai, vs, Tj.get("T1", 125))), k)
                add("D3", "sw", fsw * e_curve(gm["diode"], "erec", ai, vs, Tj.get("D3", 125)), k)
            else:
                add("D1", "cond", d * v_cond(go["diode"], i) * ai, k)
                add("D1", "sw", fsw * e_curve(go["diode"], "erec", ai, vs, Tj.get("D1", 125)), k)
                # (1−d) 期間經 T3＋D2（中間另一組），以對稱性等同下半週之 T2/D3 → 於 m<0 區段計入
        else:
            d = -m
            if i > 0:
                add("T2", "cond", (1 - d) * v_cond(gm["igbt"], i) * ai, k)
                add("D3", "cond", (1 - d) * v_cond(gm["diode"], i) * ai, k)
                add("T2", "sw", fsw * (e_curve(gm["igbt"], "eon", ai, vs, Tj.get("T2", 125)) + e_curve(gm["igbt"], "eoff", ai, vs, Tj.get("T2", 125))), k)
    for n in res:
        res[n]["total"] = res[n]["cond"] + res[n]["sw"]
    mult = {"2L": 2, "NPC": 2, "TNPC": 2}[topo]   # 上下半部對稱
    leg_total = sum(r["total"] for r in res.values()) * mult
    return res, {"M": M, "Ipk": Ipk, "phi_deg": math.degrees(phi), "leg_total_W": leg_total, "sym_mult": mult}


def foster_ripple(series, rth, f_out, cycles=40):
    """以 Foster 網路對週期性損失波形求穩態接面溫升漣波（相對殼溫）。"""
    n = len(series)
    dt = 1 / (f_out * n)
    st = [0.0] * len(rth)
    out = []
    for c in range(cycles):
        for k in range(n):
            p = series[k]
            tot = 0.0
            for j, (R, tau) in enumerate(rth):
                a = math.exp(-dt / tau)
                st[j] = st[j] * a + p * R * (1 - a)
                tot += st[j]
            if c == cycles - 1:
                out.append(tot)
    return min(out), max(out)


def analyze_loss(cfg):
    topo = cfg["topology"].upper()
    devs = cfg["devices"]
    Tj = {}
    for it in range(4):   # 損失－溫度迭代
        res, info = leg_losses(cfg, Tj)
        P_leg = info["leg_total_W"]
        P_hs = P_leg * cfg.get("legs_per_heatsink", 3)
        Th = cfg["ta"] + P_hs * cfg["rth_ha"]
        newTj = {}
        for n, r in res.items():
            g = devs["outer"] if (topo == "2L" or n in ("T1", "D1")) else (devs.get("middle") or devs.get("inner") or devs.get("clamp") or devs["outer"])
            if topo == "NPC" and n == "D5":
                g = devs.get("clamp") or devs.get("outer")
            key = "rth_jc_igbt" if n.startswith("T") else "rth_jc_diode"
            rjc = sum(R for R, _ in g[key])
            Tc = Th + r["total"] * g.get("rth_ch", 0)
            r["Tc"] = Tc
            r["Tj_avg"] = Tc + r["total"] * rjc
            lo, hi = foster_ripple(r["series"], g[key], cfg["f_out"])
            r["Tj_max"] = Tc + hi
            r["Tj_min"] = Tc + lo
            r["dTj_ripple"] = hi - lo
            newTj[n] = r["Tj_avg"]
        Tj = newTj
    P_out = cfg["s_kva"] * 1e3 * cfg.get("load_pu", 1.0) * abs(cfg["pf"])
    P_inv = info["leg_total_W"] * 3
    info.update({"P_inverter_W": P_inv, "eff_semiconductor_pct": P_out / (P_out + P_inv) * 100 if P_out else float("nan"),
                 "Th": Th, "P_heatsink_W": P_hs})
    # 電壓利用與突波
    chk = []
    vs = cfg["vdc"] if topo == "2L" else cfg["vdc"] / 2
    for gname, g in devs.items():
        if gname.startswith("_"):
            continue
        vblock = cfg["vdc"] if (topo == "2L" or (topo == "TNPC" and gname == "outer")) else vs
        over = cfg.get("ls_nH", 0) * 1e-9 * cfg.get("di_dt_A_per_us", 0) * 1e6
        util = (vblock + over) / g["vces"]
        chk.append((gname, vblock, over, util))
    info["voltage_check"] = chk
    return res, info


def loss_report(cfg, res, info):
    L = [f"=== IGBT 損失與熱分析（{cfg['topology']}，Vdc {cfg['vdc']} V，{cfg['s_kva']} kVA × {cfg.get('load_pu', 1)}，PF {cfg['pf']}，fsw {cfg['fsw']/1e3:g} kHz）===",
         f"調變比 M = {info['M']:.3f}，相電流峰值 {info['Ipk']:.1f} A，散熱器溫度 {info['Th']:.1f} °C（散熱器損失 {info['P_heatsink_W']:.0f} W）",
         f"{'元件':<5}{'導通 W':>9}{'切換 W':>9}{'合計 W':>9}{'Tc °C':>8}{'Tj平均':>8}{'Tj峰值':>8}{'ΔTj 漣波':>9}"]
    for n, r in res.items():
        L.append(f"{n:<5}{r['cond']:9.1f}{r['sw']:9.1f}{r['total']:9.1f}{r['Tc']:8.1f}{r['Tj_avg']:8.1f}{r['Tj_max']:8.1f}{r['dTj_ripple']:9.2f}")
    L.append(f"（表列為上半部元件；下半部對稱，橋臂損失 {info['leg_total_W']:.0f} W）")
    L.append(f"三相反流器半導體損失 {info['P_inverter_W']/1e3:.2f} kW → 半導體效率 {info['eff_semiconductor_pct']:.2f}%（不含濾波器、控制電源、風扇）")
    hot = max(res.items(), key=lambda kv: kv[1]["Tj_max"])
    L.append(f"最熱元件 {hot[0]}：Tj 峰值 {hot[1]['Tj_max']:.1f} °C（請與資料表 Tvj,op 比較，常見 150 或 175 °C，建議保留 ≥ 15–25 K 裕度）")
    for g, vb, ov, u in info["voltage_check"]:
        flag = "OK" if u <= 0.75 else "WARN"
        L.append(f"[{flag}] {g} 元件：阻斷 {vb:.0f} V＋關斷突波 {ov:.0f} V（Ls·di/dt）= {u*100:.0f}% VCES"
                 + ("" if u <= 0.75 else "（宇宙射線失效率與突波裕度偏緊，請依製造商 FIT 曲線檢核）"))
    return "\n".join(L)


# ============================================================================
# 3. 壽命
# ============================================================================
def nf_cycles(dTj, Tjm_C, ton, model="baseplate", kth=1.0):
    p = LIFE_MODELS[model]
    beta = math.exp(-(dTj - p["T0"]) / p["lam"])
    return (p["A0"] * p["A1"] ** beta * dTj ** (-beta) * dTj ** p["alpha"]
            * math.exp(p["Ea"] / (KB * (Tjm_C + 273.15))) * (p["C"] + ton ** p["gamma"]) / (p["C"] + 2 ** p["gamma"]) * kth)


def rainflow(series):
    """ASTM E1049 三點法雨流計數。回傳 [(range, mean, count)]，count 為 1 或 0.5。"""
    # 先取轉折點
    tp = []
    for x in series:
        if len(tp) >= 2 and (tp[-1] - tp[-2]) * (x - tp[-1]) >= 0:
            tp[-1] = x
        elif not tp or x != tp[-1]:
            tp.append(x)
    stack, out = [], []
    for x in tp:
        stack.append(x)
        while len(stack) >= 3:
            X = abs(stack[-1] - stack[-2]); Y = abs(stack[-2] - stack[-3])
            if X < Y:
                break
            if len(stack) == 3:
                out.append((Y, (stack[-2] + stack[-3]) / 2, 0.5))
                stack.pop(0)
            else:
                out.append((Y, (stack[-2] + stack[-3]) / 2, 1.0))
                last = stack.pop(); stack.pop(); stack.pop(); stack.append(last)
    for a, b in zip(stack, stack[1:]):
        out.append((abs(b - a), (a + b) / 2, 0.5))
    return out


def life(cfg, profile=None, op_fraction=1.0):
    """profile：[(hours, load_pu, ta)] 依時間排序，代表一年（或代表期，以 hours 總和換算一年）。"""
    model = cfg.get("life_model", "baseplate")
    kth = K_THICK.get(cfg.get("k_thickness", "igbt<=1200V"), 1.0)
    notes = []
    # (a) 基本頻率循環（額定點）
    res, info = analyze_loss(cfg)
    dmg_f = {}
    ton_f = 1 / (2 * cfg["f_out"])
    for n, r in res.items():
        dT = r["dTj_ripple"]
        if dT < 1.0:
            dmg_f[n] = 0.0
            continue
        Nf = nf_cycles(dT, (r["Tj_max"] + r["Tj_min"]) / 2, max(ton_f, 0.04), model, kth)
        dmg_f[n] = cfg["f_out"] * 3600 * 8760 * op_fraction / Nf
    notes.append(f"基本頻率 ΔTj 約 {max(r['dTj_ripple'] for r in res.values()):.1f} K、ton {ton_f*1e3:.0f} ms，"
                 "低於模型驗證範圍（ΔTj ≥ 30 K、ton ≥ 0.04 s）時屬外插，僅供比較")
    # (b) 任務曲線
    dmg_m = {n: 0.0 for n in res}
    cyc_summary = {}
    if profile:
        hours = sum(h for h, _, _ in profile)
        scale = 8760 / hours
        series = {n: [] for n in res}
        for h, K, ta in profile:
            c = dict(cfg); c["load_pu"] = max(K, 1e-3); c["ta"] = ta
            rr, _ = analyze_loss(c)
            for n in rr:
                series[n].append((rr[n]["Tj_avg"], h))
        for n, s in series.items():
            temps = [x for x, _ in s]
            cycles = rainflow(temps)
            mean_dur = sum(h for _, h in s) / max(len(s), 1) * 3600
            D = 0.0
            for rng, mean, cnt in cycles:
                if rng < 1.0:
                    continue
                Nf = nf_cycles(rng, mean, min(max(mean_dur, 0.04), 60), model, kth)
                D += cnt / Nf
            dmg_m[n] = D * scale
            cyc_summary[n] = {"cycles": len(cycles), "max_range_K": max((c[0] for c in cycles), default=0)}
        notes.append("任務曲線熱循環之 ton 以取樣間隔近似並限制於 60 s（模型上限）；長週期循環實際影響以焊層疲勞為主")
    total = {n: dmg_f[n] + dmg_m[n] for n in res}
    life_y = {n: (1 / d if d > 0 else float("inf")) for n, d in total.items()}
    return {"damage_fundamental_per_yr": dmg_f, "damage_mission_per_yr": dmg_m, "life_years_B15": life_y,
            "cycles": cyc_summary, "model": model, "notes": notes}


# ============================================================================
# 4. 健康監測
# ============================================================================
def health(rows, crit_pct=20.0, warn_pct=5.0):
    """rows：[(date, vce, [rth])]，需於相同電流與溫度下量測（或已溫度補償）。"""
    v0 = rows[0][1]
    out = []
    for d, v, *rest in rows:
        inc = (v - v0) / v0 * 100
        lvl = "FAIL" if inc >= crit_pct else ("WARN" if inc >= warn_pct else "OK")
        rec = {"date": d, "vce": v, "inc_pct": inc, "level": lvl}
        if rest and rest[0]:
            rinc = (rest[0] - rows[0][2]) / rows[0][2] * 100 if rows[0][2] else None
            rec["rth_inc_pct"] = rinc
        out.append(rec)
    # 線性外推達壽終之時間
    import numpy as np
    if len(rows) >= 3:
        x = np.arange(len(rows)); y = np.array([r["inc_pct"] for r in out])
        a, b = np.polyfit(x, y, 1)
        if a > 0:
            out[-1]["samples_to_criterion"] = (crit_pct - y[-1]) / a
    return out


# ============================================================================
# 5. 示範、自我測試
# ============================================================================
def demo_profile():
    """資料中心 UPS 代表日（每小時取樣，示意）：IT 負載日夜變化小，另加 2 h 低載（示範維護切換），環境 30–38 °C。"""
    prof = []
    for h in range(24):
        K = 0.45 + 0.08 * math.sin(2 * math.pi * (h - 6) / 24)
        ta = 34 + 4 * math.sin(2 * math.pi * (h - 9) / 24)
        prof.append((1.0, K, ta))
    prof += [(1.0, 0.1, 30), (1.0, 0.1, 30)]   # 維護低載
    return prof


def selftest():
    ok = True

    def chk(n, c):
        nonlocal ok
        ok &= bool(c)
        print(f"[{'PASS' if c else 'FAIL'}] {n}")
    nf = nf_cycles(60, 100, 2.0)
    chk(f"Semikron 模型 ΔTj 60 K、Tjm 100 °C、ton 2 s → Nf ≈ 4.1e5（得 {nf:.3g}）", 3.5e5 < nf < 4.7e5)
    chk("ΔTj 增加則壽命下降", nf_cycles(80, 100, 2) < nf_cycles(60, 100, 2))
    chk("Tjm 增加則壽命下降", nf_cycles(60, 120, 2) < nf_cycles(60, 80, 2))
    rf = rainflow([0, 10, 0, 10, 0])
    full = sum(c for r, m, c in rf if abs(r - 10) < 1e-9)
    chk("雨流：0-10-0-10-0 → 等效 2 個 10 K 循環", abs(full - 2.0) < 1e-9)
    cfg = json.loads(json.dumps(TEMPLATE)); cfg["topology"] = "2L"
    cfg["devices"]["outer"]["igbt"]["eon"] = [[0, 0], [100, 0]]; cfg["devices"]["outer"]["igbt"]["eoff"] = [[0, 0], [100, 0]]
    cfg["devices"]["outer"]["diode"]["erec"] = [[0, 0], [100, 0]]
    cfg["devices"]["outer"]["igbt"]["r"] = 0; cfg["devices"]["outer"]["diode"]["r"] = 0
    cfg["devices"]["outer"]["igbt"]["v0"] = 1.0; cfg["devices"]["outer"]["diode"]["v0"] = 1.0; cfg["pf"] = 1.0
    res, info = leg_losses(cfg)
    Ipk = info["Ipk"]; M = info["M"]
    exp_T = Ipk * (1 / (2 * math.pi) + M / 8)     # 解析式：V0·Î·(1/2π + M cosφ/8)
    chk(f"2 階 IGBT 導通損失與解析式一致（{res['T1']['cond']:.2f} vs {exp_T:.2f} W）", abs(res["T1"]["cond"] - exp_T) / exp_T < 0.01)
    exp_D = Ipk * (1 / (2 * math.pi) - M / 8)
    chk(f"2 階二極體導通損失與解析式一致（{res['D1']['cond']:.2f} vs {exp_D:.2f} W）", abs(res["D1"]["cond"] - exp_D) / exp_D < 0.01)
    h = health([("d0", 1.60, 0.1), ("d1", 1.65, 0.1), ("d2", 1.70, 0.11), ("d3", 1.95, 0.12)])
    chk("VCE 上升 21.9% → FAIL", h[-1]["level"] == "FAIL")
    print("自我測試：" + ("全部通過" if ok else "有失敗項目"))
    return ok


def plot_losses(res, info, path, title):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    names = list(res)
    ax[0].bar(names, [res[n]["cond"] for n in names], color="#3b7dd8", label="conduction")
    ax[0].bar(names, [res[n]["sw"] for n in names], bottom=[res[n]["cond"] for n in names], color="#d1495b", label="switching")
    ax[0].set_ylabel("W per device"); ax[0].legend(frameon=False); ax[0].set_title(title, fontsize=10)
    npts = len(next(iter(res.values()))["series"])
    th = [360 * k / npts for k in range(npts)]
    for n in names:
        ax[1].plot(th, res[n]["series"], lw=1, label=n)
    ax[1].set_xlabel("output angle [deg]"); ax[1].set_ylabel("instantaneous loss [W]"); ax[1].legend(frameon=False, fontsize=8)
    for a in ax:
        a.grid(alpha=0.25)
    fig.tight_layout(); fig.savefig(path, dpi=130); plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description="UPS IGBT 損失、溫度、壽命與健康監測")
    sub = ap.add_subparsers(dest="cmd", required=True)
    l = sub.add_parser("loss"); l.add_argument("--config"); l.add_argument("--template", action="store_true")
    l.add_argument("--plot"); l.add_argument("--set", nargs="*", help="覆寫設定，例 load_pu=0.5 pf=-1 topology=NPC")
    f = sub.add_parser("life"); f.add_argument("--config", required=True); f.add_argument("--profile", help="CSV：hours,load_pu,ta")
    f.add_argument("--op-fraction", type=float, default=1.0)
    h = sub.add_parser("health"); h.add_argument("--data", required=True, help="CSV：date,vce[,rth]")
    h.add_argument("--crit", type=float, default=20.0); h.add_argument("--warn", type=float, default=5.0)
    for sp in (l, f, h):
        sp.add_argument("--json", help="結果另存 JSON 檔")
    sub.add_parser("demo"); sub.add_parser("selftest")
    a = ap.parse_args()

    def dump(obj):
        if getattr(a, "json", None):
            with open(a.json, "w", encoding="utf-8") as fh:
                json.dump(obj, fh, ensure_ascii=False, indent=2, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))
    if a.cmd == "selftest":
        sys.exit(0 if selftest() else 1)
    if a.cmd == "loss":
        if a.template:
            print(json.dumps(TEMPLATE, ensure_ascii=False, indent=2)); return
        cfg = json.load(open(a.config, encoding="utf-8"))
        for kv in a.set or []:
            k, v = kv.split("=")
            try:
                cfg[k] = float(v)
            except ValueError:
                cfg[k] = v
        res, info = analyze_loss(cfg)
        print(loss_report(cfg, res, info))
        if a.plot:
            plot_losses(res, info, a.plot, f"{cfg['topology']} {cfg['s_kva']} kVA")
        dump({"devices": res, "summary": info})
    elif a.cmd == "life":
        cfg = json.load(open(a.config, encoding="utf-8"))
        prof = None
        if a.profile:
            with open(a.profile, encoding="utf-8-sig") as fh:
                prof = [(float(r["hours"]), float(r["load_pu"]), float(r["ta"])) for r in csv.DictReader(fh)]
        L = life(cfg, prof, a.op_fraction)
        print_life(L)
        dump(L)
    elif a.cmd == "health":
        with open(a.data, encoding="utf-8-sig") as fh:
            rows = [(r["date"], float(r["vce"]), float(r["rth"]) if r.get("rth") else None) for r in csv.DictReader(fh)]
        H = health(rows, a.crit, a.warn)
        dump(H)
        for r in H:
            print(f"[{r['level']}] {r['date']}：VCE {r['vce']:.3f} V（{r['inc_pct']:+.1f}%）"
                  + (f"，Rth {r['rth_inc_pct']:+.1f}%" if r.get("rth_inc_pct") is not None else "")
                  + (f"；依趨勢約 {r['samples_to_criterion']:.1f} 次量測後達 {a.crit}% 壽終判定" if "samples_to_criterion" in r else ""))
        print(f"判定：VCE／Rth 上升 {a.crit}% 為壽終（Semikron Danfoss AN 21-001）；上升 {a.warn}% 起列入預警（部分功率循環試驗以 5% 為壽終）。量測須於相同電流與溫度")
    elif a.cmd == "demo":
        cfg = json.loads(json.dumps(TEMPLATE))
        for topo in ("TNPC",):
            res, info = analyze_loss(cfg)
            print(loss_report(cfg, res, info))
            plot_losses(res, info, "igbt_loss_demo.png", "TNPC 100 kVA demo (illustrative parameters)")
        c2 = dict(cfg); c2["pf"] = -1.0
        r2, i2 = analyze_loss(c2)
        print(f"\n整流（PFC）模式 PF −1：三相半導體損失 {i2['P_inverter_W']/1e3:.2f} kW；最熱元件 "
              f"{max(r2, key=lambda n: r2[n]['Tj_max'])}（{max(r['Tj_max'] for r in r2.values()):.1f} °C）")
        for lp in (0.25, 0.5, 0.75):
            c3 = dict(cfg); c3["load_pu"] = lp
            _, i3 = analyze_loss(c3)
            print(f"負載 {lp*100:.0f}%：半導體效率 {i3['eff_semiconductor_pct']:.2f}%")
        print()
        print_life(life(cfg, demo_profile()))


def print_life(L):
    print(f"=== 功率循環壽命（{L['model']}，B15）===")
    for n in L["life_years_B15"]:
        y = L["life_years_B15"][n]
        print(f"{n}：年損傷 基本頻率 {L['damage_fundamental_per_yr'][n]:.2e}＋任務曲線 {L['damage_mission_per_yr'][n]:.2e} → 估計壽命 "
              + ("> 1000 年（熱循環非主要失效機制）" if y > 1000 else f"{y:.1f} 年"))
    for n in L["notes"]:
        print("• " + n)


def _run_cli():
    """輸入錯誤（檔案、欄位、參數範圍）以一行訊息結束，不顯示程式追蹤。"""
    try:
        main()
    except (ValueError, KeyError, FileNotFoundError) as e:
        print(f"錯誤：{e}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    _run_cli()
