#!/usr/bin/env python3
"""
mv_system.py — 中壓（11.4／22.8 kV 等）受電系統分析：故障電流、保護協調、PCC 諧波、電容器諧振、饋線壓降

子指令：
  fault      中壓受電點故障電流（由電力公司提供之短路容量或 kA、X/R）及經電纜至用戶變電站之衰減
  relay      反時限過電流電驛協調（IEC 60255-151／IEEE C37.112 曲線）：CTI、變壓器湧入電流點、
             變壓器短路耐受（IEC 60076-5，2 s）、靈敏度，並繪製時間－電流曲線（TCC）
  pcc        併接點諧波評估（IEEE 519-2022：電流 TDD 與個別諧波限值、電壓 THD 限值），可用 UPS 前端諧波預設譜
  resonance  電容器組並聯諧振次數 h_r = √(S_sc/Q_c)，以及加裝 p% 串聯電抗器後之調諧次數
  vdrop      三相饋線電壓降 ΔV% ≈ √3·I·L·(R cosφ + X sinφ)/V
  demo / selftest

台灣電力公司高壓配電電壓：11.4 kV、22.8 kV。電力公司諧波管制規定請以最新版本核對；本模組以 IEEE 519-2022 計算。

用法：
  python mv_system.py fault --kv 22.8 --sk-mva 500 --xr 10 --cable-km 0.8 --r-km 0.0754 --x-km 0.11
  python mv_system.py relay --config relays.json --plot tcc.png
  python mv_system.py pcc --kv 22.8 --isc-ka 12 --il 60 --preset 6pulse
  python mv_system.py pcc --kv 0.38 --isc-ka 35 --il 1800 --harm 5=4.0 7=2.5 11=1.2 --unit pct
  python mv_system.py resonance --sk-mva 25 --qc-kvar 600 --p 7 --f 60
  python mv_system.py vdrop --kv 22.8 --i 60 --km 3 --r-km 0.0754 --x-km 0.11 --pf 0.9
"""
from __future__ import annotations
import argparse
import json
import math
import sys

SQ3 = math.sqrt(3)

# ============================================================================
# 1. 故障電流（中壓受電點）
# ============================================================================
def mv_fault(kv, sk_mva=None, ik_ka=None, xr=10.0, cable_km=0.0, r_km=0.0, x_km=0.0, c=1.1):
    U = kv * 1e3
    if sk_mva is None:
        sk_mva = SQ3 * kv * ik_ka
    Zq = c * U ** 2 / (sk_mva * 1e6)
    Rq = Zq / math.sqrt(1 + xr ** 2); Xq = Rq * xr
    R = Rq + r_km * cable_km; X = Xq + x_km * cable_km
    Z = math.hypot(R, X)
    Ik = c * U / (SQ3 * Z)
    kappa = 1.02 + 0.98 * math.exp(-3 * R / X)
    return {"Sk_source_MVA": sk_mva, "Ik3_source_kA": c * U / (SQ3 * Zq) / 1e3, "Ik3_kA": Ik / 1e3,
            "ip_kA": kappa * math.sqrt(2) * Ik / 1e3, "kappa": kappa, "R_ohm": R, "X_ohm": X,
            "Sk_at_bus_MVA": SQ3 * U * Ik / 1e6 / c * c}


# ============================================================================
# 2. 反時限過電流電驛
# ============================================================================
CURVES = {
    # IEC 60255-151：t = TMS · k / (M^α − 1)
    "IEC-SI": ("iec", 0.14, 0.02, 0.0), "IEC-VI": ("iec", 13.5, 1.0, 0.0),
    "IEC-EI": ("iec", 80.0, 2.0, 0.0), "IEC-LTI": ("iec", 120.0, 1.0, 0.0),
    # IEEE C37.112：t = TD · (A / (M^p − 1) + B)
    "IEEE-MI": ("ieee", 0.0515, 0.02, 0.114), "IEEE-VI": ("ieee", 19.61, 2.0, 0.491),
    "IEEE-EI": ("ieee", 28.2, 2.0, 0.1217),
}


def trip_time(dev, I):
    """dev：dict(curve, pickup, tms, inst=None, inst_t=0.02, definite=None)；I 為同一電壓基準之電流（A）。"""
    if dev.get("inst") and I >= dev["inst"]:
        return dev.get("inst_t", 0.02)
    M = I / dev["pickup"]
    if M <= 1.0:
        return float("inf")
    if dev.get("definite"):
        return dev["definite"]
    kind, a, p, b = CURVES[dev["curve"]]
    if kind == "iec":
        return dev["tms"] * a / (M ** p - 1)
    return dev["tms"] * (a / (M ** p - 1) + b)


def coordinate(cfg):
    """cfg：{base_kv, devices:[{name, kv, curve, pickup, tms, inst?, ...}]（由下游往上游），
             faults:[{at: 設備名, kv, ik_max_ka, ik_min_ka}], transformer:{kva, kv_primary, kv_secondary, uk, relay: 名稱},
             cti: 0.2}"""
    base = cfg["base_kv"]
    devs = cfg["devices"]

    def to_base(I, kv):
        return I * kv / base

    for d in devs:
        d["_pickup_b"] = to_base(d["pickup"], d["kv"])
        d["_inst_b"] = to_base(d["inst"], d["kv"]) if d.get("inst") else None

    def t(d, Ib):
        dd = dict(d); dd["pickup"] = d["_pickup_b"]; dd["inst"] = d["_inst_b"]
        return trip_time(dd, Ib)
    F = []
    cti = cfg.get("cti", 0.2)
    flt = {f["at"]: f for f in cfg.get("faults", [])}
    for down, up in zip(devs, devs[1:]):
        f = flt.get(down["name"])
        if not f:
            continue
        for lab, ik in (("最大", f["ik_max_ka"]), ("最小", f.get("ik_min_ka"))):
            if not ik:
                continue
            Ib = to_base(ik * 1e3, f["kv"])
            td, tu = t(down, Ib), t(up, Ib)
            margin = tu - td
            lvl = "OK" if margin >= cti else ("FAIL" if margin < 0 else "WARN")
            F.append({"level": lvl, "item": f"{down['name']} → {up['name']} @ {lab}故障 {ik:g} kA（{f['kv']} kV）",
                      "value": f"下游 {td:.3f} s、上游 {tu:.3f} s、CTI {margin:.3f} s（要求 ≥ {cti} s）",
                      "possible_causes": "上游 TMS 過低或瞬時元件涵蓋下游故障" if lvl != "OK" else "—",
                      "checks": "提高上游 TMS／改曲線，或降低下游設定；瞬時元件設定須高於下游最大故障電流" if lvl != "OK" else "—"})
        if f.get("ik_min_ka"):
            Ib = to_base(f["ik_min_ka"] * 1e3, f["kv"])
            if t(down, Ib) == float("inf"):
                F.append({"level": "FAIL", "item": f"{down['name']} 靈敏度", "value": f"最小故障 {f['ik_min_ka']} kA 未達動作值",
                          "possible_causes": "始動值過高", "checks": "降低始動值或加裝接地／方向性保護"})
    tr = cfg.get("transformer")
    if tr:
        d = next(x for x in devs if x["name"] == tr["relay"])
        In = tr["kva"] * 1e3 / (SQ3 * tr["kv_primary"] * 1e3)
        Inb = to_base(In, tr["kv_primary"])
        inrush = tr.get("inrush_mult", 12) * Inb
        ti = t(d, inrush)
        F.append({"level": "OK" if ti > 0.1 else "FAIL", "item": f"變壓器湧入電流點（{tr.get('inrush_mult', 12)}×In、0.1 s）",
                  "value": f"{d['name']} 於 {inrush:.0f} A（基準 {base} kV）動作時間 {ti:.3f} s",
                  "possible_causes": "瞬時元件或曲線過低，送電時誤跳" if ti <= 0.1 else "—",
                  "checks": "提高瞬時設定或加二次諧波抑制（數位電驛）" if ti <= 0.1 else "—"})
        ik_thru = In / (tr["uk"] / 100)          # 無限大電源之一次側通過故障電流
        tt = t(d, to_base(ik_thru, tr["kv_primary"]))
        F.append({"level": "OK" if tt <= 2.0 else "FAIL", "item": "變壓器二次短路之一次側清除時間（IEC 60076-5 耐受 2 s）",
                  "value": f"通過故障電流 {ik_thru:.0f} A（一次側）→ {tt:.3f} s",
                  "possible_causes": "一次側保護過慢" if tt > 2 else "—", "checks": "調整一次側電驛使清除時間 < 2 s" if tt > 2 else "—"})
        pk = d["pickup"] / In if d["kv"] == tr["kv_primary"] else None
        if pk:
            F.append({"level": "OK" if 1.2 <= pk <= 3 else "WARN", "item": "一次側電驛始動值／變壓器額定電流",
                      "value": f"{pk:.2f}（常用 1.25–2.0，視過載需求）", "possible_causes": "—", "checks": "—"})
    return F


def plot_tcc(cfg, path):
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    base = cfg["base_kv"]
    fig, ax = plt.subplots(figsize=(7.5, 7))
    cols = ["#3b7dd8", "#2a9d8f", "#edae49", "#d1495b", "#6a4c93"]
    I = np.logspace(1, 5.5, 600)
    for k, d in enumerate(cfg["devices"]):
        dd = dict(d); dd["pickup"] = d["pickup"] * d["kv"] / base
        dd["inst"] = d["inst"] * d["kv"] / base if d.get("inst") else None
        tt = np.array([trip_time(dd, x) for x in I])
        m = np.isfinite(tt)
        ax.loglog(I[m], tt[m], color=cols[k % len(cols)], lw=1.6, label=f"{d['name']} ({d['curve']}, TMS {d['tms']})")
    for f in cfg.get("faults", []):
        x = f["ik_max_ka"] * 1e3 * f["kv"] / base
        ax.axvline(x, color="#999", ls=":", lw=0.8)
        ax.text(x, 0.012, f" Ik {f['at']}", rotation=90, fontsize=7, color="#666", va="bottom")
    tr = cfg.get("transformer")
    if tr:
        In = tr["kva"] * 1e3 / (SQ3 * tr["kv_primary"] * 1e3) * tr["kv_primary"] / base
        ax.plot([tr.get("inrush_mult", 12) * In], [0.1], "kx", ms=9, label="inrush 12×In @0.1 s")
        ik = In / (tr["uk"] / 100)
        ax.plot([ik], [2.0], "k^", ms=8, label="through-fault 2 s (IEC 60076-5)")
    ax.set_xlim(10, 10 ** 5.5); ax.set_ylim(0.01, 1000)
    ax.set_xlabel(f"Current [A] @ {base} kV"); ax.set_ylabel("Time [s]")
    ax.grid(True, which="both", alpha=0.25); ax.legend(fontsize=7, frameon=False, loc="upper right")
    ax.set_title("Time–current coordination")
    fig.tight_layout(); fig.savefig(path, dpi=130); plt.close(fig)


# ============================================================================
# 3. IEEE 519-2022 PCC 評估
# ============================================================================
# 電流限值（120 V–69 kV）：(Isc/IL 上限, [3≤h<11, 11≤h<17, 17≤h<23, 23≤h<35, 35≤h≤50], TDD)
I_LIMITS = [(20, [4.0, 2.0, 1.5, 0.6, 0.3], 5.0), (50, [7.0, 3.5, 2.5, 1.0, 0.5], 8.0),
            (100, [10.0, 4.5, 4.0, 1.5, 0.7], 12.0), (1000, [12.0, 5.5, 5.0, 2.0, 1.0], 15.0),
            (float("inf"), [15.0, 7.0, 6.0, 2.5, 1.4], 20.0)]
V_LIMITS = [(1.0, 5.0, 8.0), (69.0, 3.0, 5.0), (161.0, 1.5, 2.5), (float("inf"), 1.0, 1.5)]
PRESETS_H = {  # 相對基波電流 %（理論或典型值；實測優先）
    "6pulse": {5: 20.0, 7: 14.3, 11: 9.1, 13: 7.7, 17: 5.9, 19: 5.3, 23: 4.3, 25: 4.0},      # 理想 1/h（無直流電感濾波時實際 5 次更高）
    "12pulse": {11: 9.1, 13: 7.7, 23: 4.3, 25: 4.0},
    "igbt-pfc": {5: 2.0, 7: 1.5, 11: 1.0, 13: 0.8},       # 主動式 PFC 整流（台達 DPH/HPH 型錄 THDi < 2–3%），分布為假設
}


def pcc(kv, isc_ka, il, harm, unit="pct", iload=None):
    """harm：{h: 值}；unit='pct' 表示 % of IL（若給 iload 則視為 % of 該負載電流，再換算至 IL）；'A' 表示安培。"""
    ratio = isc_ka * 1e3 / il
    row = next(r for r in I_LIMITS if ratio < r[0])
    vrow = next(r for r in V_LIMITS if kv <= r[0])
    Ih = {}
    for h, v in harm.items():
        if unit == "A":
            Ih[h] = v / il * 100
        else:
            Ih[h] = v * (iload / il if iload else 1.0)
    tdd = math.sqrt(sum(x ** 2 for x in Ih.values()))
    F = []
    for h, x in sorted(Ih.items()):
        band = 0 if h < 11 else 1 if h < 17 else 2 if h < 23 else 3 if h < 35 else 4
        lim = row[1][band] * (0.25 if h % 2 == 0 else 1.0)
        F.append({"h": h, "pct_IL": x, "limit": lim, "pass": x <= lim})
    # 電壓失真估算：Vh ≈ Ih·h·X_sys（X_sys 由 Isc 估）
    U = kv * 1e3
    Xs = U / (SQ3 * isc_ka * 1e3)
    Vh = {h: (x / 100 * il) * h * Xs / (U / SQ3) * 100 for h, x in Ih.items()}
    thdv = math.sqrt(sum(v ** 2 for v in Vh.values()))
    return {"Isc_IL": ratio, "TDD_pct": tdd, "TDD_limit": row[2], "individual": F,
            "THDv_est_pct": thdv, "THDv_limit": vrow[2], "Vh_individual_limit": vrow[1],
            "Vh_est": Vh, "pass": tdd <= row[2] and all(f["pass"] for f in F) and thdv <= vrow[2]}


# ============================================================================
# 4. 電容器諧振、饋線壓降
# ============================================================================
def resonance(sk_mva, qc_kvar, p_pct=None, f=60.0, s_tr_kva=None, uk=None):
    sk = sk_mva * 1e3
    if s_tr_kva and uk:   # 電容器位於變壓器二次側：串聯變壓器阻抗
        sk = 1 / (1 / sk + uk / 100 / s_tr_kva)
    hr = math.sqrt(sk / qc_kvar)
    R = {"S_sc_at_cap_kVA": sk, "h_parallel": hr, "f_parallel_Hz": hr * f}
    near = [h for h in (3, 5, 7, 11, 13) if abs(hr - h) < 0.5]
    R["near_characteristic"] = near
    if p_pct:
        ht = math.sqrt(100 / p_pct)
        R["h_tuned"] = ht; R["f_tuned_Hz"] = ht * f
        R["cap_voltage_rise_factor"] = 1 / (1 - p_pct / 100)
    return R


def vdrop(kv, i, km, r_km, x_km, pf):
    sin = math.sqrt(1 - pf ** 2)
    dv = SQ3 * i * km * (r_km * pf + x_km * sin)
    return {"dV_V": dv, "dV_pct": dv / (kv * 1e3) * 100, "P_loss_kW": 3 * i ** 2 * r_km * km / 1e3}


# ============================================================================
# 5. 示範與自我測試
# ============================================================================
DEMO_RELAYS = {
    "base_kv": 22.8, "cti": 0.2,
    "devices": [
        {"name": "LV-ACB（UPS 輸入）", "kv": 0.38, "curve": "IEC-VI", "pickup": 2000, "tms": 0.1, "inst": 20000, "inst_t": 0.05},
        {"name": "Tr 一次側 51/50", "kv": 22.8, "curve": "IEC-VI", "pickup": 50, "tms": 0.15, "inst": 900, "inst_t": 0.03},
        {"name": "受電 51", "kv": 22.8, "curve": "IEC-VI", "pickup": 120, "tms": 0.3},
    ],
    "faults": [{"at": "LV-ACB（UPS 輸入）", "kv": 0.38, "ik_max_ka": 39.4, "ik_min_ka": 15.0},
               {"at": "Tr 一次側 51/50", "kv": 22.8, "ik_max_ka": 12.0, "ik_min_ka": 6.0}],
    "transformer": {"kva": 1500, "kv_primary": 22.8, "kv_secondary": 0.38, "uk": 6, "relay": "Tr 一次側 51/50"},
}


def selftest():
    ok = True

    def chk(n, c):
        nonlocal ok
        ok &= bool(c)
        print(f"[{'PASS' if c else 'FAIL'}] {n}")
    chk("IEC SI：M=10、TMS=1 → 2.97 s", abs(trip_time({"curve": "IEC-SI", "pickup": 1, "tms": 1}, 10) - 2.9706) < 1e-3)
    chk("IEC VI：M=10、TMS=1 → 1.5 s", abs(trip_time({"curve": "IEC-VI", "pickup": 1, "tms": 1}, 10) - 1.5) < 1e-9)
    chk("IEC EI：M=10、TMS=1 → 0.808 s", abs(trip_time({"curve": "IEC-EI", "pickup": 1, "tms": 1}, 10) - 80 / 99) < 1e-9)
    chk("IEEE VI：M=5、TD=1 → 19.61/24+0.491", abs(trip_time({"curve": "IEEE-VI", "pickup": 1, "tms": 1}, 5) - (19.61 / 24 + 0.491)) < 1e-9)
    chk("未達始動不動作", trip_time({"curve": "IEC-VI", "pickup": 10, "tms": 1}, 9) == float("inf"))
    r = pcc(22.8, 12, 60, {5: 3.0, 7: 2.0})
    chk("Isc/IL=200 → TDD 限值 15%", r["TDD_limit"] == 15.0 and abs(r["TDD_pct"] - math.hypot(3, 2)) < 1e-9)
    chk("22.8 kV 電壓 THD 限值 5%", r["THDv_limit"] == 5.0)
    r2 = pcc(0.38, 0.5, 60, {2: 1.5})
    chk("Isc/IL<20 偶次 2 次限值 = 4%×25% = 1%", abs(r2["individual"][0]["limit"] - 1.0) < 1e-9 and not r2["individual"][0]["pass"])
    rs = resonance(25, 1000, 7)
    chk("諧振 h = √(25000/1000) = 5", abs(rs["h_parallel"] - 5) < 1e-9 and 5 in rs["near_characteristic"])
    chk("7% 電抗器調諧 h = 3.78", abs(rs["h_tuned"] - 3.7796) < 1e-3)
    f = mv_fault(22.8, ik_ka=10, xr=10, c=1.0)
    chk("Ik 給定 10 kA → 電源端 10 kA", abs(f["Ik3_source_kA"] - 10) < 1e-9)
    print("自我測試：" + ("全部通過" if ok else "有失敗項目"))
    return ok


def _kvf(items):
    out = {}
    for it in items or []:
        k, v = it.split("="); out[int(k)] = float(v)
    return out


def fmt(F):
    return "\n".join(f"[{f['level']}] {f['item']}：{f['value']}" + (f"\n    可能原因：{f['possible_causes']}" if f['possible_causes'] != '—' else "")
                     + (f"\n    建議：{f['checks']}" if f['checks'] != '—' else "") for f in F)


def main():
    ap = argparse.ArgumentParser(description="中壓受電系統分析")
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("fault"); a.add_argument("--kv", type=float, required=True)
    a.add_argument("--sk-mva", type=float); a.add_argument("--ik-ka", type=float); a.add_argument("--xr", type=float, default=10)
    a.add_argument("--cable-km", type=float, default=0); a.add_argument("--r-km", type=float, default=0); a.add_argument("--x-km", type=float, default=0)
    b = sub.add_parser("relay"); b.add_argument("--config"); b.add_argument("--plot"); b.add_argument("--template", action="store_true")
    c = sub.add_parser("pcc"); c.add_argument("--kv", type=float, required=True); c.add_argument("--isc-ka", type=float, required=True)
    c.add_argument("--il", type=float, required=True, help="最大需量負載電流 A（PCC 電壓側）")
    c.add_argument("--harm", nargs="*"); c.add_argument("--unit", choices=["pct", "A"], default="pct")
    c.add_argument("--preset", choices=list(PRESETS_H)); c.add_argument("--iload", type=float, help="諧波源負載電流 A（預設譜以此為基準）")
    d = sub.add_parser("resonance"); d.add_argument("--sk-mva", type=float, required=True); d.add_argument("--qc-kvar", type=float, required=True)
    d.add_argument("--p", type=float); d.add_argument("--f", type=float, default=60); d.add_argument("--tr-kva", type=float); d.add_argument("--uk", type=float)
    e = sub.add_parser("vdrop")
    for k in ("kv", "i", "km", "r-km", "x-km"):
        e.add_argument(f"--{k}", type=float, required=True)
    e.add_argument("--pf", type=float, default=0.9)
    sub.add_parser("demo"); sub.add_parser("selftest")
    x = ap.parse_args()
    if x.cmd == "selftest":
        sys.exit(0 if selftest() else 1)
    if x.cmd == "fault":
        r = mv_fault(x.kv, x.sk_mva, x.ik_ka, x.xr, x.cable_km, x.r_km, x.x_km)
        print(f"=== 中壓故障電流（{x.kv} kV）===\n電源端 {r['Sk_source_MVA']:.0f} MVA（{r['Ik3_source_kA']:.2f} kA）；"
              f"經電纜 {x.cable_km} km 後 Ik'' = {r['Ik3_kA']:.2f} kA，ip = {r['ip_kA']:.2f} kA（κ = {r['kappa']:.2f}）")
        print("• 斷路器額定短路遮斷電流須 ≥ Ik''，投入容量 ≥ ip；電力公司系統擴充後故障電流可能上升，應保留裕度")
    elif x.cmd == "relay":
        if x.template:
            print(json.dumps(DEMO_RELAYS, ensure_ascii=False, indent=2)); return
        cfg = json.load(open(x.config, encoding="utf-8"))
        print("=== 保護協調 ===\n" + fmt(coordinate(cfg)))
        if x.plot:
            plot_tcc(cfg, x.plot)
    elif x.cmd == "pcc":
        harm = dict(PRESETS_H[x.preset]) if x.preset else _kvf(x.harm)
        r = pcc(x.kv, x.isc_ka, x.il, harm, x.unit, x.iload)
        print(f"=== PCC 諧波評估（IEEE 519-2022，{x.kv} kV）===")
        print(f"Isc/IL = {r['Isc_IL']:.0f} → TDD 限值 {r['TDD_limit']}%；實際 TDD {r['TDD_pct']:.2f}% {'符合' if r['TDD_pct'] <= r['TDD_limit'] else '超出'}")
        for f in r["individual"]:
            print(f"  h={f['h']:>2}：{f['pct_IL']:.2f}% IL（限值 {f['limit']:.2f}%）{'' if f['pass'] else ' ← 超出'}")
        print(f"估算電壓 THD {r['THDv_est_pct']:.2f}%（限值 {r['THDv_limit']}%；以系統短路阻抗 h·X 估算，未含背景諧波與諧振放大）")
        if x.preset:
            print(f"• 使用預設諧波譜 {x.preset}（理論或典型值），正式評估請以電力品質分析儀實測")
        print("• 請另核對電力公司諧波管制規定之現行版本")
    elif x.cmd == "resonance":
        r = resonance(x.sk_mva, x.qc_kvar, x.p, x.f, x.tr_kva, x.uk)
        print(f"=== 電容器諧振 ===\n電容器處短路容量 {r['S_sc_at_cap_kVA']:.0f} kVA；並聯諧振 h = {r['h_parallel']:.2f}（{r['f_parallel_Hz']:.0f} Hz）")
        if r["near_characteristic"]:
            print(f"[WARN] 接近特徵諧波 {r['near_characteristic']} → 諧波放大風險，宜加裝串聯電抗器（去諧）")
        if "h_tuned" in r:
            print(f"加裝 {x.p}% 電抗器 → 調諧 h = {r['h_tuned']:.2f}（{r['f_tuned_Hz']:.0f} Hz），電容器端電壓升高 {r['cap_voltage_rise_factor']:.3f} 倍（電容器額定電壓須相應提高）")
    elif x.cmd == "vdrop":
        r = vdrop(x.kv, x.i, x.km, x.r_km, x.x_km, x.pf)
        print(f"電壓降 {r['dV_V']:.1f} V（{r['dV_pct']:.2f}%），線路損失 {r['P_loss_kW']:.1f} kW")
    elif x.cmd == "demo":
        r = mv_fault(22.8, 500, None, 10, 0.8, 0.0754, 0.11)
        print(f"=== 中壓故障（22.8 kV、500 MVA、電纜 0.8 km）===\nIk'' = {r['Ik3_kA']:.2f} kA，ip = {r['ip_kA']:.2f} kA")
        print("\n=== 保護協調示範 ===\n" + fmt(coordinate(json.loads(json.dumps(DEMO_RELAYS)))))
        plot_tcc(json.loads(json.dumps(DEMO_RELAYS)), "tcc_demo.png")
        for pre in ("6pulse", "igbt-pfc"):
            p = pcc(22.8, 12.6, 60, PRESETS_H[pre], "pct", 40)
            print(f"\nPCC（22.8 kV，UPS 前端 {pre}，UPS 負載 40 A／總需量 60 A）：TDD {p['TDD_pct']:.2f}%（限值 {p['TDD_limit']}%），"
                  f"{'符合' if p['pass'] else '不符合'}")
        rs = resonance(25, 600, 7, 60, 1500, 6)
        print(f"\n電容器 600 kvar 於 1500 kVA 變壓器二次側：諧振 h = {rs['h_parallel']:.2f}；加 7% 電抗器調諧 h = {rs['h_tuned']:.2f}")


def _run_cli():
    """輸入錯誤（檔案、欄位、參數範圍）以一行訊息結束，不顯示程式追蹤。"""
    try:
        main()
    except (ValueError, KeyError, FileNotFoundError) as e:
        print(f"錯誤：{e}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    _run_cli()
