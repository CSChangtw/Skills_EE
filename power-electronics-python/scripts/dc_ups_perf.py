#!/usr/bin/env python3
"""
dc_ups_perf.py — 資料中心 UPS 性能評估：效率模型、冗餘架構比較、可用度、ECO 模式、能耗／碳排、容量規劃

子指令：
  fit        由實測或型錄效率點擬合損失模型 P_loss = S_r·(a + b·x + c·x²)（x = 負載率）
  compare    比較 N、N+1、2N、2(N+1)、分散式冗餘 DR（n 台互備）：各機負載率、效率、年損失電能、
             冷卻耗電、電費、碳排、局部 PUE、可用度、冗餘失效前之負載成長空間
  avail      可用度計算：k-out-of-n（並聯冗餘）、雙路（2N）、共因失效 β、串聯元件（靜態開關、輸出盤）
  eco        ECO（旁路經濟）模式節能與切換風險摘要
  demo / selftest

依據與預設：
  • 碳排係數預設 0.466 kg CO2e/kWh（經濟部能源署公布 114 年度「產業電力排碳係數」），請依盤查年度覆寫
  • 效率點應取自製造商依 IEC 62040-3 量測之 25／50／75／100 % 負載效率或現場實測（ups_analyze／delta_ups trend）
  • 可用度以穩態 A = MTBF/(MTBF+MTTR)，元件獨立假設＋β 共因修正；非 Uptime Institute Tier 認證計算
"""
from __future__ import annotations
import argparse
import json
import math
import sys

CO2_DEFAULT = 0.466   # kg CO2e/kWh，經濟部能源署 114 年度產業電力排碳係數


# ============================================================================
# 1. 效率模型
# ============================================================================
def fit_loss(points):
    """points：[(x, eff_pct)]，x 為負載率（0–1.25）。回傳 (a, b, c)（以額定功率為基準之損失 pu）。"""
    import numpy as np
    xs = np.array([p[0] for p in points], float)
    eff = np.array([p[1] for p in points], float) / 100
    loss = xs * (1 / eff - 1)          # 損失 pu（輸出 x pu 時）
    if len(points) >= 3:
        A = np.column_stack([np.ones_like(xs), xs, xs ** 2])
        a, b, c = np.linalg.lstsq(A, loss, rcond=None)[0]
    elif len(points) == 2:
        A = np.column_stack([np.ones_like(xs), xs ** 2])
        a, c = np.linalg.lstsq(A, loss, rcond=None)[0]; b = 0.0
    else:
        raise ValueError("至少需要 2 個效率點（建議 25/50/75/100 %）")
    return float(max(a, 0)), float(b), float(max(c, 0))


def eff_at(model, x):
    a, b, c = model
    if x <= 0:
        return 0.0
    loss = a + b * x + c * x * x
    return x / (x + loss) * 100


def loss_kw(model, x, rated_kw):
    a, b, c = model
    return rated_kw * (a + b * x + c * x * x)


# ============================================================================
# 2. 可用度
# ============================================================================
def k_of_n(A, k, n):
    """n 台中至少 k 台可用之機率（獨立、相同可用度 A）。"""
    return sum(math.comb(n, j) * A ** j * (1 - A) ** (n - j) for j in range(k, n + 1))


def availability(arch, n_need, A_unit, A_series=1.0, beta=0.0, dual_corded=True):
    """arch：N、N+1、N+2、2N、2(N+1)、DR。回傳系統可用度。β：共因失效比例（作用於單機不可用度）。"""
    U_u = 1 - A_unit
    if arch in ("N", "N+1", "N+2"):
        r = {"N": 0, "N+1": 1, "N+2": 2}[arch]
        A_ind = k_of_n(A_unit, n_need, n_need + r) * A_series
        cc = beta * U_u if r > 0 else 0.0
        return max(0.0, A_ind - cc)
    if arch in ("2N", "2(N+1)"):
        r = 0 if arch == "2N" else 1
        A_side = k_of_n(A_unit, n_need, n_need + r) * A_series
        A_ind = 1 - (1 - A_side) ** 2 if dual_corded else A_side
        return max(0.0, A_ind - beta * U_u)
    if arch.startswith("DR"):    # DRn：n 台互備，任 1 台失效時其餘承載（每台 ≤ (n−1)/n）
        n = int(arch[2:] or 3)
        A_ind = k_of_n(A_unit * A_series, n - 1, n)
        return max(0.0, A_ind - beta * U_u)
    raise ValueError(arch)


def nines(A):
    return -math.log10(1 - A) if A < 1 else float("inf")


# ============================================================================
# 3. 架構比較
# ============================================================================
def architectures(load_kw, unit_kw, which=("N", "N+1", "2N", "2(N+1)", "DR3")):
    N = math.ceil(load_kw / unit_kw)
    out = []
    for arch in which:
        if arch == "N":
            units, x = N, load_kw / (N * unit_kw)
        elif arch == "N+1":
            units, x = N + 1, load_kw / ((N + 1) * unit_kw)
        elif arch == "N+2":
            units, x = N + 2, load_kw / ((N + 2) * unit_kw)
        elif arch == "2N":
            units, x = 2 * N, (load_kw / 2) / (N * unit_kw)
        elif arch == "2(N+1)":
            units, x = 2 * (N + 1), (load_kw / 2) / ((N + 1) * unit_kw)
        elif arch.startswith("DR"):
            n = int(arch[2:] or 3)
            # 每台容量 = load/(n−1)，取 unit_kw 之整數倍
            per = math.ceil(load_kw / (n - 1) / unit_kw) * unit_kw
            out.append({"arch": arch, "units": n, "unit_kw": per, "x": load_kw / (n * per), "n_need": n - 1,
                        "installed_kw": n * per, "max_load_kw_redundant": (n - 1) * per})
            continue
        else:
            raise ValueError(arch)
        n_red = {"N": N, "N+1": N, "N+2": N, "2N": N, "2(N+1)": N}[arch]
        max_red = {"N": N * unit_kw, "N+1": N * unit_kw, "N+2": N * unit_kw, "2N": N * unit_kw, "2(N+1)": N * unit_kw}[arch]
        out.append({"arch": arch, "units": units, "unit_kw": unit_kw, "x": x, "n_need": n_red,
                    "installed_kw": units * unit_kw, "max_load_kw_redundant": max_red})
    return out


def compare(load_kw, unit_kw, model, kwh_price, cop=4.0, co2=CO2_DEFAULT, mtbf_h=None, mttr_h=8.0,
            A_series=1.0, beta=0.0, growth_kw_per_month=0.0, archs=("N", "N+1", "2N", "2(N+1)", "DR3"), eco_eff=None):
    rows = []
    for r in architectures(load_kw, unit_kw, archs):
        lk = loss_kw(model, r["x"], r["unit_kw"]) * r["units"]
        cool = lk / cop
        e_yr = (lk + cool) * 8760
        r.update({"eff_pct": eff_at(model, r["x"]), "ups_loss_kw": lk, "cooling_kw": cool,
                  "energy_kwh_yr": e_yr, "cost_yr": e_yr * kwh_price, "co2_t_yr": e_yr * co2 / 1000,
                  "pue_partial": (load_kw + lk + cool) / load_kw, "heat_btu_h": lk * 3412.14})
        if mtbf_h:
            A_u = mtbf_h / (mtbf_h + mttr_h)
            A = availability(r["arch"], r["n_need"], A_u, A_series, beta)
            r.update({"availability": A, "nines": nines(A), "downtime_min_yr": (1 - A) * 8760 * 60})
        head = r["max_load_kw_redundant"] - load_kw
        r["headroom_kw"] = head
        if growth_kw_per_month > 0:
            r["months_to_redundancy_loss"] = head / growth_kw_per_month if head > 0 else 0.0
        if r["x"] < 0.3:
            r["note"] = "單機負載率 < 30%，效率落在曲線低區"
        rows.append(r)
    if eco_eff:
        for r in rows:
            p_eco = load_kw * (100 / eco_eff - 1)
            r["eco_saving_kwh_yr"] = max(0.0, (r["ups_loss_kw"] - p_eco) * (1 + 1 / cop) * 8760)
    return rows


def compare_report(rows, load_kw, kwh_price, co2):
    L = [f"=== 資料中心 UPS 架構比較（IT 負載 {load_kw:g} kW，電價 {kwh_price}/kWh，碳排係數 {co2} kg/kWh）===",
         f"{'架構':<8}{'台數':>4}{'單機':>7}{'負載率':>7}{'效率':>7}{'UPS損失':>8}{'冷卻':>7}{'年電費':>11}{'CO2 t/年':>9}{'局部PUE':>8}"]
    for r in rows:
        L.append(f"{r['arch']:<8}{r['units']:>4}{r['unit_kw']:>6.0f}k{r['x']*100:>6.1f}%{r['eff_pct']:>6.2f}%"
                 f"{r['ups_loss_kw']:>7.1f}k{r['cooling_kw']:>6.1f}k{r['cost_yr']:>11.0f}{r['co2_t_yr']:>9.1f}{r['pue_partial']:>8.3f}")
    if "availability" in rows[0]:
        L.append("--- 可用度（獨立失效＋β 共因；未含配電、發電機、人為因素）---")
        for r in rows:
            L.append(f"{r['arch']:<8} A = {r['availability']:.9f}（{r['nines']:.1f} 個 9），期望停機 {r['downtime_min_yr']:.3f} 分鐘/年")
        hi = [r for r in rows if r["arch"] not in ("N", "N+1")]
        if len(hi) >= 2 and max(r["downtime_min_yr"] for r in hi) < 1.2 * min(r["downtime_min_yr"] for r in hi):
            L.append("• 高冗餘架構間差異很小：可用度已由共因失效（β）與串聯元件主導，增加台數之效益有限，"
                     "應改善共因（同一控制韌體、同一配電盤、維護失誤）與單點元件")
    L.append("--- 冗餘餘裕 ---")
    for r in rows:
        if r["arch"] == "N":
            txt = f"{r['arch']:<8} 無冗餘；容量上限 {r['max_load_kw_redundant']:.0f} kW，餘裕 {r['headroom_kw']:.0f} kW"
            if "months_to_redundancy_loss" in r:
                txt += f"（依成長率約 {r['months_to_redundancy_loss']:.1f} 個月後滿載）"
        else:
            txt = f"{r['arch']:<8} 維持冗餘之最大負載 {r['max_load_kw_redundant']:.0f} kW，餘裕 {r['headroom_kw']:.0f} kW"
            if "months_to_redundancy_loss" in r:
                txt += f"（依成長率約 {r['months_to_redundancy_loss']:.1f} 個月後失去冗餘）"
        if r.get("note"):
            txt += f"；{r['note']}"
        L.append(txt)
    if "eco_saving_kwh_yr" in rows[0]:
        L.append("--- ECO 模式 ---")
        for r in rows:
            L.append(f"{r['arch']:<8} 年節電 {r['eco_saving_kwh_yr']:.0f} kWh（{r['eco_saving_kwh_yr']*kwh_price:.0f} 元）")
        L.append("• ECO 模式負載由旁路供電，市電擾動時切換至反流器（動態性能常為 IEC 62040-3 分類 2 或 3），"
                 "且負載諧波直接回饋上游；關鍵 IT 負載採用前應評估電源品質與 PSU 保持時間")
    return "\n".join(L)


def plot_compare(rows, model, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    xs = np.linspace(0.05, 1.0, 200)
    ax[0].plot(xs * 100, [eff_at(model, x) for x in xs], color="#3b7dd8", lw=1.6)
    for r in rows:
        ax[0].plot(r["x"] * 100, r["eff_pct"], "o", ms=7)
        ax[0].annotate(r["arch"], (r["x"] * 100, r["eff_pct"]), textcoords="offset points", xytext=(4, -12), fontsize=8)
    ax[0].set_xlabel("UPS load per unit [%]"); ax[0].set_ylabel("efficiency [%]"); ax[0].grid(alpha=0.25)
    ax[0].set_title("Operating point on efficiency curve", fontsize=10)
    ax[1].bar([r["arch"] for r in rows], [r["energy_kwh_yr"] / 1e3 for r in rows], color="#d1495b")
    ax[1].set_ylabel("UPS loss + cooling [MWh/yr]"); ax[1].grid(alpha=0.25, axis="y")
    fig.tight_layout(); fig.savefig(path, dpi=130); plt.close(fig)


# ============================================================================
# 4. 示範、自我測試
# ============================================================================
DEMO_POINTS = [(0.25, 95.2), (0.5, 96.3), (0.75, 96.4), (1.0, 96.2)]   # 示意值（非特定型號）


def selftest():
    ok = True

    def chk(n, c):
        nonlocal ok
        ok &= bool(c)
        print(f"[{'PASS' if c else 'FAIL'}] {n}")
    m = fit_loss(DEMO_POINTS)
    chk("擬合模型重現 50% 效率點（±0.1）", abs(eff_at(m, 0.5) - 96.3) < 0.1)
    chk("k-of-n：A=0.9，1-of-2 = 0.99", abs(k_of_n(0.9, 1, 2) - 0.99) < 1e-12)
    chk("k-of-n：A=0.9，2-of-3 = 0.972", abs(k_of_n(0.9, 2, 3) - 0.972) < 1e-12)
    A = 0.999
    chk("2N（N=1）雙路 = 1−(1−A)²", abs(availability("2N", 1, A) - (1 - (1 - A) ** 2)) < 1e-15)
    chk("N+1 優於 N", availability("N+1", 2, A) > availability("N", 2, A))
    arch = {r["arch"]: r for r in architectures(400, 200)}
    chk("400 kW、200 kW 單機：N+1 為 3 台、負載率 66.7%", arch["N+1"]["units"] == 3 and abs(arch["N+1"]["x"] - 2 / 3) < 1e-9)
    chk("2N：4 台、負載率 50%", arch["2N"]["units"] == 4 and abs(arch["2N"]["x"] - 0.5) < 1e-9)
    chk("DR3：3 台各 200 kW、負載率 66.7%", arch["DR3"]["units"] == 3 and abs(arch["DR3"]["x"] - 2 / 3) < 1e-9)
    print("自我測試：" + ("全部通過" if ok else "有失敗項目"))
    return ok


def main():
    ap = argparse.ArgumentParser(description="資料中心 UPS 性能評估")
    sub = ap.add_subparsers(dest="cmd", required=True)
    f = sub.add_parser("fit"); f.add_argument("--points", nargs="+", required=True, help="負載率:效率%，例 0.25:95.2 0.5:96.3")
    c = sub.add_parser("compare")
    c.add_argument("--load-kw", type=float, required=True); c.add_argument("--unit-kw", type=float, required=True)
    c.add_argument("--points", nargs="+", help="效率點 負載率:效率%（建議 25/50/75/100%）")
    c.add_argument("--kwh", type=float, default=4.0); c.add_argument("--cop", type=float, default=4.0, help="冷卻系統 COP（每 kW 熱需耗電 1/COP kW）")
    c.add_argument("--co2", type=float, default=CO2_DEFAULT)
    c.add_argument("--mtbf", type=float, help="單機 MTBF（h）"); c.add_argument("--mttr", type=float, default=8.0)
    c.add_argument("--a-series", type=float, default=1.0, help="串聯元件（靜態開關、輸出盤）可用度")
    c.add_argument("--beta", type=float, default=0.0, help="共因失效比例（0–0.1 常見）")
    c.add_argument("--growth", type=float, default=0.0, help="負載成長 kW/月")
    c.add_argument("--arch", nargs="*", default=["N", "N+1", "2N", "2(N+1)", "DR3"])
    c.add_argument("--eco-eff", type=float, help="ECO 模式效率 %"); c.add_argument("--plot"); c.add_argument("--json")
    v = sub.add_parser("avail"); v.add_argument("--arch", required=True); v.add_argument("--n", type=int, required=True)
    v.add_argument("--mtbf", type=float, required=True); v.add_argument("--mttr", type=float, default=8.0)
    v.add_argument("--a-series", type=float, default=1.0); v.add_argument("--beta", type=float, default=0.0)
    e = sub.add_parser("eco"); e.add_argument("--load-kw", type=float, required=True); e.add_argument("--eff-online", type=float, required=True)
    e.add_argument("--eff-eco", type=float, required=True); e.add_argument("--kwh", type=float, default=4.0); e.add_argument("--cop", type=float, default=4.0)
    e.add_argument("--co2", type=float, default=CO2_DEFAULT)
    sub.add_parser("demo"); sub.add_parser("selftest")
    a = ap.parse_args()

    def pts(lst):
        return [(float(p.split(":")[0]), float(p.split(":")[1])) for p in lst]
    if a.cmd == "selftest":
        sys.exit(0 if selftest() else 1)
    if a.cmd == "fit":
        m = fit_loss(pts(a.points))
        print(f"損失模型（pu of 額定）：a = {m[0]:.5f}（無載固定）、b = {m[1]:.5f}（比例）、c = {m[2]:.5f}（平方）")
        for x in (0.1, 0.25, 0.4, 0.5, 0.75, 1.0):
            print(f"  負載 {x*100:>4.0f}% → 效率 {eff_at(m, x):.2f}%")
        xm = math.sqrt(m[0] / m[2]) if m[2] > 0 else None
        if xm:
            print(f"最高效率點約於 {xm*100:.0f}% 負載")
    elif a.cmd == "compare":
        m = fit_loss(pts(a.points) if a.points else DEMO_POINTS)
        if not a.points:
            print("（未提供效率點，使用示意曲線；請以製造商 IEC 62040-3 效率資料或實測替換）")
        rows = compare(a.load_kw, a.unit_kw, m, a.kwh, a.cop, a.co2, a.mtbf, a.mttr, a.a_series, a.beta, a.growth, a.arch, a.eco_eff)
        print(compare_report(rows, a.load_kw, a.kwh, a.co2))
        if a.plot:
            plot_compare(rows, m, a.plot)
        if a.json:
            json.dump(rows, open(a.json, "w", encoding="utf-8"), ensure_ascii=False, indent=2)
    elif a.cmd == "avail":
        A_u = a.mtbf / (a.mtbf + a.mttr)
        A = availability(a.arch, a.n, A_u, a.a_series, a.beta)
        print(f"單機可用度 {A_u:.6f}；{a.arch}（N={a.n}）系統可用度 {A:.9f}（{nines(A):.2f} 個 9），期望停機 {(1-A)*525600:.3f} 分鐘/年")
    elif a.cmd == "eco":
        lo = a.load_kw * (100 / a.eff_online - 1); le = a.load_kw * (100 / a.eff_eco - 1)
        sv = (lo - le) * (1 + 1 / a.cop) * 8760
        print(f"線上模式損失 {lo:.1f} kW，ECO 模式 {le:.1f} kW；含冷卻年節電 {sv:.0f} kWh（{sv*a.kwh:.0f} 元、{sv*a.co2/1000:.1f} t CO2e）")
        print("• 風險：切換時間（分類 2／3）、旁路諧波與突波直接到負載、發電機供電時頻率不穩頻繁切換；建議僅於市電品質良好且負載 PSU 保持時間足夠時採用")
    elif a.cmd == "demo":
        m = fit_loss(DEMO_POINTS)
        rows = compare(800, 250, m, 4.0, 4.0, CO2_DEFAULT, 200000, 8, 0.99999, 0.02, 8.0, eco_eff=99.0)
        print("（效率曲線為示意值）")
        print(compare_report(rows, 800, 4.0, CO2_DEFAULT))
        plot_compare(rows, m, "dc_ups_compare_demo.png")


def _run_cli():
    """輸入錯誤（檔案、欄位、參數範圍）以一行訊息結束，不顯示程式追蹤。"""
    try:
        main()
    except (ValueError, KeyError, FileNotFoundError) as e:
        print(f"錯誤：{e}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    _run_cli()
