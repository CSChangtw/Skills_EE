#!/usr/bin/env python3
"""
ups_inverter.py — 高壓 UPS 三相四線反流器（分離式直流匯流排 ±Vdc/2）＋ LC 濾波器之設計與開關模型模擬

功能：
  • LC 濾波器設計：依電感漣波比與諧振頻率（fsw/10 法則）選值，檢核電容無效電流與電感壓降
  • 開關模型模擬：2 階半橋或 3 階 T 型／NPC（PD-PWM），死區時間效應、直流匯流排 2f 漣波注入
  • 控制：基波幅值慢速迴路＋雙迴路（外：電容電壓 P＋多重諧振 PR，1/3/5/7/9/11 次；內：電感電流 P）＋負載電流前饋、電壓前饋
    預設增益經參數掃描確認穩定（30 kVA、20 kHz、3 階）：線性負載 THDv ≈ 1 %、參考非線性負載 ≈ 6 %。
    本控制器未含延遲相位補償，屬比較／除錯用基準，並非最佳化設計；實機可改延遲補償 PR 或重複控制。
  • 負載：線性 R-L、IEC 62040-3 參考非線性負載（整流＋Rs＋Cd∥R1）、不平衡、步階負載
  • 結果交由 ups_analyze.analyze() 評估：THD、穩態偏差、不平衡、動態性能分類

假設：各相經分離電容中性點獨立（四線制），故三相可分別模擬；DC 匯流排為理想電壓源（可加漣波）。

用法：
  python ups_inverter.py --kva 30 --vph 230 --vdc 800 --fsw 20e3 --levels 3 --load nonlinear \
      --step 0.20 0.2 1.0 --tend 0.32 --td 1e-6 --csv inv.csv --plot inv.png
  （--step T 起始負載比 步階後負載比；--load linear|nonlinear|mixed；--unbal 1 1 0.5 各相負載比例）
"""
from __future__ import annotations
import argparse
import json
import math
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


# ---------------------------------------------------------------------------
# LC 濾波器設計
# ---------------------------------------------------------------------------
def design_lc(kva, vph, f, vdc, fsw, levels=2, ripple=0.25, fres_ratio=0.1, L=None, C=None):
    S_ph = kva * 1e3 / 3
    I_pk = math.sqrt(2) * S_ph / vph
    # 最大漣波：2 階 ΔI = Vdc/(4·L·fsw)；3 階 ΔI = Vdc/(8·L·fsw)（於 m·sinθ = 0.5）
    kL = 4 if levels == 2 else 8
    if L is None:
        L = vdc / (kL * fsw * ripple * I_pk)
    if C is None:
        fres = fres_ratio * fsw
        C = 1 / ((2 * math.pi * fres) ** 2 * L)
    w = 2 * math.pi * f
    fres = 1 / (2 * math.pi * math.sqrt(L * C))
    Z0 = math.sqrt(L / C)
    out = {"L_H": L, "C_F": C, "f_res_Hz": fres, "Z0_ohm": Z0,
           "dIL_pp_max_A": vdc / (kL * fsw * L), "ripple_ratio": vdc / (kL * fsw * L) / I_pk,
           "Ic_reactive_pct": vph * w * C / (S_ph / vph) * 100,
           "VL_drop_pct": w * L * (S_ph / vph) / vph * 100,
           "m_required": (math.sqrt(2) * vph * math.hypot(1, w * L * S_ph / vph ** 2)) / (vdc / 2),
           "attenuation_at_fsw_dB": 20 * math.log10(abs(1 / (1 - (fsw / fres) ** 2)))}
    notes = []
    if not 10 * f < fres < fsw / 2:
        notes.append("諧振頻率宜介於 10·f 與 fsw/2 之間")
    if out["Ic_reactive_pct"] > 15:
        notes.append("濾波電容無效電流 > 15 % 額定電流：無載時反流器電流偏大")
    if out["VL_drop_pct"] > 10:
        notes.append("電感壓降 > 10 %：須較高調變比，DC bus 電壓裕度不足時易過調變")
    if out["m_required"] > 0.95:
        notes.append(f"所需調變比 {out['m_required']:.2f} 過高：提高 Vdc 或降低 L")
    out["notes"] = notes
    return out


def nonlinear_ref_load(s_ph, vph, f):
    """IEC 62040-3（Ed.2 Annex E）參考非線性負載之 Rs、R1、Cd（單相整流＋電容）。
    Uc ≈ 1.22·U；R1 = Uc²/(0.66·S)；Rs = 0.04·U²/S；Cd = 7.5/(f·R1)。
    Ed.3（2021）已放寬非線性負載要求，正式測試請依所採版次之 Annex E。"""
    Uc = 1.22 * vph
    R1 = Uc ** 2 / (0.66 * s_ph)
    Rs = 0.04 * vph ** 2 / s_ph
    Cd = 7.5 / (f * R1)
    return {"Rs": Rs, "R1": R1, "Cd": Cd, "Uc": Uc}


# ---------------------------------------------------------------------------
# 單相開關模擬（含控制）
# ---------------------------------------------------------------------------
def sim_phase(theta0, p, load_fn, tend, spp=100, rec_every=5):
    """p：參數 dict；load_fn(t) 回傳 (R_lin, L_lin, nl_scale)；R_lin=inf 表示無線性負載。"""
    L, C, rL = p["L"], p["C"], p.get("rL", 0.0)
    Vdc, fsw, f = p["vdc"], p["fsw"], p["f"]
    Ts = 1 / fsw; dt = Ts / spp
    w = 2 * math.pi * f
    Vpk = math.sqrt(2) * p["vph"]
    td = p.get("td", 0.0); lv = p["levels"]
    rip = p.get("vdc_ripple", 0.0)
    nl = p["nl"]
    # 控制增益
    wci = 2 * math.pi * fsw / p.get("inner_div", 15)
    Kc = L * wci
    wcv = wci / p.get("outer_div", 3)
    Kpv = C * wcv
    harm = p.get("harmonics", [1, 3, 5, 7, 9, 11])
    Kr = p.get("kr", 10.0 * Kpv)  # 諧振增益：參數掃描於 3–20·Kpv 穩定，10·Kpv 之非線性負載 THD 最低（--kr 可調）
    wc_r = p.get("wc_r", 2 * math.pi * 5.0)  # 諧振器頻寬：過窄收斂慢，過寬削弱增益
    ff_load = p.get("ff_load", True)
    closed = p.get("closed_loop", True)
    # 狀態
    iL = 0.0; vC = 0.0; iLl = 0.0; vd = 0.0
    xr = [[0.0, 0.0] for _ in harm]
    m = 0.0
    N = int(tend / dt)
    nrec = N // rec_every + 1
    T = np.empty(nrec); VC = np.empty(nrec); IO = np.empty(nrec); IL = np.empty(nrec)
    k_rec = 0
    vref_amp_ramp = p.get("soft_start", 0.02)
    # 基波幅值慢速迴路（每週期以 DFT 估算 vC 基波幅值，積分修正參考幅值）
    amp_loop = p.get("amp_loop", True); ki_amp = p.get("ki_amp", 0.3)
    amp_corr = 0.0; acc_s = 0.0; acc_c = 0.0; n_acc = 0
    per_samples = int(round(fsw / f))
    td_comp = p.get("td_comp", False)
    vc_sum = 0.0   # 開關週期內 vC 平均（抗混疊）：固定相位取樣會因 fsw 漣波產生偏差
    avg_fb = p.get("avg_feedback", True)
    for k in range(N + 1):
        t = k * dt
        Rl, Ll, nls = load_fn(t)
        # 負載電流（當前狀態）
        i_nl = 0.0
        if nls > 0:
            Rs = nl["Rs"] / nls
            av = abs(vC)
            i_nl = math.copysign(max(av - vd, 0.0) / Rs, vC) if av > vd else 0.0
        i_o = iLl + i_nl
        # 控制：每開關週期起點取樣、更新
        if k % spp == 0:
            ramp = min(1.0, t / vref_amp_ramp) if vref_amp_ramp > 0 else 1.0
            vc_avg = vc_sum / spp if (k > 0 and avg_fb) else vC
            vc_sum = 0.0
            if amp_loop and closed:
                tm = t - 0.5 * Ts  # 週期平均值對應之時間中點
                acc_s += vc_avg * math.sin(w * tm + theta0); acc_c += vc_avg * math.cos(w * tm + theta0); n_acc += 1
                if n_acc >= per_samples:
                    v1 = 2 * math.hypot(acc_s, acc_c) / n_acc
                    if ramp >= 1.0:
                        amp_corr += ki_amp * (Vpk - v1) / Vpk
                        amp_corr = max(-0.2, min(0.2, amp_corr))
                    acc_s = acc_c = 0.0; n_acc = 0
            vref = ramp * Vpk * (1 + amp_corr) * math.sin(w * t + theta0)
            if closed:
                e = vref - vC
                y = Kpv * e
                for j, h in enumerate(harm):
                    wh = h * w
                    x1, x2 = xr[j]
                    x2 += Ts * (-wh * wh * x1 - 2 * wc_r * x2 + e)
                    x1 += Ts * x2
                    xr[j] = [x1, x2]
                    y += 2 * Kr * wc_r * x2
                iref = y + (i_o if ff_load else 0.0) + C * w * ramp * Vpk * math.cos(w * t + theta0)
                vinv = Kc * (iref - iL) + vC
            else:
                vinv = vref * p.get("ol_gain", 1.0)
            vdc_now = Vdc * (1 + rip * math.sin(2 * w * t))
            m = max(-1.0, min(1.0, vinv / (vdc_now / 2)))
            # 死區效應：有效調變比誤差（2 階：2·td·fsw；3 階：作用於導通之開關對，約一半）
            if td > 0:
                dm = (2 if lv == 2 else 1) * td * fsw
                m -= math.copysign(dm, iL)
                if td_comp:
                    m += math.copysign(dm, iL)   # 理想死區補償（依電流極性前饋）
        # 載波比較
        ph = (k % spp) / spp
        tri = 2 * abs(2 * ph - 1) - 1
        vdc_now = Vdc * (1 + rip * math.sin(2 * w * t))
        if lv == 2:
            s = 1.0 if m > tri else -1.0
        else:
            c01 = (tri + 1) / 2  # 0..1
            if m >= 0:
                s = 1.0 if m > c01 else 0.0
            else:
                s = -1.0 if -m > c01 else 0.0
        vpwm = s * vdc_now / 2
        # 狀態方程（Heun）
        def deriv(iL_, vC_, iLl_, vd_):
            i_nl_ = 0.0
            if nls > 0:
                av_ = abs(vC_)
                i_nl_ = math.copysign(max(av_ - vd_, 0.0) / (nl["Rs"] / nls), vC_) if av_ > vd_ else 0.0
            diL = (vpwm - vC_ - rL * iL_) / L
            dvC = (iL_ - iLl_ - i_nl_) / C
            diLl = ((vC_ - Rl * iLl_) / Ll) if (Ll > 0 and math.isfinite(Rl)) else 0.0
            dvd = ((abs(i_nl_) - vd_ / (nl["R1"] / nls)) / (nl["Cd"] * nls)) if nls > 0 else (-vd_ / (nl["R1"] * nl["Cd"]))
            return diL, dvC, diLl, dvd
        if Ll == 0 and math.isfinite(Rl):
            iLl = vC / Rl
        a1 = deriv(iL, vC, iLl, vd)
        s2 = (iL + a1[0] * dt, vC + a1[1] * dt, iLl + a1[2] * dt, vd + a1[3] * dt)
        a2 = deriv(*s2)
        iL += 0.5 * (a1[0] + a2[0]) * dt
        vC += 0.5 * (a1[1] + a2[1]) * dt
        if Ll > 0 and math.isfinite(Rl):
            iLl += 0.5 * (a1[2] + a2[2]) * dt
        elif not math.isfinite(Rl):
            iLl = 0.0
        vd = max(0.0, vd + 0.5 * (a1[3] + a2[3]) * dt)
        vc_sum += vC
        if k % rec_every == 0 and k_rec < nrec:
            T[k_rec] = t; VC[k_rec] = vC; IO[k_rec] = i_o; IL[k_rec] = iL; k_rec += 1
    return T[:k_rec], VC[:k_rec], IO[:k_rec], IL[:k_rec]


def make_load(kva, vph, f, kind, pf, scale_fn, unbal, nl):
    S_ph = kva * 1e3 / 3

    def factory(phase_idx):
        def load(t):
            sc = scale_fn(t) * unbal[phase_idx]
            if sc <= 0:
                return float("inf"), 0.0, 0.0
            if kind == "linear":
                Z = vph ** 2 / (S_ph * sc)
                R = Z * pf; X = Z * math.sqrt(max(0.0, 1 - pf ** 2))
                return R, X / (2 * math.pi * f), 0.0
            if kind == "nonlinear":
                return float("inf"), 0.0, sc
            # mixed：50 % 線性 + 50 % 非線性
            Z = vph ** 2 / (S_ph * sc * 0.5)
            R = Z * pf; X = Z * math.sqrt(max(0.0, 1 - pf ** 2))
            return R, X / (2 * math.pi * f), 0.5 * sc
        return load
    return factory


def run(kva=30, vph=230, f=50, vdc=800, fsw=20e3, levels=3, load="linear", pf=1.0,
        step=None, unbal=(1, 1, 1), tend=0.3, td=0.0, vdc_ripple=0.0, L=None, C=None,
        closed_loop=True, harmonics=(1, 3, 5, 7, 9, 11), ff_load=True, spp=100, phases="abc", kr=None,
        td_comp=False, amp_loop=True):
    lc = design_lc(kva, vph, f, vdc, fsw, levels, L=L, C=C)
    nl = nonlinear_ref_load(kva * 1e3 / 3, vph, f)
    if step:
        t_s, s0, s1 = step
        scale_fn = lambda t: s1 if t >= t_s else s0
    else:
        scale_fn = lambda t: 1.0
    fac = make_load(kva, vph, f, load, pf, scale_fn, unbal, nl)
    p = dict(L=lc["L_H"], C=lc["C_F"], vdc=vdc, fsw=fsw, f=f, vph=vph, levels=levels, td=td,
             vdc_ripple=vdc_ripple, nl=nl, closed_loop=closed_loop, harmonics=list(harmonics), ff_load=ff_load,
             td_comp=td_comp, amp_loop=amp_loop)
    if kr is not None:
        p["kr"] = kr
    ch = {}
    t_out = None
    for idx, ph in enumerate("abc"):
        if ph not in phases:
            continue
        th0 = -idx * 2 * math.pi / 3
        T, V, I, ILx = sim_phase(th0, p, fac(idx), tend, spp=spp)
        ch[f"v{ph}"] = V; ch[f"i{ph}"] = I; ch[f"iL{ph}"] = ILx; t_out = T
    return t_out, ch, lc, nl


def main():
    ap = argparse.ArgumentParser(description="UPS 三相反流器＋LC 濾波器模擬")
    ap.add_argument("--kva", type=float, default=30); ap.add_argument("--vph", type=float, default=230)
    ap.add_argument("--f", type=float, default=60, help="輸出頻率 Hz（台灣 60）"); ap.add_argument("--vdc", type=float, default=800)
    ap.add_argument("--fsw", type=float, default=20e3); ap.add_argument("--levels", type=int, choices=[2, 3], default=3)
    ap.add_argument("--load", choices=["linear", "nonlinear", "mixed"], default="linear")
    ap.add_argument("--pf", type=float, default=1.0)
    ap.add_argument("--step", type=float, nargs=3, metavar=("T", "S0", "S1"))
    ap.add_argument("--unbal", type=float, nargs=3, default=[1, 1, 1])
    ap.add_argument("--tend", type=float, default=0.3); ap.add_argument("--td", type=float, default=0.0)
    ap.add_argument("--vdc-ripple", type=float, default=0.0, help="DC bus 2f 漣波振幅比例")
    ap.add_argument("--L", type=float); ap.add_argument("--C", type=float)
    ap.add_argument("--open-loop", action="store_true")
    ap.add_argument("--harmonics", type=int, nargs="*", default=[1, 3, 5, 7, 9, 11])
    ap.add_argument("--no-ff", action="store_true"); ap.add_argument("--kr", type=float)
    ap.add_argument("--td-comp", action="store_true", help="啟用死區補償")
    ap.add_argument("--no-amp-loop", action="store_true", help="關閉基波幅值迴路（除錯比較用）")
    ap.add_argument("--spp", type=int, default=100); ap.add_argument("--phases", default="abc")
    ap.add_argument("--design-only", action="store_true")
    ap.add_argument("--csv"); ap.add_argument("--plot"); ap.add_argument("--json")
    a = ap.parse_args()
    lc = design_lc(a.kva, a.vph, a.f, a.vdc, a.fsw, a.levels, L=a.L, C=a.C)
    print("=== LC 濾波器 ===")
    print(f"L = {lc['L_H']*1e6:.1f} µH，C = {lc['C_F']*1e6:.1f} µF，f_res = {lc['f_res_Hz']:.0f} Hz，"
          f"漣波 {lc['dIL_pp_max_A']:.1f} A p-p（{lc['ripple_ratio']*100:.0f} % 峰值電流），"
          f"電容無效電流 {lc['Ic_reactive_pct']:.1f} %，電感壓降 {lc['VL_drop_pct']:.1f} %，"
          f"所需調變比 {lc['m_required']:.2f}，fsw 處衰減 {lc['attenuation_at_fsw_dB']:.1f} dB")
    for n in lc["notes"]:
        print("• " + n)
    if a.design_only:
        return
    t, ch, lc, nl = run(a.kva, a.vph, a.f, a.vdc, a.fsw, a.levels, a.load, a.pf, a.step, a.unbal, a.tend,
                        a.td, a.vdc_ripple, a.L, a.C, not a.open_loop, a.harmonics, not a.no_ff, a.spp, a.phases, a.kr,
                        a.td_comp, not a.no_amp_loop)
    if a.load != "linear":
        print(f"參考非線性負載（每相）：Rs = {nl['Rs']:.3f} Ω，R1 = {nl['R1']:.2f} Ω，Cd = {nl['Cd']*1e3:.2f} mF")
    if a.csv:
        cols = ["t"] + list(ch.keys())
        np.savetxt(a.csv, np.column_stack([t] + [ch[k] for k in ch]), delimiter=",", header=",".join(cols),
                   comments="", fmt="%.6e")
    from ups_analyze import analyze, report, plot
    T1 = a.step[0] if a.step else a.tend
    win = (T1 - 10 / a.f - 0.002, T1 - 0.002)
    vch = {k: v for k, v in ch.items() if not k.startswith("iL")}
    R = analyze(t, vch, a.vph, a.f, None, 10, win, t_ignore_before=win[0],
                t_event=a.step[0] if a.step else None)
    print(report(R))
    if a.plot:
        plot(R, t, vch, a.plot)
    if a.json:
        from ups_analyze import _jsonable
        with open(a.json, "w", encoding="utf-8") as fh:
            json.dump({"lc": lc, "nl_load": nl, "analysis": _jsonable(R)}, fh, ensure_ascii=False, indent=2)


def _run_cli():
    """輸入錯誤（檔案、欄位、參數範圍）以一行訊息結束，不顯示程式追蹤。"""
    try:
        main()
    except (ValueError, KeyError, FileNotFoundError) as e:
        print(f"錯誤：{e}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    _run_cli()
