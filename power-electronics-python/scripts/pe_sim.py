#!/usr/bin/env python3
"""
pe_sim.py — DC-DC 轉換器開關模型（switched model）時域模擬，含 DCM、開／閉迴路、負載步階

模型：理想開關＋二極體（電流不可逆，自動進入 DCM）、電感 DCR、電容 ESR；
      Heun（二階 Runge-Kutta）固定步長積分，每週期取樣一次更新工作週期（模擬數位 PWM 更新）。
閉迴路：
  --pi KP KI           ：離散 PI（Ki 單位 1/s），d = Kp·e + Ki·∫e dt
  --comp-from-control  ：呼叫 pe_control.design_loop 之 Type II/III 補償器，以 Tustin 離散化

用法：
  python pe_sim.py buck --vin 12 --vout 3.3 --R 1.1 --L 4.7e-6 --C 100e-6 --esr 0.005 --fs 500e3 \
      --tend 2e-3 --soft-start 0.3e-3 --step 1e-3 0.55 --comp-from-control --vm 1 --H 0.25 --fc 40e3 \
      --csv out.csv --plot out.png
輸出：CSV（t, iL, vo, d）、PNG 波形、穩態摘要（平均值、漣波、過衝、安定時間）。
"""
from __future__ import annotations
import argparse
import json
import os
import sys
import numpy as np


def _deriv(topo, on, iL, vC, vin, R, L, C, rL, esr):
    """回傳 (diL, dvC, vo)。vC 為電容電壓（取正值，buckboost 輸出極性為負）。"""
    # 輸出電壓 vo = vC + esr·iC，iC = i_in_cap - vo/R → 解出 vo
    def vo_of(i_feed):
        return (vC + esr * i_feed) * R / (R + esr) if esr > 0 else vC
    if topo == "buck":
        i_feed = iL
        vo = vo_of(i_feed)
        diL = ((vin if on else 0.0) - vo - rL * iL) / L
    elif topo == "boost":
        i_feed = 0.0 if on else iL
        vo = vo_of(i_feed)
        diL = (vin - rL * iL - (0.0 if on else vo)) / L
    else:  # buckboost（反相）
        i_feed = 0.0 if on else iL
        vo = vo_of(i_feed)
        diL = ((vin if on else -vo) - rL * iL) / L
    dvC = (i_feed - vo / R) / C
    return diL, dvC, vo


def simulate(topo, vin, vout, R, L, C, fs, tend, esr=0.0, rL=0.0, spp=200,
             duty=None, pi=None, comp=None, vm=1.0, H=1.0, step=None, vin_step=None,
             x0=(0.0, 0.0), dmax=0.9, record_every=1, soft_start=0.0):
    """
    duty    : 開迴路固定工作週期（None 時由理想公式計算）
    pi      : (Kp, Ki) 離散 PI，誤差單位為伏特（輸出電壓）
    comp    : dict(num_c, den_c)（類比補償器，誤差單位為 H·vo），以 Tustin 離散化
    step    : (t_step, R_new) 負載步階；vin_step：(t_step, Vin_new)
    soft_start : 閉迴路參考電壓線性爬升時間 [s]（0 = 無軟啟動）
    """
    Ts = 1.0 / fs
    dt = Ts / spp
    N = int(round(tend / dt))
    vo_ref = abs(vout)
    if duty is None:
        duty = {"buck": vo_ref / vin, "boost": 1 - vin / vo_ref,
                "buckboost": vo_ref / (vo_ref + vin)}[topo]
    d = float(duty)
    iL, vC = x0
    integ = 0.0
    # 補償器離散化
    if comp is not None:
        from scipy.signal import cont2discrete, tf2ss
        A, B, Cc, Dc = tf2ss(comp["num_c"], comp["den_c"])
        Ad, Bd, Cd, Dd, _ = cont2discrete((A, B, Cc, Dc), Ts, method="bilinear")
        xc = np.zeros((Ad.shape[0], 1))
        # 以開迴路 duty 初始化補償器狀態，避免啟動暫態過大（積分器狀態）
    n_rec = N // record_every + 1
    t_out = np.empty(n_rec); iL_out = np.empty(n_rec); vo_out = np.empty(n_rec); d_out = np.empty(n_rec)
    k_rec = 0
    Rn, Vn = R, vin
    for k in range(N + 1):
        t = k * dt
        if step and t >= step[0]:
            Rn = step[1]
        if vin_step and t >= vin_step[0]:
            Vn = vin_step[1]
        # 每週期起點更新 duty（取樣－保持）
        if k % spp == 0:
            _, _, vo_s = _deriv(topo, False, iL, vC, Vn, Rn, L, C, rL, esr)
            ref = vo_ref * (min(1.0, t / soft_start) if soft_start > 0 else 1.0)
            if pi is not None:
                e = ref - vo_s
                integ += e * Ts
                d = pi[0] * e + pi[1] * integ
            elif comp is not None:
                e = H * (ref - vo_s)
                y = (Cd @ xc + Dd * e).item()
                xc = Ad @ xc + Bd * e
                d = y / vm
            d = min(max(d, 0.0), dmax)
        phase = (k % spp) / spp
        on = phase < d
        a1, b1, vo = _deriv(topo, on, iL, vC, Vn, Rn, L, C, rL, esr)
        i2 = iL + a1 * dt; v2 = vC + b1 * dt
        a2, b2, _ = _deriv(topo, on, i2, v2, Vn, Rn, L, C, rL, esr)
        iL_new = iL + 0.5 * (a1 + a2) * dt
        if not on and iL_new < 0:
            # 二極體阻斷（DCM）：於步內零電流交越點內插，交越後電感不再供電給電容
            theta = iL / (iL - iL_new) if iL > 0 else 0.0
            _, b0, vo0 = _deriv(topo, False, 0.0, vC, Vn, Rn, L, C, rL, esr)
            vC = vC + b1 * dt * theta + b0 * dt * (1 - theta)
            iL_new = 0.0
        else:
            vC = vC + 0.5 * (b1 + b2) * dt
        iL = iL_new
        if k % record_every == 0 and k_rec < n_rec:
            t_out[k_rec] = t; iL_out[k_rec] = iL; vo_out[k_rec] = vo; d_out[k_rec] = d
            k_rec += 1
    return {"t": t_out[:k_rec], "iL": iL_out[:k_rec], "vo": vo_out[:k_rec], "d": d_out[:k_rec],
            "fs": fs, "spp": spp // record_every, "vo_ref": vo_ref}


def summarize(res, window_periods=20, step_t=None):
    t, iL, vo = res["t"], res["iL"], res["vo"]
    n_win = int(window_periods * res["spp"])

    def stats(sl):
        return {"vo_avg": float(np.mean(vo[sl])), "vo_pp": float(np.ptp(vo[sl])),
                "iL_avg": float(np.mean(iL[sl])), "iL_pp": float(np.ptp(iL[sl])),
                "iL_min": float(np.min(iL[sl])), "dcm": bool(np.min(iL[sl]) <= 1e-9)}

    out = {"final": stats(slice(-n_win, None))}
    ref = out["final"]["vo_avg"]
    if step_t is not None:
        i0 = np.searchsorted(t, step_t)
        pre = stats(slice(max(i0 - n_win, 0), i0))
        seg = vo[i0:]
        dev = seg - ref
        peak = float(dev[np.argmax(np.abs(dev))])
        band = 0.02 * abs(ref)
        outside = np.where(np.abs(dev) > band)[0]
        ts = float(t[i0 + outside[-1]] - step_t) if len(outside) else 0.0
        out.update({"before_step": pre, "step_peak_dev_V": peak, "settling_2pct_s": ts})
    else:
        dev = vo - ref
        out["overshoot_pct"] = float((np.max(vo) - ref) / abs(ref) * 100) if ref else None
    return out


def plot(res, path, title="", step_t=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    t = res["t"] * 1e3
    fig, ax = plt.subplots(3, 1, figsize=(9, 7), sharex=True,
                           gridspec_kw={"height_ratios": [3, 3, 1.4]})
    ax[0].plot(t, res["vo"], color="#d1495b", lw=0.9)
    ax[0].axhline(res["vo_ref"], color="k", lw=0.6, ls="--")
    ax[0].set_ylabel("v_o [V]")
    ax[1].plot(t, res["iL"], color="#3b7dd8", lw=0.6)
    ax[1].set_ylabel("i_L [A]")
    ax[2].plot(t, res["d"], color="#2a9d8f", lw=0.9)
    ax[2].set_ylabel("d"); ax[2].set_xlabel("t [ms]")
    if step_t is not None:
        for a in ax:
            a.axvline(step_t * 1e3, color="#888", lw=0.6, ls=":")
    for a in ax:
        a.grid(alpha=0.25)
    ax[0].set_title(title)
    fig.tight_layout(); fig.savefig(path, dpi=150); plt.close(fig)
    return path



def _emit_json(obj, dest):
    """--json 單獨使用：輸出到畫面；--json 檔名：寫入檔案（與其他腳本一致）。"""
    txt = json.dumps(obj, ensure_ascii=False, indent=2, default=float)
    if dest in (None, "-", True):
        print(txt)
    else:
        with open(dest, "w", encoding="utf-8") as fh:
            fh.write(txt)


def main():
    ap = argparse.ArgumentParser(description="DC-DC 開關模型時域模擬")
    ap.add_argument("topology", choices=["buck", "boost", "buckboost"])
    for k in ["vin", "vout", "R", "L", "C", "fs"]:
        ap.add_argument(f"--{k}", type=float, required=True)
    ap.add_argument("--esr", type=float, default=0.0); ap.add_argument("--rL", type=float, default=0.0)
    ap.add_argument("--tend", type=float, default=None, help="模擬時間 [s]，預設 300 週期")
    ap.add_argument("--spp", type=int, default=200, help="每開關週期步數")
    ap.add_argument("--duty", type=float)
    ap.add_argument("--pi", type=float, nargs=2, metavar=("KP", "KI"))
    ap.add_argument("--comp-from-control", action="store_true")
    ap.add_argument("--vm", type=float, default=1.0); ap.add_argument("--H", type=float, default=None)
    ap.add_argument("--fc", type=float); ap.add_argument("--pm", type=float, default=55)
    ap.add_argument("--soft-start", type=float, default=0.0, help="參考電壓爬升時間 [s]")
    ap.add_argument("--step", type=float, nargs=2, metavar=("T", "R_NEW"))
    ap.add_argument("--vin-step", type=float, nargs=2, metavar=("T", "VIN_NEW"))
    ap.add_argument("--csv"); ap.add_argument("--plot"); ap.add_argument("--json", nargs="?", const="-", metavar="FILE", help="輸出 JSON：不給檔名時印在畫面")
    a = ap.parse_args()
    tend = a.tend or 300 / a.fs
    comp = None; H = a.H or 1.0
    if a.comp_from_control:
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        from pe_control import design_loop
        r = design_loop(a.topology, a.vin, a.vout, a.R, a.L, a.C, a.esr, a.fs, a.vm, H, a.fc, a.pm)
        comp = r["_tf"]
        print(f"[補償器] Type {r['comp_type']}，fc={r['achieved']['fc']:.0f} Hz，PM={r['achieved']['PM']:.1f}°",
              file=sys.stderr)
    res = simulate(a.topology, a.vin, a.vout, a.R, a.L, a.C, a.fs, tend, a.esr, a.rL, a.spp,
                   a.duty, tuple(a.pi) if a.pi else None, comp, a.vm, H,
                   tuple(a.step) if a.step else None, tuple(a.vin_step) if a.vin_step else None, soft_start=a.soft_start)
    st = summarize(res, step_t=a.step[0] if a.step else (a.vin_step[0] if a.vin_step else None))
    if a.csv:
        np.savetxt(a.csv, np.column_stack([res["t"], res["iL"], res["vo"], res["d"]]),
                   delimiter=",", header="t,iL,vo,d", comments="", fmt="%.6e")
    if a.plot:
        mode = "closed-loop" if (a.pi or comp) else "open-loop"
        plot(res, a.plot, f"{a.topology} {mode}: Vin={a.vin} V, Vout*={a.vout} V, R={a.R} Ω",
             step_t=a.step[0] if a.step else (a.vin_step[0] if a.vin_step else None))
    # 摘要一律輸出；--json 檔名時另存檔
    if a.json and a.json != "-":
        _emit_json(st, a.json)
    print(json.dumps(st, ensure_ascii=False, indent=2, default=float))


def _run_cli():
    """輸入錯誤（檔案、欄位、參數範圍）以一行訊息結束，不顯示程式追蹤。"""
    try:
        main()
    except (ValueError, KeyError, FileNotFoundError) as e:
        print(f"錯誤：{e}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    _run_cli()
