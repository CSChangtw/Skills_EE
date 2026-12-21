#!/usr/bin/env python3
"""
pe_control.py — 電壓模式（Voltage-mode）DC-DC 小信號模型與 Type II／Type III 補償器設計（k-factor 法）

小信號模型（CCM，狀態空間平均法）：Erickson & Maksimović 3rd ed., Ch.7–8
k-factor 法：H. Dean Venable, "The K Factor: A New Mathematical Tool for Stability Analysis
            and Synthesis," Proc. Powercon 10, 1983.

用法（CLI）：
  python pe_control.py buck --vin 12 --vout 3.3 --R 1.1 --L 4.7e-6 --C 100e-6 --esr 0.005 \
      --fs 500e3 --vm 1.0 --H 0.25 --fc 40e3 --pm 55 --type auto --plot bode.png
輸出：補償器極零點、Type II/III 運算放大器 RC 元件值、實際穿越頻率、相位裕度、增益裕度。
"""
from __future__ import annotations
import argparse
import json
import sys
import math
import numpy as np

TWO_PI = 2 * math.pi


# ---------- 功率級 G_vd(s) ----------
def plant(topology: str, vin: float, vout: float, R: float, L: float, C: float, esr: float = 0.0):
    """回傳 (num, den, info)：控制至輸出 G_vd(s) 之多項式係數（高次在前）。"""
    t = topology.lower()
    vo = abs(vout)
    if t == "buck":
        D = vo / vin
        K = vin
        Le = L
        num = K * np.array([esr * C, 1.0])
        info = {"D": D}
    elif t in ("boost", "buckboost"):
        if t == "boost":
            D = 1 - vin / vo
            K = vo / (1 - D)
            wrhp = R * (1 - D) ** 2 / L
        else:
            D = vo / (vo + vin)
            K = vin / (1 - D) ** 2
            wrhp = R * (1 - D) ** 2 / (D * L)
        Le = L / (1 - D) ** 2
        num = K * np.polymul([-1.0 / wrhp, 1.0], [esr * C, 1.0])
        info = {"D": D, "f_rhpz": wrhp / TWO_PI}
    else:
        raise ValueError("pe_control 支援 buck / boost / buckboost；flyback 可以 buckboost 加匝比等效")
    den = np.array([Le * C * (1 + esr / R), Le / R + esr * C, 1.0])
    info.update({"f0": 1 / (TWO_PI * math.sqrt(Le * C)), "Q": R * math.sqrt(C / Le),
                 "f_esr": (1 / (TWO_PI * esr * C)) if esr > 0 else None, "Gvd0": K})
    return num, den, info


def freqresp(num, den, f):
    s = 1j * TWO_PI * np.asarray(f)
    return np.polyval(num, s) / np.polyval(den, s)


# ---------- 補償器 ----------
def comp_circuit(ctype: str, p: dict):
    """由 RC 元件值計算反相運算放大器補償器之 (num, den)（取絕對值，忽略反相）。"""
    R1, R2, C1, C2 = p["R1"], p["R2"], p["C1"], p["C2"]
    Cs = C1 * C2 / (C1 + C2)
    if ctype == "II":
        num = np.array([R2 * C1, 1.0])
        den = np.polymul([R1 * (C1 + C2), 0.0], [R2 * Cs, 1.0])
    else:
        R3, C3 = p["R3"], p["C3"]
        num = np.polymul([R2 * C1, 1.0], [(R1 + R3) * C3, 1.0])
        den = np.polymul(np.polymul([R1 * (C1 + C2), 0.0], [R2 * Cs, 1.0]), [R3 * C3, 1.0])
    return num, den


def k_factor_design(ctype: str, fc: float, G: float, boost_deg: float, R1: float = 10e3):
    """Venable k-factor 法求 RC 值。G：補償器於 fc 所需增益（V/V）；boost_deg：所需相位提升。"""
    wc = TWO_PI * fc
    if ctype == "II":
        k = math.tan(math.radians(boost_deg / 2 + 45))
        C2 = 1 / (wc * G * k * R1)
        C1 = C2 * (k ** 2 - 1)
        R2 = k / (wc * C1)
        return k, dict(R1=R1, R2=R2, C1=C1, C2=C2)
    k = math.tan(math.radians(boost_deg / 4 + 45)) ** 2
    C2 = 1 / (wc * G * R1)
    C1 = C2 * (k - 1)
    R2 = math.sqrt(k) / (wc * C1)
    R3 = R1 / (k - 1)
    C3 = 1 / (wc * math.sqrt(k) * R3)
    return k, dict(R1=R1, R2=R2, C1=C1, C2=C2, R3=R3, C3=C3)


def margins(f, Lj):
    """由迴路增益頻率響應求穿越頻率、相位裕度、增益裕度（數值內插）。"""
    mag = np.abs(Lj)
    ph = np.unwrap(np.angle(Lj)) * 180 / math.pi
    out = {"fc": None, "PM": None, "f180": None, "GM_dB": None}
    idx = np.where((mag[:-1] >= 1) & (mag[1:] < 1))[0]
    if len(idx):
        i = idx[0]
        x = (0 - 20 * np.log10(mag[i])) / (20 * np.log10(mag[i + 1]) - 20 * np.log10(mag[i]))
        lf = np.log10(f[i]) + x * (np.log10(f[i + 1]) - np.log10(f[i]))
        out["fc"] = 10 ** lf
        out["PM"] = 180 + (ph[i] + x * (ph[i + 1] - ph[i]))
        # 正規化至 (-180,180]
        out["PM"] = (out["PM"] + 180) % 360 - 180
    # 增益裕度：展開相位向下穿越 -180°（取穿越頻率之後第一個）
    start = idx[0] if len(idx) else 0
    jj = np.where((ph[:-1] > -180) & (ph[1:] <= -180))[0]
    jj = jj[jj >= start]
    if len(jj):
        k = jj[0]
        out["f180"] = float(f[k])
        out["GM_dB"] = float(-20 * np.log10(mag[k]))
    return out


def design_loop(topology, vin, vout, R, L, C, esr=0.0, fs=None, vm=1.0, H=None,
                fc=None, pm=55.0, ctype="auto", R1=10e3):
    num_p, den_p, info = plant(topology, vin, vout, R, L, C, esr)
    if H is None:
        H = 1.0  # 回授分壓比 Vref/Vout，未給則視為 1
    Fm = 1.0 / vm
    if fc is None:
        fc = (fs / 10) if fs else 10 * info["f0"]
        if "f_rhpz" in info:
            fc = min(fc, info["f_rhpz"] / 5)
    notes = []
    if "f_rhpz" in info and fc > info["f_rhpz"] / 3:
        notes.append(f"fc={fc:.0f} Hz 過於接近 RHPZ（{info['f_rhpz']:.0f} Hz），建議降至 f_RHPZ/5 以下")
    if fs and fc > fs / 5:
        notes.append("fc 超過 fs/5，平均模型精度不足，建議 fc ≤ fs/10")

    # 功率級相位須沿頻率展開（unwrap），否則超過 -180° 會被折返為正值
    f_sw = np.logspace(math.log10(fc / 1e4), math.log10(fc), 3000)
    Psw = freqresp(num_p, den_p, f_sw) * Fm * H
    Pc = Psw[-1]
    phase_p = math.degrees(np.unwrap(np.angle(Psw))[-1])
    G = 1 / abs(Pc)
    boost = pm - 90 - phase_p
    if ctype == "auto":
        ctype = "II" if boost < 60 else "III"
    lim = 90 if ctype == "II" else 180
    if boost >= lim - 1:
        notes.append(f"所需相位提升 {boost:.1f}° 超出 Type {ctype} 能力；請降低 fc 或 PM")
        boost = lim - 5
    if boost < 0:
        boost = 1.0
        notes.append("功率級相位已足夠，Type II 取最小提升")
    k, parts = k_factor_design(ctype, fc, G, boost, R1)
    num_c, den_c = comp_circuit(ctype, parts)

    f = np.logspace(math.log10(fc / 1000), math.log10(max(fc * 1000, (fs or fc * 10) * 2)), 4000)
    Lj = freqresp(num_c, den_c, f) * freqresp(num_p, den_p, f) * Fm * H
    m = margins(f, Lj)
    if m["PM"] is not None and m["PM"] < 45:
        notes.append("相位裕度 < 45°，暫態響應振鈴明顯")
    return {
        "plant": info, "Fm": Fm, "H": H, "fc_target": fc, "pm_target": pm,
        "comp_type": ctype, "k": k, "boost_deg": boost, "G_at_fc": G,
        "components": parts, "achieved": m, "notes": notes,
        "_tf": {"num_p": num_p.tolist(), "den_p": den_p.tolist(),
                "num_c": num_c.tolist(), "den_c": den_c.tolist()},
    }


def bode_plot(res, path, fs=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    t = res["_tf"]
    fc = res["fc_target"]
    f = np.logspace(math.log10(fc / 1000), math.log10(fc * 1000), 2000)
    P = freqresp(t["num_p"], t["den_p"], f) * res["Fm"] * res["H"]
    Cc = freqresp(t["num_c"], t["den_c"], f)
    Lj = P * Cc
    fig, ax = plt.subplots(2, 1, figsize=(8, 6.5), sharex=True)
    for y, lab, c in [(P, "Plant·Fm·H", "#8a8a8a"), (Cc, "Compensator", "#3b7dd8"), (Lj, "Loop T(s)", "#d1495b")]:
        ax[0].semilogx(f, 20 * np.log10(np.abs(y)), label=lab, color=c, lw=1.8 if lab.startswith("Loop") else 1.2)
        ax[1].semilogx(f, np.unwrap(np.angle(y)) * 180 / math.pi, color=c, lw=1.8 if lab.startswith("Loop") else 1.2)
    ax[0].axhline(0, color="k", lw=0.6)
    ax[1].axhline(-180, color="k", lw=0.6, ls="--")
    a = res["achieved"]
    if a["fc"]:
        for x in ax:
            x.axvline(a["fc"], color="#d1495b", lw=0.6, ls=":")
        ax[0].set_title(f"fc = {a['fc'] / 1e3:.2f} kHz, PM = {a['PM']:.1f}°"
                        + (f", GM = {a['GM_dB']:.1f} dB" if a["GM_dB"] is not None else ""))
    ax[0].set_ylabel("Magnitude [dB]"); ax[1].set_ylabel("Phase [deg]"); ax[1].set_xlabel("Frequency [Hz]")
    ax[0].legend(frameon=False, fontsize=9)
    for x in ax:
        x.grid(True, which="both", alpha=0.25)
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
    ap = argparse.ArgumentParser(description="電壓模式補償器設計（k-factor）")
    ap.add_argument("topology", choices=["buck", "boost", "buckboost"])
    for k in ["vin", "vout", "R", "L", "C"]:
        ap.add_argument(f"--{k}", type=float, required=True)
    ap.add_argument("--esr", type=float, default=0.0)
    ap.add_argument("--fs", type=float)
    ap.add_argument("--vm", type=float, default=1.0, help="PWM 鋸齒波峰值 Vm")
    ap.add_argument("--H", type=float, help="回授分壓比 Vref/Vout")
    ap.add_argument("--fc", type=float); ap.add_argument("--pm", type=float, default=55)
    ap.add_argument("--type", default="auto", choices=["auto", "II", "III"])
    ap.add_argument("--R1", type=float, default=10e3)
    ap.add_argument("--plot"); ap.add_argument("--json", nargs="?", const="-", metavar="FILE", help="輸出 JSON：不給檔名時印在畫面")
    a = ap.parse_args()
    r = design_loop(a.topology, a.vin, a.vout, a.R, a.L, a.C, a.esr, a.fs, a.vm, a.H,
                    a.fc, a.pm, a.type, a.R1)
    if a.plot:
        bode_plot(r, a.plot, a.fs)
    if a.json:
        r2 = dict(r); r2.pop("_tf")
        _emit_json(r2, a.json)
        if a.json == "-":
            return
    p = r["plant"]; c = r["components"]; m = r["achieved"]
    print(f"=== {a.topology.upper()} 電壓模式補償器設計 ===")
    print(f"D = {p['D']:.3f}, f0 = {p['f0']:.0f} Hz, Q = {p['Q']:.2f}"
          + (f", f_ESR = {p['f_esr']:.0f} Hz" if p.get('f_esr') else "")
          + (f", f_RHPZ = {p['f_rhpz']:.0f} Hz" if p.get('f_rhpz') else ""))
    print(f"Type {r['comp_type']}，k = {r['k']:.3f}，相位提升 {r['boost_deg']:.1f}°，fc 處所需增益 {20*math.log10(r['G_at_fc']):.1f} dB")
    print("元件值：" + "，".join(f"{k} = {v:.4g}" for k, v in c.items()))
    print(f"實得：fc = {m['fc']:.0f} Hz，PM = {m['PM']:.1f}°" + (f"，GM = {m['GM_dB']:.1f} dB" if m['GM_dB'] is not None else ""))
    for s in r["notes"]:
        print("• " + s)


def _run_cli():
    """輸入錯誤（檔案、欄位、參數範圍）以一行訊息結束，不顯示程式追蹤。"""
    try:
        main()
    except (ValueError, KeyError, FileNotFoundError) as e:
        print(f"錯誤：{e}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    _run_cli()
