#!/usr/bin/env python3
"""
ups_analyze.py — 高壓 UPS（三相線上式雙轉換）錄波分析、性能評估與故障診斷

輸入：示波器／錄波器／模擬輸出之 CSV（時間欄＋任意通道），以 --map 指定通道對應。
  可用通道名：va vb vc（相電壓 L-N）、vab vbc vca（線電壓）、ia ib ic in（輸出電流）、
             vdc（直流匯流排）、vdcp vdcn（正負半匯流排）、vbat ibat（電池）、
             vin_a vin_b vin_c iin_a iin_b iin_c（市電輸入）
分析：
  • 頻率（零交越內插）、RMS、直流偏移、波峰因數、THD 與 2–50 次諧波（整數週期重取樣，避免洩漏）
  • 三相對稱分量（V1/V2/V0）、電壓不平衡率 u2、相角偏移、P/Q/S/PF、中性線電流
  • 直流匯流排平均值、漣波峰對峰值、主要漣波頻率（判讀 1f／2f／6f／fsw）
  • 半週期 RMS（IEC 61000-4-30 Urms(1/2) 概念）事件偵測：驟降、驟升、中斷；切換時間
  • 動態輸出性能包絡判定（IEC 62040-3 分類 1／2／3，近似包絡，可覆寫）
  • 規則式診斷：輸出「現象 → 可能原因 → 建議檢查」
自我測試（除錯分析程式本身）：  python ups_analyze.py --selftest
示範（合成含故障波形）：          python ups_analyze.py --demo --plot demo.png

用法：
  python ups_analyze.py rec.csv --map t=Time va=CH1 vb=CH2 vc=CH3 vdc=CH4 --scale va=100 vb=100 vc=100 vdc=200 \
      --vnom 220 --fnom 60 --event-ref va --plot report.png --json result.json
"""
from __future__ import annotations
import argparse
import json
import math
import sys
import numpy as np

# ---------------------------------------------------------------------------
# 判定門檻（預設值；依合約規格或製造商宣告覆寫）
# ---------------------------------------------------------------------------
LIMITS = {
    "v_reg_pct": 1.0,          # 穩態輸出電壓偏差 ±%（線上式 UPS 常見宣告值 ±1%）
    "thd_v_linear_pct": 3.0,   # 線性負載輸出 THDv（常見宣告值 ≤2–3%）
    "thd_v_compat_pct": 8.0,   # IEC 61000-2-2 相容位準 THD 8%
    "unbalance_pct": 2.0,      # 電壓不平衡 u2（IEC 61000-2-2 相容位準 2%）
    "phase_dev_deg": 2.0,      # 相角偏離 120° 容許值
    "freq_dev_pct": 0.2,       # 自由振盪頻率偏差
    "dc_offset_pct": 0.2,      # 輸出直流成分 / Vrms
    "vdc_ripple_pct": 3.0,     # 直流匯流排漣波 p-p / 平均
    "crest_v_dev": 0.05,       # 電壓波峰因數偏離 √2 之比例
}

# IEC 61000-2-2 個別諧波電壓相容位準（% of U1），用於 SS 波形檢核參考
def compat_level(h: int) -> float:
    if h % 2 == 0:
        return {2: 2.0, 4: 1.0, 6: 0.5}.get(h, 0.25 * 10 / h + 0.25)
    if h % 3 == 0:
        return {3: 5.0, 9: 1.5, 15: 0.4, 21: 0.3}.get(h, 0.2)
    return {5: 6.0, 7: 5.0, 11: 3.5, 13: 3.0}.get(h, 2.27 * 17 / h - 0.27)

# 動態輸出性能包絡：(t_end_s, 下限 %, 上限 %)，t 自事件起算；最後一段之後回到穩態帶。
# 依公開二手資料整理之近似值（分類 1：不中斷，5 ms 內 ±30%、10 ms 內 ±20%、100 ms 內 ±10%；
# 分類 2：容許 ≤1 ms 中斷；分類 3：容許 ≤10 ms 中斷、100 ms 內 +10/−20%）。
# 正式判定前請以 IEC 62040-3:2021 Figure（Curve 1/2/3）原圖數值覆寫。
ENVELOPES = {
    1: [(0.010, -30, 30), (0.100, -20, 20), (1.0, -10, 10)],
    2: [(0.001, -100, 30), (0.010, -30, 30), (0.100, -20, 20), (1.0, -10, 10)],
    3: [(0.010, -100, 30), (0.100, -30, 20), (1.0, -20, 10)],
}

PHASES = ("a", "b", "c")


# ---------------------------------------------------------------------------
# 基本訊號處理
# ---------------------------------------------------------------------------
def est_freq(t, x, fnom=50.0):
    """零交越（正斜率）線性內插估頻率；先以移動平均濾除開關漣波。"""
    dt = np.median(np.diff(t))
    w = max(1, int(round(1 / (fnom * 40) / dt)))
    xf = np.convolve(x - np.mean(x), np.ones(w) / w, mode="same")
    s = np.signbit(xf)
    idx = np.where(s[:-1] & ~s[1:])[0]
    idx = idx[(idx > w) & (idx < len(x) - w - 1)]
    if len(idx) < 3:
        return fnom
    tz = t[idx] - xf[idx] * (t[idx + 1] - t[idx]) / (xf[idx + 1] - xf[idx])
    per = np.diff(tz)
    per = per[np.abs(per - np.median(per)) < 0.2 * np.median(per)]
    return float(1.0 / np.mean(per)) if len(per) else fnom


def resample_cycles(t, x, f, ncyc=None, spc=1024, t0=None):
    """重取樣至整數週期均勻格點（每週期 spc 點），消除時基抖動與頻譜洩漏。"""
    T = 1.0 / f
    if t0 is None:
        t0 = t[0]
    avail = int((t[-1] - t0) / T)
    n = avail if ncyc is None else min(ncyc, avail)
    if n < 1:
        raise ValueError("資料長度不足一個基本週期")
    tu = t0 + np.arange(n * spc) * (T / spc)
    return tu, np.interp(tu, t, x), n


def spectrum(xu, ncyc, hmax=50):
    """回傳 (dc, 各次諧波峰值振幅 A[h], 相位 phi[h]) ；h=1..hmax。"""
    N = len(xu)
    X = np.fft.rfft(xu) / N
    dc = X[0].real
    A = np.zeros(hmax + 1); P = np.zeros(hmax + 1)
    for h in range(1, hmax + 1):
        k = h * ncyc
        if k < len(X):
            A[h] = 2 * abs(X[k]); P[h] = np.angle(X[k])
    return dc, A, P


def thd(A, hmax=50):
    return float(np.sqrt(np.sum(A[2:hmax + 1] ** 2)) / A[1] * 100) if A[1] > 0 else float("nan")


def channel_stats(t, x, f, hmax=50, ncyc=10):
    tu, xu, n = resample_cycles(t, x, f, ncyc)
    dc, A, P = spectrum(xu, n, hmax)
    rms = float(np.sqrt(np.mean(xu ** 2)))
    pk = float(np.max(np.abs(xu)))
    return {"rms": rms, "dc": float(dc), "peak": pk, "crest": pk / rms if rms else float("nan"),
            "fund_rms": float(A[1] / math.sqrt(2)), "fund_phase_deg": float(np.degrees(P[1])),
            "thd_pct": thd(A, hmax), "harm_pct": (A / A[1] * 100).tolist() if A[1] else [],
            "ncyc": n, "_A": A, "_P": P}


def half_cycle_rms(t, x, f):
    """一週期窗、每半週期更新之 RMS（Urms(1/2) 概念），回傳 (t_end, rms)。"""
    tu, xu, n = resample_cycles(t, x, f, None, spc=256)
    half = 128
    r, te = [], []
    for k in range(0, len(xu) - 256 + 1, half):
        seg = xu[k:k + 256]
        r.append(math.sqrt(np.mean(seg ** 2))); te.append(tu[k + 255])
    return np.array(te), np.array(r)


def seq_components(Va, Vb, Vc):
    a = np.exp(1j * 2 * np.pi / 3)
    V0 = (Va + Vb + Vc) / 3
    V1 = (Va + a * Vb + a * a * Vc) / 3
    V2 = (Va + a * a * Vb + a * Vc) / 3
    return V0, V1, V2


def phasor(st):
    return st["fund_rms"] * np.exp(1j * np.radians(st["fund_phase_deg"]))


def dc_bus_stats(t, v, f_hint=50.0):
    v = np.asarray(v)
    mean = float(np.mean(v)); pp = float(np.ptp(v))
    dt = np.median(np.diff(t))
    x = v - mean
    win = np.hanning(len(x))
    X = np.abs(np.fft.rfft(x * win)); fr = np.fft.rfftfreq(len(x), dt)
    X[fr < 0.5 * f_hint] = 0
    k = int(np.argmax(X)) if len(X) else 0
    fdom = float(fr[k]) if len(fr) else 0.0
    # 各關鍵頻率成分（相對大小）
    def band(fc):
        m = (fr > 0.9 * fc) & (fr < 1.1 * fc)
        return float(X[m].max()) if np.any(m) else 0.0
    comps = {f"{m}f": band(m * f_hint) for m in (1, 2, 3, 6)}
    tot = max(sum(comps.values()), 1e-12)
    return {"mean": mean, "pp": pp, "ripple_pct": pp / mean * 100 if mean else float("nan"),
            "f_dominant": fdom, "ripple_order": fdom / f_hint, "rel_components": {k: v / tot for k, v in comps.items()}}


# ---------------------------------------------------------------------------
# 事件與動態性能
# ---------------------------------------------------------------------------
def detect_events(te, r, vnom, dip=0.90, swell=1.10, intr=0.10):
    """以半週期 RMS 偵測驟降／驟升／中斷（門檻比例）。"""
    ev = []
    state = None; t_start = None; extreme = None
    for ti, ri in zip(te, r):
        u = ri / vnom
        cur = "interruption" if u < intr else "dip" if u < dip else "swell" if u > swell else None
        if cur and state is None:
            state, t_start, extreme = cur, ti, u
        elif state:
            if cur is None:
                ev.append({"type": state, "t_start": float(t_start), "duration_s": float(ti - t_start),
                           "extreme_pu": float(extreme)})
                state = None
            else:
                if cur == "interruption":
                    state = "interruption"
                extreme = min(extreme, u) if u < 1 else max(extreme, u)
    if state:
        ev.append({"type": state, "t_start": float(t_start), "duration_s": float(te[-1] - t_start),
                   "extreme_pu": float(extreme), "unfinished": True})
    return ev


def fit_ideal(t, x, f, t_fit, hmax=13):
    """於 t_fit=(t0,t1) 擬合基波＋奇次諧波（至 hmax），外推為整段之「理想」波形。"""
    m = (t >= t_fit[0]) & (t < t_fit[1])
    cols = [np.ones(m.sum())]
    hs = [1] + list(range(3, hmax + 1, 2))
    for h in hs:
        w = 2 * np.pi * h * f
        cols += [np.sin(w * t[m]), np.cos(w * t[m])]
    c, *_ = np.linalg.lstsq(np.column_stack(cols), x[m], rcond=None)
    fund = c[1] * np.sin(2 * np.pi * f * t) + c[2] * np.cos(2 * np.pi * f * t)
    full = c[0] + fund
    for j, h in enumerate(hs[1:]):
        w = 2 * np.pi * h * f
        full = full + c[3 + 2 * j] * np.sin(w * t) + c[4 + 2 * j] * np.cos(w * t)
    return full, fund, float(math.hypot(c[1], c[2]))


def cycle_template(t, x, f, t_fit, nbins=512):
    """以穩態窗之「週期平均波形」為樣板並週期外推（含全部諧波，非線性負載不誤判）。"""
    m = (t >= t_fit[0]) & (t < t_fit[1])
    ph = ((t[m] - t_fit[0]) * f) % 1.0
    b = np.minimum((ph * nbins).astype(int), nbins - 1)
    s = np.bincount(b, weights=x[m], minlength=nbins); c = np.bincount(b, minlength=nbins)
    tpl = np.where(c > 0, s / np.maximum(c, 1), np.nan)
    ok = np.isfinite(tpl)
    tpl = np.interp(np.arange(nbins), np.arange(nbins)[ok], tpl[ok], period=nbins)
    phase_all = ((t - t_fit[0]) * f) % 1.0
    ideal = np.interp(phase_all * nbins, np.arange(nbins + 1), np.append(tpl, tpl[0]))
    X = np.fft.rfft(tpl) / nbins
    return ideal, 2 * abs(X[1])


def instantaneous_events(t, x, f, t_fit, thr_pct=10.0, min_dur=1e-4, merge=1e-3):
    """瞬時波形與理想（穩態週期樣板）之偏差超過 thr_pct（% of 基波峰值）之區段；可捕捉次週期中斷。
    另回傳相對偏差 dev_rel = v/ideal − 1（%，僅於 |ideal| > 0.5 峰值處有效），供包絡判定。"""
    ideal, Vpk = cycle_template(t, x, f, t_fit)
    fund = ideal
    err = (x - ideal) / Vpk * 100
    bad = np.abs(err) > thr_pct
    segs = []
    i = 0; n = len(t)
    while i < n:
        if bad[i]:
            j = i
            while j + 1 < n and (bad[j + 1] or (t[min(j + 1, n - 1)] - t[j] < merge and np.any(bad[j + 1:np.searchsorted(t, t[j] + merge)]))):
                j += 1
            if t[j] - t[i] >= min_dur:
                segs.append({"type": "transient", "t_start": float(t[i]), "duration_s": float(t[j] - t[i]),
                             "max_dev_pct": float(err[i:j + 1][np.argmax(np.abs(err[i:j + 1]))])})
            i = j + 1
        else:
            i += 1
    valid = np.abs(fund) > 0.5 * Vpk
    dev_rel = np.full_like(x, np.nan)
    dev_rel[valid] = (x[valid] / fund[valid] - 1) * 100
    return segs, dev_rel, err


def instantaneous_deviation(t, x, f, t_event, vnom):
    """以事件前 2 週期擬合理想正弦，計算瞬時偏差 %（相對 √2·Vnom）。"""
    T = 1 / f
    m = (t >= t_event - 2 * T) & (t < t_event)
    tt, xx = t[m], x[m]
    M = np.column_stack([np.sin(2 * np.pi * f * tt), np.cos(2 * np.pi * f * tt), np.ones_like(tt)])
    c, *_ = np.linalg.lstsq(M, xx, rcond=None)
    ideal = c[0] * np.sin(2 * np.pi * f * t) + c[1] * np.cos(2 * np.pi * f * t)
    return (x - ideal) / (math.sqrt(2) * vnom) * 100


def envelope_check(t_rel, dev_pct, cls, steady_band=10.0):
    """回傳 (是否符合, 首個違反點)。dev_pct：相對偏差 %，t_rel：事件後時間。"""
    env = ENVELOPES[cls]
    for ti, d in zip(t_rel, dev_pct):
        if ti < 0:
            continue
        lo, hi = -steady_band, steady_band
        for t_end, l, h in env:
            if ti <= t_end:
                lo, hi = l, h
                break
        if d < lo - 1e-9 or d > hi + 1e-9:
            return False, {"t_s": float(ti), "dev_pct": float(d), "limit": [lo, hi]}
    return True, None


def classify_dynamic(t_rel, dev_pct, steady_band=10.0):
    res = {}
    for cls in (1, 2, 3):
        ok, viol = envelope_check(t_rel, dev_pct, cls, steady_band)
        res[cls] = {"pass": ok, "violation": viol}
    best = next((c for c in (1, 2, 3) if res[c]["pass"]), None)
    return best, res


# ---------------------------------------------------------------------------
# 規則式診斷
# ---------------------------------------------------------------------------
def diagnose(R, lim=LIMITS, fsw=None):
    F = []

    def add(level, item, value, cause, check):
        F.append({"level": level, "item": item, "value": value, "possible_causes": cause, "checks": check})

    vn, fn = R["vnom"], R["fnom"]
    f = R["freq"]
    if abs(f - fn) / fn * 100 > lim["freq_dev_pct"]:
        add("WARN", "輸出頻率偏差", f"{f:.3f} Hz",
            "同步追蹤旁路頻率（市電頻率偏移）、PLL 參數、自由振盪時脈誤差",
            "確認 UPS 是否處於同步模式；檢查旁路頻率與同步窗設定")
    for p, st in R.get("phase", {}).items():
        if "v" not in st:
            continue
        s = st["v"]; tag = f"{p} 相"
        dev = (s["fund_rms"] - vn) / vn * 100
        if abs(dev) > lim["v_reg_pct"]:
            add("FAIL" if abs(dev) > 3 * lim["v_reg_pct"] else "WARN", f"{tag}電壓偏差", f"{dev:+.2f} %",
                "電壓感測增益或分壓電阻偏差、參考值設定、外迴路積分飽和、DC bus 不足造成過調變",
                "以校正過之量測比對 UPS 顯示值；檢查感測通道校正係數與調變比 ma")
        A = np.array(s["harm_pct"])
        if len(A) > 7:
            if s["thd_pct"] > lim["thd_v_compat_pct"]:
                lvl = "FAIL"
            elif s["thd_pct"] > lim["thd_v_linear_pct"]:
                lvl = "WARN"
            else:
                lvl = None
            if lvl:
                h_dom = int(np.argmax(A[2:]) + 2)
                thd_i = st["i"]["thd_pct"] if "i" in st else 0.0
                cause, check = _harmonic_cause(h_dom, A, thd_i)
                add(lvl, f"{tag}電壓 THD", f"{s['thd_pct']:.2f} %（主要 {h_dom} 次 {A[h_dom]:.2f} %）", cause, check)
            over = [h for h in range(2, min(len(A), 51)) if A[h] > compat_level(h)]
            if over:
                add("WARN", f"{tag}個別諧波超過 IEC 61000-2-2 相容位準", ", ".join(f"{h}次" for h in over[:8]),
                    "見 THD 項之原因", "逐次比對諧波表")
        if abs(s["dc"]) / max(s["rms"], 1e-9) * 100 > lim["dc_offset_pct"]:
            add("WARN", f"{tag}輸出直流成分", f"{s['dc']:.2f} V",
                "電流／電壓感測器零點偏移、PWM 正負半週不對稱、驅動延遲不一致；會造成輸出變壓器偏磁飽和",
                "斷電狀態量測感測器零點；檢查 DC 偏移補償迴路；觀察變壓器激磁電流是否不對稱")
        cv = s["crest"] / math.sqrt(2) - 1
        if abs(cv) > lim["crest_v_dev"] and s["thd_pct"] <= lim["thd_v_linear_pct"]:
            add("INFO", f"{tag}電壓波峰因數", f"{s['crest']:.3f}",
                "平頂（<√2）常見於非線性負載及輸出阻抗偏高", "比對無載與滿載之波形")
        if "i" in st:
            ci = st["i"]["crest"]
            if ci > 2.5:
                add("INFO", f"{tag}負載電流波峰因數", f"{ci:.2f}",
                    "電容輸入型整流負載（IT 設備）", "確認 UPS 額定之容許波峰因數（常見 3:1）及限流設定")
    if "unbalance" in R:
        u = R["unbalance"]
        if u["u2_pct"] > lim["unbalance_pct"]:
            add("WARN", "電壓不平衡率 u2", f"{u['u2_pct']:.2f} %",
                "負載不平衡且輸出阻抗偏高、某相濾波電容容量衰退、各相控制增益不一致、感測通道增益不同",
                "比對三相電流；量測各相濾波電容容量；檢查各相感測校正")
        for k, v in u["angle_dev_deg"].items():
            if abs(v) > lim["phase_dev_deg"]:
                add("WARN", f"相角偏移 {k}", f"{v:+.2f}°", "相位參考產生或 PLL 錯誤、感測延遲不同", "檢查相序與相角參考")
    if "neutral" in R and R["neutral"]["ratio_to_phase"] > 1.0:
        add("WARN", "中性線電流大於相電流", f"{R['neutral']['ratio_to_phase']:.2f} × 相電流",
            "三的倍數次諧波（非線性單相負載）於中性線疊加", "中性線線徑宜 ≥ 1.73 倍相線；檢查中性點溫升")
    if "dcbus" in R:
        d = R["dcbus"]
        order = round(d["ripple_order"])
        if d["ripple_pct"] > lim["vdc_ripple_pct"]:
            cause = {
                1: "整流器某相或某元件開路、輸入電壓嚴重不平衡、正負半匯流排不平衡（中性點偏移）",
                2: "輸出負載不平衡或單相負載（三相反流器之 2f 功率脈動）、輸入不平衡（負序）",
                3: "三相四線三階反流器中性點電流（3 次）",
                6: "六脈波整流正常頻率；幅度過大表示匯流排電容容量衰退或負載過大",
            }.get(order, f"漣波頻率 {d['f_dominant']:.0f} Hz；若接近 fsw 表示電容 ESR 上升或高頻去耦不足")
            add("WARN", "直流匯流排漣波", f"{d['ripple_pct']:.2f} %（主頻 {d['f_dominant']:.0f} Hz ≈ {d['ripple_order']:.1f}f）",
                cause, "量測匯流排電容容量與 ESR（LCR 表）；確認各相輸入電流；比對正負半匯流排電壓")
    if "dcbus_split" in R and abs(R["dcbus_split"]["imbalance_pct"]) > 2.0:
        add("WARN", "正負半匯流排不平衡", f"{R['dcbus_split']['imbalance_pct']:+.2f} %",
            "中性點平衡控制失效、負載含直流或偶次諧波、均壓電阻失效", "檢查中性點平衡迴路及均壓電阻")
    for e in R.get("events", []):
        if e["type"] in ("interruption", "dip") and e.get("ref") == "output":
            add("FAIL" if e["type"] == "interruption" else "WARN", f"輸出{_evname(e['type'])}",
                f"t={e['t_start']:.4f} s，持續 {e['duration_s']*1e3:.1f} ms，最低 {e['extreme_pu']*100:.0f} %",
                "反流器停機、靜態開關切換延遲、電池模式切換時 DC bus 塌陷、負載短路觸發限流",
                "比對事件時刻之 DC bus、電池電流、旁路電壓與告警紀錄")
    for e in R.get("transients", [])[:5]:
        if not any(ev["type"] in ("dip", "interruption") and abs(ev["t_start"] - e["t_start"]) < 0.05 for ev in R.get("events", [])):
            add("WARN", "輸出暫態偏差（次週期）",
                f"t={e['t_start']:.4f} s，持續 {e['duration_s']*1e3:.2f} ms，最大偏差 {e['max_dev_pct']:+.0f} %（相對基波峰值）",
                "靜態開關切換間隙、反流器短暫封鎖（過流保護動作）、步階負載、電池模式切換",
                "比對事件時刻之告警紀錄、靜態開關閘極訊號、反流器電流")
    if "dynamic" in R:
        dyn = R["dynamic"]
        if dyn["best_class"] is None:
            add("FAIL", "動態輸出性能", "不符合分類 1/2/3 任一包絡",
                "切換時間過長、電壓迴路頻寬不足、步階負載下限流動作", "檢查靜態開關閘極驅動、同步狀態及電壓迴路")
        else:
            add("INFO", "動態輸出性能", f"符合分類 {dyn['best_class']}（近似包絡）", "—", "正式判定請依標準原圖")
    if not F:
        add("OK", "全部檢查項目", "在門檻內", "—", "—")
    return _merge_phases(F)


def _merge_phases(F):
    out, idx = [], {}
    for f in F:
        it = f["item"]
        if len(it) > 2 and it[0] in "abc" and it[1:3] == " 相":
            key = (f["level"], it[3:], f["possible_causes"])
            if key in idx:
                g = out[idx[key]]
                g["phases"].append(it[0]); g["value"] += f"；{it[0]}：{f['value']}"
                g["item"] = "、".join(g["phases"]) + " 相" + it[3:]
                continue
            g = dict(f); g["phases"] = [it[0]]; g["value"] = f"{it[0]}：{f['value']}"
            idx[key] = len(out); out.append(g)
        else:
            out.append(f)
    return out


def _harmonic_cause(h, A, thd_i=0.0):
    if thd_i > 30:
        return (f"非線性負載電流（THDi {thd_i:.0f} %）之諧波流經 UPS 輸出阻抗；電壓迴路對第 {h} 次之增益不足"
                "（諧振控制器未涵蓋或頻寬不足、數位延遲未補償）",
                "以線性負載重測比較；檢查輸出阻抗頻率響應；增加諧振次數並加延遲相位補償，或改重複控制")
    even = sum(A[k] ** 2 for k in range(2, min(len(A), 21), 2)) ** 0.5
    if h in (5, 7, 11, 13):
        return ("死區時間補償不足、DC bus 電壓不足致過調變、電壓迴路對 5/7 次諧波增益不足（缺諧振控制器）",
                "比對空載與滿載 THD；死區時間 × fs × Vdc 估算電壓誤差；確認調變比 ma < 1")
    if h % 3 == 0:
        return ("非線性單相負載之 3 次倍數電流流經過高輸出阻抗；四線制輸出之零序控制不足",
                "以線性負載重測比較；檢查 3 次諧波補償；量測中性線電流")
    if h % 2 == 0 or even > 1.0:
        return ("正負半週不對稱：驅動延遲不一致、電流感測偏移、半波整流負載",
                "比對正負峰值；檢查上下臂驅動延遲與感測器零點")
    if h > 20:
        return ("LC 濾波器衰減不足、濾波電容失效、開關頻率附近共振", "量測濾波電容容量；以 FFT 觀察 fsw 邊帶")
    return ("負載諧波電流與輸出阻抗交互作用", "比對不同負載下之諧波分布")


def _evname(t):
    return {"dip": "電壓驟降", "swell": "電壓驟升", "interruption": "中斷"}[t]


# ---------------------------------------------------------------------------
# 主分析流程
# ---------------------------------------------------------------------------
def analyze(t, ch, vnom=230.0, fnom=50.0, event_ref=None, ncyc=10, t_window=None, limits=None, fsw=None,
            t_ignore_before=None, t_event=None):
    """t_ignore_before：此時間之前不做事件偵測（排除啟動、軟啟動暫態）。
    t_event：已知事件時刻（如步階負載、切換指令），直接作動態性能評估。"""
    lim = dict(LIMITS); lim.update(limits or {})
    t = np.asarray(t, float)
    order = np.argsort(t); t = t[order]
    ch = {k: np.asarray(v, float)[order] for k, v in ch.items()}
    # 線電壓轉相電壓（假設平衡、無零序）
    if "va" not in ch and all(k in ch for k in ("vab", "vbc", "vca")):
        ch["va"] = (ch["vab"] - ch["vca"]) / 3; ch["vb"] = (ch["vbc"] - ch["vab"]) / 3; ch["vc"] = (ch["vca"] - ch["vbc"]) / 3
    ref = next((k for k in ("va", "vb", "vc", "vab", "vin_a") if k in ch), None)
    if ref is None:
        raise ValueError("至少需要一個交流電壓通道（va/vb/vc 或 vab…）")
    m = np.ones_like(t, bool) if t_window is None else (t >= t_window[0]) & (t <= t_window[1])
    f = est_freq(t[m], ch[ref][m], fnom)
    R = {"vnom": vnom, "fnom": fnom, "freq": f, "phase": {}, "limits": lim}
    for p in PHASES:
        for kind in ("v", "i"):
            k = f"{kind}{p}"
            if k in ch:
                R["phase"].setdefault(p, {})[kind] = channel_stats(t[m], ch[k][m], f, ncyc=ncyc)
    ph = R["phase"]
    if all(p in ph and "v" in ph[p] for p in PHASES):
        Va, Vb, Vc = (phasor(ph[p]["v"]) for p in PHASES)
        V0, V1, V2 = seq_components(Va, Vb, Vc)
        ang = {"ab": np.degrees(np.angle(Va / Vb)), "bc": np.degrees(np.angle(Vb / Vc)), "ca": np.degrees(np.angle(Vc / Va))}
        R["unbalance"] = {"V1": abs(V1), "V2": abs(V2), "V0": abs(V0), "u2_pct": abs(V2) / abs(V1) * 100,
                          "u0_pct": abs(V0) / abs(V1) * 100,
                          "angle_dev_deg": {k: ((v - 120 + 180) % 360) - 180 for k, v in ang.items()}}
        # 相序檢查
        R["phase_sequence"] = "正序 a-b-c" if abs(V1) > abs(V2) else "逆序（a-c-b），請檢查接線"
    for p in PHASES:
        if p in ph and "v" in ph[p] and "i" in ph[p]:
            v, i = ch[f"v{p}"][m], ch[f"i{p}"][m]
            tu, vu, n = resample_cycles(t[m], v, f, ncyc); _, iu, _ = resample_cycles(t[m], i, f, ncyc)
            P = float(np.mean(vu * iu)); S = ph[p]["v"]["rms"] * ph[p]["i"]["rms"]
            dphi = np.radians(ph[p]["v"]["fund_phase_deg"] - ph[p]["i"]["fund_phase_deg"])
            ph[p]["power"] = {"P": P, "S": S, "PF": P / S if S else float("nan"),
                              "DPF": float(math.cos(dphi)),
                              "Q1": float(ph[p]["v"]["fund_rms"] * ph[p]["i"]["fund_rms"] * math.sin(dphi))}
    if all(f"i{p}" in ch for p in PHASES):
        i_n = ch["in"][m] if "in" in ch else ch["ia"][m] + ch["ib"][m] + ch["ic"][m]
        rms_n = float(np.sqrt(np.mean(i_n ** 2)))
        rms_ph = np.mean([ph[p]["i"]["rms"] for p in PHASES])
        R["neutral"] = {"rms": rms_n, "ratio_to_phase": rms_n / rms_ph if rms_ph else float("nan")}
    if "vdc" in ch or ("vdcp" in ch and "vdcn" in ch):
        vdc = ch["vdc"][m] if "vdc" in ch else ch["vdcp"][m] + ch["vdcn"][m]
        R["dcbus"] = dc_bus_stats(t[m], vdc, f)
    if "vdcp" in ch and "vdcn" in ch:
        p_, n_ = np.mean(ch["vdcp"][m]), np.mean(ch["vdcn"][m])
        R["dcbus_split"] = {"vp": float(p_), "vn": float(n_), "imbalance_pct": float((p_ - n_) / (p_ + n_) * 100)}
    # 事件（使用全長資料）
    evref = event_ref or ref
    te, r = half_cycle_rms(t, ch[evref], f)
    if t_ignore_before is not None:
        keep = te >= t_ignore_before + 1.0 / f
        te, r = te[keep], r[keep]
    evs = detect_events(te, r, vnom if evref.startswith("v") and "dc" not in evref else np.median(r))
    for e in evs:
        e["ref"] = "output" if evref in ("va", "vb", "vc", "vab") else evref
    R["events"] = evs
    R["_hcrms"] = (te, r)
    # 瞬時偵測（擬合窗：穩態窗或前 5 週期）
    t_fit = t_window if t_window is not None else (t[0], t[0] + 5.0 / f)
    segs, dev_rel, err = instantaneous_events(t, ch[evref], f, t_fit)
    if t_ignore_before is not None:
        segs = [s_ for s_ in segs if s_["t_start"] >= t_ignore_before]
    R["transients"] = segs
    t_ev = None
    if t_event is not None:
        t_ev = t_event
    elif segs:
        t_ev = segs[0]["t_start"]
    elif evs:
        t_ev = evs[0]["t_start"] - 1.0 / f
    if t_ev is not None:
        rr = (r / vnom - 1) * 100
        best_rms, det_rms = classify_dynamic(te - t_ev, rr)
        ok_i = np.isfinite(dev_rel)
        best_ins, det_ins = classify_dynamic((t - t_ev)[ok_i], dev_rel[ok_i])
        # 取兩種評估中較嚴格者（分類號較大者）
        cands = [c for c in (best_rms, best_ins)]
        best = None if None in cands else max(cands)
        R["dynamic"] = {"t_event": float(t_ev), "best_class": best, "class_rms": best_rms,
                        "class_instantaneous": best_ins, "detail_rms": det_rms, "detail_inst": det_ins,
                        "transfer_time_s": float(segs[0]["duration_s"]) if segs else (float(evs[0]["duration_s"]) if evs else 0.0)}
        # 事件後之最大偏差與恢復時間（回到 ±2 % 內）
        post = (te - t_ev) >= 0
        if np.any(post):
            rrp = rr[post]; tp = (te - t_ev)[post]
            R["dynamic"]["max_rms_dev_pct"] = float(rrp[np.argmax(np.abs(rrp))])
            out = np.where(np.abs(rrp) > 2.0)[0]
            R["dynamic"]["recovery_2pct_s"] = float(tp[out[-1]]) if len(out) else 0.0
        R["_dev"] = (t - t_ev, dev_rel, te - t_ev, rr)
    R["findings"] = diagnose(R, lim, fsw)
    return R


# ---------------------------------------------------------------------------
# 報表、圖表
# ---------------------------------------------------------------------------
def report(R):
    L = ["=== UPS 錄波分析報告 ===", f"頻率 {R['freq']:.4f} Hz（額定 {R['fnom']} Hz），額定相電壓 {R['vnom']} V"]
    L.append(f"{'相':<3}{'Vrms':>9}{'V1':>9}{'THDv%':>8}{'DC V':>8}{'CF':>7}{'Irms':>9}{'THDi%':>8}{'PF':>7}")
    for p, st in R["phase"].items():
        v = st.get("v", {}); i = st.get("i", {}); pw = st.get("power", {})
        L.append(f"{p:<3}{v.get('rms', float('nan')):9.2f}{v.get('fund_rms', float('nan')):9.2f}"
                 f"{v.get('thd_pct', float('nan')):8.2f}{v.get('dc', float('nan')):8.2f}{v.get('crest', float('nan')):7.3f}"
                 f"{i.get('rms', float('nan')):9.2f}{i.get('thd_pct', float('nan')):8.2f}{pw.get('PF', float('nan')):7.3f}")
    if "unbalance" in R:
        u = R["unbalance"]
        L.append(f"不平衡 u2 = {u['u2_pct']:.3f} %，u0 = {u['u0_pct']:.3f} %；{R['phase_sequence']}；相角偏差 "
                 + "，".join(f"{k} {v:+.2f}°" for k, v in u["angle_dev_deg"].items()))
    if "neutral" in R:
        L.append(f"中性線電流 {R['neutral']['rms']:.2f} A（{R['neutral']['ratio_to_phase']:.2f} × 相電流）")
    if "dcbus" in R:
        d = R["dcbus"]
        L.append(f"DC bus 平均 {d['mean']:.1f} V，漣波 {d['pp']:.2f} V p-p（{d['ripple_pct']:.2f} %），主頻 {d['f_dominant']:.1f} Hz")
    for e in R["events"]:
        L.append(f"事件：{_evname(e['type'])} @ {e['t_start']:.4f} s，持續 {e['duration_s']*1e3:.1f} ms，極值 {e['extreme_pu']*100:.1f} %")
    for e in R.get("transients", []):
        L.append(f"瞬時暫態 @ {e['t_start']:.4f} s，持續 {e['duration_s']*1e3:.2f} ms，最大偏差 {e['max_dev_pct']:+.1f} %")
    if "dynamic" in R:
        d = R["dynamic"]; b = d["best_class"]
        fmt = lambda c: f"分類 {c}" if c else "不符合"
        L.append(f"動態性能（近似包絡）：綜合 {fmt(b)}（半週期 RMS：{fmt(d['class_rms'])}；瞬時：{fmt(d['class_instantaneous'])}）")
        if "max_rms_dev_pct" in d:
            L.append(f"事件後最大 RMS 偏差 {d['max_rms_dev_pct']:+.2f} %，恢復至 ±2 % 需 {d['recovery_2pct_s']*1e3:.1f} ms")
    L.append("--- 診斷 ---")
    for f in R["findings"]:
        L.append(f"[{f['level']}] {f['item']}：{f['value']}")
        if f["possible_causes"] != "—":
            L.append(f"    可能原因：{f['possible_causes']}")
            L.append(f"    建議檢查：{f['checks']}")
    return "\n".join(L)


def plot(R, t, ch, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    has_dev = "_dev" in R
    nrow = 3 + (1 if has_dev else 0)
    fig, ax = plt.subplots(nrow, 1, figsize=(10, 2.6 * nrow))
    cols = {"a": "#d1495b", "b": "#edae49", "c": "#3b7dd8"}
    # (1) 波形
    for p in PHASES:
        if f"v{p}" in ch:
            ax[0].plot(t * 1e3, ch[f"v{p}"], lw=0.8, color=cols[p], label=f"v{p}")
    ax[0].set_ylabel("V"); ax[0].set_xlabel("t [ms]"); ax[0].legend(frameon=True, ncol=3, fontsize=8, loc="upper right")
    ax[0].set_title("Output voltages")
    # (2) 諧波
    w = 0.27
    for j, p in enumerate(PHASES):
        if p in R["phase"] and "v" in R["phase"][p]:
            A = np.array(R["phase"][p]["v"]["harm_pct"])
            h = np.arange(2, min(len(A), 41))
            ax[1].bar(h + (j - 1) * w, A[h], width=w, color=cols[p], label=f"v{p} THD {R['phase'][p]['v']['thd_pct']:.2f}%")
    hh = np.arange(2, 41)
    ax[1].step(hh, [compat_level(int(x)) for x in hh], where="mid", color="k", lw=0.8, label="IEC 61000-2-2")
    ax[1].set_xlabel("harmonic order"); ax[1].set_ylabel("% of V1"); ax[1].legend(frameon=False, fontsize=8)
    ax[1].set_yscale("log"); ax[1].set_ylim(0.01, 20)
    # (3) 半週期 RMS 或 DC bus
    te, r = R["_hcrms"]
    ax[2].plot(te * 1e3, r, color="#2a9d8f", lw=1.0, label="half-cycle RMS (ref)")
    ax[2].axhline(R["vnom"], color="k", lw=0.6, ls="--")
    ax[2].set_ylabel("V rms"); ax[2].set_xlabel("t [ms]")
    if "vdc" in ch:
        a2 = ax[2].twinx(); a2.plot(t * 1e3, ch["vdc"], color="#888", lw=0.4, alpha=0.45, label="Vdc"); a2.set_ylabel("Vdc [V]")
    ax[2].legend(frameon=False, fontsize=8, loc="lower left")
    # (4) 偏差 vs 包絡
    if has_dev:
        tr, dev, ter, rr = R["_dev"]
        k = (tr > -0.02) & (tr < 0.25)
        ax[3].plot(tr[k] * 1e3, dev[k], ".", ms=1, color="#999", label="instantaneous v/v_ideal − 1")
        kr = (ter > -0.02) & (ter < 0.25)
        ax[3].plot(ter[kr] * 1e3, rr[kr], lw=1.4, color="#d1495b", label="half-cycle RMS dev")
        for cls, ls in ((1, "-"), (2, "--"), (3, ":")):
            xs, lo, hi = [0], [], []
            for t_end, l, h in ENVELOPES[cls]:
                xs.append(t_end * 1e3); lo.append(l); hi.append(h)
            ax[3].step(xs, [lo[0]] + lo, where="pre", color="k", lw=0.7, ls=ls)
            ax[3].step(xs, [hi[0]] + hi, where="pre", color="k", lw=0.7, ls=ls, label=f"class {cls}")
        ax[3].set_xlim(-20, 250); ax[3].set_ylim(-110, 50)
        ax[3].set_xlabel("time after event [ms]"); ax[3].set_ylabel("deviation [%]")
        ax[3].legend(frameon=False, fontsize=8, ncol=3)
    for a in ax:
        a.grid(alpha=0.25)
    fig.tight_layout(); fig.savefig(path, dpi=140); plt.close(fig)
    return path


# ---------------------------------------------------------------------------
# I/O、示範、自我測試
# ---------------------------------------------------------------------------
def load_csv(path, mapping, scale=None, skip=0):
    import csv
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.reader(fh))[skip:]
    # 找到標頭列（第一個含非數值之列）
    hdr_i = 0
    for i, row in enumerate(rows[:50]):
        try:
            [float(x) for x in row if x.strip()]
        except ValueError:
            hdr_i = i
            continue
        break
    header = [h.strip() for h in rows[hdr_i]]
    data = np.array([[float(x) if x.strip() else np.nan for x in r] for r in rows[hdr_i + 1:] if r and len(r) == len(header)])
    col = {h: data[:, j] for j, h in enumerate(header)}
    mapping = mapping or {}
    tname = mapping.pop("t", None) or next((h for h in header if h.lower() in ("t", "time", "time(s)", "time [s]", "x-axis")), header[0])
    t = col[tname]
    ch = {}
    for k, src in mapping.items():
        ch[k] = col[src] * (scale or {}).get(k, 1.0)
    if not mapping:  # 標頭即為通道名
        for h in header:
            if h != tname:
                ch[h.lower()] = col[h] * (scale or {}).get(h.lower(), 1.0)
    return t, ch


def demo_signals(fs_samp=50e3, tend=0.4, vnom=230, f=50.0, seed=1):
    """合成含多種異常之三相 UPS 輸出：5/7 次諧波（死區）、b 相 DC 偏移、c 相增益偏低、
    DC bus 2f 漣波，以及 t=0.2 s 起 3 ms 之輸出中斷（模擬靜態開關切換）。"""
    rng = np.random.default_rng(seed)
    t = np.arange(0, tend, 1 / fs_samp)
    Vp = math.sqrt(2) * vnom
    ch = {}
    gains = {"a": 1.0, "b": 1.0, "c": 0.965}
    for k, p in enumerate(PHASES):
        th = 2 * np.pi * f * t - k * 2 * np.pi / 3
        v = gains[p] * Vp * (np.sin(th) + 0.035 * np.sin(5 * th + 0.3) + 0.022 * np.sin(7 * th - 0.4))
        if p == "b":
            v += 2.5
        ch[f"v{p}"] = v + rng.normal(0, 0.3, len(t))
        ch[f"i{p}"] = 30 * math.sqrt(2) * (np.sin(th - 0.2) + 0.25 * np.sin(3 * th))
    gap = (t >= 0.2) & (t < 0.203)
    for p in PHASES:
        ch[f"v{p}"][gap] *= 0.0
    rec = (t >= 0.203) & (t < 0.25)
    for p in PHASES:
        ch[f"v{p}"][rec] *= 1 + 0.12 * np.exp(-(t[rec] - 0.203) / 0.01)
    ch["vdc"] = 800 + 14 * np.sin(2 * 2 * np.pi * f * t) + rng.normal(0, 0.5, len(t))
    return t, ch


def selftest():
    """驗證分析演算法本身（已知答案之合成訊號）。用於除錯或修改程式後之回歸測試。"""
    ok = True

    def check(name, got, exp, tol):
        nonlocal ok
        good = abs(got - exp) <= tol
        ok &= good
        print(f"[{'PASS' if good else 'FAIL'}] {name}: got {got:.5g}, expect {exp:.5g} ± {tol:g}")

    f = 49.8
    t = np.arange(0, 0.3, 1 / 20e3) + np.random.default_rng(0).normal(0, 2e-7, 6000)  # 時基抖動
    t.sort()
    x = 325 * np.sin(2 * np.pi * f * t) + 16.25 * np.sin(2 * np.pi * 5 * f * t) + 9.75 * np.sin(2 * np.pi * 3 * f * t) + 1.0
    check("頻率估計 (Hz)", est_freq(t, x, 50), f, 0.01)
    st = channel_stats(t, x, f)
    check("THD (%)", st["thd_pct"], math.hypot(5, 3), 0.05)
    check("基波 RMS (V)", st["fund_rms"], 325 / math.sqrt(2), 0.2)
    check("直流成分 (V)", st["dc"], 1.0, 0.02)
    # 不平衡：V2/V1 = 2 %
    a = np.exp(1j * 2 * np.pi / 3)
    V1, V2 = 230, 4.6
    Va, Vb, Vc = V1 + V2, V1 * a ** 2 + V2 * a, V1 * a + V2 * a ** 2
    _, s1, s2 = seq_components(Va, Vb, Vc)
    check("不平衡率 u2 (%)", abs(s2) / abs(s1) * 100, 2.0, 1e-6)
    # 事件：10 ms 中斷
    t2 = np.arange(0, 0.3, 1 / 20e3)
    v2 = 325 * np.sin(2 * np.pi * 50 * t2); v2[(t2 >= 0.1) & (t2 < 0.11)] = 0
    te, r = half_cycle_rms(t2, v2, 50)
    ev = detect_events(te, r, 230)
    check("事件數", len(ev), 1, 0)
    check("中斷事件持續（半週期 RMS 解析度 ≈ 10 ms 級）", ev[0]["duration_s"] * 1e3 if ev else -1, 20, 10.01)
    # 包絡
    ok1, _ = envelope_check(np.array([0.002, 0.05, 0.5]), np.array([-25, -15, -5]), 1)
    ok2, _ = envelope_check(np.array([0.0005, 0.05]), np.array([-100, -5]), 1)
    check("分類 1 包絡（應通過）", float(ok1), 1, 0)
    check("分類 1 包絡（0.5 ms 中斷應不通過）", float(ok2), 0, 0)
    print("自我測試：" + ("全部通過" if ok else "有失敗項目，請檢查演算法或相依套件版本"))
    return ok


def _kv(items, conv=str):
    out = {}
    for it in items or []:
        k, v = it.split("=", 1)
        out[k.strip()] = conv(v.strip())
    return out


def _jsonable(R):
    def clean(o):
        if isinstance(o, dict):
            return {k: clean(v) for k, v in o.items() if not str(k).startswith("_")}
        if isinstance(o, (list, tuple)):
            return [clean(v) for v in o]
        if isinstance(o, (np.floating, np.integer)):
            return o.item()
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, complex):
            return [o.real, o.imag]
        return o
    return clean(R)


def main():
    ap = argparse.ArgumentParser(description="高壓 UPS 錄波分析、評估與診斷")
    ap.add_argument("csv", nargs="?")
    ap.add_argument("--map", nargs="*", help="通道對應，例：t=Time va=CH1 vdc=CH4")
    ap.add_argument("--scale", nargs="*", help="倍率（探棒衰減），例：va=100 vdc=200")
    ap.add_argument("--skip", type=int, default=0, help="略過 CSV 前幾列（示波器表頭）")
    ap.add_argument("--vnom", type=float, default=230.0, help="額定相電壓 L-N [V rms]")
    ap.add_argument("--fnom", type=float, default=60.0, help="額定頻率 Hz（台灣電網 60；歐規 50）")
    ap.add_argument("--fsw", type=float)
    ap.add_argument("--ncyc", type=int, help="穩態分析週期數；預設依 IEC 61000-4-7 之 200 ms 視窗：60 Hz 取 12、50 Hz 取 10")
    ap.add_argument("--window", type=float, nargs=2, metavar=("T0", "T1"), help="穩態分析時間窗")
    ap.add_argument("--event-ref", help="事件偵測參考通道（預設第一個相電壓）")
    ap.add_argument("--ignore-before", type=float, help="忽略此時間前之事件（啟動暫態）")
    ap.add_argument("--t-event", type=float, help="已知事件時刻 [s]（步階負載、切換命令）")
    ap.add_argument("--limit", nargs="*", help="覆寫門檻，例：thd_v_linear_pct=2 v_reg_pct=1")
    ap.add_argument("--plot"); ap.add_argument("--json")
    ap.add_argument("--demo", action="store_true"); ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        sys.exit(0 if selftest() else 1)
    if a.demo:
        t, ch = demo_signals(vnom=a.vnom, f=a.fnom)
        win = a.window or (0.0, 0.19)
    else:
        if not a.csv:
            ap.error("請提供 CSV 檔，或使用 --demo / --selftest")
        t, ch = load_csv(a.csv, _kv(a.map), _kv(a.scale, float), a.skip)
        win = a.window
    if a.ncyc is None:
        a.ncyc = max(1, round(0.2 * a.fnom))
        if a.demo:                       # 示範事件在 0.2 s，穩態視窗限 0.19 s 內
            a.ncyc = min(a.ncyc, int(0.19 * a.fnom))
    R = analyze(t, ch, a.vnom, a.fnom, a.event_ref, a.ncyc, win, _kv(a.limit, float), a.fsw, a.ignore_before, a.t_event)
    print(report(R))
    if a.plot:
        plot(R, t, ch, a.plot)
    if a.json:
        with open(a.json, "w", encoding="utf-8") as fh:
            json.dump(_jsonable(R), fh, ensure_ascii=False, indent=2)


def _run_cli():
    """輸入錯誤（檔案、欄位、參數範圍）以一行訊息結束，不顯示程式追蹤。"""
    try:
        main()
    except (ValueError, KeyError, FileNotFoundError) as e:
        print(f"錯誤：{e}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    _run_cli()
