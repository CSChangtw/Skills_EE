#!/usr/bin/env python3
"""
scope.py — 示波器波形分析：讀檔、量測品質檢核、脈波參數、振鈴、開關損失、漣波與頻譜

子指令：
  info      讀檔並列出通道、取樣率、記錄長度；自動辨識 Tektronix（新舊 CSV、ISF 二進位）、Keysight、
            Rigol（Start/Increment）、LeCroy、Yokogawa 與一般 CSV
  check     量測品質：削波（ADC 飽和）、垂直解析度（量化階 vs 訊號振幅）、取樣率對邊緣（上升時間取樣點數）、
            混疊徵兆（Nyquist 附近能量）、時間軸不等距、缺值；系統頻寬對上升時間之限制
  meas      IEEE 181 脈波參數：狀態位準（直方圖眾數法）、振幅、Vpp、平均、RMS、頻率、工作週期、脈寬、
            上升／下降時間（10–90 或 20–80）、過衝／前衝、斜率、安定時間；可依示波器與探棒頻寬修正上升時間
  ring      邊緣後振鈴：頻率、阻尼比（對數衰減）、Q；給 C 推寄生 L（或給 L 推 C）
  switch    開關損失（雙脈衝或實機）：Eon／Eoff 積分（有 VGE 時依 IEC 60747-9 積分界限；否則 10% I→2% V、10% V→2% I），
            開通／關斷時間、dv/dt、di/dt、電壓過衝、電流尖峰；探棒時間差（deskew）敏感度
  ripple    漣波與雜訊：頻寬限制（預設 20 MHz）、Vpp／RMS、主要頻譜成分、開關尖峰與基頻漣波分離
  fft       頻譜（Hann／flat-top 窗）、諧波、THD
  demo / selftest

用法範例：
  python scope.py info --data tek.csv
  python scope.py check --data dpt.csv --bw 500e6 --probe-bw 200e6
  python scope.py meas --data pwm.csv --ch CH1 --ref 10-90 --bw 200e6
  python scope.py ring --data dpt.csv --ch VCE --edge fall --c 1.2e-9
  python scope.py switch --data dpt.csv --v VCE --i IC --vg VGE --deskew 3e-9 --plot sw.png
  python scope.py ripple --data out.csv --ch CH2 --bwl 20e6 --fsw 100e3 --plot ripple.png
  python scope.py fft --data inv.csv --ch VA --f0 50 --hmax 50
"""
from __future__ import annotations
import argparse
import csv
import json
import math
import os
import re
import struct
import sys

import numpy as np


# ============================================================================
# 1. 讀檔
# ============================================================================
def _isnum(s):
    try:
        float(s)
        return True
    except (TypeError, ValueError):
        return False


def load_isf(path):
    """Tektronix ISF：ASCII 前導（WFMPRE）＋ #<n><len> 二進位曲線。"""
    raw = open(path, "rb").read()
    k = raw.index(b"#")
    head = raw[:k].decode("latin-1")
    nd = int(chr(raw[k + 1])); nbytes = int(raw[k + 2:k + 2 + nd]); data = raw[k + 2 + nd:k + 2 + nd + nbytes]

    def g(key, cast=float, default=None):
        m = re.search(r"(?:^|;|:)" + key + r"\s+([^;]+)", head)
        return cast(m.group(1).strip().strip('"')) if m else default
    byt = g("BYT_NR", int, 2) or g("BYT_N", int, 2)
    order = (g("BYT_OR", str, "MSB") or g("BYT_O", str, "MSB")).upper()
    fmt = (g("BN_FMT", str, "RI") or g("BN_F", str, "RI")).upper()
    xincr = g("XINCR") or g("XIN"); xzero = g("XZERO", float, 0.0) or g("XZE", float, 0.0)
    ptoff = g("PT_OFF", float, 0.0) or g("PT_O", float, 0.0)
    ymult = g("YMULT") or g("YMU"); yzero = g("YZERO", float, 0.0) or g("YZE", float, 0.0); yoff = g("YOFF", float, 0.0) or g("YOF", float, 0.0)
    code = {1: "b", 2: "h", 4: "i"}[byt]
    if fmt.startswith("RP"):
        code = code.upper()
    n = len(data) // byt
    vals = np.array(struct.unpack((">" if order.startswith("MSB") else "<") + code * n, data[:n * byt]), float)
    y = (vals - yoff) * ymult + yzero
    t = xzero + (np.arange(n) - ptoff) * xincr
    name = os.path.splitext(os.path.basename(path))[0]
    return t, {name: y}, {"format": "Tektronix ISF", "units": g("YUNIT", str, "")}


def load(path, tcol=None):
    """回傳 (t 秒, {通道: 陣列}, meta)。"""
    if path.lower().endswith((".isf",)):
        return load_isf(path)
    with open(path, newline="", encoding="utf-8-sig", errors="replace") as fh:
        lines = [r for r in csv.reader(fh)]
    lines = [[c.strip() for c in r] for r in lines if r]
    meta = {"format": "CSV"}
    # Tektronix 舊式：每列 [標頭名, 標頭值, '', 時間, 數值]
    if len(lines) > 20 and all(len(r) >= 5 for r in lines[:20]) and _isnum(lines[30][3] if len(lines) > 30 else "") \
            and any(r[0].lower().startswith("record length") for r in lines[:20]):
        t = np.array([float(r[3]) for r in lines if _isnum(r[3])]); y = np.array([float(r[4]) for r in lines if _isnum(r[3])])
        units = next((r[1] for r in lines[:20] if r[0].lower() == "vertical units"), "")
        meta.update({"format": "Tektronix legacy CSV", "units": units})
        return t, {"CH1": y}, meta
    # Rigol：X,CH1,…,Start,Increment ／ Sequence,Volt,…,<start>,<inc>
    h0 = [c.lower() for c in lines[0]]
    if "start" in h0 and "increment" in h0:
        si, ii = h0.index("start"), h0.index("increment")
        start, inc = float(lines[1][si]), float(lines[1][ii])
        chs = [i for i, c in enumerate(lines[0]) if c and c.lower() not in ("x", "start", "increment")]
        rows = [r for r in lines[2:] if r and _isnum(r[0])]
        idx = np.array([float(r[0]) for r in rows])
        t = start + idx * inc
        meta.update({"format": "Rigol CSV"})
        return t, {lines[0][i]: np.array([float(r[i]) if _isnum(r[i]) else np.nan for r in rows]) for i in chs}, meta
    # 一般：找到第一列「連續多列皆為數值」的資料起點，往上一列（或兩列，Keysight 有單位列）找名稱
    def numeric_row(r):
        vals = [c for c in r if c != ""]
        return len(vals) >= 2 and all(_isnum(c) for c in vals)
    start = next(i for i in range(len(lines) - 3) if numeric_row(lines[i]) and numeric_row(lines[i + 1]) and numeric_row(lines[i + 2]))
    names = None
    for j in range(start - 1, max(start - 4, -1), -1):
        cand = lines[j]
        if len(cand) >= 2 and not any(_isnum(c) for c in cand if c):
            low = [c.lower() for c in cand]
            if any(w in " ".join(low) for w in ("second", "volt", "ampere")) and j - 1 >= 0 and not any(_isnum(c) for c in lines[j - 1] if c):
                meta["units"] = cand[1] if len(cand) > 1 else ""
                names = lines[j - 1]
                meta["format"] = "Keysight CSV"
            else:
                names = cand
            break
    rows = [r for r in lines[start:] if r and _isnum(r[0])]
    ncol = max(len(r) for r in rows)
    names = (names or [f"col{i}" for i in range(ncol)]) + [f"col{i}" for i in range(len(names or []), ncol)]
    head = " ".join(c.lower() for r in lines[:start] for c in r)
    if "lecroy" in head:
        meta["format"] = "LeCroy CSV"
    elif "model" in head and ("dl" in head or "yokogawa" in head):
        meta["format"] = "Yokogawa CSV"
    elif "tektronix" in head or re.search(r"\b(mso[2-6]|dpo|mdo|tbs|tds)\d*", head):
        meta["format"] = "Tektronix CSV"
    ti = names.index(tcol) if tcol in names else next((i for i, n in enumerate(names) if n.lower() in ("time", "t", "x-axis", "second", "time(s)", "time[s]", "time (s)", "x")), 0)
    t = np.array([float(r[ti]) for r in rows])
    ch = {}
    for i, n in enumerate(names):
        if i == ti or not n:
            continue
        col = [float(r[i]) if i < len(r) and _isnum(r[i]) else np.nan for r in rows]
        if not all(np.isnan(col)):
            ch[n] = np.array(col)
    return t, ch, meta


# ============================================================================
# 2. 量測品質檢核
# ============================================================================
def system_rise(bw_scope=None, bw_probe=None, k=0.35):
    ts = [k / b for b in (bw_scope, bw_probe) if b]
    return math.sqrt(sum(x * x for x in ts)) if ts else None


def check(t, ch, bw=None, probe_bw=None):
    fs = []
    dt = np.diff(t)
    md = float(np.median(dt))
    info = {"fs_hz": 1 / md, "n": len(t), "span_s": float(t[-1] - t[0])}
    if np.max(np.abs(dt - md)) > 0.01 * md:
        fs.append(("WARN", "時間軸", f"取樣間隔不等距（最大偏差 {np.max(np.abs(dt-md))/md*100:.1f}%），可能為拼接或分段記錄"))
    tsys = system_rise(bw, probe_bw)
    for name, y in ch.items():
        y0 = y[~np.isnan(y)]
        if len(y0) < len(y):
            fs.append(("WARN", name, f"{len(y)-len(y0)} 個缺值"))
        span = float(np.ptp(y0)) or 1e-12
        # 削波：最大或最小值連續出現多點且佔比顯著
        for lab, ext in (("上限", np.max(y0)), ("下限", np.min(y0))):
            hit = np.isclose(y0, ext, rtol=0, atol=span * 1e-6)
            run = best = 0
            for h in hit:
                run = run + 1 if h else 0
                best = max(best, run)
            if best >= 5 and hit.mean() > 0.002:
                fs.append(("FAIL", name, f"疑似削波：{lab}值 {ext:.4g} 連續 {best} 點（ADC 飽和），峰值與能量量測不可信；放大 V/div 或調整偏移重測"))
        # 量化
        info.setdefault("ch", {}).setdefault(name, {})
        u = np.unique(np.round(y0, 12))
        if len(u) > 2:
            q = float(np.min(np.diff(u)))
            levels = span / q if q > 0 else float("inf")
            info["ch"][name] = {"q_step": q, "levels_used": round(levels), "eff_bits": round(math.log2(levels), 1) if levels > 1 else 0}
            if levels < 64:
                fs.append(("WARN", name, f"訊號僅使用約 {levels:.0f} 個量化階（≈{math.log2(max(levels,2)):.1f} bit），垂直刻度過大；小訊號（漣波、導通壓降）量測誤差大"))
        # 邊緣取樣點數
        lo, hi = state_levels(y0)
        amp = hi - lo
        if amp > 0.2 * span:
            e = edges(t[~np.isnan(y)], y0, lo, hi, (0.1, 0.9))
            if e:
                tr = min(x["dur"] for x in e)
                npts = tr / md
                info["ch"][name]["fastest_edge_s"] = tr
                if npts < 5:
                    fs.append(("WARN", name, f"最快邊緣 {tr*1e9:.2f} ns 僅 {npts:.1f} 個取樣點，上升時間與開關能量誤差大；提高取樣率（建議 ≥ 5–10 點／邊緣）"))
                if tsys and tr < 3 * tsys:
                    fs.append(("WARN", name, f"量得邊緣 {tr*1e9:.2f} ns < 3 倍系統上升時間 {tsys*1e9:.2f} ns，結果受示波器／探棒頻寬限制"))
        # 混疊徵兆：Nyquist 附近 10% 頻帶能量
        yy = y0 - np.mean(y0)
        if len(yy) > 256:
            P = np.abs(np.fft.rfft(yy * np.hanning(len(yy)))) ** 2
            frac = P[int(0.9 * len(P)):].sum() / max(P.sum(), 1e-30)
            if frac > 0.01:
                fs.append(("WARN", name, f"Nyquist 附近頻帶能量佔 {frac*100:.1f}%，可能混疊；提高取樣率或開啟頻寬限制"))
    return info, fs


# ============================================================================
# 3. IEEE 181 脈波參數
# ============================================================================
def state_levels(y, bins=200):
    """直方圖眾數法：分上下兩半各取眾數為低、高狀態位準（IEEE 181-2011）。"""
    y = y[~np.isnan(y)]
    lo_e, hi_e = np.min(y), np.max(y)
    if hi_e - lo_e <= 0:
        return lo_e, hi_e
    h, e = np.histogram(y, bins=bins, range=(lo_e, hi_e))
    c = (e[:-1] + e[1:]) / 2
    mid = bins // 2
    return float(c[:mid][np.argmax(h[:mid])]), float(c[mid:][np.argmax(h[mid:])])


def _cross(t, y, level, i0, i1, rising):
    """在 [i0, i1) 找第一次穿越 level，線性內插回傳時間。"""
    seg = y[i0:i1]
    s = (seg >= level) if rising else (seg <= level)
    k = np.argmax(s)
    if not s[k]:
        return None
    k += i0
    if k == 0:
        return float(t[0])
    y0, y1 = y[k - 1], y[k]
    return float(t[k - 1] + (level - y0) * (t[k] - t[k - 1]) / (y1 - y0)) if y1 != y0 else float(t[k])


def edges(t, y, lo, hi, ref=(0.1, 0.9)):
    """找出所有完整邊緣（低參考→高參考或反向），回傳 [{type, t_start, t_end, t50, dur}]。"""
    amp = hi - lo
    L, M, H = lo + ref[0] * amp, lo + 0.5 * amp, lo + ref[1] * amp
    st = np.where(y > M, 1, 0)
    idx = np.where(np.diff(st) != 0)[0]
    out = []
    for k in idx:
        rising = st[k + 1] == 1
        # 往回找離開低（高）參考位準、往前找到達高（低）參考位準
        a = k
        while a > 0 and ((y[a] > L) if rising else (y[a] < H)):
            a -= 1
        b = k + 1
        while b < len(y) - 1 and ((y[b] < H) if rising else (y[b] > L)):
            b += 1
        if a <= 0 or b >= len(y) - 1:
            continue
        t1 = _cross(t, y, L if rising else H, a, b + 1, rising)
        t2 = _cross(t, y, H if rising else L, a, b + 1, rising)
        t50 = _cross(t, y, M, a, b + 1, rising)
        if t1 is None or t2 is None:
            continue
        out.append({"type": "rise" if rising else "fall", "t_start": t1, "t_end": t2, "t50": t50, "dur": t2 - t1, "i_a": a, "i_b": b})
    return out


def measure(t, y, ref=(0.1, 0.9), settle_band=0.02, bw=None, probe_bw=None):
    y = np.asarray(y, float)
    m = ~np.isnan(y)
    t, y = t[m], y[m]
    lo, hi = state_levels(y)
    amp = hi - lo
    r = {"vpp": float(np.ptp(y)), "mean": float(np.mean(y)), "rms": float(np.sqrt(np.mean(y * y))),
         "ac_rms": float(np.std(y)), "low": lo, "high": hi, "amplitude": amp, "max": float(np.max(y)), "min": float(np.min(y))}
    e = edges(t, y, lo, hi, ref)
    r["edges"] = len(e)
    rises = [x for x in e if x["type"] == "rise"]; falls = [x for x in e if x["type"] == "fall"]
    if rises:
        r["rise_time"] = float(np.median([x["dur"] for x in rises]))
        r["slew_rise"] = (ref[1] - ref[0]) * amp / r["rise_time"]
    if falls:
        r["fall_time"] = float(np.median([x["dur"] for x in falls]))
        r["slew_fall"] = (ref[1] - ref[0]) * amp / r["fall_time"]
    tsys = system_rise(bw, probe_bw)
    if tsys and "rise_time" in r:
        tm = r["rise_time"]
        r["rise_time_corrected"] = math.sqrt(tm * tm - tsys * tsys) if tm > tsys else None
        r["t_sys"] = tsys
    # 週期、頻率、工作週期、脈寬（以 50% 交越）
    t50r = [x["t50"] for x in rises]; t50f = [x["t50"] for x in falls]
    if len(t50r) >= 2:
        per = float(np.median(np.diff(t50r)))
        r["period"] = per; r["freq"] = 1 / per
        pw = [f - s for s in t50r for f in t50f if 0 < f - s < per]
        if pw:
            r["pos_width"] = float(np.median(pw)); r["duty"] = r["pos_width"] / per
    # 過衝／前衝（第一個上升邊緣後到下一邊緣前）
    if rises:
        x0 = rises[0]
        nxt = next((x for x in e if x["t_start"] > x0["t_end"]), None)
        i_end = np.searchsorted(t, nxt["t_start"]) if nxt else len(t)
        seg = y[x0["i_b"]:i_end]
        if len(seg):
            r["overshoot_pct"] = float(max(0.0, (np.max(seg) - hi) / amp * 100))
            pre = y[max(0, x0["i_a"] - 50):x0["i_a"] + 1]
            r["preshoot_pct"] = float(max(0.0, (lo - np.min(pre)) / amp * 100)) if len(pre) else 0.0
            band = settle_band * amp
            outside = np.where(np.abs(seg - hi) > band)[0]
            r["settling_time"] = float(t[x0["i_b"] + outside[-1]] - x0["t50"]) if len(outside) else float(t[x0["i_b"]] - x0["t50"])
    return r


# ============================================================================
# 4. 振鈴
# ============================================================================
def ringing(t, y, edge="any", n_after=None, c=None, l=None, skip_frac=0.1):
    lo, hi = state_levels(y)
    e = edges(t, y, lo, hi, (0.1, 0.9))
    if edge != "any":
        e = [x for x in e if x["type"] == edge]
    if not e:
        raise ValueError("找不到邊緣")
    x0 = e[0]
    nxt = next((x for x in edges(t, y, lo, hi, (0.1, 0.9)) if x["t_start"] > x0["t_end"]), None)
    i0 = x0["i_b"]; i1 = np.searchsorted(t, nxt["t_start"]) if nxt else len(t)
    if n_after:
        i1 = min(i1, i0 + n_after)
    final = hi if x0["type"] == "rise" else lo
    seg = y[i0:i1] - final
    tt = t[i0:i1] - t[i0]
    if len(seg) < 20:
        raise ValueError("邊緣後資料點不足")
    # 只分析振鈴明顯高於雜訊之區段：雜訊以後 20% 區段之 MAD 估計
    tail = seg[int(0.8 * len(seg)):]
    noise = 1.4826 * float(np.median(np.abs(tail - np.median(tail)))) if len(tail) > 10 else 0.0
    thr = max(0.02 * float(np.max(np.abs(seg[:max(len(seg) // 5, 20)]))), 5 * noise)
    above = np.where(np.abs(seg) > thr)[0]
    if len(above) < 10:
        return {"note": "邊緣後無高於雜訊之振鈴"}
    seg = seg[above[0]:above[-1] + 1]; tt = tt[above[0]:above[-1] + 1]
    res_noise = noise
    # 遲滯過零：狀態僅在超過 ±h 時翻轉，避免雜訊在零點附近反覆穿越
    h = max(3 * noise, 0.1 * thr)
    state = 1 if seg[0] > 0 else -1
    zc = []
    for k in range(1, len(seg)):
        if state > 0 and seg[k] < -h:
            state = -1
        elif state < 0 and seg[k] > h:
            state = 1
        else:
            continue
        # 往回找實際過零點
        j = k
        while j > 0 and np.sign(seg[j]) == np.sign(seg[k]):
            j -= 1
        zc.append(j)
    zc = np.array(sorted(set(zc)), int)
    if len(zc) < 3:
        return {"note": "無明顯振鈴（過零不足 3 次）"}
    zt = tt[zc]
    period = 2 * float(np.median(np.diff(zt)))
    f = 1 / period
    pk = []
    for a, b in zip(zc[:-1], zc[1:]):
        k = a + 1 + int(np.argmax(np.abs(seg[a + 1:b + 1])))
        pk.append((tt[k], abs(seg[k])))
    pk = [p for p in pk if p[1] > thr]
    res = {"edge": x0["type"], "t_edge": x0["t50"], "f_ring_hz": f, "cycles": len(zc) / 2, "first_peak": pk[0][1] if pk else None,
           "noise_rms": res_noise}
    if len(pk) >= 3:
        tp = np.array([p[0] for p in pk]); ap = np.array([p[1] for p in pk])
        sl, _ = np.polyfit(tp, np.log(ap), 1)        # ap ∝ e^(−σt)
        sigma = -sl
        wd = 2 * math.pi * f
        zeta = sigma / math.sqrt(sigma * sigma + wd * wd)
        res.update({"sigma": sigma, "zeta": zeta, "Q": 1 / (2 * zeta) if zeta > 0 else None, "decay_tau_s": 1 / sigma if sigma > 0 else None})
        w0 = math.sqrt(sigma * sigma + wd * wd)
        if c:
            res["L_est_h"] = 1 / (w0 * w0 * c)
            if zeta > 0:
                res["R_est_ohm"] = 2 * zeta * math.sqrt(res["L_est_h"] / c)
        if l:
            res["C_est_f"] = 1 / (w0 * w0 * l)
    return res


# ============================================================================
# 5. 開關損失
# ============================================================================
def _first_cross(t, y, level, i0, rising):
    seg = y[i0:]
    s = (seg >= level) if rising else (seg <= level)
    if not s.any():
        return None
    k = i0 + int(np.argmax(s))
    return k


def switching(t, v, i, vg=None, deskew=0.0, vdc=None, ion=None):
    """
    回傳 turn-on／turn-off 事件清單。deskew：電流相對電壓之延遲修正（s，正值表示電流波形往前移）。
    積分界限：有 vg 時依 IEC 60747-9（Eon：10% VGE → VCE 降至 2% VCC；Eoff：90% VGE → IC 降至 2%）；
    無 vg 時（常用替代）：Eon 10% I → 2% V；Eoff 10% V → 2% I。
    """
    dt = float(np.median(np.diff(t)))
    if deskew:
        i = np.interp(t + deskew, t, i)
    vlo, vhi = state_levels(v)
    vdc = vdc or vhi
    if np.max(i) < 0.5 * abs(np.min(i)):
        raise ValueError("電流波形以負值為主：電流探棒方向相反，請加 --scale <電流通道>=-1 後重算")
    p = v * i
    ev = []
    lv, lvi = state_levels(vg) if vg is not None else (None, None)
    # 以電壓狀態變化找開關事件
    st = (v > 0.5 * vdc).astype(int)
    ks = np.where(np.diff(st) != 0)[0]
    span = int(2e-6 / dt)
    for j, k in enumerate(ks):
        turn_off = st[k + 1] == 1                       # 電壓上升 = 關斷
        # 搜尋視窗限制在相鄰事件之中點，避免跨到前後開關事件
        a = max(k - span, (ks[j - 1] + k) // 2 if j > 0 else 0, 0)
        b = min(k + span, (ks[j + 1] + k) // 2 if j + 1 < len(ks) else len(t) - 1, len(t) - 1)
        i_on = ion or float(np.max(np.abs(i[a:b])))
        if turn_off:
            if vg is not None:
                gate = lvi - 0.1 * (lvi - lv)
                k1 = next((j for j in range(k, a, -1) if vg[j] >= gate), None)
                start = k1 if k1 is not None else a
                lim = "IEC 60747-9：90% VGE → 2% IC"
            else:
                start = next((j for j in range(k, a, -1) if v[j] <= vlo + 0.1 * (vdc - vlo)), a)
                lim = "10% V → 2% I"
            end = _first_cross(t, i, 0.02 * i_on, k, False)
            end = end if end is not None else b
        else:
            if vg is not None:
                gate = lv + 0.1 * (lvi - lv)
                k1 = next((j for j in range(k, a, -1) if vg[j] <= gate), None)
                start = k1 if k1 is not None else a
                lim = "IEC 60747-9：10% VGE → 2% VCC"
            else:
                start = next((j for j in range(k, a, -1) if i[j] <= 0.1 * i_on), a)
                lim = "10% I → 2% V"
            end = _first_cross(t, v, vlo + 0.02 * (vdc - vlo), k, False)
            end = end if end is not None else b
        if end <= start:
            continue
        E = float(np.trapezoid(p[start:end + 1], t[start:end + 1])) if hasattr(np, "trapezoid") else float(np.trapz(p[start:end + 1], t[start:end + 1]))
        # 速率（10–90%）
        def rate(y, rising, y0, y1):
            L, H = y0 + 0.1 * (y1 - y0), y0 + 0.9 * (y1 - y0)
            s0 = max(start - int(20e-9 / dt), a)      # 由積分起點附近開始搜尋，避免前段斜坡誤觸
            ta = _cross(t, y, L if rising else H, s0, b, rising)
            tb = _cross(t, y, H if rising else L, s0, b, rising) if ta is not None else None
            return ((0.8 * (y1 - y0)) / (tb - ta), tb - ta) if (ta is not None and tb is not None and tb > ta) else (None, None)
        dvdt, tv = rate(v, turn_off, vlo, vdc)
        i_pre = float(np.median(i[max(start - int(50e-9 / dt), a):start + 1]))
        didt, ti = rate(i, not turn_off, 0.0, i_pre if turn_off else i_on)
        e = {"type": "off" if turn_off else "on", "t": float(t[k]), "E_J": E, "limits": lim, "i_switched": i_on,
             "dvdt": dvdt, "didt": didt, "t_v": tv, "t_i": ti, "window": [float(t[start]), float(t[end])]}
        if turn_off:
            e["v_peak"] = float(np.max(v[k:b])); e["v_overshoot"] = e["v_peak"] - vdc
        else:
            e["i_peak"] = float(np.max(i[k:b])); e["i_overshoot"] = e["i_peak"] - i_on
        ev.append(e)
    return ev, {"vdc": vdc, "deskew": deskew}


def deskew_sensitivity(t, v, i, vg=None, steps=(-2e-9, -1e-9, 0, 1e-9, 2e-9), base=0.0):
    out = []
    for s in steps:
        ev, _ = switching(t, v, i, vg, base + s)
        out.append((base + s, {e["type"]: e["E_J"] for e in ev}))
    return out


def switch_findings(ev, sens=None, v_rating=None):
    fs = []
    for e in ev:
        if e["E_J"] < 0:
            fs.append(("FAIL", f"E{e['type']}", f"積分為負（{e['E_J']*1e3:.3f} mJ），探棒時間差或電流方向錯誤"))
        if e["type"] == "off" and v_rating and e["v_peak"] > 0.8 * v_rating:
            fs.append(("WARN", "Eoff", f"關斷電壓峰值 {e['v_peak']:.0f} V 超過額定 {v_rating:g} V 之 80%；檢查換流迴路電感與閘極電阻"))
    if sens:
        for typ in ("on", "off"):
            vals = [d.get(typ) for _, d in sens if d.get(typ) is not None]
            if len(vals) >= 3 and abs(vals[len(vals) // 2]) > 0:
                per_ns = (max(vals) - min(vals)) / (len(vals) - 1) / abs(vals[len(vals) // 2]) * 100
                if per_ns > 5:
                    fs.append(("WARN", f"E{typ}", f"每 1 ns 時間差使 E{typ} 變化約 {per_ns:.0f}%，deskew 須以夾具實測校正"))
    return fs


# ============================================================================
# 6. 漣波與頻譜
# ============================================================================
def bw_limit(t, y, fc):
    from scipy.signal import butter, filtfilt
    fs = 1 / float(np.median(np.diff(t)))
    if fc >= fs / 2:
        return y
    b, a = butter(2, fc / (fs / 2))
    return filtfilt(b, a, y)


def spectrum(t, y, window="hann"):
    fs = 1 / float(np.median(np.diff(t)))
    n = len(y)
    if window == "flattop":
        from scipy.signal.windows import flattop
        w = flattop(n)
    else:
        w = np.hanning(n)
    Y = np.fft.rfft((y - np.mean(y)) * w)
    A = 2 * np.abs(Y) / np.sum(w)
    f = np.fft.rfftfreq(n, 1 / fs)
    return f, A


def ripple(t, y, bwl=20e6, fsw=None, npk=5):
    yf = bw_limit(t, y, bwl) if bwl else y
    ac = yf - np.mean(yf)
    r = {"dc": float(np.mean(yf)), "vpp": float(np.ptp(ac)), "rms": float(np.std(ac)), "bwl_hz": bwl}
    f, A = spectrum(t, ac)
    m = f > 0
    idx = np.argsort(A[m])[::-1]
    peaks = []
    for k in idx:
        fk = f[m][k]
        if all(abs(fk - p[0]) > 3 * (f[1] - f[0]) for p in peaks):
            peaks.append((float(fk), float(A[m][k])))
        if len(peaks) >= npk:
            break
    r["peaks"] = peaks
    if fsw:
        # 以 10·fsw 低通分離「開關頻率漣波（含前幾次諧波）」與「高頻尖峰」
        lf = bw_limit(t, y, 10 * fsw) - np.mean(yf)
        r["vpp_fsw_band"] = float(np.ptp(lf))
        r["vpp_spikes"] = float(np.ptp(ac - lf))
        k = np.argmin(np.abs(f - fsw))
        r["a_fsw"] = float(np.max(A[max(k - 2, 0):k + 3]))
    return r, yf


def harmonics(t, y, f0, hmax=50):
    f, A = spectrum(t, y, "flattop")
    df = f[1] - f[0]
    H = []
    for h in range(1, hmax + 1):
        k = int(round(h * f0 / df))
        if k >= len(A):
            break
        H.append((h, float(np.max(A[max(k - 2, 0):k + 3]))))
    a1 = H[0][1] if H else 0
    thd = math.sqrt(sum(a * a for h, a in H[1:])) / a1 * 100 if a1 else None
    return H, thd


# ============================================================================
# 7. demo 資料
# ============================================================================
def demo_dpt(path, deskew_true=4e-9, seed=2):
    """合成雙脈衝：VCC 600 V、IC 200 A；含關斷電壓過衝與振鈴、開通電流尖峰（二極體逆向恢復）、電流探棒延遲 4 ns。"""
    rng = np.random.default_rng(seed)
    dt = 0.5e-9
    t = np.arange(0, 6e-6, dt)
    vcc, i0 = 600.0, 200.0
    v = np.full_like(t, 2.0); i = np.zeros_like(t); vg = np.full_like(t, -8.0)
    # 第一脈衝導通 0–2 µs（電流已建立），2 µs 關斷，4 µs 再開通
    t_off, t_on = 2e-6, 4e-6
    vg[t < t_off] = 15.0
    vg[t >= t_on] = 15.0
    gate_tau = 20e-9
    vg = np.convolve(vg, np.exp(-np.arange(0, 200e-9, dt) / gate_tau) / np.sum(np.exp(-np.arange(0, 200e-9, dt) / gate_tau)), mode="full")[:len(t)]
    vg[:400] = 15.0
    # 關斷：電壓 60 ns 線性上升（延遲 120 ns），之後電流 80 ns 下降，電壓過衝 + 振鈴 25 MHz
    tv_r, ti_f, d_off = 60e-9, 80e-9, 120e-9
    for k, tk in enumerate(t):
        if tk < t_off + d_off:
            v[k], i[k] = 2.0, i0 * (0.5 + 0.5 * tk / (t_off + d_off))      # 第一脈衝電感充電
        elif tk < t_off + d_off + tv_r:
            v[k], i[k] = 2 + (vcc - 2) * (tk - t_off - d_off) / tv_r, i0
        elif tk < t_off + d_off + tv_r + ti_f:
            x = (tk - t_off - d_off - tv_r) / ti_f
            v[k], i[k] = vcc, i0 * (1 - x)
        elif tk < t_on + 100e-9:
            v[k], i[k] = vcc, 0.0
        else:
            # 開通：電流 50 ns 上升，逆向恢復尖峰 60 A，之後電壓 40 ns 下降
            x = tk - t_on - 100e-9
            if x < 50e-9:
                i[k], v[k] = i0 * x / 50e-9, vcc - 30
            elif x < 90e-9:
                y = (x - 50e-9) / 40e-9
                i[k] = i0 + 60 * math.sin(math.pi * y) ; v[k] = vcc - 30 - (vcc - 32) * y
            else:
                i[k], v[k] = i0, 2.0
    toff_ring = t_off + d_off + tv_r + ti_f
    m = t > toff_ring - 30e-9
    tr_ = t[m] - (toff_ring - 30e-9)
    v[m] += 110 * np.exp(-tr_ / 120e-9) * np.sin(2 * np.pi * 25e6 * tr_) * (t[m] < t_on + 100e-9)
    v += rng.normal(0, 0.8, t.size); i += rng.normal(0, 0.4, t.size); vg += rng.normal(0, 0.05, t.size)
    i_meas = np.interp(t - deskew_true, t, i)           # 電流探棒延遲
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["Model", "MSO58"]); w.writerow(["Waveform Type", "ANALOG"]); w.writerow(["Sample Interval", f"{dt:.3e}"])
        w.writerow([]); w.writerow(["TIME", "VCE", "IC", "VGE"])
        for row in zip(t, v, i_meas, vg):
            w.writerow([f"{row[0]:.4e}", f"{row[1]:.3f}", f"{row[2]:.3f}", f"{row[3]:.3f}"])
    return path


def demo_ripple(path, seed=3):
    """12 V 輸出：100 kHz 三角漣波 40 mVpp ＋ 開關邊緣尖峰（120 MHz 阻尼振盪）＋ 寬頻雜訊；Rigol 格式。"""
    rng = np.random.default_rng(seed)
    inc = 1e-9
    n = 40000
    t = np.arange(n) * inc - 20e-6
    tri = 0.02 * (2 * np.abs(2 * ((t * 100e3) % 1) - 1) - 1)
    y = 12 + tri + rng.normal(0, 0.003, n)
    for k in range(-2, 3):
        for edge in (0.0, 0.45):
            t0 = (k + edge) / 100e3
            m = t >= t0
            x = t[m] - t0
            y[m] += 0.15 * np.exp(-x / 15e-9) * np.sin(2 * np.pi * 120e6 * x)
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["X", "CH1", "Start", "Increment"]); w.writerow(["Sequence", "Volt", f"{t[0]:.6e}", f"{inc:.6e}"])
        for k in range(n):
            w.writerow([k, f"{y[k]:.5f}"])
    return path


# ============================================================================
# 8. 自我測試
# ============================================================================
def selftest():
    import tempfile
    ok = True

    def chk(n, c):
        nonlocal ok
        ok &= bool(c)
        print(f"[{'PASS' if c else 'FAIL'}] {n}")
    # 一階 RC 步階：10–90% 上升時間 = τ·ln9 ≈ 2.197τ
    dt = 0.1e-9; tau = 10e-9
    t = np.arange(0, 2e-6, dt)
    y = np.where((t % 1e-6) < 0.5e-6, 1 - np.exp(-(t % 1e-6) / tau), np.exp(-((t % 1e-6) - 0.5e-6) / tau))
    r = measure(t, y)
    chk(f"RC 步階 10–90% 上升時間 = τ·ln9 = 21.97 ns（得 {r['rise_time']*1e9:.2f}）", abs(r["rise_time"] - tau * math.log(9)) < 0.3e-9)
    chk(f"頻率 1 MHz、工作週期 50%（得 {r['freq']/1e6:.4f} MHz、{r['duty']*100:.1f}%）", abs(r["freq"] - 1e6) < 1e3 and abs(r["duty"] - 0.5) < 0.01)
    rc = measure(t, y, bw=500e6, probe_bw=None)
    chk("系統上升時間 0.35/BW 修正：tr_corr = √(tm² − ts²)", abs(rc["rise_time_corrected"] - math.sqrt(rc["rise_time"] ** 2 - (0.35 / 500e6) ** 2)) < 1e-15)
    # 二階欠阻尼步階：過衝 = exp(−πζ/√(1−ζ²))
    zeta, fn = 0.3, 20e6
    wn = 2 * math.pi * fn; wd = wn * math.sqrt(1 - zeta ** 2)
    t2 = np.arange(-0.2e-6, 1.5e-6, 0.2e-9)
    tt = np.clip(t2, 0, None)
    y2 = np.where(t2 < 0, 0.0, 1 - np.exp(-zeta * wn * tt) * (np.cos(wd * tt) + zeta / math.sqrt(1 - zeta ** 2) * np.sin(wd * tt)))
    r2 = measure(t2, y2)
    os_th = math.exp(-math.pi * zeta / math.sqrt(1 - zeta ** 2)) * 100
    chk(f"二階系統過衝 {os_th:.1f}%（得 {r2['overshoot_pct']:.1f}%）", abs(r2["overshoot_pct"] - os_th) < 1.0)
    rg = ringing(t2, y2, "rise", c=1e-9)
    chk(f"振鈴頻率 = fd = {wd/2/math.pi/1e6:.2f} MHz（得 {rg['f_ring_hz']/1e6:.2f}）", abs(rg["f_ring_hz"] - wd / 2 / math.pi) / (wd / 2 / math.pi) < 0.02)
    chk(f"振鈴阻尼比 ζ = 0.30（得 {rg['zeta']:.3f}）", abs(rg["zeta"] - zeta) < 0.02)
    chk(f"由 C = 1 nF 推 L = 1/(ω0²C) = {1/(wn*wn*1e-9)*1e9:.1f} nH（得 {rg['L_est_h']*1e9:.1f}）", abs(rg["L_est_h"] * wn * wn * 1e-9 - 1) < 0.05)
    # 開關能量解析：關斷 V 由 0→Vdc 線性 tr，I 由 I0→0 線性 tf；10% V → 2% I
    dt = 0.1e-9
    t3 = np.arange(0, 1e-6, dt)
    Vdc, I0, tr, tf, t0 = 600.0, 100.0, 50e-9, 80e-9, 300e-9
    v3 = np.clip((t3 - t0) / tr, 0, 1) * Vdc
    i3 = I0 * np.clip(1 - (t3 - t0 - tr) / tf, 0, 1)
    ev, _ = switching(t3, v3, i3, vdc=Vdc, ion=I0)
    E_th = Vdc * I0 * tr * (1 - 0.01) / 2 + Vdc * I0 * tf * (0.98 - 0.98 ** 2 / 2)
    eoff = next(e for e in ev if e["type"] == "off")
    chk(f"Eoff 解析值 {E_th*1e3:.4f} mJ（得 {eoff['E_J']*1e3:.4f}）", abs(eoff["E_J"] / E_th - 1) < 0.01)
    chk(f"dv/dt = Vdc/tr = {Vdc/tr/1e9:.1f} V/ns（得 {eoff['dvdt']/1e9:.2f}）", abs(eoff["dvdt"] / (Vdc / tr) - 1) < 0.01)
    d = tempfile.mkdtemp()
    p = demo_dpt(os.path.join(d, "dpt.csv"))
    t4, ch4, meta = load(p)
    chk(f"讀檔：Tektronix 風格 CSV 通道 {list(ch4)}", set(ch4) == {"VCE", "IC", "VGE"})
    ev0, _ = switching(t4, ch4["VCE"], ch4["IC"], ch4["VGE"])
    ev1, _ = switching(t4, ch4["VCE"], ch4["IC"], ch4["VGE"], deskew=4e-9)
    e_off0 = next(e for e in ev0 if e["type"] == "off")["E_J"]; e_off1 = next(e for e in ev1 if e["type"] == "off")["E_J"]
    chk(f"deskew 4 ns 修正改變 Eoff（{e_off0*1e3:.2f} → {e_off1*1e3:.2f} mJ）", abs(e_off1 - e_off0) / e_off1 > 0.01)
    rgv = ringing(t4, ch4["VCE"], "rise")
    chk(f"DPT 關斷振鈴 25 MHz（得 {rgv['f_ring_hz']/1e6:.1f} MHz）", abs(rgv["f_ring_hz"] - 25e6) / 25e6 < 0.05)
    p2 = demo_ripple(os.path.join(d, "rip.csv"))
    t5, ch5, meta5 = load(p2)
    chk(f"讀檔：Rigol Start/Increment（{meta5['format']}，dt = {np.median(np.diff(t5))*1e9:.2f} ns）", meta5["format"] == "Rigol CSV" and abs(np.median(np.diff(t5)) - 1e-9) < 1e-15)
    rr, _ = ripple(t5, ch5["CH1"], 20e6, 100e3)
    chk(f"漣波：20 MHz 頻寬限制後開關尖峰被抑制（全頻寬 {np.ptp(ch5['CH1'])*1e3:.0f} mVpp → {rr['vpp']*1e3:.0f} mVpp）", rr["vpp"] < 0.6 * np.ptp(ch5["CH1"]))
    chk(f"漣波：fsw 頻帶 Vpp ≈ 40 mV（得 {rr['vpp_fsw_band']*1e3:.1f}）", abs(rr["vpp_fsw_band"] - 0.04) < 0.008)
    tt6 = np.arange(0, 0.2, 1e-5)
    y6 = np.sin(2 * np.pi * 50 * tt6) + 0.05 * np.sin(2 * np.pi * 250 * tt6) + 0.03 * np.sin(2 * np.pi * 350 * tt6)
    H, thd = harmonics(tt6, y6, 50, 20)
    chk(f"THD = √(5²+3²) = 5.83%（得 {thd:.2f}%）", abs(thd - math.sqrt(34)) < 0.05)
    yc = np.clip(np.sin(2 * np.pi * 1e3 * np.arange(0, 5e-3, 1e-6)), -0.8, 0.8)
    _, fsc = check(np.arange(0, 5e-3, 1e-6), {"CH1": yc})
    chk("品質檢核：偵測削波", any("削波" in m for _, _, m in fsc))
    print("自我測試：" + ("全部通過" if ok else "有失敗項目"))
    return ok


# ============================================================================
# 9. 繪圖與 CLI
# ============================================================================
def _eng(x, unit=""):
    if x is None:
        return "—"
    for k, p in ((1e9, "G"), (1e6, "M"), (1e3, "k"), (1, ""), (1e-3, "m"), (1e-6, "µ"), (1e-9, "n"), (1e-12, "p")):
        if abs(x) >= k:
            return f"{x/k:.4g} {p}{unit}"
    return f"{x:.4g} {unit}"


def plot_switch(t, v, i, vg, ev, path, deskew=0.0):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    if deskew:
        i = np.interp(t + deskew, t, i)
    n = len(ev)
    fig, ax = plt.subplots(2, max(n, 1), figsize=(5.5 * max(n, 1), 6), squeeze=False)
    for c, e in enumerate(ev):
        a, b = e["window"]
        w = (b - a)
        m = (t > a - 1.5 * w - 100e-9) & (t < b + 1.5 * w + 100e-9)
        x = (t[m] - e["t"]) * 1e9
        ax[0][c].plot(x, v[m], color="#1f3b73", label="v"); ax2 = ax[0][c].twinx(); ax2.plot(x, i[m], color="#d9480f", label="i")
        if vg is not None:
            ax2.plot(x, vg[m] * (np.max(i[m]) / max(np.max(vg[m]), 1)), color="#6b7280", lw=.8, label="vg (scaled)")
        ax[0][c].axvspan((a - e["t"]) * 1e9, (b - e["t"]) * 1e9, color="#ffd8a8", alpha=.4)
        ax[0][c].set_title(f"turn-{e['type']}: E = {e['E_J']*1e3:.3f} mJ", fontsize=10); ax[0][c].set_ylabel("V"); ax2.set_ylabel("A")
        ax[1][c].plot(x, (v * i)[m] / 1e3, color="#0b7a5c"); ax[1][c].set_ylabel("p [kW]"); ax[1][c].set_xlabel("t [ns]")
        ax[1][c].axvspan((a - e["t"]) * 1e9, (b - e["t"]) * 1e9, color="#ffd8a8", alpha=.4)
        for aa in (ax[0][c], ax[1][c]):
            aa.grid(alpha=.25)
    fig.tight_layout(); fig.savefig(path, dpi=130); plt.close(fig)


def plot_wave(t, series, path, title=""):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(len(series), 1, figsize=(11, 2.8 * len(series)), squeeze=False)
    for k, (lab, y, extra) in enumerate(series):
        ax[k][0].plot(t * 1e6, y, lw=.7, label=lab)
        for lab2, y2 in extra:
            ax[k][0].plot(t * 1e6, y2, lw=1.2, label=lab2)
        ax[k][0].grid(alpha=.25); ax[k][0].legend(frameon=False, fontsize=8)
    ax[-1][0].set_xlabel("t [µs]"); ax[0][0].set_title(title, fontsize=10)
    fig.tight_layout(); fig.savefig(path, dpi=130); plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description="示波器波形分析")
    sub = ap.add_subparsers(dest="cmd", required=True)

    def common(p):
        p.add_argument("--data", required=True); p.add_argument("--tcol"); p.add_argument("--json")
        p.add_argument("--scale", action="append", default=[], help="通道=倍率（探棒衰減未套用時）")
    i_ = sub.add_parser("info"); common(i_)
    c = sub.add_parser("check"); common(c); c.add_argument("--bw", type=float, help="示波器頻寬 Hz"); c.add_argument("--probe-bw", type=float)
    m = sub.add_parser("meas"); common(m); m.add_argument("--ch", required=True)
    m.add_argument("--ref", default="10-90", choices=["10-90", "20-80"]); m.add_argument("--bw", type=float); m.add_argument("--probe-bw", type=float)
    m.add_argument("--settle", type=float, default=2.0, help="安定帶 %")
    r = sub.add_parser("ring"); common(r); r.add_argument("--ch", required=True); r.add_argument("--edge", choices=["rise", "fall", "any"], default="any")
    r.add_argument("--c", type=float, help="已知諧振電容 F（如 Coss）"); r.add_argument("--l", type=float, help="已知迴路電感 H")
    s = sub.add_parser("switch"); common(s); s.add_argument("--v", required=True); s.add_argument("--i", required=True); s.add_argument("--vg")
    s.add_argument("--deskew", type=float, default=0.0, help="電流相對電壓之延遲 s"); s.add_argument("--vdc", type=float); s.add_argument("--ion", type=float)
    s.add_argument("--v-rating", type=float, help="元件額定電壓"); s.add_argument("--plot")
    p = sub.add_parser("ripple"); common(p); p.add_argument("--ch", required=True); p.add_argument("--bwl", type=float, default=20e6)
    p.add_argument("--fsw", type=float); p.add_argument("--limit", type=float, help="漣波 Vpp 上限 V"); p.add_argument("--plot")
    f = sub.add_parser("fft"); common(f); f.add_argument("--ch", required=True); f.add_argument("--f0", type=float, required=True); f.add_argument("--hmax", type=int, default=50)
    d = sub.add_parser("demo"); d.add_argument("--dir", default="scope_demo")
    sub.add_parser("selftest")
    A = ap.parse_args()

    if A.cmd == "selftest":
        sys.exit(0 if selftest() else 1)
    if A.cmd == "demo":
        os.makedirs(A.dir, exist_ok=True)
        pd = demo_dpt(os.path.join(A.dir, "dpt.csv")); pr = demo_ripple(os.path.join(A.dir, "ripple.csv"))
        t, ch, meta = load(pd)
        print(f"=== 雙脈衝（{meta['format']}）===")
        info, fs = check(t, ch, 500e6, 200e6)
        for lv, n, msg in fs:
            print(f"[{lv}] {n}：{msg}")
        sens = deskew_sensitivity(t, ch["VCE"], ch["IC"], ch["VGE"], base=4e-9)
        ev, _ = switching(t, ch["VCE"], ch["IC"], ch["VGE"], 4e-9)
        for e in ev:
            print(f"turn-{e['type']}：E = {e['E_J']*1e3:.3f} mJ（{e['limits']}）、dv/dt {_eng(e['dvdt'],'V/s')}、di/dt {_eng(e['didt'],'A/s')}"
                  + (f"、Vpk {e['v_peak']:.0f} V（過衝 {e['v_overshoot']:.0f} V）" if e["type"] == "off" else f"、Ipk {e['i_peak']:.0f} A"))
        for lv, n, msg in switch_findings(ev, sens, 1200):
            print(f"[{lv}] {n}：{msg}")
        rg = ringing(t, ch["VCE"], "rise", c=1.2e-9)
        print(f"關斷振鈴 {rg['f_ring_hz']/1e6:.1f} MHz、ζ = {rg['zeta']:.3f}；以 Coss 1.2 nF 推寄生 L ≈ {rg['L_est_h']*1e9:.1f} nH")
        plot_switch(t, ch["VCE"], ch["IC"], ch["VGE"], ev, os.path.join(A.dir, "switch.png"), 4e-9)
        t2, ch2, meta2 = load(pr)
        print(f"\n=== 輸出漣波（{meta2['format']}）===")
        rr, yf = ripple(t2, ch2["CH1"], 20e6, 100e3)
        print(f"全頻寬 {np.ptp(ch2['CH1'])*1e3:.1f} mVpp；20 MHz 限頻 {rr['vpp']*1e3:.1f} mVpp、RMS {rr['rms']*1e3:.2f} mV；"
              f"開關漣波 {rr['vpp_fsw_band']*1e3:.1f} mVpp、尖峰成分 {rr['vpp_spikes']*1e3:.1f} mVpp")
        plot_wave(t2, [("CH1 full BW", ch2["CH1"], [("20 MHz BWL", yf)])], os.path.join(A.dir, "ripple.png"), "Output ripple")
        print(f"\n輸出：{A.dir}/（dpt.csv、ripple.csv、switch.png、ripple.png）")
        return

    t, ch, meta = load(A.data, A.tcol)
    for key in ("ch", "v", "i", "vg"):
        name = getattr(A, key, None)
        if name and name not in ch:
            ap.error(f"找不到通道「{name}」；檔案內通道：{', '.join(ch)}")
    for s_ in A.scale:
        n_, k_ = s_.split("="); ch[n_] = ch[n_] * float(k_)
    out = {}
    if A.cmd == "info":
        dt = float(np.median(np.diff(t)))
        print(f"格式：{meta['format']}；通道：{', '.join(ch)}；點數 {len(t)}；取樣率 {_eng(1/dt,'Sa/s')}；時間 {_eng(t[0],'s')} ～ {_eng(t[-1],'s')}")
        for n_, y in ch.items():
            print(f"  {n_}: min {y.min():.4g}、max {y.max():.4g}、mean {np.nanmean(y):.4g}")
        out = {"meta": meta, "channels": list(ch), "n": len(t), "fs": 1 / dt}
    elif A.cmd == "check":
        info, fs = check(t, ch, A.bw, A.probe_bw)
        print(f"取樣率 {_eng(info['fs_hz'],'Sa/s')}、{info['n']} 點、時間 {_eng(info['span_s'],'s')}")
        for n_, q in info.get("ch", {}).items():
            if "q_step" not in q:
                print(f"  {n_}: 數值僅 ≤ 2 個位準（數位訊號或固定值）")
                continue
            print(f"  {n_}: 量化階 {q['q_step']:.4g}、使用 {q['levels_used']} 階（{q['eff_bits']} bit）" + (f"、最快邊緣 {_eng(q.get('fastest_edge_s'),'s')}" if q.get("fastest_edge_s") else ""))
        for lv, n_, msg in fs:
            print(f"[{lv}] {n_}：{msg}")
        if not fs:
            print("未發現量測品質問題")
        out = {"info": info, "findings": fs}
    elif A.cmd == "meas":
        ref = (0.1, 0.9) if A.ref == "10-90" else (0.2, 0.8)
        r_ = measure(t, ch[A.ch], ref, A.settle / 100, A.bw, A.probe_bw)
        units = {"vpp": "", "mean": "", "rms": "", "ac_rms": "", "rise_time": "s", "fall_time": "s", "period": "s", "freq": "Hz", "pos_width": "s",
                 "settling_time": "s", "slew_rise": "/s", "slew_fall": "/s", "rise_time_corrected": "s", "t_sys": "s"}
        for k_, v_ in r_.items():
            if isinstance(v_, float):
                print(f"  {k_:<20} " + (f"{v_:.2f} %" if k_.endswith("pct") else (f"{v_*100:.2f} %" if k_ == "duty" else _eng(v_, units.get(k_, "")))))
            else:
                print(f"  {k_:<20} {v_}")
        out = r_
    elif A.cmd == "ring":
        r_ = ringing(t, ch[A.ch], A.edge, c=A.c, l=A.l)
        for k_, v_ in r_.items():
            print(f"  {k_:<14} {v_ if not isinstance(v_, float) else format(v_, '.4g')}")
        if r_.get("L_est_h"):
            print(f"寄生電感估計 {r_['L_est_h']*1e9:.1f} nH（以 C = {A.c*1e12:.0f} pF）")
        out = r_
    elif A.cmd == "switch":
        vg = ch[A.vg] if A.vg else None
        ev, meta2 = switching(t, ch[A.v], ch[A.i], vg, A.deskew, A.vdc, A.ion)
        sens = deskew_sensitivity(t, ch[A.v], ch[A.i], vg, base=A.deskew)
        for e in ev:
            print(f"turn-{e['type']} @ {_eng(e['t'],'s')}：E = {e['E_J']*1e3:.4f} mJ（{e['limits']}）；I = {e['i_switched']:.1f} A；"
                  f"dv/dt {_eng(e['dvdt'],'V/s')}、di/dt {_eng(e['didt'],'A/s')}"
                  + (f"；Vpk {e['v_peak']:.1f} V" if e["type"] == "off" else f"；Ipk {e['i_peak']:.1f} A"))
        print("deskew 敏感度（mJ）：" + "；".join(f"{s*1e9:+.0f} ns → " + "、".join(f"E{k} {v*1e3:.3f}" for k, v in dd.items()) for s, dd in sens))
        for lv, n_, msg in switch_findings(ev, sens, A.v_rating):
            print(f"[{lv}] {n_}：{msg}")
        if A.plot:
            plot_switch(t, ch[A.v], ch[A.i], vg, ev, A.plot, A.deskew)
        out = {"events": ev, "deskew_sensitivity": sens}
    elif A.cmd == "ripple":
        r_, yf = ripple(t, ch[A.ch], A.bwl, A.fsw)
        print(f"DC {r_['dc']:.4g}；限頻 {_eng(A.bwl,'Hz')} 後 Vpp {r_['vpp']*1e3:.2f} m、RMS {r_['rms']*1e3:.3f} m（全頻寬 Vpp {np.ptp(ch[A.ch])*1e3:.2f} m）")
        if A.fsw:
            print(f"開關頻帶漣波 Vpp {r_['vpp_fsw_band']*1e3:.2f} m；高頻尖峰 Vpp {r_['vpp_spikes']*1e3:.2f} m")
        print("主要頻譜成分：" + "、".join(f"{_eng(fk,'Hz')} {a*1e3:.2f} m" for fk, a in r_["peaks"]))
        if A.limit:
            print(("[FAIL]" if r_["vpp"] > A.limit else "[OK]") + f" 漣波 {r_['vpp']*1e3:.2f} mVpp，上限 {A.limit*1e3:g} mVpp")
        if A.fsw and r_["vpp_spikes"] > r_["vpp_fsw_band"]:
            print("[WARN] 尖峰成分大於開關漣波：多為探棒接地迴路拾取或共模雜訊；改用彈簧接地針、在輸出電容端點直接量測後再判定")
        if A.plot:
            plot_wave(t, [(A.ch, ch[A.ch], [(f"BWL {_eng(A.bwl,'Hz')}", yf)])], A.plot, "Ripple")
        out = r_
    elif A.cmd == "fft":
        H, thd = harmonics(t, ch[A.ch], A.f0, A.hmax)
        print(f"基波 {H[0][1]:.4g}；THD {thd:.3f}%")
        for h, a in H[1:]:
            if a / H[0][1] > 0.002:
                print(f"  h{h:<3} {a/H[0][1]*100:.3f}%")
        out = {"harmonics": H, "thd_pct": thd}
    if getattr(A, "json", None):
        json.dump(out, open(A.json, "w", encoding="utf-8"), ensure_ascii=False, indent=2, default=lambda o: None)


def _run_cli():
    """輸入錯誤（檔案、欄位、參數範圍）以一行訊息結束，不顯示程式追蹤。"""
    try:
        main()
    except (ValueError, KeyError, FileNotFoundError) as e:
        print(f"錯誤：{e}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    _run_cli()
