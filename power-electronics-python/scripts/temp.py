#!/usr/bin/env python3
"""
temp.py — 溫度量測：感測器換算、允差、比較法校正與不確定度、溫度曲線分析、暫態熱阻抗

子指令：
  convert   熱電偶（B E J K N R S T，NIST ITS-90 參考函數，含冷接點補償與塞貝克係數）、
            鉑電阻 Pt100／Pt1000（IEC 60751 Callendar–Van Dusen）、NTC（β 或 Steinhart–Hart）讀值 ↔ 溫度；
            並計算 IEC 60584-1／IEC 60751 允差等級
  shfit     NTC 三點以上擬合 Steinhart–Hart 係數
  cal       比較法校正：各點平均誤差、重複性、修正模型（offset／linear／quad／Pt100 之 CVD 係數）、
            GUM 不確定度（參考器、解析度、槽穩定度與均勻度、重複性、擬合殘差）、擴充不確定度、
            依允差等級或 MPE 判定 PASS／FAIL／UNDECIDED（ILAC-G8）
  curve     多通道溫度紀錄：資料品質（缺值、缺口、尖峰、斷線超範圍、凍結）、極值、升降溫率、
            到達設定值時間與超越量、穩定時刻、一階擬合（τ、T∞ 外插）、對環境溫升、
            成對溫差上限（如巨積混凝土核心－表面）、多點均勻度；可套用校正係數
  zth       加熱或冷卻曲線 → 暫態熱阻抗 Zth(t)，擬合 Foster 網路（Ri, τi），輸出可直接填入 igbt.py
  demo / selftest

依據：NIST ITS-90 熱電偶參考函數（NIST SRD 60；IEC 60584-1:2013 採相同參考函數）；IEC 60751:2008；
     JCGM 100:2008（GUM）；ILAC-G8:09/2019；JESD51-14（暫態冷卻法觀念）。
係數來源：thermocouples_reference（public domain）所轉錄之 NIST 係數，已以 NIST 表值驗證（selftest）。

用法範例：
  python temp.py convert --sensor K --value 4.096 --cj 25 --class 1
  python temp.py convert --sensor PT100 --value 138.51 --class A
  python temp.py cal --data cal.csv --sensor PT100 --model linear --u-ref 0.02 --res 0.01 --stab 0.01 --class A --save-coef ch1.json
  python temp.py curve --data log.csv --ambient ambient --pair core:surface:20 --cal core=ch1.json --plot curve.png
  python temp.py zth --data cooling.csv --col tj --power 120 --cooling --n 3 --plot zth.png
"""
from __future__ import annotations
import argparse
import csv
import json
import math
import os
import sys

TC_REF = {  # NIST ITS-90 參考函數 E(t)（mV，t 為 °C），係數依升冪 c0, c1, …；K 型附指數項 a0·exp(a1·(t−a2)²)
    "B": [
        (0.0, 630.615, [0.0, -0.00024650818346, 5.9040421171e-06, -1.3257931636e-09, 1.5668291901e-12, -1.694452924e-15, 6.2990347094e-19], None),
        (630.615, 1820.0, [-3.8938168621, 0.02857174747, -8.4885104785e-05, 1.5785280164e-07, -1.6835344864e-10, 1.1109794013e-13, -4.4515431033e-17, 9.8975640821e-21, -9.3791330289e-25], None),
    ],
    "E": [
        (-270.0, 0.0, [0.0, 0.058665508708, 4.5410977124e-05, -7.7998048686e-07, -2.5800160843e-08, -5.9452583057e-10, -9.3214058667e-12, -1.0287605534e-13, -8.0370123621e-16, -4.3979497391e-18, -1.6414776355e-20, -3.9673619516e-23, -5.5827328721e-26, -3.4657842013e-29], None),
        (0.0, 1000.0, [0.0, 0.05866550871, 4.5032275582e-05, 2.8908407212e-08, -3.3056896652e-10, 6.502440327e-13, -1.9197495504e-16, -1.2536600497e-18, 2.1489217569e-21, -1.4388041782e-24, 3.5960899481e-28], None),
    ],
    "J": [
        (-210.0, 760.0, [0.0, 0.050381187815, 3.047583693e-05, -8.568106572e-08, 1.3228195295e-10, -1.7052958337e-13, 2.0948090697e-16, -1.2538395336e-19, 1.5631725697e-23], None),
        (760.0, 1200.0, [296.45625681, -1.4976127786, 0.0031787103924, -3.1847686701e-06, 1.5720819004e-09, -3.0691369056e-13], None),
    ],
    "K": [
        (-270.0, 0.0, [0.0, 0.039450128025, 2.3622373598e-05, -3.2858906784e-07, -4.9904828777e-09, -6.7509059173e-11, -5.7410327428e-13, -3.1088872894e-15, -1.0451609365e-17, -1.9889266878e-20, -1.6322697486e-23], None),
        (0.0, 1372.0, [-0.017600413686, 0.038921204975, 1.8558770032e-05, -9.9457592874e-08, 3.1840945719e-10, -5.6072844889e-13, 5.6075059059e-16, -3.2020720003e-19, 9.7151147152e-23, -1.2104721275e-26], [0.1185976, -0.0001183432, 126.9686]),
    ],
    "N": [
        (-270.0, 0.0, [0.0, 0.026159105962, 1.0957484228e-05, -9.3841111554e-08, -4.6412039759e-11, -2.6303357716e-12, -2.2653438003e-14, -7.6089300791e-17, -9.3419667835e-20], None),
        (0.0, 1300.0, [0.0, 0.025929394601, 1.571014188e-05, 4.3825627237e-08, -2.5261169794e-10, 6.4311819339e-13, -1.0063471519e-15, 9.9745338992e-19, -6.0863245607e-22, 2.0849229339e-25, -3.0682196151e-29], None),
    ],
    "R": [
        (-50.0, 1064.18, [0.0, 0.00528961729765, 1.39166589782e-05, -2.38855693017e-08, 3.56916001063e-11, -4.62347666298e-14, 5.00777441034e-17, -3.73105886191e-20, 1.57716482367e-23, -2.81038625251e-27], None),
        (1064.18, 1664.5, [2.95157925316, -0.00252061251332, 1.59564501865e-05, -7.64085947576e-09, 2.05305291024e-12, -2.93359668173e-16], None),
        (1664.5, 1768.1, [152.232118209, -0.268819888545, 0.000171280280471, -3.45895706453e-08, -9.34633971046e-15], None),
    ],
    "S": [
        (-50.0, 1064.18, [0.0, 0.00540313308631, 1.2593428974e-05, -2.32477968689e-08, 3.22028823036e-11, -3.31465196389e-14, 2.55744251786e-17, -1.25068871393e-20, 2.71443176145e-24], None),
        (1064.18, 1664.5, [1.32900444085, 0.00334509311344, 6.54805192818e-06, -1.64856259209e-09, 1.29989605174e-14], None),
        (1664.5, 1768.1, [146.628232636, -0.258430516752, 0.000163693574641, -3.30439046987e-08, -9.43223690612e-15], None),
    ],
    "T": [
        (-270.0, 0.0, [0.0, 0.038748106364, 4.4194434347e-05, 1.1844323105e-07, 2.0032973554e-08, 9.0138019559e-10, 2.2651156593e-11, 3.6071154205e-13, 3.8493939883e-15, 2.8213521925e-17, 1.4251594779e-19, 4.8768662286e-22, 1.079553927e-24, 1.3945027062e-27, 7.9795153927e-31], None),
        (0.0, 400.0, [0.0, 0.038748106364, 3.329222788e-05, 2.0618243404e-07, -2.1882256846e-09, 1.0996880928e-11, -3.0815758772e-14, 4.547913529e-17, -2.7512901673e-20], None),
    ],
}



def _isnum(s):
    try:
        float(s)
        return True
    except (TypeError, ValueError):
        return False


# ============================================================================
# 1. 感測器換算
# ============================================================================
def tc_emf(tc, t):
    """熱電偶參考 EMF（mV），t：°C。"""
    for lo, hi, c, ex in TC_REF[tc]:
        if lo - 1e-9 <= t <= hi + 1e-9:
            e = sum(ci * t ** k for k, ci in enumerate(c))
            if ex:
                e += ex[0] * math.exp(ex[1] * (t - ex[2]) ** 2)
            return e
    raise ValueError(f"Type {tc} 參考函數範圍 {TC_REF[tc][0][0]}–{TC_REF[tc][-1][1]} °C，{t} °C 超出")


def tc_temp(tc, mv, t_cj=None):
    """由量測 EMF（mV）求溫度；t_cj 為冷接點溫度（°C），None 表示 EMF 已為 0 °C 參考。以二分法反解參考函數。"""
    e = mv + (tc_emf(tc, t_cj) if t_cj is not None else 0.0)
    lo, hi = TC_REF[tc][0][0], TC_REF[tc][-1][1]
    if tc == "B":
        lo = 250.0                     # B 型低溫段 EMF 非單調，限 250 °C 以上
    f_lo, f_hi = tc_emf(tc, lo) - e, tc_emf(tc, hi) - e
    if f_lo * f_hi > 0:
        raise ValueError(f"{mv} mV 超出 Type {tc} 範圍")
    for _ in range(80):
        mid = (lo + hi) / 2
        fm = tc_emf(tc, mid) - e
        if f_lo * fm <= 0:
            hi = mid
        else:
            lo, f_lo = mid, fm
    return (lo + hi) / 2


def tc_seebeck(tc, t, h=0.01):
    """塞貝克係數 µV/°C。"""
    return (tc_emf(tc, t + h) - tc_emf(tc, t - h)) / (2 * h) * 1e3


# IEC 60751 Callendar–Van Dusen（標準鉑電阻 α = 0.00385）
CVD_A, CVD_B, CVD_C = 3.9083e-3, -5.775e-7, -4.183e-12


def rtd_r(t, r0=100.0, A=CVD_A, B=CVD_B, C=CVD_C):
    r = r0 * (1 + A * t + B * t * t)
    if t < 0:
        r += r0 * C * (t - 100) * t ** 3
    return r


def rtd_t(r, r0=100.0, A=CVD_A, B=CVD_B, C=CVD_C):
    """t ≥ 0 用解析解；t < 0 以牛頓法。"""
    if r >= r0:
        return (-A + math.sqrt(A * A - 4 * B * (1 - r / r0))) / (2 * B)
    t = (r / r0 - 1) / A
    for _ in range(50):
        f = rtd_r(t, r0, A, B, C) - r
        d = (rtd_r(t + 1e-4, r0, A, B, C) - rtd_r(t - 1e-4, r0, A, B, C)) / 2e-4
        t -= f / d
        if abs(f) < 1e-10:
            break
    return t


def ntc_t(r, r25=10e3, beta=3950.0, sh=None):
    """NTC：有 Steinhart–Hart 係數 (a, b, c) 時優先，否則用 β 模型。回傳 °C。"""
    if sh:
        a, b, c = sh
        ln = math.log(r)
        return 1 / (a + b * ln + c * ln ** 3) - 273.15
    return 1 / (1 / 298.15 + math.log(r / r25) / beta) - 273.15


def steinhart_fit(points):
    """points：[(t °C, R Ω)] 三點以上，最小平方求 (a, b, c)。"""
    import numpy as np
    T = np.array([p[0] + 273.15 for p in points]); R = np.array([p[1] for p in points])
    L = np.log(R)
    M = np.column_stack([np.ones_like(L), L, L ** 3])
    a, b, c = np.linalg.lstsq(M, 1 / T, rcond=None)[0]
    return float(a), float(b), float(c)


def to_temp(sensor, raw, t_cj=None, r0=None, ntc=None):
    s = sensor.upper()
    if s in TC_REF:
        return tc_temp(s, raw, t_cj)
    if s in ("PT100", "PT1000", "PT500"):
        return rtd_t(raw, r0 or float(s[2:]))
    if s == "NTC":
        return ntc_t(raw, **(ntc or {}))
    if s in ("C", "DEGC", "°C"):
        return raw
    raise ValueError(f"未支援之感測器 {sensor}")


# ============================================================================
# 2. 允差等級
# ============================================================================
def tolerance(sensor, t, cls):
    """回傳 (允差 °C 或 None, 說明)。熱電偶依 IEC 60584-1；鉑電阻依 IEC 60751:2008（|t| 取絕對值）。"""
    s = sensor.upper(); c = str(cls).upper()
    if s in ("PT100", "PT1000", "PT500"):
        tab = {"AA": (0.1, 0.0017), "A": (0.15, 0.002), "B": (0.3, 0.005), "C": (0.6, 0.01)}
        if c not in tab:
            return None, "等級須為 AA／A／B／C"
        a, b = tab[c]
        return a + b * abs(t), f"IEC 60751 Class {c}：±({a} + {b}·|t|)；適用溫度範圍依線繞／薄膜元件而異"
    # IEC 60584-1：(固定值, 比例, 適用下限, 適用上限)
    TCT = {
        ("K", "1"): (1.5, 0.004, -40, 1000), ("K", "2"): (2.5, 0.0075, -40, 1200), ("K", "3"): (2.5, 0.015, -200, 40),
        ("N", "1"): (1.5, 0.004, -40, 1000), ("N", "2"): (2.5, 0.0075, -40, 1200), ("N", "3"): (2.5, 0.015, -200, 40),
        ("J", "1"): (1.5, 0.004, -40, 750), ("J", "2"): (2.5, 0.0075, -40, 750),
        ("T", "1"): (0.5, 0.004, -40, 350), ("T", "2"): (1.0, 0.0075, -40, 350), ("T", "3"): (1.0, 0.015, -200, 40),
        ("E", "1"): (1.5, 0.004, -40, 800), ("E", "2"): (2.5, 0.0075, -40, 900), ("E", "3"): (2.5, 0.015, -200, 40),
    }
    k = (s, c)
    if k not in TCT:
        return None, "熱電偶允差僅內建 K／N／J／T／E 之 Class 1／2／3"
    a, b, lo, hi = TCT[k]
    note = f"IEC 60584-1 Type {s} Class {c}：±{a} °C 或 ±{b}·|t|（取大者），適用 {lo}～{hi} °C"
    if not (lo <= t <= hi):
        note += f"；{t:g} °C 超出適用範圍"
    return max(a, b * abs(t)), note


# ============================================================================
# 3. 校正（比較法）
# ============================================================================
def calibrate(rows, model="linear", u_ref=0.0, k_ref=2.0, res=0.0, stab=0.0, unif=0.0, k=2.0,
              sensor=None, cls=None, mpe=None, t_cj=None):
    """
    rows：[{point, ref, dut}]；dut 可為 °C 或原始值（給 sensor 時換算）。
    model：offset（t = dut + c0）、linear（t = c0 + c1·dut）、quad、cvd（dut 為 Ω，擬合 R0、A、B）。
    不確定度（GUM）：u_A = s/√n；參考器 U_ref/k_ref；解析度 res/√12；穩定度與均勻度以矩形分布 /√3；擬合殘差。
    """
    import numpy as np
    pts = {}
    for r in rows:
        p = str(r.get("point") or r.get("set") or r["ref"])
        raw = float(r["dut"])
        d = to_temp(sensor, raw, t_cj) if (sensor and model != "cvd") else raw
        pts.setdefault(p, {"ref": [], "dut": [], "raw": []})
        pts[p]["ref"].append(float(r["ref"])); pts[p]["dut"].append(d); pts[p]["raw"].append(raw)
    P = []
    for name, v in pts.items():
        n = len(v["ref"])
        ref = float(np.mean(v["ref"])); dut = float(np.mean(v["dut"]))
        err = np.array(v["dut"]) - np.array(v["ref"])
        s = float(np.std(err, ddof=1)) if n > 1 else 0.0
        P.append({"point": name, "n": n, "ref": ref, "dut": dut, "error": dut - ref, "s": s, "uA": s / math.sqrt(n) if n > 1 else 0.0})
    P.sort(key=lambda x: x["ref"])
    x = np.array([p["dut"] for p in P]); y = np.array([p["ref"] for p in P])
    coef = None
    if model == "offset":
        c0 = float(np.mean(y - x)); coef = {"c0": c0}
        pred = x + c0
    elif model == "linear":
        if len(P) < 2:
            raise ValueError("linear 至少 2 個校正點")
        c1, c0 = np.polyfit(x, y, 1); coef = {"c0": float(c0), "c1": float(c1)}
        pred = c0 + c1 * x
    elif model == "quad":
        if len(P) < 3:
            raise ValueError("quad 至少 3 個校正點")
        c2, c1, c0 = np.polyfit(x, y, 2); coef = {"c0": float(c0), "c1": float(c1), "c2": float(c2)}
        pred = c0 + c1 * x + c2 * x * x
    elif model == "cvd":
        # R = R0(1 + A·t + B·t²)，t ≥ 0；以參考溫度 t 與量得電阻 R（Ω）線性最小平方求 R0、R0·A、R0·B
        if len(P) < 3:
            raise ValueError("cvd 至少 3 個校正點（t ≥ 0 °C）")
        R = np.array([np.mean(pts[p["point"]]["raw"]) for p in P])
        M = np.column_stack([np.ones_like(y), y, y * y])
        r0, r0a, r0b = np.linalg.lstsq(M, R, rcond=None)[0]
        coef = {"R0": float(r0), "A": float(r0a / r0), "B": float(r0b / r0)}
        pred = np.array([rtd_t(Ri, coef["R0"], coef["A"], coef["B"]) for Ri in R])
        for p, ti in zip(P, pred):
            p["dut"] = float(rtd_t(float(np.mean(pts[p["point"]]["raw"]))))   # 標準曲線換算值
            p["error"] = p["dut"] - p["ref"]
    resid = y - pred
    dof = max(len(P) - len(coef), 1)
    u_fit = float(math.sqrt(np.sum(resid ** 2) / dof)) if len(P) > len(coef) else 0.0
    budget = {"u_ref": u_ref / k_ref, "u_res": res / math.sqrt(12), "u_stab": stab / math.sqrt(3),
              "u_unif": unif / math.sqrt(3), "u_fit": u_fit}
    for p, rr in zip(P, resid):
        p["residual"] = float(rr)
        uc = math.sqrt(p["uA"] ** 2 + sum(v * v for v in budget.values()))
        p["uc"] = uc; p["U"] = k * uc
        lim = None
        if mpe is not None:
            lim = mpe
        elif sensor and cls:
            lim, _ = tolerance(sensor, p["ref"], cls)
        p["limit"] = lim
        if lim is not None:
            e = abs(p["error"])
            p["conform"] = "PASS" if e + p["U"] <= lim else ("FAIL" if e - p["U"] > lim else "UNDECIDED")
    return {"points": P, "model": model, "coef": coef, "budget": budget, "k": k}


def cal_report(C):
    b = C["budget"]
    out = [f"校正模型：{C['model']}；係數：" + "、".join(f"{k}={v:.6g}" for k, v in C["coef"].items()),
           "不確定度分量（標準，°C）：" + "、".join(f"{k} {v:.4f}" for k, v in b.items()) + f"；涵蓋因子 k = {C['k']}",
           "",
           f"{'點':<8}{'n':>3}{'參考 °C':>10}{'待校 °C':>10}{'誤差':>8}{'s':>7}{'殘差':>8}{'U(k)':>8}{'允差':>7}{'判定':>10}"]
    for p in C["points"]:
        out.append(f"{p['point']:<8}{p['n']:>3}{p['ref']:>10.3f}{p['dut']:>10.3f}{p['error']:>+8.3f}{p['s']:>7.3f}"
                   f"{p['residual']:>+8.3f}{p['U']:>8.3f}{'' if p['limit'] is None else format(p['limit'], '.2f'):>7}{p.get('conform', ''):>10}")
    if C["model"] in ("offset", "linear", "quad"):
        out.append("\n修正式：t_corr = " + {"offset": "t + c0", "linear": "c0 + c1·t", "quad": "c0 + c1·t + c2·t²"}[C["model"]]
                   + "（t 為待校感測器讀值 °C）；可存成 JSON 以 curve --cal 套用")
    out.append("判定：|誤差| + U ≤ 允差 為 PASS；|誤差| − U > 允差 為 FAIL；其間為 UNDECIDED（ILAC-G8 不確定度共用區）")
    return "\n".join(out)


def apply_cal(t, coef):
    if "c2" in coef:
        return coef["c0"] + coef["c1"] * t + coef["c2"] * t * t
    if "c1" in coef:
        return coef["c0"] + coef["c1"] * t
    return t + coef.get("c0", 0.0)


# ============================================================================
# 4. 溫度曲線分析
# ============================================================================
def load_log(path, tcol=None, tunit="s"):
    """讀多通道溫度紀錄：時間欄可為秒／分／時數值，或日期時間字串（YYYY-MM-DD HH:MM:SS 等）。回傳 (t 秒, {ch: array})。"""
    import numpy as np
    from datetime import datetime
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rd = csv.reader(fh)
        rows = [r for r in rd if any(c.strip() for c in r)]
    if len(rows) < 3:
        raise ValueError(f"{path}：資料不足（需標題列與至少 2 筆紀錄）")
    head = [h.strip() for h in rows[0]]
    if all(_isnum(h) for h in head if h):
        raise ValueError(f"{path}：第一列須為欄位名稱（如 t_h, ambient, core …）")
    data = rows[1:]
    ti = head.index(tcol) if tcol else next((i for i, h in enumerate(head) if h.lower() in ("t", "time", "t_s", "t_min", "t_h", "datetime", "timestamp", "時間")), 0)
    tname = head[ti].lower()
    if tname == "t_min":
        tunit = "min"
    elif tname == "t_h":
        tunit = "h"
    scale = {"s": 1, "min": 60, "h": 3600}[tunit]
    tt = []
    for r in data:
        v = r[ti].strip()
        try:
            tt.append(float(v) * scale)
        except ValueError:
            for fmt in ("%Y-%m-%d %H:%M:%S", "%Y/%m/%d %H:%M:%S", "%Y-%m-%dT%H:%M:%S", "%Y-%m-%d %H:%M", "%Y/%m/%d %H:%M"):
                try:
                    tt.append(datetime.strptime(v, fmt).timestamp()); break
                except ValueError:
                    continue
            else:
                raise ValueError(f"無法解析時間：{v}")
    t = np.array(tt); t = t - t[0]
    ch = {}
    for i, h in enumerate(head):
        if i == ti:
            continue
        vals = []
        for r in data:
            try:
                vals.append(float(r[i]))
            except (ValueError, IndexError):
                vals.append(float("nan"))
        ch[h] = np.array(vals)
    return t, ch


def quality(t, x, open_hi=1300.0, open_lo=-200.0, spike_c=None, flat_n=30):
    """資料品質：缺值、時間缺口、尖峰、斷線（超範圍）、凍結（長時間完全不變而其他時段有變化）。"""
    import numpy as np
    q = {"nan": int(np.isnan(x).sum())}
    dt = np.diff(t); md = float(np.median(dt)) if len(dt) else 0
    q["gaps"] = int((dt > 3 * md).sum()) if md > 0 else 0
    q["open_or_range"] = int(((x > open_hi) | (x < open_lo)).sum())
    y = np.where(np.isnan(x), np.nanmedian(x), x)
    from scipy.ndimage import median_filter
    med = median_filter(y, size=11, mode="nearest")
    dev = np.abs(y - med)
    mad = float(np.median(dev)) or 0.05
    thr = spike_c if spike_c else max(8 * 1.4826 * mad, 2.0)
    q["spikes"] = int((dev > thr).sum())
    run = best = 0
    for d in np.diff(y):
        run = run + 1 if d == 0 else 0
        best = max(best, run)
    q["max_flat_run"] = best
    q["flat"] = bool(best >= flat_n and float(np.ptp(y)) > 1.0)
    return q, med


def first_order_fit(t, x):
    """T(t) = T∞ − (T∞ − T0)·e^(−t/τ)；以 scipy 擬合，失敗回傳 None。"""
    import numpy as np
    from scipy.optimize import curve_fit
    m = ~np.isnan(x)
    t, x = t[m], x[m]
    if len(t) < 6 or np.ptp(x) < 0.5:
        return None
    f = lambda tt, Tinf, T0, tau: Tinf - (Tinf - T0) * np.exp(-tt / tau)
    p0 = [x[-1] + (x[-1] - x[len(x) // 2]), x[0], max((t[-1] - t[0]) / 3, 1)]
    try:
        p, _ = curve_fit(f, t - t[0], x, p0=p0, maxfev=20000)
        r = x - f(t - t[0], *p)
        return {"T_inf": float(p[0]), "T0": float(p[1]), "tau_s": float(abs(p[2])), "rmse": float(np.sqrt(np.mean(r * r)))}
    except Exception:
        return None


def analyze_curve(t, ch, setpoint=None, band=1.0, stable_c=0.5, window_s=1800.0, ambient=None, pairs=(),
                  max_rate=None, cal=None, quality_on=True):
    """
    每通道：min／max／平均／終值、最大升降溫率（°C/min，平滑後）、到達設定值 ±band 之時間、
    超越量、穩定時間（之後任一 window_s 視窗內變化 ≤ stable_c）、一階擬合（τ、T∞）、對環境溫升。
    跨通道：成對溫差上限（如核心－表面）、均勻度（同時刻最大－最小）。
    """
    import numpy as np
    res, fs = {}, []
    if cal:
        for k_, coef in cal.items():
            if k_ in ch:
                ch[k_] = apply_cal(ch[k_], coef)
    amb = ch.get(ambient) if ambient else None
    dtm = float(np.median(np.diff(t)))
    filt = {}
    for name, x in ch.items():
        r = {}
        if quality_on:
            q, med = quality(t, x)
            r["quality"] = q
            if q["nan"] or q["gaps"]:
                fs.append(("WARN", name, f"缺值 {q['nan']} 筆、時間缺口 {q['gaps']} 處"))
            if q["open_or_range"]:
                fs.append(("FAIL", name, f"{q['open_or_range']} 筆超出感測範圍（熱電偶斷線或接線錯誤之典型值）；該通道統計與擬合不具意義"))
            if q["spikes"]:
                fs.append(("WARN", name, f"{q['spikes']} 個尖峰（雜訊耦合、接點鬆動、記錄器多工切換）；分析時以中值濾波排除"))
            if q["flat"] and not q["open_or_range"]:
                fs.append(("WARN", name, f"連續 {q['max_flat_run']} 筆數值完全不變（感測器凍結、通道停用或記錄器重複上一筆）"))
            y = med
        else:
            y = np.where(np.isnan(x), np.nanmedian(x), x)
        filt[name] = y
        r.update({"min": float(np.min(y)), "max": float(np.max(y)), "mean": float(np.mean(y)), "final": float(y[-1])})
        n = max(int(60 / dtm), 1) if dtm > 0 else 1
        if len(y) > n + 1:
            rate = (y[n:] - y[:-n]) / ((t[n:] - t[:-n]) / 60)
            r["max_rise_c_per_min"] = float(np.max(rate)); r["max_fall_c_per_min"] = float(np.min(rate))
            if max_rate and np.max(np.abs(rate)) > max_rate:
                fs.append(("FAIL", name, f"升降溫率 {np.max(np.abs(rate)):.2f} °C/min 超過限值 {max_rate:g}"))
        if setpoint is not None:
            inb = np.where(np.abs(y - setpoint) <= band)[0]
            r["t_reach_s"] = float(t[inb[0]]) if len(inb) else None
            up = y[0] < setpoint
            r["overshoot_c"] = float((np.max(y) - setpoint) if up else (setpoint - np.min(y)))
            if r["t_reach_s"] is None:
                fs.append(("WARN", name, f"未到達設定值 {setpoint:g} ±{band:g} °C（終值 {y[-1]:.2f}）"))
        # 穩定時間：最早時刻 ts，使 ts 之後每個 window 內 ptp ≤ stable_c
        w = max(int(window_s / dtm), 2) if dtm > 0 else 2
        ts = None
        if len(y) > w:
            from scipy.ndimage import maximum_filter1d, minimum_filter1d
            o = w // 2           # 視窗 [i, i+w)：以 origin 對齊左端
            mx = maximum_filter1d(y, w, origin=-o, mode="nearest")[:len(y) - w]
            mn = minimum_filter1d(y, w, origin=-o, mode="nearest")[:len(y) - w]
            ok = (mx - mn) <= stable_c
            bad = np.where(~ok)[0]
            if len(bad) == 0:
                ts = 0.0
            elif bad[-1] + 1 < len(ok):
                ts = float(t[bad[-1] + 1])
        r["t_stable_s"] = ts
        fit = first_order_fit(t, y)
        r["fit"] = fit
        if ts is None and fit:
            fs.append(("INFO", name, f"未達穩定（{window_s/60:g} min 內變化 ≤ {stable_c} °C）；一階外插終值 {fit['T_inf']:.2f} °C、τ ≈ {fit['tau_s']/60:.1f} min"))
        if amb is not None and name != ambient:
            r["rise_over_ambient_final"] = float(y[-1] - amb[-1])
        res[name] = r
    for spec in pairs:
        a, b, lim = spec
        if a in filt and b in filt:
            d = filt[a] - filt[b]          # 以濾除尖峰後之序列計算，避免單點尖峰誤判
            k = int(np.nanargmax(np.abs(d)))
            res.setdefault("_pairs", []).append({"pair": f"{a}-{b}", "max_abs_c": float(abs(d[k])), "t_s": float(t[k]), "limit": lim})
            if lim is not None and abs(d[k]) > lim:
                over = t[np.abs(d) > lim]
                fs.append(("FAIL", f"{a}-{b}", f"溫差最大 {abs(d[k]):.1f} °C（t = {t[k]/3600:.2f} h）超過 {lim:g} °C，超限累計 {len(over)*dtm/3600:.2f} h"))
    names = [k for k in ch if k != ambient]
    if len(names) >= 3 and all(n_ in res for n_ in names):
        bad = {n_ for n_ in names if res[n_].get("quality", {}).get("open_or_range")}
        names = [n_ for n_ in names if n_ not in bad]     # 斷線通道不納入均勻度
        M = np.vstack([filt[k] for k in names])
        spread = np.nanmax(M, axis=0) - np.nanmin(M, axis=0)
        res["_uniformity"] = {"final_spread_c": float(spread[-1]), "max_spread_c": float(np.nanmax(spread)),
                              "hottest_final": names[int(np.nanargmax(M[:, -1]))], "coldest_final": names[int(np.nanargmin(M[:, -1]))]}
    return res, fs


def plot_curve(t, ch, res, path, setpoint=None, pairs=(), tunit="h"):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    div = {"s": 1, "min": 60, "h": 3600}[tunit]
    import numpy as np
    rows = 2 if pairs else 1
    fig, ax = plt.subplots(rows, 1, figsize=(11, 3.6 * rows), sharex=True)
    ax = ax if rows > 1 else [ax]
    clean = {}
    for k, x in ch.items():
        y = np.where((x > 1300) | (x < -200), np.nan, x)          # 斷線值不畫，避免壓縮刻度
        _, med = quality(t, y)
        clean[k] = np.where(np.isnan(y), np.nan, med)
    for k, y in clean.items():
        bad = res.get(k, {}).get("quality", {}).get("open_or_range")
        ax[0].plot(t / div, y, lw=1, label=k + (" (open: masked)" if bad else ""))
        f = res.get(k, {}).get("fit")
        if f and res[k].get("t_stable_s") is None:
            ax[0].axhline(f["T_inf"], lw=.6, ls=":", color=ax[0].lines[-1].get_color())
    if setpoint is not None:
        ax[0].axhline(setpoint, color="k", lw=.8, ls="--")
    ax[0].set_ylabel("°C"); ax[0].grid(alpha=.25); ax[0].legend(frameon=False, fontsize=8, ncol=4)
    ax[0].set_title("Temperature log (median-filtered; dotted: first-order extrapolated final)", fontsize=10)
    if pairs:
        for a, b, lim in pairs:
            if a in clean and b in clean:
                ax[1].plot(t / div, clean[a] - clean[b], lw=1.2, label=f"{a} − {b}")
                if lim is not None:
                    ax[1].axhline(lim, color="#d9480f", ls="--", lw=.8)
        ax[1].set_ylabel("ΔT [°C]"); ax[1].grid(alpha=.25); ax[1].legend(frameon=False, fontsize=8)
    ax[-1].set_xlabel(f"t [{tunit}]")
    fig.tight_layout(); fig.savefig(path, dpi=130); plt.close(fig)


# ============================================================================
# 5. 暫態熱阻抗 Zth（Foster 網路擬合）
# ============================================================================
def zth_fit(t, T, power_w, n=3, cooling=False):
    """
    加熱曲線：Zth(t) = (T(t) − T(0)) / P；冷卻曲線：Zth(t) = (T(0) − T(t)) / P（JESD51-14 冷卻法觀念）。
    擬合 Zth(t) = Σ Ri·(1 − e^(−t/τi))，於對數時間軸重取樣，回傳 [(Ri, τi)] 與 Rth = ΣRi。
    """
    import numpy as np
    from scipy.optimize import least_squares
    t = np.asarray(t, float); T = np.asarray(T, float)
    z = ((T[0] - T) if cooling else (T - T[0])) / power_w
    m = t > 0
    tl = np.logspace(np.log10(t[m][0]), np.log10(t[-1]), 120)
    zl = np.interp(tl, t, z)
    taus0 = np.logspace(np.log10(tl[0] * 3), np.log10(tl[-1] / 3), n)

    def model(p, tt):
        R = np.exp(p[:n]); tau = np.exp(p[n:])
        return np.sum(R[:, None] * (1 - np.exp(-tt[None, :] / tau[:, None])), axis=0)
    p0 = np.concatenate([np.log(np.full(n, max(zl[-1], 1e-6) / n)), np.log(taus0)])
    sol = least_squares(lambda p: (model(p, tl) - zl) / max(zl[-1], 1e-9), p0)
    R = np.exp(sol.x[:n]); tau = np.exp(sol.x[n:])
    order = np.argsort(tau)
    pairs = [(float(R[i]), float(tau[i])) for i in order]
    rmse = float(np.sqrt(np.mean((model(sol.x, tl) - zl) ** 2)))
    return {"foster": pairs, "rth": float(R.sum()), "rmse_k_per_w": rmse, "z_end": float(z[-1]),
            "settled": bool(abs(z[-1] - R.sum()) / R.sum() < 0.02)}


# ============================================================================
# demo 資料
# ============================================================================
def demo_files(d):
    import numpy as np
    os.makedirs(d, exist_ok=True)
    rng = np.random.default_rng(7)
    # 校正：Pt100 待校，以標準溫度計比較；誤差 = 0.12 + 0.0012·t，各點重複 3 次
    with open(os.path.join(d, "cal.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["point", "ref", "dut"])
        for sp in (0, 50, 100, 150, 200):
            for _ in range(3):
                ref = sp + rng.normal(0, 0.01)
                t_d = ref + 0.12 + 0.0012 * ref + rng.normal(0, 0.015)
                w.writerow([f"{sp}C", f"{ref:.3f}", f"{rtd_r(t_d):.4f}"])
    # 溫度紀錄：巨積混凝土核心／表面／環境，24 h、10 min 一筆；含尖峰、凍結、斷線
    t = np.arange(0, 72 * 3600 + 1, 600.0)
    amb = 24 + 4 * np.sin(2 * np.pi * (t / 3600 - 9) / 24)
    core = 28 + 38 * (1 - np.exp(-t / (20 * 3600))) * np.exp(-t / (120 * 3600))
    surf = amb + 0.30 * (core - amb)
    mid = 0.5 * (core + surf) + rng.normal(0, 0.05, t.size)
    core += rng.normal(0, 0.05, t.size); surf += rng.normal(0, 0.05, t.size)
    surf[200] += 9.0
    mid[300:340] = mid[300]
    tc4 = core.copy(); tc4[380:] = 1372.0
    with open(os.path.join(d, "log.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["t_h", "ambient", "core", "mid", "surface", "tc4"])
        for row in zip(t / 3600, amb, core, mid, surf, tc4):
            w.writerow([f"{row[0]:.4f}"] + [f"{v:.2f}" for v in row[1:]])
    # 冷卻曲線：P = 120 W，Foster 三階 R = 0.05/0.12/0.18 K/W、τ = 0.02/0.4/8 s
    tt = np.concatenate([[0], np.logspace(-4, 2, 300)])
    Rf, tf = np.array([0.05, 0.12, 0.18]), np.array([0.02, 0.4, 8.0])
    Tc = 25 + 120 * np.sum(Rf[:, None] * np.exp(-tt[None, :] / tf[:, None]), axis=0) + rng.normal(0, 0.01, tt.size)
    with open(os.path.join(d, "cooling.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["t", "tj"])
        for a, b in zip(tt, Tc):
            w.writerow([f"{a:.6g}", f"{b:.4f}"])
    return d


# ============================================================================
# 自我測試
# ============================================================================
def selftest():
    import tempfile
    import numpy as np
    ok = True

    def chk(n, c):
        nonlocal ok
        ok &= bool(c)
        print(f"[{'PASS' if c else 'FAIL'}] {n}")
    for (tc, T, e) in (("K", 100, 4.096), ("K", 1000, 41.276), ("K", -100, -3.554), ("J", 500, 27.393), ("T", 100, 4.279),
                       ("E", 100, 6.319), ("N", 100, 2.774), ("S", 1000, 9.587), ("R", 1000, 10.506), ("B", 1000, 4.834)):
        chk(f"Type {tc} {T} °C → {e} mV（NIST 表值）", abs(tc_emf(tc, T) - e) < 0.0015)
    chk("Type K 反解：4.096 mV → 100.0 °C", abs(tc_temp("K", 4.096) - 100) < 0.03)
    chk("冷接點補償：Type K 量得 3.096 mV、冷接點 25 °C → 約 100 °C",
        abs(tc_temp("K", tc_emf("K", 100) - tc_emf("K", 25), 25) - 100) < 1e-6)
    chk("Pt100：100 °C → 138.5055 Ω", abs(rtd_r(100) - 138.5055) < 1e-3)
    chk("Pt100：−100 °C → 60.2558 Ω（含 C 項）", abs(rtd_r(-100) - 60.2558) < 1e-3)
    chk("Pt100 反解：138.5055 Ω → 100 °C、60.2558 Ω → −100 °C", abs(rtd_t(138.5055) - 100) < 1e-3 and abs(rtd_t(60.2558) + 100) < 1e-3)
    chk("NTC β 模型：R25 → 25 °C", abs(ntc_t(10e3) - 25) < 1e-9)
    sh = steinhart_fit([(0, 32650), (25, 10000), (85, 1070)])
    chk("Steinhart–Hart 三點擬合重現 25 °C", abs(ntc_t(10000, sh=sh) - 25) < 0.01)
    chk("允差：Pt100 Class A 100 °C = ±0.35 °C", abs(tolerance("PT100", 100, "A")[0] - 0.35) < 1e-9)
    chk("允差：Type K Class 1 500 °C = ±2.0 °C；100 °C = ±1.5 °C",
        abs(tolerance("K", 500, "1")[0] - 2.0) < 1e-9 and abs(tolerance("K", 100, "1")[0] - 1.5) < 1e-9)
    d = demo_files(os.path.join(tempfile.mkdtemp(), "t"))
    rows = list(csv.DictReader(open(os.path.join(d, "cal.csv"))))
    C = calibrate(rows, "linear", u_ref=0.02, res=0.01, stab=0.01, sensor="PT100", cls="A")
    c0, c1 = C["coef"]["c0"], C["coef"]["c1"]
    chk(f"校正：線性修正還原誤差模型（c0 ≈ −0.12、c1 ≈ 1/1.0012；得 {c0:.3f}、{c1:.5f}）", abs(c0 + 0.12) < 0.03 and abs(c1 - 1 / 1.0012) < 3e-4)
    chk("校正：200 °C 點誤差約 +0.36 °C，Class A 允差 0.55 °C → PASS", next(p for p in C["points"] if p["point"] == "200C")["conform"] == "PASS")
    Cv = calibrate(rows, "cvd")
    chk(f"CVD 擬合 R0 ≈ 100.047 Ω（得 {Cv['coef']['R0']:.3f}）", abs(Cv["coef"]["R0"] - rtd_r(0.12)) < 0.02)
    t, ch = load_log(os.path.join(d, "log.csv"))
    res, fs = analyze_curve(t, ch, ambient="ambient", pairs=[("core", "surface", 20.0)])
    chk("曲線：偵測 tc4 斷線（1372 °C）", any(a == "FAIL" and b == "tc4" for a, b, c in fs))
    chk("曲線：偵測 surface 尖峰", any(b == "surface" and "尖峰" in c for a, b, c in fs))
    chk("曲線：偵測 mid 凍結", any(b == "mid" and "不變" in c for a, b, c in fs))
    chk(f"曲線：核心－表面溫差最大 {res['_pairs'][0]['max_abs_c']:.1f} °C > 20 °C → FAIL", any(a == "FAIL" and b == "core-surface" for a, b, c in fs))
    tt = np.linspace(0, 20000, 401); x = 80 - 55 * np.exp(-tt / 3000)
    f = first_order_fit(tt, x)
    chk(f"一階擬合：τ = 3000 s、T∞ = 80 °C（得 {f['tau_s']:.0f}、{f['T_inf']:.2f}）", abs(f["tau_s"] - 3000) < 5 and abs(f["T_inf"] - 80) < 0.05)
    tz, ch2 = load_log(os.path.join(d, "cooling.csv"))
    Z = zth_fit(tz, ch2["tj"], 120.0, 3, cooling=True)
    chk(f"Zth：Foster 三階 Rth = 0.35 K/W（得 {Z['rth']:.3f}）", abs(Z["rth"] - 0.35) < 0.01)
    print("自我測試：" + ("全部通過" if ok else "有失敗項目"))
    return ok


# ============================================================================
# CLI
# ============================================================================
def main():
    ap = argparse.ArgumentParser(description="溫度感測器換算、校正與溫度曲線分析")
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("convert", help="感測器讀值 ↔ 溫度")
    c.add_argument("--sensor", required=True, help="K J T E N R S B／PT100 PT1000／NTC")
    c.add_argument("--value", type=float, help="讀值：熱電偶 mV、RTD／NTC Ω"); c.add_argument("--t", type=float, help="溫度 °C（反向計算讀值）")
    c.add_argument("--cj", type=float, help="熱電偶冷接點溫度 °C"); c.add_argument("--r0", type=float)
    c.add_argument("--r25", type=float, default=10e3); c.add_argument("--beta", type=float, default=3950.0)
    c.add_argument("--sh", help="Steinhart–Hart a,b,c")
    c.add_argument("--class", dest="cls", help="允差等級：RTD AA/A/B/C；熱電偶 1/2/3")
    s = sub.add_parser("shfit", help="NTC 三點以上擬合 Steinhart–Hart"); s.add_argument("--points", nargs="+", required=True, help="t:R，例 0:32650 25:10000 85:1070")
    k = sub.add_parser("cal", help="比較法校正")
    k.add_argument("--data", required=True, help="CSV：point, ref, dut")
    k.add_argument("--model", choices=["offset", "linear", "quad", "cvd"], default="linear")
    k.add_argument("--sensor", help="dut 為原始值時之感測器（Pt100 Ω、K mV …）"); k.add_argument("--cj", type=float)
    k.add_argument("--class", dest="cls"); k.add_argument("--mpe", type=float, help="最大容許誤差 °C（取代等級允差）")
    k.add_argument("--u-ref", type=float, default=0.0, help="參考溫度計擴充不確定度 U（證書值）")
    k.add_argument("--k-ref", type=float, default=2.0); k.add_argument("--res", type=float, default=0.0, help="待校解析度 °C")
    k.add_argument("--stab", type=float, default=0.0, help="恆溫槽穩定度（半寬）°C"); k.add_argument("--unif", type=float, default=0.0, help="恆溫槽均勻度（半寬）°C")
    k.add_argument("--k", type=float, default=2.0); k.add_argument("--json"); k.add_argument("--save-coef", help="另存修正係數 JSON（通道名=檔名主檔名）")
    v = sub.add_parser("curve", help="多通道溫度曲線分析")
    v.add_argument("--data", required=True); v.add_argument("--tcol"); v.add_argument("--tunit", choices=["s", "min", "h"], default="s")
    v.add_argument("--setpoint", type=float); v.add_argument("--band", type=float, default=1.0)
    v.add_argument("--stable-c", type=float, default=0.5); v.add_argument("--window-min", type=float, default=30.0)
    v.add_argument("--ambient"); v.add_argument("--pair", action="append", default=[], help="A:B:限值，例 core:surface:20")
    v.add_argument("--max-rate", type=float, help="升降溫率限值 °C/min")
    v.add_argument("--cal", action="append", default=[], help="通道=係數 JSON（cal --save-coef 產生）")
    v.add_argument("--plot"); v.add_argument("--plot-unit", choices=["s", "min", "h"], default="h"); v.add_argument("--json")
    z = sub.add_parser("zth", help="加熱／冷卻曲線擬合 Foster 熱網路")
    z.add_argument("--data", required=True); z.add_argument("--col", required=True); z.add_argument("--power", type=float, required=True)
    z.add_argument("--n", type=int, default=3); z.add_argument("--cooling", action="store_true"); z.add_argument("--plot")
    dm = sub.add_parser("demo"); dm.add_argument("--dir", default="temp_demo")
    sub.add_parser("selftest")
    A = ap.parse_args()

    if A.cmd == "selftest":
        sys.exit(0 if selftest() else 1)
    if A.cmd == "convert":
        sname = A.sensor.upper()
        if A.t is not None:
            if sname in TC_REF:
                e = tc_emf(sname, A.t) - (tc_emf(sname, A.cj) if A.cj is not None else 0)
                print(f"Type {sname} {A.t:g} °C → {e:.4f} mV" + (f"（冷接點 {A.cj:g} °C）" if A.cj is not None else "（0 °C 參考）")
                      + f"；塞貝克係數 {tc_seebeck(sname, A.t):.2f} µV/°C")
            elif sname.startswith("PT"):
                r0 = A.r0 or float(sname[2:])
                print(f"{sname} {A.t:g} °C → {rtd_r(A.t, r0):.4f} Ω；靈敏度 {(rtd_r(A.t+0.5, r0)-rtd_r(A.t-0.5, r0)):.4f} Ω/°C")
            tt = A.t
        else:
            sh = [float(x) for x in A.sh.split(",")] if A.sh else None
            tt = to_temp(sname, A.value, A.cj, A.r0, {"r25": A.r25, "beta": A.beta, "sh": sh})
            print(f"{sname} 讀值 {A.value:g} → {tt:.3f} °C")
        if A.cls:
            tol, note = tolerance(sname, tt, A.cls)
            print(f"允差：±{tol:.3f} °C（{note}）" if tol is not None else note)
        return
    if A.cmd == "shfit":
        pts = [(float(p.split(":")[0]), float(p.split(":")[1])) for p in A.points]
        a, b, cc = steinhart_fit(pts)
        print(f"Steinhart–Hart：a = {a:.6e}、b = {b:.6e}、c = {cc:.6e}")
        for tp, R in pts:
            print(f"  {R:g} Ω → {ntc_t(R, sh=(a, b, cc)):.3f} °C（給定 {tp:g}）")
        return
    if A.cmd == "cal":
        rows = list(csv.DictReader(open(A.data, encoding="utf-8-sig")))
        C = calibrate(rows, A.model, A.u_ref, A.k_ref, A.res, A.stab, A.unif, A.k, A.sensor, A.cls, A.mpe, A.cj)
        print(cal_report(C))
        if A.json:
            json.dump(C, open(A.json, "w", encoding="utf-8"), ensure_ascii=False, indent=2)
        if A.save_coef:
            json.dump(C["coef"], open(A.save_coef, "w"), indent=2)
        return
    if A.cmd == "curve":
        t, ch = load_log(A.data, A.tcol, A.tunit)
        cal = {}
        for s_ in A.cal:
            name, path = s_.split("=", 1)
            cal[name] = json.load(open(path))
        pairs = [(p.split(":")[0], p.split(":")[1], float(p.split(":")[2]) if len(p.split(":")) > 2 else None) for p in A.pair]
        res, fs = analyze_curve(t, ch, A.setpoint, A.band, A.stable_c, A.window_min * 60, A.ambient, pairs, A.max_rate, cal)
        print(f"{'通道':<10}{'最低':>8}{'最高':>8}{'終值':>8}{'最大升溫':>10}{'最大降溫':>10}{'穩定時刻h':>10}{'τ h':>7}{'T∞':>8}")
        for k_, r in res.items():
            if k_.startswith("_"):
                continue
            f = r.get("fit") or {}
            ts = r.get("t_stable_s")
            print(f"{k_:<10}{r['min']:>8.2f}{r['max']:>8.2f}{r['final']:>8.2f}{r.get('max_rise_c_per_min', 0):>10.3f}"
                  f"{r.get('max_fall_c_per_min', 0):>10.3f}{'' if ts is None else format(ts/3600, '.2f'):>10}"
                  f"{'' if not f else format(f['tau_s']/3600, '.1f'):>7}{'' if not f else format(f['T_inf'], '.2f'):>8}")
        for p in res.get("_pairs", []):
            print(f"溫差 {p['pair']}：最大 {p['max_abs_c']:.2f} °C（t = {p['t_s']/3600:.2f} h）" + (f"，限值 {p['limit']:g}" if p['limit'] else ""))
        if "_uniformity" in res:
            u = res["_uniformity"]
            print(f"均勻度：終了時最大溫差 {u['final_spread_c']:.2f} °C（最熱 {u['hottest_final']}、最冷 {u['coldest_final']}）；全程最大 {u['max_spread_c']:.2f} °C")
        for lv, name, msg in fs:
            print(f"[{lv:<4}] {name}：{msg}")
        if A.plot:
            plot_curve(t, ch, res, A.plot, A.setpoint, pairs, A.plot_unit)
        if A.json:
            json.dump({"results": res, "findings": fs}, open(A.json, "w", encoding="utf-8"), ensure_ascii=False, indent=2, default=float)
        return
    if A.cmd == "zth":
        t, ch = load_log(A.data)
        Z = zth_fit(t, ch[A.col], A.power, A.n, A.cooling)
        print(f"Rth = {Z['rth']:.4f} K/W；擬合 RMSE {Z['rmse_k_per_w']*1e3:.2f} mK/W；"
              + ("曲線已達穩態" if Z["settled"] else "曲線末端未達穩態，Rth 為外插值"))
        print("Foster 網路（Ri K/W, τi s）：" + "、".join(f"({r:.4f}, {tau:.4g})" for r, tau in Z["foster"]))
        print('igbt.py 設定可直接填入："zth": [' + ", ".join(f"[{r:.4f}, {tau:.4g}]" for r, tau in Z["foster"]) + "]")
        if A.plot:
            import numpy as np
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
            T = ch[A.col]
            z = ((T[0] - T) if A.cooling else (T - T[0])) / A.power
            m = t > 0
            fig, ax = plt.subplots(figsize=(6.4, 3.6))
            ax.semilogx(t[m], z[m], ".", ms=3, color="#9aa5b8", label="measured")
            tl = np.logspace(np.log10(t[m][0]), np.log10(t[-1]), 200)
            ax.semilogx(tl, sum(r * (1 - np.exp(-tl / tau)) for r, tau in Z["foster"]), color="#1f3b73", label=f"Foster n={A.n}")
            ax.set_xlabel("t [s]"); ax.set_ylabel("Zth [K/W]"); ax.grid(alpha=.25, which="both"); ax.legend(frameon=False, fontsize=8)
            fig.tight_layout(); fig.savefig(A.plot, dpi=130); plt.close(fig)
        return
    if A.cmd == "demo":
        d = demo_files(A.dir)
        rows = list(csv.DictReader(open(os.path.join(d, "cal.csv"))))
        C = calibrate(rows, "linear", u_ref=0.02, res=0.01, stab=0.01, sensor="PT100", cls="A")
        print("=== cal：Pt100 Class A 比較校正（線性修正）===")
        print(cal_report(C))
        print("\n=== curve：巨積混凝土測溫 72 h（核心－表面限值 20 °C）===")
        t, ch = load_log(os.path.join(d, "log.csv"))
        pairs = [("core", "surface", 20.0)]
        res, fs = analyze_curve(t, ch, ambient="ambient", pairs=pairs)
        for lv, name, msg in fs:
            print(f"[{lv:<4}] {name}：{msg}")
        plot_curve(t, ch, res, os.path.join(d, "curve.png"), None, pairs)
        print("\n=== zth：冷卻曲線 Foster 擬合（P = 120 W）===")
        tz, cz = load_log(os.path.join(d, "cooling.csv"))
        Z = zth_fit(tz, cz["tj"], 120.0, 3, True)
        print(f"Rth = {Z['rth']:.4f} K/W；Foster：" + "、".join(f"({r:.4f}, {tau:.4g})" for r, tau in Z["foster"]))
        print(f"\n輸出：{d}/（cal.csv、log.csv、cooling.csv、curve.png）")


def _run_cli():
    """輸入錯誤（檔案、欄位、參數範圍）以一行訊息結束，不顯示程式追蹤。"""
    try:
        main()
    except (ValueError, KeyError, FileNotFoundError) as e:
        print(f"錯誤：{e}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    _run_cli()
