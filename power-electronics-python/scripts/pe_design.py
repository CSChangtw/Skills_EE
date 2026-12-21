#!/usr/bin/env python3
"""
pe_design.py — 非隔離／隔離 DC-DC 轉換器穩態設計計算（CCM 為主，並檢查 CCM/DCM 邊界）

支援拓樸：buck、boost、buckboost（反相）、flyback
依據：Erickson & Maksimović, Fundamentals of Power Electronics, 3rd ed., Ch.2, 5, 6；
      TI SLVA477B（Buck）、SLVA372C（Boost）、SLVA721（Inverting Buck-Boost）

用法（CLI）：
  python pe_design.py buck --vin 10 14 --vout 5 --iout 3 --fs 300e3 --ripple-i 0.3 --ripple-v 0.01
  python pe_design.py flyback --vin 36 72 --vout 12 --iout 2 --fs 100e3 --n 3 --vf 0.5
  加 --json 只輸出 JSON。

亦可 import：from pe_design import design; r = design("boost", vin=(9,12), vout=24, iout=1, fs=200e3)
"""
from __future__ import annotations
import argparse
import json
import sys
import math
from dataclasses import dataclass, asdict, field

E_SERIES = {
    "E6": [1.0, 1.5, 2.2, 3.3, 4.7, 6.8],
    "E12": [1.0, 1.2, 1.5, 1.8, 2.2, 2.7, 3.3, 3.9, 4.7, 5.6, 6.8, 8.2],
}


def next_std(x: float, series: str = "E6") -> float:
    """取不小於 x 之 E 系列標準值（電感、電容選值用）。"""
    if x <= 0:
        return x
    dec = 10 ** math.floor(math.log10(x))
    for m in E_SERIES[series] + [10.0]:
        if m * dec >= x * (1 - 1e-9):
            return m * dec
    return 10 * dec


@dataclass
class OperatingPoint:
    vin: float
    D: float
    IL_avg: float
    dIL: float
    IL_pk: float
    IL_rms: float
    Isw_rms: float
    Id_avg: float
    Vsw_pk: float
    Vd_pk: float
    Icout_rms: float
    Icin_rms: float
    dVout: float
    ccm: bool


@dataclass
class DesignResult:
    topology: str
    inputs: dict
    L_required: float
    L_selected: float
    C_required: float
    C_selected: float
    L_crit_ccm: float
    worst: dict = field(default_factory=dict)
    points: list = field(default_factory=list)
    notes: list = field(default_factory=list)


def _rms_trap(I_avg, dI, duty):
    """梯形（含漣波）電流在 duty 期間之 RMS。"""
    return math.sqrt(duty * (I_avg ** 2 + dI ** 2 / 12.0))


def _point(topo, vin, vout, iout, fs, L, C, esr, eff, n, vf):
    vo = abs(vout)
    if topo == "buck":
        D = vo / (vin * eff)
        IL = iout
        dIL = (vin - vo) * D / (L * fs)
        Vsw, Vd = vin, vin
        Isw_rms = _rms_trap(IL, dIL, D)
        Id_avg = IL * (1 - D)
        Icout = dIL / math.sqrt(12)
        Icin = math.sqrt(max(Isw_rms ** 2 - (IL * D) ** 2, 0))
        dV = dIL / (8 * fs * C) + dIL * esr
        Lcrit = (1 - D) * (vo / iout) / (2 * fs)
    elif topo in ("boost", "buckboost"):
        if topo == "boost":
            D = 1 - vin * eff / vo
            Vsw, Vd = vo, vo
        else:
            D = vo / (vo + vin * eff)
            Vsw, Vd = vin + vo, vin + vo
        IL = iout / (1 - D)
        dIL = vin * D / (L * fs)
        Isw_rms = _rms_trap(IL, dIL, D)
        Id_avg = iout
        Id_rms = _rms_trap(IL, dIL, 1 - D)
        Icout = math.sqrt(max(Id_rms ** 2 - iout ** 2, 0))
        if topo == "boost":
            Icin = dIL / math.sqrt(12)
        else:
            Icin = math.sqrt(max(Isw_rms ** 2 - (IL * D) ** 2, 0))
        dV = iout * D / (fs * C) + (IL + dIL / 2) * esr
        R = vo / iout
        Lcrit = (D * (1 - D) ** 2 * R / (2 * fs)) if topo == "boost" else ((1 - D) ** 2 * R / (2 * fs))
    elif topo == "flyback":
        vr = n * (vo + vf)                      # 反射電壓
        D = vr / (vin * eff + vr)
        Ipri_avg = iout * (vo + vf) / (vin * eff * D) / 1.0  # 一次側導通期間平均電流（輸入功率守恆）
        IL = Ipri_avg                           # 以一次側激磁電感等效
        dIL = vin * D / (L * fs)
        Vsw = vin + vr
        Vd = vo + vin / n
        Isw_rms = _rms_trap(IL, dIL, D)
        Isec_avg_on = IL * n
        Id_avg = iout
        Id_rms = _rms_trap(Isec_avg_on, dIL * n, 1 - D)
        Icout = math.sqrt(max(Id_rms ** 2 - iout ** 2, 0))
        Icin = math.sqrt(max(Isw_rms ** 2 - (IL * D) ** 2, 0))
        dV = iout * D / (fs * C) + (Isec_avg_on + dIL * n / 2) * esr
        R = vo / iout
        Lcrit = (n ** 2) * (1 - D) ** 2 * R / (2 * fs)   # 一次側換算
    else:
        raise ValueError(f"未支援之拓樸：{topo}")
    if not (0 < D < 1):
        raise ValueError(f"Vin={vin} V 時工作週期 D={D:.3f} 超出 (0,1)，規格不可行")
    op = OperatingPoint(
        vin=vin, D=D, IL_avg=IL, dIL=dIL, IL_pk=IL + dIL / 2,
        IL_rms=math.sqrt(IL ** 2 + dIL ** 2 / 12), Isw_rms=Isw_rms, Id_avg=Id_avg,
        Vsw_pk=Vsw, Vd_pk=Vd, Icout_rms=Icout, Icin_rms=Icin, dVout=dV,
        ccm=dIL / 2 < IL,
    )
    return op, Lcrit


def design(topology: str, vin, vout: float, iout: float, fs: float,
           ripple_i: float = 0.3, ripple_v: float = 0.01, esr: float = 0.0,
           eff: float = 1.0, n: float = 1.0, vf: float = 0.0,
           L: float | None = None, C: float | None = None,
           series: str = "E6") -> DesignResult:
    """
    topology : buck | boost | buckboost | flyback
    vin      : 單值或 (vin_min, vin_max)
    ripple_i : 電感漣波電流比 ΔIL/IL（常用 0.2–0.4）
    ripple_v : 輸出漣波電壓比 ΔVo/Vo
    esr      : 輸出電容 ESR [Ω]（陶瓷電容可設 0.002–0.01）
    eff      : 預估效率，用於修正工作週期
    n        : flyback 匝比 Np/Ns；vf：二極體順向壓降
    L, C     : 若給定則以此值檢核，否則自動選值
    """
    topo = topology.lower()
    vins = sorted(set([float(v) for v in (vin if isinstance(vin, (list, tuple)) else [vin])]))
    vo = abs(vout)
    notes = []

    # 1) 決定電感：於 Vin 範圍內取最嚴格（最大）需求
    def L_need(v):
        if topo == "buck":
            D = vo / (v * eff); IL = iout
            return (v - vo) * D / (fs * ripple_i * IL)
        if topo == "boost":
            D = 1 - v * eff / vo; IL = iout / (1 - D)
            return v * D / (fs * ripple_i * IL)
        if topo == "buckboost":
            D = vo / (vo + v * eff); IL = iout / (1 - D)
            return v * D / (fs * ripple_i * IL)
        if topo == "flyback":
            vr = n * (vo + vf); D = vr / (v * eff + vr)
            IL = iout * (vo + vf) / (v * eff * D)
            return v * D / (fs * ripple_i * IL)
        raise ValueError(topo)

    # boost 之 ΔIL·IL 比值於 D=1/3 附近極值，故於範圍內細分搜尋
    grid = vins if len(vins) == 1 else [vins[0] + (vins[-1] - vins[0]) * k / 50 for k in range(51)]
    L_req = max(L_need(v) for v in grid)
    L_sel = L if L else next_std(L_req, series)

    # 2) 決定電容：以選定電感之最大漣波計算
    def C_need(v):
        op, _ = _point(topo, v, vo, iout, fs, L_sel, 1.0, 0.0, eff, n, vf)
        dv_allow = ripple_v * vo
        if topo == "buck":
            dv_cap = dv_allow - op.dIL * esr
            if dv_cap <= 0:
                return float("inf")
            return op.dIL / (8 * fs * dv_cap)
        Ipk_out = (op.IL_avg + op.dIL / 2) * (n if topo == "flyback" else 1)
        dv_cap = dv_allow - Ipk_out * esr
        if dv_cap <= 0:
            return float("inf")
        return iout * op.D / (fs * dv_cap)

    C_req = max(C_need(v) for v in grid)
    if math.isinf(C_req):
        notes.append("ESR 造成之漣波已超過允許值，須降低 ESR（改用陶瓷電容或並聯）")
        C_req = float("nan")
    C_sel = C if C else (next_std(C_req, series) if not math.isnan(C_req) else float("nan"))

    pts, Lcrits = [], []
    for v in vins:
        op, Lc = _point(topo, v, vo, iout, fs, L_sel, C_sel if not math.isnan(C_sel) else 1.0, esr, eff, n, vf)
        pts.append(asdict(op)); Lcrits.append(Lc)

    worst = {
        "IL_pk_max": max(p["IL_pk"] for p in pts),
        "IL_rms_max": max(p["IL_rms"] for p in pts),
        "Isw_rms_max": max(p["Isw_rms"] for p in pts),
        "Vsw_pk_max": max(p["Vsw_pk"] for p in pts),
        "Vd_pk_max": max(p["Vd_pk"] for p in pts),
        "Icout_rms_max": max(p["Icout_rms"] for p in pts),
        "Icin_rms_max": max(p["Icin_rms"] for p in pts),
        "dVout_max": max(p["dVout"] for p in pts),
        "D_range": [min(p["D"] for p in pts), max(p["D"] for p in pts)],
    }
    if any(not p["ccm"] for p in pts):
        notes.append("部分工作點進入 DCM（ΔIL/2 ≥ IL），CCM 公式不再適用")
    if worst["D_range"][1] > 0.85:
        notes.append("最大工作週期 > 0.85，須確認控制器最大 duty 及最小關斷時間")
    if topo in ("boost", "buckboost", "flyback"):
        notes.append("右半平面零點（RHPZ）存在，回授穿越頻率宜 ≤ f_RHPZ/5")
    notes.append("選用元件額定：電壓取峰值 × 1.2–1.5；電感飽和電流 ≥ IL_pk × 1.2；電容須檢核 RMS 漣波電流額定")

    return DesignResult(
        topology=topo,
        inputs=dict(vin=vins, vout=vout, iout=iout, fs=fs, ripple_i=ripple_i,
                    ripple_v=ripple_v, esr=esr, eff=eff, n=n, vf=vf),
        L_required=L_req, L_selected=L_sel, C_required=C_req, C_selected=C_sel,
        L_crit_ccm=max(Lcrits), worst=worst, points=pts, notes=notes,
    )


def _eng(x, unit=""):
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return "—"
    if x == 0:
        return f"0 {unit}"
    pref = [(1e-12, "p"), (1e-9, "n"), (1e-6, "µ"), (1e-3, "m"), (1, ""), (1e3, "k"), (1e6, "M")]
    for s, p in reversed(pref):
        if abs(x) >= s:
            return f"{x / s:.4g} {p}{unit}"
    return f"{x:.3g} {unit}"


def report(r: DesignResult) -> str:
    lines = [f"=== {r.topology.upper()} 轉換器設計結果 ===",
             f"Vin = {r.inputs['vin']} V, Vout = {r.inputs['vout']} V, Iout = {r.inputs['iout']} A, fs = {_eng(r.inputs['fs'], 'Hz')}",
             f"L 需求 = {_eng(r.L_required, 'H')} → 選用 {_eng(r.L_selected, 'H')}（CCM 臨界 {_eng(r.L_crit_ccm, 'H')}）",
             f"Cout 需求 = {_eng(r.C_required, 'F')} → 選用 {_eng(r.C_selected, 'F')}",
             "--- 各工作點 ---",
             f"{'Vin':>7} {'D':>6} {'IL':>8} {'ΔIL':>8} {'IL_pk':>8} {'Isw_rms':>8} {'ΔVo':>9} CCM"]
    for p in r.points:
        lines.append(f"{p['vin']:7.2f} {p['D']:6.3f} {p['IL_avg']:8.3f} {p['dIL']:8.3f} {p['IL_pk']:8.3f} "
                     f"{p['Isw_rms']:8.3f} {_eng(p['dVout'], 'V'):>9} {'是' if p['ccm'] else '否'}")
    w = r.worst
    lines += ["--- 最嚴苛應力 ---",
              f"開關峰值電壓 {w['Vsw_pk_max']:.2f} V；二極體/同步整流峰值反向電壓 {w['Vd_pk_max']:.2f} V",
              f"電感峰值電流 {w['IL_pk_max']:.3f} A；RMS {w['IL_rms_max']:.3f} A",
              f"輸出電容 RMS 電流 {w['Icout_rms_max']:.3f} A；輸入電容 RMS 電流 {w['Icin_rms_max']:.3f} A",
              "--- 注意事項 ---"] + [f"• {s}" for s in r.notes]
    return "\n".join(lines)



def _emit_json(obj, dest):
    """--json 單獨使用：輸出到畫面；--json 檔名：寫入檔案（與其他腳本一致）。"""
    txt = json.dumps(obj, ensure_ascii=False, indent=2, default=float)
    if dest in (None, "-", True):
        print(txt)
    else:
        with open(dest, "w", encoding="utf-8") as fh:
            fh.write(txt)


def main():
    ap = argparse.ArgumentParser(description="DC-DC 轉換器穩態設計計算")
    ap.add_argument("topology", choices=["buck", "boost", "buckboost", "flyback"])
    ap.add_argument("--vin", type=float, nargs="+", required=True, help="Vin 或 Vin_min Vin_max")
    ap.add_argument("--vout", type=float, required=True)
    ap.add_argument("--iout", type=float, required=True)
    ap.add_argument("--fs", type=float, required=True)
    ap.add_argument("--ripple-i", type=float, default=0.3)
    ap.add_argument("--ripple-v", type=float, default=0.01)
    ap.add_argument("--esr", type=float, default=0.0)
    ap.add_argument("--eff", type=float, default=1.0)
    ap.add_argument("--n", type=float, default=1.0, help="flyback 匝比 Np/Ns")
    ap.add_argument("--vf", type=float, default=0.0)
    ap.add_argument("--L", type=float); ap.add_argument("--C", type=float)
    ap.add_argument("--json", nargs="?", const="-", metavar="FILE", help="輸出 JSON：不給檔名時印在畫面")
    a = ap.parse_args()
    r = design(a.topology, a.vin, a.vout, a.iout, a.fs, a.ripple_i, a.ripple_v, a.esr,
               a.eff, a.n, a.vf, a.L, a.C)
    if a.json:
        _emit_json(asdict(r), a.json)
        if a.json != "-":
            print(report(r))
    else:
        print(report(r))


def _run_cli():
    """輸入錯誤（檔案、欄位、參數範圍）以一行訊息結束，不顯示程式追蹤。"""
    try:
        main()
    except (ValueError, KeyError, FileNotFoundError) as e:
        print(f"錯誤：{e}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    _run_cli()
