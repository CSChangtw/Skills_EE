#!/usr/bin/env python3
"""
pe_loss.py — DC-DC 轉換器損失、效率與接面溫度估算（一階工程模型）

損失項：
  MOSFET 導通  P = Isw_rms² · Rds(on) · k_T（k_T：高溫電阻係數，約 1.3–1.6 @100 °C）
  MOSFET 切換  P = ½ · Vsw · I_L · (tr + tf) · fs           （硬切換三角近似）
  Coss         P = ½ · Coss · Vsw² · fs
  閘極驅動      P = Qg · Vgs · fs                            （損耗於驅動器）
  二極體導通    P = Vf · Id_avg + Id_rms² · rd
  反向恢復      P = Qrr · Vd · fs
  同步整流（取代二極體時）：P = Isr_rms² · Rds_sr · k_T + Vf_body · IL · t_dead · 2 · fs
  電感銅損      P = IL_rms² · DCR；鐵損由使用者提供（--p-core）
  電容 ESR      P = Ic_rms² · ESR
依據：TI SLPA009A "Power Loss Calculation With Common Source Inductance Consideration"；
      Erickson & Maksimović Ch.4；Infineon AN "MOSFET Power Losses Calculation Using the Datasheet Parameters"

用法：
  python pe_loss.py buck --vin 12 --vout 3.3 --iout 3 --fs 500e3 --L 4.7e-6 \
      --rds 8e-3 --tr 8e-9 --tf 6e-9 --coss 300e-12 --qg 10e-9 --vgs 5 \
      --sync --rds-sr 5e-3 --tdead 20e-9 --dcr 10e-3 --esr-out 5e-3 --esr-in 5e-3 \
      --rth 40 --ta 40
"""
from __future__ import annotations
import argparse
import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pe_design import _point  # noqa: E402


def losses(topo, vin, vout, iout, fs, L, rds, tr, tf, coss=0.0, qg=0.0, vgs=10.0, kT=1.4,
           vf=0.5, rd=0.0, qrr=0.0, sync=False, rds_sr=None, tdead=0.0, vf_body=0.8,
           dcr=0.0, p_core=0.0, esr_out=0.0, esr_in=0.0, rth=None, ta=25.0, n=1.0):
    op, _ = _point(topo, vin, abs(vout), iout, fs, L, 1.0, 0.0, 1.0, n, vf if topo == "flyback" else 0.0)
    D = op.D
    Isw_rms = op.Isw_rms
    Vsw = op.Vsw_pk
    I_turn_on = max(op.IL_avg - op.dIL / 2, 0.0)
    I_turn_off = op.IL_avg + op.dIL / 2
    P = {}
    P["MOSFET 導通"] = Isw_rms ** 2 * rds * kT
    P["MOSFET 切換"] = 0.5 * Vsw * (I_turn_on * tr + I_turn_off * tf) * fs
    P["Coss 放電"] = 0.5 * coss * Vsw ** 2 * fs
    P["閘極驅動"] = qg * vgs * fs
    # 整流元件（二次側換算：flyback 以 n 倍電流）
    scale = n if topo == "flyback" else 1.0
    Id_rms = math.sqrt((1 - D) * ((op.IL_avg * scale) ** 2 + (op.dIL * scale) ** 2 / 12))
    if sync:
        rsr = rds_sr if rds_sr is not None else rds
        P["同步整流導通"] = Id_rms ** 2 * rsr * kT
        P["死區本體二極體"] = vf_body * op.IL_avg * scale * tdead * 2 * fs
    else:
        P["二極體導通"] = vf * op.Id_avg + Id_rms ** 2 * rd
        P["反向恢復"] = qrr * op.Vd_pk * fs
    P["電感銅損"] = op.IL_rms ** 2 * dcr
    P["電感鐵損"] = p_core
    P["輸出電容 ESR"] = op.Icout_rms ** 2 * esr_out
    P["輸入電容 ESR"] = op.Icin_rms ** 2 * esr_in
    Pout = abs(vout) * iout
    Ploss = sum(P.values())
    res = {"D": D, "Pout": Pout, "Ploss": Ploss, "efficiency": Pout / (Pout + Ploss),
           "breakdown": P, "op_point": op.__dict__}
    if rth is not None:
        p_fet = P["MOSFET 導通"] + P["MOSFET 切換"] + P["Coss 放電"]
        res["Tj_main_switch"] = ta + p_fet * rth
        if sync:
            res["Tj_sync_rect"] = ta + (P["同步整流導通"] + P["死區本體二極體"]) * rth
    return res



def _emit_json(obj, dest):
    """--json 單獨使用：輸出到畫面；--json 檔名：寫入檔案（與其他腳本一致）。"""
    txt = json.dumps(obj, ensure_ascii=False, indent=2, default=float)
    if dest in (None, "-", True):
        print(txt)
    else:
        with open(dest, "w", encoding="utf-8") as fh:
            fh.write(txt)


def main():
    ap = argparse.ArgumentParser(description="DC-DC 損失與效率估算")
    ap.add_argument("topology", choices=["buck", "boost", "buckboost", "flyback"])
    for k in ["vin", "vout", "iout", "fs", "L", "rds", "tr", "tf"]:
        ap.add_argument(f"--{k}", type=float, required=True)
    opt = dict(coss=0.0, qg=0.0, vgs=10.0, kT=1.4, vf=0.5, rd=0.0, qrr=0.0, tdead=0.0,
               vf_body=0.8, dcr=0.0, p_core=0.0, esr_out=0.0, esr_in=0.0, ta=25.0, n=1.0)
    for k, v in opt.items():
        ap.add_argument("--" + k.replace("_", "-"), type=float, default=v)
    ap.add_argument("--rds-sr", type=float); ap.add_argument("--rth", type=float)
    ap.add_argument("--sync", action="store_true"); ap.add_argument("--json", nargs="?", const="-", metavar="FILE", help="輸出 JSON：不給檔名時印在畫面")
    a = ap.parse_args()
    kw = {k: getattr(a, k) for k in opt}
    r = losses(a.topology, a.vin, a.vout, a.iout, a.fs, a.L, a.rds, a.tr, a.tf,
               sync=a.sync, rds_sr=a.rds_sr, rth=a.rth, **kw)
    if a.json:
        _emit_json(r, a.json)
        if a.json == "-":
            return
    print(f"=== {a.topology.upper()} 損失估算（Vin={a.vin} V, Iout={a.iout} A, fs={a.fs/1e3:.0f} kHz）===")
    for k, v in sorted(r["breakdown"].items(), key=lambda x: -x[1]):
        if v > 0:
            print(f"{k:<10s} {v*1e3:9.1f} mW  ({v / r['Ploss'] * 100:5.1f} %)")
    print(f"總損失 {r['Ploss']:.3f} W；輸出 {r['Pout']:.2f} W；效率 {r['efficiency']*100:.2f} %")
    if "Tj_main_switch" in r:
        print(f"主開關 Tj ≈ {r['Tj_main_switch']:.1f} °C" +
              (f"；同步整流 Tj ≈ {r['Tj_sync_rect']:.1f} °C" if "Tj_sync_rect" in r else ""))


def _run_cli():
    """輸入錯誤（檔案、欄位、參數範圍）以一行訊息結束，不顯示程式追蹤。"""
    try:
        main()
    except (ValueError, KeyError, FileNotFoundError) as e:
        print(f"錯誤：{e}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    _run_cli()
