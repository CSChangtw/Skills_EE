#!/usr/bin/env python3
"""
ups_sizing.py — 高壓三相線上式 UPS 系統與電池組容量評估

計算項目：
  1. 輸出：額定電流、實功率、中性線（非線性負載）電流估計
  2. 電池組：串聯數與電壓窗（浮充／放電終止）相容性、放電電流、所需每 cell 功率
     （老化係數、溫度係數、設計裕度依 IEEE 485／IEEE 1184 慣例）
  3. 備援時間：(a) 製造商「W/cell 對時間」表內插（log-log）；(b) 鉛酸 Peukert 估算；(c) 鋰電能量法
     以及目標備援時間反推所需容量
  4. 充電器與整流器輸入電流（含再充電功率）
  5. 直流匯流排電容：保持時間、2f 漣波（不平衡負載）、放電電阻之降壓時間
  6. 電池組短路電流估算（直流保護元件 Icu 選用參考）

依據：IEEE 1184-2022（UPS 電池指引）；IEEE 485-2020（鉛酸電池容量計算，老化係數 1.25）；
      IEC 62040-3:2021（性能規格）；製造商定功率放電表（W/cell to EODV）

用法：
  python ups_sizing.py --kva 200 --pf 1.0 --load 1.0 --vll 400 --runtime 15 \
      --chem vrla --cells 240 --eod 1.67 --cref 150 --tref 10 --peukert 1.15 \
      --vdc-min 380 --vdc-max 560 --cdc 9.4e-3 --vdc 800 --rbleed 100e3 --json
  W/cell 表（CSV：minutes,W_per_cell）：--wpc-table table.csv
"""
from __future__ import annotations
import argparse
import json
import sys
import math

CHEM = {
    # 每 cell 電壓：nominal, float, eod_default, 開路電壓（短路估算）
    "vrla": dict(v_nom=2.0, v_float=2.27, v_eod=1.67, v_oc=2.13, label="閥控式鉛酸 VRLA"),
    "lfp": dict(v_nom=3.2, v_float=3.45, v_eod=2.80, v_oc=3.30, label="磷酸鋰鐵 LFP"),
    "nmc": dict(v_nom=3.6, v_float=4.10, v_eod=3.00, v_oc=3.70, label="三元鋰 NMC"),
}


def wpc_runtime_from_table(table, w_per_cell):
    """以 log-log 內插由 W/cell 求放電時間（分鐘）。table：[(minutes, W/cell), ...]"""
    pts = sorted(table, key=lambda x: x[0])
    for (t1, w1), (t2, w2) in zip(pts, pts[1:]):
        if min(w1, w2) <= w_per_cell <= max(w1, w2):
            r = math.log(w_per_cell / w1) / math.log(w2 / w1)
            return math.exp(math.log(t1) + r * (math.log(t2) - math.log(t1)))
    return None  # 超出表格範圍


def wpc_from_table(table, minutes):
    pts = sorted(table, key=lambda x: x[0])
    for (t1, w1), (t2, w2) in zip(pts, pts[1:]):
        if t1 <= minutes <= t2:
            r = math.log(minutes / t1) / math.log(t2 / t1)
            return math.exp(math.log(w1) + r * (math.log(w2) - math.log(w1)))
    return None


def size(kva, pf=1.0, load=1.0, vll=400.0, f=50.0, eff_inv=0.96, eff_rect=0.975,
         chem="vrla", cells=None, eod=None, vdc_min=None, vdc_max=None,
         runtime_min=None, k_aging=1.25, k_temp=1.0, k_margin=1.0,
         cref=None, tref=10.0, peukert=1.15, ah=None, dod=0.9, wpc_table=None,
         recharge_h=None, eff_chg=0.95, vll_in=None, pf_in=0.99,
         cdc=None, vdc=None, t_hold=None, vdc_min_hold=None, unbalance=0.0,
         rbleed=None, v_safe=60.0, r_cell=None, r_ext=0.0, thd_i_3rd=0.0):
    c = CHEM[chem]
    notes = []
    S = kva * 1e3 * load
    P = S * pf
    I_out = S / (math.sqrt(3) * vll)
    res = {"output": {"S_VA": S, "P_W": P, "I_phase_A": I_out, "V_phase_V": vll / math.sqrt(3)}}
    if thd_i_3rd > 0:
        # 三次諧波相電流比 h3（相對基波）→ 中性線電流 ≈ 3·I3
        I1 = I_out / math.sqrt(1 + thd_i_3rd ** 2)
        res["output"]["I_neutral_A"] = 3 * I1 * thd_i_3rd
        res["output"]["I_neutral_ratio"] = 3 * I1 * thd_i_3rd / I_out
        if res["output"]["I_neutral_ratio"] > 1:
            notes.append("中性線電流大於相電流：中性線截面積須放大（常見 1.73 倍）")

    # ---- 電池組 ----
    v_eod = eod or c["v_eod"]
    if cells is None:
        if vdc_min is None:
            raise ValueError("請給定 --cells 或 --vdc-min 以決定串聯數")
        cells = math.ceil(vdc_min / v_eod)
    N = cells
    V_float, V_end, V_nom = N * c["v_float"], N * v_eod, N * c["v_nom"]
    P_bat = P / eff_inv
    bat = {"chemistry": c["label"], "cells": N, "V_nominal": V_nom, "V_float": V_float, "V_eod": V_end,
           "P_battery_W": P_bat, "I_at_eod_A": P_bat / V_end, "I_at_nominal_A": P_bat / V_nom}
    if vdc_min is not None and V_end < vdc_min:
        notes.append(f"放電終止電壓 {V_end:.0f} V 低於反流器最低輸入 {vdc_min:.0f} V：增加串聯數或提高 EODV")
    if vdc_max is not None and V_float > vdc_max:
        notes.append(f"浮充電壓 {V_float:.0f} V 高於最高輸入 {vdc_max:.0f} V：減少串聯數")
    k_all = k_aging * k_temp * k_margin
    wpc_req = P_bat * k_all / N
    bat.update({"k_aging": k_aging, "k_temp": k_temp, "k_margin": k_margin, "W_per_cell_required": wpc_req})

    # 備援時間
    rt = {}
    if wpc_table:
        t_tab = wpc_runtime_from_table(wpc_table, wpc_req)
        rt["table_min"] = t_tab
        if t_tab is None:
            notes.append("所需 W/cell 超出放電表範圍，無法內插")
        if runtime_min:
            w_need = wpc_from_table(wpc_table, runtime_min)
            if w_need:
                rt["table_W_per_cell_at_target"] = w_need
                rt["table_ok"] = w_need >= wpc_req
                rt["parallel_strings_needed"] = math.ceil(wpc_req / w_need)
    I_avg = P_bat * k_all / ((V_nom + V_end) / 2)   # 定功率放電之平均電流近似
    if chem == "vrla" and cref:
        # Peukert：t = H·(C/(I·H))^k
        t_h = tref * (cref / (I_avg * tref)) ** peukert
        rt["peukert_min"] = t_h * 60
        rt["I_avg_A"] = I_avg
        if runtime_min:
            C_need = I_avg * tref * (runtime_min / 60 / tref) ** (1 / peukert)
            rt["C_ref_required_Ah"] = C_need
        notes.append("Peukert 法於 5–15 分鐘高倍率放電誤差可達 ±20%，正式選型以製造商 W/cell 表為準")
    if chem in ("lfp", "nmc") and ah:
        E = V_nom * ah * dod
        rt["energy_min"] = E * 0.97 / (P_bat * k_all) * 60
        if runtime_min:
            rt["Ah_required"] = P_bat * k_all * runtime_min / 60 / (V_nom * dod * 0.97)
        notes.append("鋰電池高倍率放電須確認 BMS 最大放電電流（C-rate）及電芯溫升")
        notes.append("老化係數 1.25 源自鉛酸（IEEE 485，壽終容量 80%）；鋰電池請依製造商壽終定義調整 --k-aging")
        rt["C_rate"] = bat["I_at_eod_A"] / ah
    bat["runtime"] = rt

    # 短路電流
    if r_cell:
        R = N * r_cell + r_ext
        bat["I_short_circuit_A"] = N * c["v_oc"] / R
        notes.append("直流斷路器／熔絲之遮斷容量須 ≥ 電池短路電流，且額定直流電壓 ≥ 浮充電壓")

    # ---- 充電器與輸入 ----
    inp = {}
    cap_ah = cref or ah
    if recharge_h and cap_ah:
        I_chg = 1.1 * cap_ah * 0.9 / recharge_h   # 補充 90% 容量（含 10% 充電損失）
        P_chg = I_chg * V_float / eff_chg
        inp.update({"I_charge_A": I_chg, "P_charge_W": P_chg})
    else:
        P_chg = 0.0
    P_in = P / (eff_inv * eff_rect) + P_chg
    vin = vll_in or vll
    inp.update({"P_in_W": P_in, "I_in_A": P_in / (math.sqrt(3) * vin * pf_in), "V_LL_in": vin, "PF_in": pf_in,
                "efficiency_double_conversion": eff_inv * eff_rect})
    res["input"] = inp

    # ---- DC bus ----
    if cdc and vdc:
        d = {"C_F": cdc, "Vdc_V": vdc, "energy_J": 0.5 * cdc * vdc ** 2}
        if t_hold:
            v2 = vdc_min_hold or vdc_min or 0.8 * vdc
            d["C_required_for_holdup_F"] = 2 * P_bat * t_hold / (vdc ** 2 - v2 ** 2)
        v2 = vdc_min_hold or vdc_min or 0.8 * vdc
        d["holdup_s"] = cdc * (vdc ** 2 - v2 ** 2) / (2 * P_bat)
        if unbalance > 0:
            # 不平衡 → 2f 功率脈動 ΔP ≈ unbalance·P，漣波 ΔVpp ≈ ΔP/(ω·C·Vdc)
            w = 2 * math.pi * f
            d["ripple_2f_pp_V"] = unbalance * P / (w * cdc * vdc)
        if rbleed:
            tau = rbleed * cdc
            d["bleed_tau_s"] = tau
            d[f"t_to_{v_safe:.0f}V_s"] = tau * math.log(vdc / v_safe)
            d["bleed_power_W"] = vdc ** 2 / rbleed
            notes.append("維修前須確認匯流排電壓已降至安全值，並以電表實測驗證（不可僅依計算時間）")
        res["dcbus"] = d

    res["battery"] = bat
    res["notes"] = notes
    return res


def report(r):
    o, b, i = r["output"], r["battery"], r["input"]
    L = ["=== UPS 系統容量評估 ===",
         f"負載 {o['S_VA']/1e3:.1f} kVA / {o['P_W']/1e3:.1f} kW；相電流 {o['I_phase_A']:.1f} A（相電壓 {o['V_phase_V']:.1f} V）"]
    if "I_neutral_A" in o:
        L.append(f"中性線電流估計 {o['I_neutral_A']:.1f} A（{o['I_neutral_ratio']:.2f} × 相電流）")
    L += [f"--- 電池組：{b['chemistry']} × {b['cells']} cells ---",
          f"標稱 {b['V_nominal']:.0f} V，浮充 {b['V_float']:.0f} V，放電終止 {b['V_eod']:.0f} V",
          f"電池放電功率 {b['P_battery_W']/1e3:.1f} kW；終止電壓時電流 {b['I_at_eod_A']:.1f} A",
          f"所需每 cell 功率 {b['W_per_cell_required']:.1f} W/cell（老化 {b['k_aging']} × 溫度 {b['k_temp']} × 裕度 {b['k_margin']}）"]
    rt = b["runtime"]
    if "table_min" in rt and rt["table_min"]:
        L.append(f"放電表內插備援時間：{rt['table_min']:.1f} min")
    if "parallel_strings_needed" in rt:
        L.append(f"目標時間之表列 W/cell {rt['table_W_per_cell_at_target']:.1f} → 需並聯 {rt['parallel_strings_needed']} 串")
    if "peukert_min" in rt:
        L.append(f"Peukert 估算備援時間：{rt['peukert_min']:.1f} min（平均電流 {rt['I_avg_A']:.1f} A）")
    if "C_ref_required_Ah" in rt:
        L.append(f"達成目標所需容量：{rt['C_ref_required_Ah']:.0f} Ah（以 {r.get('tref', '')}參考放電率）")
    if "energy_min" in rt:
        L.append(f"能量法備援時間：{rt['energy_min']:.1f} min；放電倍率 {rt['C_rate']:.2f} C")
    if "Ah_required" in rt:
        L.append(f"達成目標所需容量：{rt['Ah_required']:.0f} Ah")
    if "I_short_circuit_A" in b:
        L.append(f"電池組短路電流估計 {b['I_short_circuit_A']/1e3:.1f} kA")
    L += ["--- 輸入 ---",
          f"整流器輸入功率 {i['P_in_W']/1e3:.1f} kW，輸入電流 {i['I_in_A']:.1f} A（{i['V_LL_in']:.0f} V，PF {i['PF_in']}）；雙轉換效率 {i['efficiency_double_conversion']*100:.1f} %"]
    if "I_charge_A" in i:
        L.append(f"再充電電流 {i['I_charge_A']:.1f} A（充電功率 {i['P_charge_W']/1e3:.1f} kW）")
    if "dcbus" in r:
        d = r["dcbus"]
        L += ["--- 直流匯流排 ---", f"C = {d['C_F']*1e3:.2f} mF @ {d['Vdc_V']:.0f} V，儲能 {d['energy_J']/1e3:.2f} kJ；保持時間 {d['holdup_s']*1e3:.2f} ms"]
        if "C_required_for_holdup_F" in d:
            L.append(f"保持時間需求所需電容 {d['C_required_for_holdup_F']*1e3:.2f} mF")
        if "ripple_2f_pp_V" in d:
            L.append(f"不平衡負載 2f 漣波估計 {d['ripple_2f_pp_V']:.1f} V p-p")
        for k, v in d.items():
            if k.startswith("t_to_"):
                L.append(f"放電電阻降壓至 {k[5:-3]} V 所需時間 {v:.1f} s（τ = {d['bleed_tau_s']:.1f} s，損耗 {d['bleed_power_W']:.1f} W）")
    L += ["--- 注意事項 ---"] + [f"• {n}" for n in r["notes"]]
    return "\n".join(L)



def _emit_json(obj, dest):
    """--json 單獨使用：輸出到畫面；--json 檔名：寫入檔案（與其他腳本一致）。"""
    txt = json.dumps(obj, ensure_ascii=False, indent=2, default=float)
    if dest in (None, "-", True):
        print(txt)
    else:
        with open(dest, "w", encoding="utf-8") as fh:
            fh.write(txt)


def main():
    ap = argparse.ArgumentParser(description="UPS 系統與電池組容量評估")
    ap.add_argument("--kva", type=float, required=True)
    ap.add_argument("--pf", type=float, default=1.0); ap.add_argument("--load", type=float, default=1.0)
    ap.add_argument("--vll", type=float, default=400); ap.add_argument("--f", type=float, default=60, help="頻率 Hz（台灣 60）")
    ap.add_argument("--eff-inv", type=float, default=0.96); ap.add_argument("--eff-rect", type=float, default=0.975)
    ap.add_argument("--chem", choices=list(CHEM), default="vrla")
    ap.add_argument("--cells", type=int); ap.add_argument("--eod", type=float)
    ap.add_argument("--vdc-min", type=float); ap.add_argument("--vdc-max", type=float)
    ap.add_argument("--runtime", type=float, help="目標備援時間 [min]")
    ap.add_argument("--k-aging", type=float, default=1.25); ap.add_argument("--k-temp", type=float, default=1.0)
    ap.add_argument("--k-margin", type=float, default=1.0)
    ap.add_argument("--cref", type=float, help="鉛酸參考容量 Ah（於 tref 小時率）")
    ap.add_argument("--tref", type=float, default=10.0); ap.add_argument("--peukert", type=float, default=1.15)
    ap.add_argument("--ah", type=float, help="鋰電池容量 Ah"); ap.add_argument("--dod", type=float, default=0.9)
    ap.add_argument("--wpc-table", help="CSV：minutes,W_per_cell")
    ap.add_argument("--recharge-h", type=float); ap.add_argument("--vll-in", type=float); ap.add_argument("--pf-in", type=float, default=0.99)
    ap.add_argument("--cdc", type=float); ap.add_argument("--vdc", type=float)
    ap.add_argument("--t-hold", type=float); ap.add_argument("--vdc-min-hold", type=float)
    ap.add_argument("--unbalance", type=float, default=0.0, help="負載不平衡比例（0–1）")
    ap.add_argument("--rbleed", type=float); ap.add_argument("--v-safe", type=float, default=60.0)
    ap.add_argument("--r-cell", type=float, help="每 cell 內阻 Ω"); ap.add_argument("--r-ext", type=float, default=0.0)
    ap.add_argument("--h3", type=float, default=0.0, help="負載相電流 3 次諧波比（相對基波）")
    ap.add_argument("--json", nargs="?", const="-", metavar="FILE", help="輸出 JSON：不給檔名時印在畫面")
    a = ap.parse_args()
    table = None
    if a.wpc_table:
        import csv
        with open(a.wpc_table, encoding="utf-8-sig") as fh:
            table = [(float(r[0]), float(r[1])) for r in csv.reader(fh) if r and r[0].replace(".", "", 1).isdigit()]
    r = size(a.kva, a.pf, a.load, a.vll, a.f, a.eff_inv, a.eff_rect, a.chem, a.cells, a.eod, a.vdc_min, a.vdc_max,
             a.runtime, a.k_aging, a.k_temp, a.k_margin, a.cref, a.tref, a.peukert, a.ah, a.dod, table,
             a.recharge_h, 0.95, a.vll_in, a.pf_in, a.cdc, a.vdc, a.t_hold, a.vdc_min_hold, a.unbalance,
             a.rbleed, a.v_safe, a.r_cell, a.r_ext, a.h3)
    r["tref"] = f"{a.tref:g} h "
    if a.json:
        _emit_json(r, a.json)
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
