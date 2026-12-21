#!/usr/bin/env python3
"""
wft.py — 見證工廠測試（WFT／FAT）與安規測試結果分析、判定與問題判識

適用：UPS、整流器、HVDC 電源、變頻器等電力電子設備出廠前之見證測試紀錄與安規（例行）測試紀錄。

子指令：
  template  產生結果紀錄 CSV 範本（--kind wft／safety／heatrun／battery）
  judge     讀取結果 CSV，逐項判定 PASS／MARGINAL／FAIL／INVALID，並做：
              • 判定規則：simple（直接比限值）或 guarded（依量測不確定度設保護帶，參考 ILAC-G8）
              • 資料完整性：缺值、單位混用、重複編號、儀器校正逾期、三相數值完全相同（疑抄錄）、
                報告效率與 Pin／Pout 重算不符
              • 效率：重算、單調性與物理合理性、擬合損失模型（固定／比例／平方項）
              • 三相：相間差異
              • 動態：以 IEC 62040-3 Class 1/2/3 包絡判定偏差-持續時間點
              • 安規：耐壓（施加電壓、時間、漏電流、閃絡）、絕緣電阻（含 PI）、接地連續性（由 V/I 計算、
                測試電流是否足夠）、接觸電流
            輸出：缺失清單（Critical／Major／Minor／Observation）、可能原因與下一步、整體結論
  heatrun   溫升試驗時間序列：各測點溫升、穩定判定（最後 N 分鐘變化 ≤ 門檻）、未穩定時指數外插終值
  battery   電池放電試驗：備援時間、容量百分比（含溫度修正係數）、弱電池（單體電壓偏離）辨識
  report    彙整 judge／heatrun／battery 結果成單一 HTML 報告（圖表以 base64 內嵌）
  demo / selftest

原則：
  • 限值一律來自核定之測試程序書（ITP）、合約規格或適用標準條文；範本與 demo 之限值為示意。
  • 安規項目任一 FAIL 即列 Critical，整體結論不得為「接受」。
  • 本工具判讀紀錄，不取代見證人員現場確認；原始波形、儀器序號與校正證書須可追溯。

用法範例：
  python wft.py template --kind wft > wft.csv
  python wft.py judge --data wft.csv --data safety.csv --rule guarded --json judge.json
  python wft.py heatrun --data heat.csv --limit igbt_hs=55 --limit choke=80 --stable-k 1 --window-min 60 --plot heat.png
  python wft.py battery --data dis.csv --required-min 15 --end-v 1.75 --cells 240 --kt 1.0 --plot dis.png
  python wft.py report --judge judge.json --heatrun heat.json --battery bat.json --html WFT_report.html
"""
from __future__ import annotations
import argparse
import base64
import csv
import io
import json
import math
import os
import sys
from datetime import date

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

SEV_ORDER = {"Critical": 0, "Major": 1, "Minor": 2, "Observation": 3}
# MARGINAL 以絕對餘裕判定之類別（單位同量測值）；其餘類別以相對限值百分比（--guard）判定
GUARD_ABS = {"efficiency": 0.2, "thd_v": 0.2, "thd_i": 0.2, "pf_in": 0.005}
SAFETY_CATS = {"hipot", "ir", "ground_bond", "touch_current", "safety_func"}

# 單位換算至各類別基準單位
UNIT = {
    "ohm": {"Ω": 1, "ohm": 1, "mΩ": 1e-3, "mohm": 1e-3, "kΩ": 1e3, "kohm": 1e3, "MΩ": 1e6, "Mohm": 1e6, "GΩ": 1e9, "Gohm": 1e9},
    "a": {"A": 1, "mA": 1e-3, "uA": 1e-6, "µA": 1e-6, "kA": 1e3},
    "v": {"V": 1, "kV": 1e3, "mV": 1e-3},
    "s": {"s": 1, "ms": 1e-3, "min": 60, "h": 3600},
    "pct": {"%": 1},
    "k": {"K": 1, "°C": 1, "degC": 1},
}
CAT_UNIT = {"ir": ("ohm", "MΩ"), "ground_bond": ("ohm", "mΩ"), "touch_current": ("a", "mA"), "hipot": ("a", "mA"),
            "efficiency": ("pct", "%"), "transfer": ("s", "ms")}

# 可能原因與下一步（判識知識表）
KB = {
    ("efficiency", "low_light"): ("輕載效率偏低：固定損失（風扇、控制電源、磁性元件鐵損、待機電路）比例大",
                                  "核對風扇轉速策略與控制電源耗電；確認未開啟測試用附加負載；比對型錄 25% 效率"),
    ("efficiency", "low_heavy"): ("重載效率偏低：導通損失或溫度偏高、接點電阻、濾波電感銅損",
                                  "量功率模組與匯流排接點溫度；確認散熱與環境溫度；以 igbt.py 拆解半導體損失"),
    ("efficiency", "mismatch"): ("報告效率與 Pout/Pin 重算不符：抄錄或計算錯誤、功率計設定（相位補償、CT 比）",
                                 "調閱功率分析儀原始畫面或匯出檔；確認量測接線與 CT 校正"),
    ("efficiency", "implausible"): ("效率高於雙轉換常見上限：量測方式或模式（ECO、旁路）可疑",
                                    "確認測試時運轉模式為線上雙轉換；功率計精度等級與同步取樣"),
    ("efficiency", "non_monotonic"): ("效率曲線非單調（中載以下應遞增）：個別點量測不穩或負載未穩定",
                                      "延長穩定時間（溫度穩定後再讀）；重測該點"),
    ("vreg", "fail"): ("輸出電壓穩態偏差超限：電壓迴路參考值或感測校正偏移、輸出變壓器分接",
                       "以校正過之電錶比對 UPS 面板讀值；確認感測點位置；檢查校正參數"),
    ("thd_v", "fail"): ("輸出電壓 THD 超限：濾波電容劣化或容量不足、諧波補償控制未啟用、非線性負載條件不符",
                        "確認負載為 IEC 62040-3 參考非線性負載；量各相濾波電容電流；以 ups_analyze.py 分析錄波"),
    ("thd_i", "fail"): ("輸入電流 THD 超限：整流器（PFC）控制、輸入濾波、電源端電壓本身失真或不平衡",
                        "量測輸入電壓 THD 與不平衡（背景失真會抬高 THDi）；確認負載率符合規格條件"),
    ("pf_in", "fail"): ("輸入功率因數不足：PFC 控制、輕載時濾波電容無效功率",
                        "確認負載率；輕載 PF 下降通常屬正常，需對照規格條件"),
    ("unbalance", "fail"): ("輸出電壓不平衡超限：單相控制偏移、不平衡負載下中性點控制",
                            "重做 100% 不平衡負載測試並錄波；以 ups_analyze.py 計算 u2"),
    ("freq", "fail"): ("頻率偏差超限：自由振盪頻率設定或同步追蹤範圍設定",
                       "核對頻率設定值與同步視窗參數"),
    ("transient", "fail"): ("動態響應未達要求等級：電壓迴路頻寬不足、DC bus 電容不足、步階負載條件不符",
                            "以示波器錄波重做並用 ups_analyze.py 判定 Class；確認負載步階大小與 PF"),
    ("transfer", "fail"): ("切換時間超限：靜態開關偵測／觸發延遲、同步狀態不符",
                           "確認旁路與反流器同步；檢查 STS 觸發與 SCR 狀態；錄波量測無電流區間"),
    ("overload", "fail"): ("過載耐受不足：電流量測校正、熱模型參數、模組降額設定",
                           "核對過載曲線設定值與型錄；量測實際過載電流與持續時間"),
    ("sharing", "fail"): ("並機均流偏差超限：均流迴路校正、各機輸出電纜阻抗不一致、韌體版本不一",
                          "核對各機韌體與參數；量各機輸出電纜長度與接點；重做均流測試"),
    ("battery", "fail"): ("備援時間不足：電池未充飽（均充時間不足）、溫度偏低、弱電池、放電功率高於規定",
                          "確認放電前浮充時間與電流；以 battery 子指令找弱電池；核對放電功率與溫度修正"),
    ("heatrun", "fail"): ("溫升超限：風扇故障或風路阻塞、散熱膏／接觸不良、環境溫度偏高、負載高於規定",
                          "檢查風扇運轉與風量；量進出風溫差；紅外線熱像掃描接點"),
    ("heatrun", "unstable"): ("溫升試驗未達穩定即停止，終值不確定",
                              "延長試驗至穩定判據成立；或以外插終值評估並列為待確認"),
    ("hipot", "breakdown"): ("耐壓試驗閃絡／擊穿：沿面距離或空間距離不足、污染受潮、絕緣破損",
                             "定位放電點（暗室或局部放電）；檢查佈線壓傷與受潮；不可在未修復前重測放行"),
    ("hipot", "leak"): ("耐壓漏電流超過設定：EMI 濾波 Y 電容、突波保護器（SPD）、量測電路未依程序斷開；或絕緣受潮",
                        "核對 ITP 是否要求斷開 SPD／Y 電容或改用 DC 耐壓；確認後重測；排除後仍高則查受潮"),
    ("hipot", "procedure"): ("施加電壓或時間未達程序要求，試驗無效",
                             "依 ITP 規定電壓與時間重測"),
    ("ir", "fail"): ("絕緣電阻偏低：受潮、污染、SPD／壓敏電阻或電子電路未斷開",
                     "確認斷開項目後重測；若仍低，烘乾或清潔後再測；比較 PI"),
    ("ir", "pi_low"): ("極化指數 PI 偏低：絕緣受潮或污染特徵",
                       "清潔烘乾後重測；比對同型設備數據"),
    ("ground_bond", "fail"): ("接地連續性電阻超限：接點塗漆未刮除、缺少齒形墊圈、跨接線遺漏、端子未鎖緊",
                              "逐段量測定位高阻點；檢查各門板與框體跨接；鎖緊後重測"),
    ("ground_bond", "procedure"): ("測試電流低於程序要求，低電流下接觸不良不易顯現",
                                   "以 ITP 規定電流重測"),
    ("touch_current", "fail"): ("接觸電流超限：EMI 濾波 Y 電容總量、PE 未連接、多台共用 PE 未計總和",
                                "確認 PE 連接；核對濾波器規格；依標準評估是否需強化 PE 與警告標示"),
    ("safety_func", "fail"): ("安全功能（EPO、連鎖、門開關、標示）未正常動作",
                              "依電路圖檢查回路；修復後重做功能驗證並記錄"),
    ("generic", "fail"): ("量測值超出規定範圍", "核對量測條件與 ITP 規定；重測並查原因"),
    ("data", "cal_expired"): ("量測儀器校正逾期，該儀器所測結果不具效力", "以有效校正儀器重測，或取得校正證明"),
    ("data", "missing"): ("結果欄位空白或非數值", "補齊原始數據；未測項目須註明原因"),
    ("data", "unit"): ("同類別單位混用或無法辨識", "統一單位並重新確認數值"),
    ("data", "duplicate"): ("測試編號重複", "確認是否為重測；重測須保留兩次結果並註明"),
    ("data", "copied"): ("三相或多點數值完全相同，疑抄錄而非實測", "調閱原始量測紀錄或儀器存檔"),
}


# ============================================================================
# 讀取與基礎工具
# ============================================================================
def fnum(x):
    if x is None:
        return None
    s = str(x).strip().replace(",", "")
    if s == "" or s.lower() in ("na", "n/a", "-", "nan"):
        return None
    try:
        return float(s)
    except ValueError:
        return None


def read_rows(paths):
    rows = []
    for p in paths:
        with open(p, newline="", encoding="utf-8-sig") as fh:
            for r in csv.DictReader(fh):
                r = {k.strip(): (v.strip() if isinstance(v, str) else v) for k, v in r.items() if k}
                r["_src"] = os.path.basename(p)
                rows.append(r)
    return rows


def to_base(val, unit, cat):
    """依類別換算為顯示基準單位；回傳 (值, 是否可辨識)。"""
    if val is None:
        return None, True
    if cat not in CAT_UNIT:
        return val, True
    fam, disp = CAT_UNIT[cat]
    table = UNIT[fam]
    u = (unit or disp).strip()
    if u not in table:
        return val, False
    return val * table[u] / table[disp], True


def parse_date(s):
    try:
        y, m, d = [int(x) for x in str(s).replace("/", "-").split("-")[:3]]
        return date(y, m, d)
    except Exception:
        return None


def finding(sev, rid, cat, item, msg, key=None):
    cause, nxt = KB.get(key, ("", "")) if key else ("", "")
    return {"severity": sev, "id": rid, "category": cat, "item": item, "msg": msg, "cause": cause, "next": nxt}


# ============================================================================
# 判定規則
# ============================================================================
def decide(v, lo, hi, u=0.0, rule="simple", guard_pct=2.0, guard_abs=None):
    """
    simple：限值內 PASS，外 FAIL；距限值小於 guard_pct（相對限值範圍或限值本身）列 MARGINAL。
    guarded：以擴充不確定度 u（同單位）設保護帶——v 在 [lo+u, hi−u] 內 PASS；
             超出 [lo−u, hi+u] FAIL；其間為 MARGINAL（不確定，無法判定符合）。
    """
    if v is None:
        return "INVALID", None
    if rule == "guarded" and u:
        if (lo is not None and v < lo - u) or (hi is not None and v > hi + u):
            return "FAIL", None
        if (lo is not None and v < lo + u) or (hi is not None and v > hi - u):
            return "MARGINAL", None
    else:
        if (lo is not None and v < lo) or (hi is not None and v > hi):
            return "FAIL", None
    # 餘裕
    marg = []
    span = (hi - lo) if (lo is not None and hi is not None and hi > lo) else None
    for lim in (lo, hi):
        if lim is None:
            continue
        ref = span if span else (abs(lim) if lim else 1.0)
        marg.append(abs(v - lim) / ref * 100)
    m = min(marg) if marg else None
    if guard_abs is not None:
        d = min(abs(v - lim) for lim in (lo, hi) if lim is not None) if (lo is not None or hi is not None) else None
        return ("MARGINAL", m) if (d is not None and d < guard_abs) else ("PASS", m)
    if m is not None and m < guard_pct:
        return "MARGINAL", m
    return "PASS", m


# ============================================================================
# IEC 62040-3 動態包絡（沿用 ups_analyze）
# ============================================================================
def transient_class(dev_pct, dur_ms):
    """以單一偏差點（偏差 dev_pct 持續 dur_ms）檢核各級包絡，回傳最佳符合等級（1/2/3/None）。"""
    try:
        from ups_analyze import envelope_check
    except Exception:
        return None
    best = None
    ts = [k * dur_ms / 1e3 / 20 for k in range(21)]
    for cls in (1, 2, 3):
        ok, _ = envelope_check(ts, [dev_pct] * len(ts), cls)
        if ok:
            best = cls
            break
    return best


# ============================================================================
# 主判定
# ============================================================================
def judge(rows, rule="simple", guard_pct=2.0, test_date=None, eff_max_plaus=97.5, eff_tol_pt=0.1):
    out, fs = [], []
    seen = {}
    by_cat = {}
    for r in rows:
        rid = r.get("id") or f"row{len(out)+1}"
        cat = (r.get("category") or "generic").strip().lower()
        item = r.get("item", "")
        cond = r.get("condition", "")
        raw = r.get("value")
        unit = r.get("unit", "")
        v, unit_ok = to_base(fnum(raw), unit, cat)
        lo, _ = to_base(fnum(r.get("min")), unit, cat)
        hi, _ = to_base(fnum(r.get("max")), unit, cat)
        u, _ = to_base(fnum(r.get("uncert")), unit, cat)
        res = {"id": rid, "category": cat, "item": item, "condition": cond, "phase": r.get("phase", ""),
               "value": v, "unit": CAT_UNIT.get(cat, (None, unit))[1], "min": lo, "max": hi, "src": r.get("_src")}
        sev_fail = "Critical" if cat in SAFETY_CATS else "Major"
        # --- 資料完整性 ---
        if rid in seen:
            fs.append(finding("Minor", rid, cat, item, f"編號重複（亦見於 {seen[rid]}）", ("data", "duplicate")))
        seen[rid] = r.get("_src")
        if not unit_ok:
            fs.append(finding("Minor", rid, cat, item, f"單位「{unit}」無法辨識", ("data", "unit")))
        tdate = parse_date(r.get("date")) or test_date
        cal = parse_date(r.get("cal_due"))
        invalid = False
        if cal and tdate and cal < tdate:
            invalid = True
            fs.append(finding("Critical" if cat in SAFETY_CATS else "Major", rid, cat, item,
                              f"儀器 {r.get('instrument','')} 校正到期日 {cal} 早於測試日 {tdate}", ("data", "cal_expired")))
        # --- 文字型結果（功能、目視） ---
        txt = str(raw or "").strip().upper()
        if fnum(raw) is None and txt in ("PASS", "OK", "合格", "FAIL", "NG", "不合格"):
            st = "PASS" if txt in ("PASS", "OK", "合格") else "FAIL"
            res["status"] = "INVALID" if invalid else st
            if st == "FAIL":
                fs.append(finding(sev_fail, rid, cat, item, f"{cond + '：' if cond else ''}結果 {raw}", (cat if (cat, "fail") in KB else "generic", "fail")))
            out.append(res); by_cat.setdefault(cat, []).append(res)
            continue
        if v is None:
            res["status"] = "INVALID"
            fs.append(finding("Major" if cat not in SAFETY_CATS else "Critical", rid, cat, item, "未填數值", ("data", "missing")))
            out.append(res); by_cat.setdefault(cat, []).append(res)
            continue
        st, margin = decide(v, lo, hi, u or 0.0, rule, guard_pct, GUARD_ABS.get(cat))
        where = "／".join(x for x in (cond, res["phase"]) if x)
        where = where + "：" if where else ""
        res["margin_pct"] = None if margin is None else round(margin, 2)
        extra = []
        # --- 類別專屬檢核 ---
        if cat == "efficiency":
            pin, pout = fnum(r.get("pin_kw")), fnum(r.get("pout_kw"))
            if pin and pout:
                e = pout / pin * 100
                res["eff_recalc"] = round(e, 3)
                if abs(e - v) > eff_tol_pt:
                    invalid = True
                    fs.append(finding("Major", rid, cat, item, f"{where}報告 {v:.2f}%，Pout/Pin 重算 {e:.2f}%（差 {e-v:+.2f} 點）",
                                      ("efficiency", "mismatch")))
            if v > eff_max_plaus:
                fs.append(finding("Major", rid, cat, item, f"{where}效率 {v:.2f}% 高於合理上限 {eff_max_plaus}%", ("efficiency", "implausible")))
        if cat == "transient":
            dur = fnum(r.get("dur_ms"))
            req = fnum(r.get("req_class"))
            if dur is not None:
                cls = transient_class(abs(v), dur)
                res["class"] = cls
                if req and (cls is None or cls > req):
                    st = "FAIL"
                    extra.append(f"偏差 {v:+.1f}% 持續 {dur:g} ms → 符合 Class {cls or '無'}，要求 Class {int(req)}")
        if cat == "hipot":
            tv, rv = fnum(r.get("test_v")), fnum(r.get("req_test_v"))
            dur, rdur = fnum(r.get("dur_s")), fnum(r.get("req_dur_s"))
            bd = str(r.get("breakdown", "")).strip().upper() in ("Y", "YES", "1", "TRUE", "是")
            if bd:
                st = "FAIL"
                fs.append(finding("Critical", rid, cat, item, f"{where}發生閃絡／擊穿", ("hipot", "breakdown")))
            if (tv is not None and rv is not None and tv < rv * 0.99) or (dur is not None and rdur is not None and dur < rdur):
                st = "INVALID"
                fs.append(finding("Critical", rid, cat, item,
                                  f"{where}施加 {tv} V／{dur} s，程序要求 {rv} V／{rdur} s", ("hipot", "procedure")))
            elif st == "FAIL" and not bd:
                fs.append(finding("Critical", rid, cat, item, f"{where}漏電流 {v:.3g} mA 超過 {hi} mA", ("hipot", "leak")))
        if cat == "ir":
            r1, r10 = fnum(r.get("ir_1min")), fnum(r.get("ir_10min"))
            if r1 and r10:
                pi = r10 / r1
                res["pi"] = round(pi, 2)
                if pi < 2.0:
                    fs.append(finding("Minor", rid, cat, item, f"{where}PI = {pi:.2f}（< 2.0）", ("ir", "pi_low")))
            if st == "FAIL":
                fs.append(finding("Critical", rid, cat, item, f"{where}{v:.3g} MΩ 低於 {lo} MΩ", ("ir", "fail")))
        if cat == "ground_bond":
            vt, it, rit = fnum(r.get("v_test")), fnum(r.get("i_test")), fnum(r.get("req_i_test"))
            if vt is not None and it:
                rc = vt / it * 1e3
                res["r_recalc_mohm"] = round(rc, 2)
                if abs(rc - v) > max(0.05 * v, 1.0):
                    fs.append(finding("Minor", rid, cat, item, f"{where}報告 {v:.1f} mΩ，V/I 重算 {rc:.1f} mΩ", ("data", "copied")))
            if it is not None and rit is not None and it < rit * 0.99:
                st = "INVALID"
                fs.append(finding("Critical", rid, cat, item, f"{where}測試電流 {it} A 低於要求 {rit} A", ("ground_bond", "procedure")))
            elif st == "FAIL":
                fs.append(finding("Critical", rid, cat, item, f"{where}{v:.1f} mΩ 超過 {hi} mΩ", ("ground_bond", "fail")))
        if cat == "touch_current" and st == "FAIL":
            fs.append(finding("Critical", rid, cat, item, f"{where}{v:.3g} mA 超過 {hi} mA", ("touch_current", "fail")))
        if invalid:
            st = "INVALID"
        res["status"] = st
        # 一般性 FAIL／MARGINAL
        handled = cat in ("hipot", "ir", "ground_bond", "touch_current")
        if st == "FAIL" and not handled:
            key = (cat, "fail") if (cat, "fail") in KB else ("generic", "fail")
            if cat == "efficiency":
                load = fnum(str(cond).replace("%", "").split("=")[-1]) if cond else None
                key = ("efficiency", "low_light" if (load is not None and load <= 50) else "low_heavy")
            uu = res['unit'] or unit
            lim = (f"低於下限 {lo:g} {uu}" if (lo is not None and v < lo) else f"高於上限 {hi:g} {uu}") if (lo is not None or hi is not None) else "未達要求"
            fs.append(finding(sev_fail, rid, cat, item, f"{where}{v:g} {uu}，{lim}"
                              + ("；" + "；".join(extra) if extra else ""), key))
        elif st == "MARGINAL":
            fs.append(finding("Minor", rid, cat, item, f"{where}{v:g} 接近限值（" + (f"距限值 < {GUARD_ABS[cat]:g}" if cat in GUARD_ABS else f"餘裕 {res.get('margin_pct')}%")
                              + ("，或落在不確定度保護帶內" if rule == "guarded" else "") + "）"))
        out.append(res)
        by_cat.setdefault(cat, []).append(res)

    # --- 跨列檢核 ---
    # 三相（或多點）數值完全相同
    groups = {}
    for r_ in out:
        if r_.get("phase") and r_.get("value") is not None:
            groups.setdefault((r_["category"], r_["item"], r_["condition"]), []).append(r_)
    for (cat, item, cond), g in groups.items():
        vals = [x["value"] for x in g]
        if len(vals) >= 3 and len(set(vals)) == 1 and not float(vals[0]).is_integer():
            fs.append(finding("Minor", ",".join(x["id"] for x in g), cat, item, f"{cond}：{len(vals)} 相數值皆為 {vals[0]}", ("data", "copied")))
        if len(vals) >= 2 and cat in ("vreg", "sharing", "thd_v", "thd_i"):
            mean = sum(vals) / len(vals)
            spread = (max(vals) - min(vals)) / abs(mean) * 100 if mean else 0
            if cat == "sharing" and spread > 5:
                for x in g:
                    if x["status"] == "PASS":
                        x["status"] = "FAIL"
                fs.append(finding("Major", ",".join(x["id"] for x in g), cat, item, f"{cond}：各機（相）差異 {spread:.1f}%", ("sharing", "fail")))
    # 效率曲線
    eff = sorted([(fnum(str(x["condition"]).replace("%", "").split("=")[-1]), x["value"], x["id"]) for x in by_cat.get("efficiency", [])
                  if x.get("value") is not None and x.get("condition")], key=lambda z: (z[0] is None, z[0]))
    eff = [e for e in eff if e[0] is not None]
    model = None
    if len(eff) >= 2:
        for a, b in zip(eff, eff[1:]):
            if b[0] <= 50 and b[1] < a[1] - 0.05:
                fs.append(finding("Minor", b[2], "efficiency", "效率", f"負載 {a[0]:g}%→{b[0]:g}% 效率由 {a[1]:.2f}% 降為 {b[1]:.2f}%",
                                  ("efficiency", "non_monotonic")))
        try:
            from dc_ups_perf import fit_loss
            model = fit_loss([(x / 100, e) for x, e, _ in eff])
        except Exception:
            model = None
    fs.sort(key=lambda f: (SEV_ORDER[f["severity"]], f["category"]))
    n = {k: sum(1 for x in out if x["status"] == k) for k in ("PASS", "MARGINAL", "FAIL", "INVALID")}  # 跨列檢核後再計數
    crit = sum(1 for f in fs if f["severity"] == "Critical")
    major = sum(1 for f in fs if f["severity"] == "Major")
    if crit:
        verdict = "不接受（REJECT）：安規或資料效力有 Critical 缺失，修正並重測後方可出廠"
    elif major:
        verdict = "有條件接受（CONDITIONAL）：Major 缺失須於出廠前改善並重測該項，或經業主書面同意"
    elif any(f["severity"] == "Minor" for f in fs):
        verdict = "接受，附待辦清單（ACCEPT with punch list）"
    else:
        verdict = "接受（ACCEPT）"
    return {"rule": rule, "counts": n, "verdict": verdict, "results": out, "findings": fs,
            "eff_points": [(x, e) for x, e, _ in eff], "loss_model": model}


def judge_report(J):
    c = J["counts"]
    lines = [f"判定規則：{J['rule']}；共 {sum(c.values())} 項：PASS {c['PASS']}、MARGINAL {c['MARGINAL']}、FAIL {c['FAIL']}、INVALID {c['INVALID']}",
             f"整體結論：{J['verdict']}", ""]
    if J.get("loss_model"):
        a, b, cc = J["loss_model"]
        lines.append(f"效率損失模型（pu）：固定 {a:.4f}、比例 {b:.4f}、平方 {cc:.4f}" + (f"；最高效率點約 {math.sqrt(a/cc)*100:.0f}% 負載" if cc > 0 else ""))
        lines.append("")
    lines.append("缺失清單：")
    for f in J["findings"]:
        lines.append(f"[{f['severity']:<11}] {f['id']}｜{f['category']}｜{f['item']}：{f['msg']}")
        if f["cause"]:
            lines.append(f"{'':14}可能原因：{f['cause']}")
            lines.append(f"{'':14}下一步：{f['next']}")
    return "\n".join(lines)


# ============================================================================
# 溫升試驗
# ============================================================================
def heatrun(cols, limits, ambient_key="ambient", stable_k=1.0, window_min=60.0):
    import numpy as np
    t = cols.get("t_min")
    if t is None:
        raise ValueError("溫升 CSV 需含 t_min 欄（分鐘）")
    amb = cols.get(ambient_key)
    sensors = [k for k in cols if k not in ("t_min", ambient_key)]
    res, fs = [], []
    for s in sensors:
        T = cols[s]
        rise = T - (amb if amb is not None else 0.0)
        m = t >= t[-1] - window_min
        d_window = float(rise[m][-1] - rise[m][0]) if m.sum() >= 2 else float("nan")
        stable = abs(d_window) <= stable_k and (t[-1] - t[0]) >= window_min
        final = float(rise[-1])
        tau = None
        if not stable and len(t) >= 6:
            # 指數外插：rise(t) = Rf − (Rf − R0)·e^(−t/τ)；以三等距點法求 Rf
            k = len(t) - 1
            i1, i2, i3 = k - 2 * (k // 3), k - (k // 3), k
            r1, r2, r3 = rise[i1], rise[i2], rise[i3]
            den = (r3 - r2) - (r2 - r1)
            if abs(t[i2] - t[i1] - (t[i3] - t[i2])) < 1e-6 and den < 0 and abs(den) > 1e-9:
                final = float(r3 - (r3 - r2) ** 2 / den)
                q = (r3 - r2) / (r2 - r1)
                if 0 < q < 1:
                    tau = float((t[i2] - t[i1]) / -math.log(q))
        lim = limits.get(s)
        st = "PASS"
        if lim is not None and final > lim:
            st = "FAIL"
        elif lim is not None and final > lim - 2:
            st = "MARGINAL"
        if not stable:
            st = st if st == "FAIL" else ("UNSTABLE" if st == "PASS" else st)
        row = {"sensor": s, "rise_end_k": round(float(rise[-1]), 2), "rise_final_k": round(final, 2),
               "d_last_window_k": round(d_window, 2), "stable": bool(stable), "tau_min": None if tau is None else round(tau, 1),
               "limit_k": lim, "status": st}
        res.append(row)
        if st == "FAIL":
            fs.append(finding("Major", s, "heatrun", s, f"溫升{'外插終值' if not stable else ''} {final:.1f} K 超過限值 {lim} K", ("heatrun", "fail")))
        if not stable:
            fs.append(finding("Minor" if st != "FAIL" else "Major", s, "heatrun", s,
                              f"最後 {window_min:g} 分鐘變化 {d_window:+.2f} K（> {stable_k} K），未達穩定；外插終值 {final:.1f} K"
                              + (f"、τ ≈ {tau:.0f} min" if tau else ""), ("heatrun", "unstable")))
        elif st == "MARGINAL":
            fs.append(finding("Minor", s, "heatrun", s, f"溫升 {final:.1f} K 距限值 {lim} K 不足 2 K"))
    if amb is not None:
        if float(np.ptp(amb)) > 5:
            fs.append(finding("Minor", "ambient", "heatrun", "環境溫度", f"試驗期間環境溫度變化 {float(np.ptp(amb)):.1f} K，溫升判讀需注意",
                              None))
    return res, fs


# ============================================================================
# 電池放電
# ============================================================================
def battery(cols, required_min, end_v_cell, cells, kt=1.0, weak_mv=None):
    import numpy as np
    t = cols.get("t_min"); v = cols.get("v_string")
    if t is None or v is None:
        raise ValueError("放電 CSV 需含 t_min 與 v_string 欄")
    v_end = end_v_cell * cells
    below = np.where(v <= v_end)[0]
    if len(below):
        k = below[0]
        if k > 0:
            t_end = float(t[k - 1] + (v_end - v[k - 1]) * (t[k] - t[k - 1]) / (v[k] - v[k - 1]))
        else:
            t_end = float(t[0])
        reached = True
    else:
        t_end = float(t[-1]); reached = False
    cap = t_end / required_min * 100 * kt
    fs = []
    res = {"v_end_string": round(v_end, 1), "t_end_min": round(t_end, 2), "reached_end_v": reached,
           "required_min": required_min, "kt": kt, "capacity_pct": round(cap, 1)}
    if reached and t_end < required_min:
        fs.append(finding("Major", "battery", "battery", "備援時間",
                          f"放電至 {end_v_cell} V/cell（{v_end:.0f} V）僅 {t_end:.1f} min，要求 {required_min:g} min（容量 {cap:.0f}%）",
                          ("battery", "fail")))
    elif not reached and t_end < required_min:
        fs.append(finding("Major", "battery", "battery", "備援時間", f"紀錄僅至 {t_end:.1f} min，未達要求 {required_min:g} min 亦未達終止電壓，資料不完整",
                          ("data", "missing")))
    # 弱電池
    cell_keys = sorted([c for c in cols if c.startswith("cell")], key=lambda s: int("".join(ch for ch in s if ch.isdigit()) or 0))
    weak = []
    if cell_keys:
        k_end = (below[0] if len(below) else len(t) - 1)
        vend = np.array([cols[c][k_end] for c in cell_keys])
        med = float(np.median(vend))
        # 監測單元可能為 2 V 單體或 12 V 電池塊：以末端平均電壓 ÷ 1.9 V 估計每單元串聯單體數，門檻按比例放大
        n_cell_unit = max(1, round(float(np.median(vend)) / 1.9))
        thr = (weak_mv if weak_mv is not None else 50.0) / 1e3 * n_cell_unit
        res["cells_per_unit_est"] = n_cell_unit
        for c, x in zip(cell_keys, vend):
            if med - x > thr:
                weak.append({"cell": c, "v_end": round(float(x), 3), "below_median_mv": round((med - x) * 1e3, 1)})
        res.update({"cells_logged": len(cell_keys), "cell_median_v_end": round(med, 3), "weak_cells": weak})
        if weak:
            fs.append(finding("Major" if (reached and t_end < required_min) else "Minor", "battery", "battery", "弱電池",
                              "放電末端低於中位數之單體：" + "、".join(f"{w['cell']}（{w['v_end']} V，−{w['below_median_mv']} mV）" for w in weak),
                              ("battery", "fail")))
    return res, fs


# ============================================================================
# 範本與 demo 資料
# ============================================================================
TEMPLATE_WFT = [
    ["id", "category", "item", "condition", "phase", "value", "unit", "min", "max", "uncert", "pin_kw", "pout_kw", "dur_ms", "req_class",
     "instrument", "cal_due", "date", "note"],
    ["E-25", "efficiency", "效率（線上模式）", "load=25%", "", "", "%", "", "", "", "", "", "", "", "功率分析儀 PA-01", "", "", "限值依 ITP"],
    ["E-50", "efficiency", "效率（線上模式）", "load=50%", "", "", "%", "", "", "", "", "", "", "", "", "", "", ""],
    ["E-75", "efficiency", "效率（線上模式）", "load=75%", "", "", "%", "", "", "", "", "", "", "", "", "", "", ""],
    ["E-100", "efficiency", "效率（線上模式）", "load=100%", "", "", "%", "", "", "", "", "", "", "", "", "", "", ""],
    ["V-100A", "vreg", "輸出電壓", "load=100%", "A", "", "V", "", "", "", "", "", "", "", "", "", "", ""],
    ["THD-NL", "thd_v", "輸出 THDv（非線性負載）", "load=100%", "A", "", "%", "", "", "", "", "", "", "", "", "", "", ""],
    ["THDI-100", "thd_i", "輸入 THDi", "load=100%", "A", "", "%", "", "", "", "", "", "", "", "", "", "", ""],
    ["TR-0-100", "transient", "步階負載 0→100%", "step", "A", "", "%", "", "", "", "", "", "", "1", "示波器 OSC-02", "", "", "value=最大偏差%"],
    ["XF-INV-BYP", "transfer", "反流器→旁路切換", "", "", "", "ms", "", "", "", "", "", "", "", "", "", "", ""],
    ["OL-125", "overload", "125% 過載持續", "load=125%", "", "", "s", "", "", "", "", "", "", "", "", "", "", ""],
    ["SH-1", "sharing", "並機均流", "load=100%", "UPS1", "", "A", "", "", "", "", "", "", "", "", "", "", ""],
]
TEMPLATE_SAFETY = [
    ["id", "category", "item", "condition", "phase", "value", "unit", "min", "max", "uncert", "test_v", "req_test_v", "dur_s", "req_dur_s",
     "breakdown", "ir_1min", "ir_10min", "v_test", "i_test", "req_i_test", "instrument", "cal_due", "date", "note"],
    ["HP-1", "hipot", "耐壓：一次側對 PE", "AC", "", "", "mA", "", "", "", "", "", "", "", "N", "", "", "", "", "", "耐壓測試器", "", "", "電壓與時間依 ITP／標準"],
    ["IR-1", "ir", "絕緣電阻：一次側對 PE", "DC", "", "", "MΩ", "", "", "", "", "", "", "", "", "", "", "", "", "", "絕緣電阻計", "", "", ""],
    ["GB-1", "ground_bond", "接地連續性：門板", "", "", "", "mΩ", "", "", "", "", "", "", "", "", "", "", "", "", "", "接地電阻測試器", "", "", ""],
    ["TC-1", "touch_current", "接觸電流", "", "", "", "mA", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", ""],
    ["SF-EPO", "safety_func", "EPO 緊急停機", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "value=PASS/FAIL"],
]


def demo_files(d):
    """示意資料（限值為示意，非任何標準或合約規定值），內含若干刻意缺失供判識展示。"""
    os.makedirs(d, exist_ok=True)
    w = [TEMPLATE_WFT[0],
         ["E-25", "efficiency", "效率（線上模式）", "load=25%", "", "94.6", "%", "95.0", "", "0.1", "52.85", "50.0", "", "", "PA-01", "2027-06-30", "2026-12-15", ""],
         ["E-50", "efficiency", "效率（線上模式）", "load=50%", "", "96.3", "%", "96.0", "", "0.1", "103.84", "100.0", "", "", "PA-01", "2027-06-30", "2026-12-15", ""],
         ["E-75", "efficiency", "效率（線上模式）", "load=75%", "", "96.6", "%", "96.0", "", "0.1", "155.93", "150.0", "", "", "PA-01", "2027-06-30", "2026-12-15", ""],
         ["E-100", "efficiency", "效率（線上模式）", "load=100%", "", "96.2", "%", "95.5", "", "0.1", "207.90", "200.0", "", "", "PA-01", "2027-06-30", "2026-12-15", ""],
         ["V-100A", "vreg", "輸出電壓", "load=100%", "A", "230.46", "V", "227.7", "232.3", "", "", "", "", "", "DMM-05", "2027-03-01", "2026-12-15", ""],
         ["V-100B", "vreg", "輸出電壓", "load=100%", "B", "230.46", "V", "227.7", "232.3", "", "", "", "", "", "DMM-05", "2027-03-01", "2026-12-15", ""],
         ["V-100C", "vreg", "輸出電壓", "load=100%", "C", "230.46", "V", "227.7", "232.3", "", "", "", "", "", "DMM-05", "2027-03-01", "2026-12-15", ""],
         ["THD-NL", "thd_v", "輸出 THDv（非線性負載）", "load=100%", "A", "4.6", "%", "", "5.0", "", "", "", "", "", "PA-01", "2027-06-30", "2026-12-15", ""],
         ["THDI-100", "thd_i", "輸入 THDi", "load=100%", "A", "3.4", "%", "", "3.0", "", "", "", "", "", "PA-01", "2027-06-30", "2026-12-15", ""],
         ["TR-0-100", "transient", "步階負載 0→100%", "step", "A", "-12", "%", "", "", "", "", "", "8", "1", "OSC-02", "2026-11-30", "2026-12-15", "示波器校正逾期"],
         ["XF-INV-BYP", "transfer", "反流器→旁路切換", "", "", "0", "ms", "", "4", "", "", "", "", "", "OSC-03", "2027-05-01", "2026-12-15", ""],
         ["OL-125", "overload", "125% 過載持續", "load=125%", "", "612", "s", "600", "", "", "", "", "", "", "", "", "2026-12-15", ""],
         ["SH-1", "sharing", "並機均流", "load=100%", "UPS1", "290", "A", "", "", "", "", "", "", "", "", "", "2026-12-15", ""],
         ["SH-2", "sharing", "並機均流", "load=100%", "UPS2", "312", "A", "", "", "", "", "", "", "", "", "", "2026-12-15", ""],
         ["SF-ALM", "alarm", "遠端告警乾接點", "", "", "PASS", "", "", "", "", "", "", "", "", "", "", "2026-12-15", ""]]
    s = [TEMPLATE_SAFETY[0],
         ["HP-1", "hipot", "耐壓：一次側對 PE", "AC", "", "12.5", "mA", "", "10", "", "2500", "2500", "60", "60", "N", "", "", "", "", "", "HV-01", "2027-02-01", "2026-12-15", "未斷開 SPD"],
         ["HP-2", "hipot", "耐壓：直流側對 PE", "DC", "", "0.8", "mA", "", "10", "", "2800", "3000", "60", "60", "N", "", "", "", "", "", "HV-01", "2027-02-01", "2026-12-15", ""],
         ["IR-1", "ir", "絕緣電阻：一次側對 PE", "DC 1000 V", "", "150", "MΩ", "100", "", "", "", "", "", "", "", "120", "190", "", "", "", "IR-01", "2027-02-01", "2026-12-15", ""],
         ["GB-1", "ground_bond", "接地連續性：門板", "", "", "132", "mΩ", "", "100", "", "", "", "", "", "", "", "", "3.3", "25", "25", "GB-01", "2027-02-01", "2026-12-15", ""],
         ["GB-2", "ground_bond", "接地連續性：框體", "", "", "18", "mΩ", "", "100", "", "", "", "", "", "", "", "", "0.45", "25", "25", "GB-01", "2027-02-01", "2026-12-15", ""],
         ["TC-1", "touch_current", "接觸電流", "", "", "2.1", "mA", "", "3.5", "", "", "", "", "", "", "", "", "", "", "", "TC-01", "2027-02-01", "2026-12-15", ""],
         ["SF-EPO", "safety_func", "EPO 緊急停機", "", "", "PASS", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "2026-12-15", ""]]
    for name, rows in (("wft.csv", w), ("safety.csv", s)):
        with open(os.path.join(d, name), "w", newline="", encoding="utf-8") as fh:
            csv.writer(fh).writerows(rows)
    import numpy as np
    t = np.arange(0, 241, 10.0)
    amb = 25 + 0.5 * np.sin(t / 40)
    hs = amb + 48 * (1 - np.exp(-t / 45))
    ch = amb + 85 * (1 - np.exp(-t / 120))           # 未穩定且外插超限
    with open(os.path.join(d, "heat.csv"), "w", newline="") as fh:
        wr = csv.writer(fh); wr.writerow(["t_min", "ambient", "igbt_hs", "choke"])
        for row in zip(t, amb, hs, ch):
            wr.writerow([f"{x:.2f}" for x in row])
    tb = np.arange(0, 16.01, 0.25)
    n = 40
    rng = np.random.default_rng(3)
    base = 2.10 - 0.012 * tb - 0.25 * (tb / 14.0) ** 6
    cellv = np.array([base + rng.normal(0, 0.004, tb.size) for _ in range(n)])
    cellv[7] -= 0.03 * tb / 14 + 0.12 * (tb / 14) ** 4
    cellv[22] -= 0.02 * tb / 14 + 0.09 * (tb / 14) ** 4
    vs = cellv.sum(axis=0) * 6                         # 240 只：每記錄單體代表 6 只
    with open(os.path.join(d, "dis.csv"), "w", newline="") as fh:
        wr = csv.writer(fh); wr.writerow(["t_min", "v_string"] + [f"cell{k+1}" for k in range(n)])
        for k in range(tb.size):
            wr.writerow([f"{tb[k]:.2f}", f"{vs[k]:.1f}"] + [f"{cellv[j][k]:.3f}" for j in range(n)])
    return d


def load_ts(path):
    import numpy as np
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rd = csv.DictReader(fh)
        cols = {k.strip(): [] for k in rd.fieldnames}
        for row in rd:
            for k, v in row.items():
                cols[k.strip()].append(fnum(v) if fnum(v) is not None else float("nan"))
    return {k: np.array(v, float) for k, v in cols.items()}


# ============================================================================
# 圖表與 HTML 報告
# ============================================================================
def _png(fig):
    buf = io.BytesIO(); fig.savefig(buf, format="png", dpi=110); buf.seek(0)
    import matplotlib.pyplot as plt
    plt.close(fig)
    return base64.b64encode(buf.read()).decode()


def plot_eff(J, path=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    pts = J.get("eff_points") or []
    if not pts:
        return None
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    x = [p[0] for p in pts]; y = [p[1] for p in pts]
    ax.plot(x, y, "o", color="#1f3b73", label="measured")
    mins = [(fnum(str(r["condition"]).replace("%", "").split("=")[-1]), r["min"]) for r in J["results"]
            if r["category"] == "efficiency" and r.get("min") is not None]
    if mins:
        ax.plot([m[0] for m in mins], [m[1] for m in mins], "_", ms=18, mew=2, color="#d9480f", label="spec min")
    if J.get("loss_model"):
        from dc_ups_perf import eff_at
        xs = [k for k in range(10, 126, 2)]
        ax.plot(xs, [eff_at(J["loss_model"], k / 100) for k in xs], lw=1, color="#6b7280", label="loss-model fit")
    ax.set_xlabel("load [%]"); ax.set_ylabel("efficiency [%]"); ax.grid(alpha=.25); ax.legend(frameon=False, fontsize=8)
    ax.set_title("Efficiency vs load", fontsize=10); fig.tight_layout()
    if path:
        fig.savefig(path, dpi=130)
    return _png(fig)


def plot_heat(cols, res, path=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    amb = cols.get("ambient")
    for r in res:
        rise = cols[r["sensor"]] - (amb if amb is not None else 0)
        ln, = ax.plot(cols["t_min"], rise, lw=1.6, label=f"{r['sensor']} ({r['status']})")
        if r["limit_k"] is not None:
            ax.axhline(r["limit_k"], color=ln.get_color(), ls="--", lw=.8)
        if not r["stable"]:
            ax.plot([cols["t_min"][-1]], [r["rise_final_k"]], "x", color=ln.get_color(), ms=8)
    ax.set_xlabel("t [min]"); ax.set_ylabel("temperature rise [K]"); ax.grid(alpha=.25); ax.legend(frameon=False, fontsize=8)
    ax.set_title("Heat run (dashed: limit, x: extrapolated final)", fontsize=10); fig.tight_layout()
    if path:
        fig.savefig(path, dpi=130)
    return _png(fig)


def plot_batt(cols, res, end_v_cell, path=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.6))
    ax[0].plot(cols["t_min"], cols["v_string"], color="#1f3b73")
    ax[0].axhline(res["v_end_string"], color="#d9480f", ls="--", lw=1)
    ax[0].axvline(res["required_min"], color="#6b7280", ls=":", lw=1)
    ax[0].set_xlabel("t [min]"); ax[0].set_ylabel("string V"); ax[0].grid(alpha=.25)
    ax[0].set_title(f"Discharge: {res['t_end_min']} min to end voltage (req. {res['required_min']:g})", fontsize=10)
    weak = {w["cell"] for w in res.get("weak_cells", [])}
    for c in [k for k in cols if k.startswith("cell")]:
        ax[1].plot(cols["t_min"], cols[c], lw=1.6 if c in weak else .5, color="#d9480f" if c in weak else "#9aa5b8",
                   label=c if c in weak else None)
    ax[1].axhline(end_v_cell, color="#d9480f", ls="--", lw=1)
    ax[1].set_xlabel("t [min]"); ax[1].set_ylabel("cell V"); ax[1].grid(alpha=.25)
    if weak:
        ax[1].legend(frameon=False, fontsize=8)
    ax[1].set_title("Cell voltages (orange: weak)", fontsize=10); fig.tight_layout()
    if path:
        fig.savefig(path, dpi=130)
    return _png(fig)


def html_report(title, J=None, H=None, B=None):
    esc = lambda s: (str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"))
    fs = (J or {}).get("findings", []) + (H or {}).get("findings", []) + (B or {}).get("findings", [])
    fs.sort(key=lambda f: SEV_ORDER[f["severity"]])
    crit = sum(f["severity"] == "Critical" for f in fs); major = sum(f["severity"] == "Major" for f in fs)
    verdict = (J or {}).get("verdict") or ("不接受（REJECT）" if crit else "有條件接受（CONDITIONAL）" if major else "接受（ACCEPT）")
    if crit and J is None:
        verdict = "不接受（REJECT）"
    elif major and J and "REJECT" not in verdict and "CONDITIONAL" not in verdict:
        verdict = "有條件接受（CONDITIONAL）：溫升或電池項目有 Major 缺失"
    color = "#c0262d" if "REJECT" in verdict else "#d9480f" if "CONDITIONAL" in verdict else "#0b7a5c"
    h = [f"""<!DOCTYPE html><html lang="zh-Hant"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{esc(title)}</title><style>
body{{font-family:"Noto Sans TC","PingFang TC","Microsoft JhengHei",sans-serif;color:#1d2433;margin:0;background:#fff;line-height:1.7}}
main{{max-width:1080px;margin:0 auto;padding:24px 18px 60px}}h1{{font-size:26px;margin:0 0 6px}}h2{{font-size:20px;margin:34px 0 10px;border-bottom:2px solid #e3e7ef;padding-bottom:4px}}
.v{{border-left:6px solid {color};background:#f6f8fb;padding:12px 16px;font-weight:700;color:{color};font-size:17px}}
table{{border-collapse:collapse;width:100%;font-size:14px}}th,td{{border-bottom:1px solid #e3e7ef;padding:6px 8px;text-align:left;vertical-align:top}}th{{background:#f4f6fa}}
.scroll{{overflow-x:auto}}.Critical{{color:#c0262d;font-weight:700}}.Major{{color:#d9480f;font-weight:700}}.Minor{{color:#8a6d00}}.Observation{{color:#6b7280}}
.PASS{{color:#0b7a5c}}.FAIL{{color:#c0262d;font-weight:700}}.MARGINAL,.UNSTABLE{{color:#b45309;font-weight:700}}.INVALID{{color:#7c3aed;font-weight:700}}
img{{max-width:100%;height:auto}}.small{{color:#6b7280;font-size:13px}}
@media(max-width:640px){{th,td{{font-size:13px;padding:5px}}}}
</style></head><body><main><h1>{esc(title)}</h1><p class="small">由 wft.py 產生。限值取自輸入紀錄（ITP）；本報告為紀錄判讀，最終判定以見證人員簽認為準。</p>
<div class="v">整體結論：{esc(verdict)}</div>"""]
    cnt = {s: sum(f["severity"] == s for f in fs) for s in SEV_ORDER}
    h.append("<p>缺失統計：" + "、".join(f'<span class="{k}">{k} {v}</span>' for k, v in cnt.items()) + "</p>")
    h.append("<h2>缺失清單（Punch list）</h2><div class='scroll'><table><tr><th>等級</th><th>編號</th><th>類別／項目</th><th>內容</th><th>可能原因</th><th>下一步</th></tr>")
    for f in fs:
        h.append(f"<tr><td class='{f['severity']}'>{f['severity']}</td><td>{esc(f['id'])}</td><td>{esc(f['category'])}<br>{esc(f['item'])}</td>"
                 f"<td>{esc(f['msg'])}</td><td>{esc(f['cause'])}</td><td>{esc(f['next'])}</td></tr>")
    h.append("</table></div>")
    if J:
        h.append(f"<h2>逐項結果</h2><p class='small'>判定規則：{J['rule']}</p><div class='scroll'><table><tr><th>編號</th><th>類別</th><th>項目</th><th>條件</th><th>相</th><th>量測值</th><th>下限</th><th>上限</th><th>判定</th></tr>")
        for r in J["results"]:
            val = "" if r.get("value") is None else f"{r['value']:g} {r.get('unit') or ''}"
            h.append(f"<tr><td>{esc(r['id'])}</td><td>{esc(r['category'])}</td><td>{esc(r['item'])}</td><td>{esc(r['condition'])}</td><td>{esc(r.get('phase',''))}</td>"
                     f"<td>{esc(val)}</td><td>{'' if r.get('min') is None else r['min']}</td><td>{'' if r.get('max') is None else r['max']}</td>"
                     f"<td class='{r['status']}'>{r['status']}</td></tr>")
        h.append("</table></div>")
        if J.get("_img"):
            h.append(f"<img alt='效率對負載曲線與規格下限' src='data:image/png;base64,{J['_img']}'>")
    if H:
        h.append("<h2>溫升試驗</h2><div class='scroll'><table><tr><th>測點</th><th>結束溫升 K</th><th>終值（外插）K</th><th>最後視窗變化 K</th><th>穩定</th><th>限值 K</th><th>判定</th></tr>")
        for r in H["results"]:
            h.append(f"<tr><td>{esc(r['sensor'])}</td><td>{r['rise_end_k']}</td><td>{r['rise_final_k']}</td><td>{r['d_last_window_k']}</td>"
                     f"<td>{'是' if r['stable'] else '否'}</td><td>{'' if r['limit_k'] is None else r['limit_k']}</td><td class='{r['status']}'>{r['status']}</td></tr>")
        h.append("</table></div>")
        if H.get("_img"):
            h.append(f"<img alt='溫升曲線' src='data:image/png;base64,{H['_img']}'>")
    if B:
        r = B["result"]
        h.append(f"<h2>電池放電試驗</h2><p>放電至終止電壓 {r['v_end_string']} V：{r['t_end_min']} min（要求 {r['required_min']} min），"
                 f"容量 {r['capacity_pct']}%（溫度修正係數 {r['kt']}）。</p>")
        if B.get("_img"):
            h.append(f"<img alt='電池組與單體放電曲線' src='data:image/png;base64,{B['_img']}'>")
    h.append("</main></body></html>")
    return "\n".join(h)


# ============================================================================
# 自我測試
# ============================================================================
def selftest():
    import tempfile
    ok = True

    def chk(n, c):
        nonlocal ok
        ok &= bool(c)
        print(f"[{'PASS' if c else 'FAIL'}] {n}")

    chk("判定：simple 限值內 PASS", decide(5, 0, 10)[0] == "PASS")
    chk("判定：simple 距上限 1%（< 2%）→ MARGINAL", decide(9.9, 0, 10)[0] == "MARGINAL")
    chk("判定：guarded 在保護帶內 → MARGINAL", decide(9.8, None, 10, 0.3, "guarded")[0] == "MARGINAL")
    chk("判定：guarded 超出 限值+u → FAIL", decide(10.4, None, 10, 0.3, "guarded")[0] == "FAIL")
    chk("單位：0.132 Ω → 132 mΩ（接地連續性）", abs(to_base(0.132, "Ω", "ground_bond")[0] - 132) < 1e-9)
    chk("單位：0.15 GΩ → 150 MΩ（絕緣電阻）", abs(to_base(0.15, "GΩ", "ir")[0] - 150) < 1e-6)
    chk("動態：偏差 5% 持續 1 ms 符合 Class 1", transient_class(5, 1) == 1)
    d = demo_files(os.path.join(tempfile.mkdtemp(), "wft"))
    J = judge(read_rows([os.path.join(d, "wft.csv"), os.path.join(d, "safety.csv")]))
    F = J["findings"]
    has = lambda sev, rid, word="": any(f["severity"] == sev and rid in f["id"] and word in (f["msg"] + f["cause"]) for f in F)
    chk("效率：25% 載低於規格 → Major（輕載固定損失）", has("Major", "E-25", "固定損失"))
    chk("效率：100% 載報告值與重算一致（96.20%）不誤報", not has("Major", "E-100", "重算"))
    chk("效率：50% 載 96.3% 距下限 0.3 點 → 不列 MARGINAL", not any(f["id"] == "E-50" for f in F))
    chk("效率：75% 載報告 96.6%、重算 96.20% → 不符", has("Major", "E-75", "重算"))
    chk("三相數值完全相同 → 疑抄錄", has("Minor", "V-100A", "皆為"))
    chk("示波器校正逾期 → 動態測試 INVALID", any(r["id"] == "TR-0-100" and r["status"] == "INVALID" for r in J["results"]))
    chk("並機均流差 7.3% → Major，兩機判定改為 FAIL", has("Major", "SH-1", "差異") and all(r["status"] == "FAIL" for r in J["results"] if r["category"] == "sharing"))
    chk("效率重算不符之紀錄判定為 INVALID", any(r["id"] == "E-75" and r["status"] == "INVALID" for r in J["results"]))
    chk("耐壓漏電流超限 → Critical（Y 電容／SPD）", has("Critical", "HP-1", "SPD"))
    chk("耐壓施加電壓不足 → Critical 程序無效", has("Critical", "HP-2", "要求"))
    chk("接地連續性 132 mΩ > 100 mΩ → Critical", has("Critical", "GB-1", "超過"))
    chk("PI = 190/120 = 1.58 < 2 → Minor", has("Minor", "IR-1", "PI"))
    chk("整體結論為不接受", "REJECT" in J["verdict"])
    hr, hf = heatrun(load_ts(os.path.join(d, "heat.csv")), {"igbt_hs": 55, "choke": 80})
    hs = {r["sensor"]: r for r in hr}
    chk(f"溫升：散熱座穩定且 PASS（{hs['igbt_hs']['rise_final_k']} K）", hs["igbt_hs"]["stable"] and hs["igbt_hs"]["status"] == "PASS")
    chk(f"溫升：電抗器未穩定，外插終值 ≈ 85 K（得 {hs['choke']['rise_final_k']} K）→ FAIL",
        (not hs["choke"]["stable"]) and abs(hs["choke"]["rise_final_k"] - 85) < 2 and hs["choke"]["status"] == "FAIL")
    br, bf = battery(load_ts(os.path.join(d, "dis.csv")), 15, 1.75, 240)
    chk(f"電池：放電時間 {br['t_end_min']} min < 15 min → Major", br["t_end_min"] < 15 and any(f["severity"] == "Major" for f in bf))
    chk(f"電池：辨識弱電池 cell8、cell23（得 {[w['cell'] for w in br.get('weak_cells', [])]}）",
        {w["cell"] for w in br.get("weak_cells", [])} == {"cell8", "cell23"})
    print("自我測試：" + ("全部通過" if ok else "有失敗項目"))
    return ok


# ============================================================================
# CLI
# ============================================================================
def main():
    ap = argparse.ArgumentParser(description="WFT／FAT 與安規測試結果分析")
    sub = ap.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("template"); t.add_argument("--kind", choices=["wft", "safety", "heatrun", "battery"], required=True)
    j = sub.add_parser("judge")
    j.add_argument("--data", action="append", required=True, help="結果 CSV，可重複")
    j.add_argument("--rule", choices=["simple", "guarded"], default="simple")
    j.add_argument("--guard", type=float, default=2.0, help="MARGINAL 門檻：距限值 < 此百分比")
    j.add_argument("--test-date", help="未逐列填日期時之測試日 YYYY-MM-DD")
    j.add_argument("--eff-max", type=float, default=97.5, help="線上雙轉換效率合理上限 %")
    j.add_argument("--json"); j.add_argument("--plot")
    h = sub.add_parser("heatrun")
    h.add_argument("--data", required=True); h.add_argument("--limit", action="append", default=[], help="測點=溫升限值K")
    h.add_argument("--ambient", default="ambient"); h.add_argument("--stable-k", type=float, default=1.0)
    h.add_argument("--window-min", type=float, default=60.0); h.add_argument("--plot"); h.add_argument("--json")
    b = sub.add_parser("battery")
    b.add_argument("--data", required=True); b.add_argument("--required-min", type=float, required=True)
    b.add_argument("--end-v", type=float, required=True, help="終止電壓 V/cell"); b.add_argument("--cells", type=int, required=True)
    b.add_argument("--kt", type=float, default=1.0, help="溫度修正係數（依電池製造商或 IEEE 450 表）")
    b.add_argument("--weak-mv", type=float, help="弱電池判定：低於中位數 mV（2 V 單體預設 50）")
    b.add_argument("--plot"); b.add_argument("--json")
    r = sub.add_parser("report")
    r.add_argument("--judge"); r.add_argument("--heatrun"); r.add_argument("--battery")
    r.add_argument("--title", default="見證工廠測試（WFT）與安規測試結果分析報告"); r.add_argument("--html", required=True)
    dm = sub.add_parser("demo"); dm.add_argument("--dir", default="wft_demo")
    sub.add_parser("selftest")
    A = ap.parse_args()

    if A.cmd == "selftest":
        sys.exit(0 if selftest() else 1)
    if A.cmd == "template":
        w = csv.writer(sys.stdout)
        if A.kind == "wft":
            w.writerows(TEMPLATE_WFT)
        elif A.kind == "safety":
            w.writerows(TEMPLATE_SAFETY)
        elif A.kind == "heatrun":
            w.writerows([["t_min", "ambient", "sensor1", "sensor2"], [0, "", "", ""]])
        else:
            w.writerows([["t_min", "v_string", "cell1", "cell2", "..."], [0, "", "", "", ""]])
        return
    if A.cmd == "judge":
        J = judge(read_rows(A.data), A.rule, A.guard, parse_date(A.test_date) if A.test_date else None, A.eff_max)
        print(judge_report(J))
        if A.plot:
            plot_eff(J, A.plot)
        if A.json:
            with open(A.json, "w", encoding="utf-8") as fh:
                json.dump(J, fh, ensure_ascii=False, indent=2)
        return
    if A.cmd == "heatrun":
        cols = load_ts(A.data)
        lim = {s.split("=")[0]: float(s.split("=")[1]) for s in A.limit}
        res, fs = heatrun(cols, lim, A.ambient, A.stable_k, A.window_min)
        for r_ in res:
            print(f"{r_['sensor']:<12} 結束 {r_['rise_end_k']:>6} K  終值 {r_['rise_final_k']:>6} K  視窗變化 {r_['d_last_window_k']:+.2f} K  "
                  f"{'穩定' if r_['stable'] else '未穩定'}  限值 {r_['limit_k']}  → {r_['status']}")
        for f in fs:
            print(f"[{f['severity']}] {f['item']}：{f['msg']}")
        if A.plot:
            plot_heat(cols, res, A.plot)
        if A.json:
            with open(A.json, "w", encoding="utf-8") as fh:
                json.dump({"results": res, "findings": fs, "_data": A.data}, fh, ensure_ascii=False, indent=2)
        return
    if A.cmd == "battery":
        cols = load_ts(A.data)
        res, fs = battery(cols, A.required_min, A.end_v, A.cells, A.kt, A.weak_mv)
        print(json.dumps(res, ensure_ascii=False))
        for f in fs:
            print(f"[{f['severity']}] {f['item']}：{f['msg']}")
        if A.plot:
            plot_batt(cols, res, A.end_v, A.plot)
        if A.json:
            with open(A.json, "w", encoding="utf-8") as fh:
                json.dump({"result": res, "findings": fs, "_data": A.data, "_end_v": A.end_v}, fh, ensure_ascii=False, indent=2)
        return
    if A.cmd == "report":
        J = H = B = None
        if A.judge:
            J = json.load(open(A.judge, encoding="utf-8")); J["_img"] = plot_eff(J)
        if A.heatrun:
            H = json.load(open(A.heatrun, encoding="utf-8"))
            if os.path.exists(H.get("_data", "")):
                H["_img"] = plot_heat(load_ts(H["_data"]), H["results"])
        if A.battery:
            B = json.load(open(A.battery, encoding="utf-8"))
            if os.path.exists(B.get("_data", "")):
                B["_img"] = plot_batt(load_ts(B["_data"]), B["result"], B.get("_end_v", 1.75))
        with open(A.html, "w", encoding="utf-8") as fh:
            fh.write(html_report(A.title, J, H, B))
        print(f"已輸出 {A.html}")
        return
    if A.cmd == "demo":
        d = demo_files(A.dir)
        J = judge(read_rows([os.path.join(d, "wft.csv"), os.path.join(d, "safety.csv")]))
        print(judge_report(J))
        cols = load_ts(os.path.join(d, "heat.csv"))
        hr, hf = heatrun(cols, {"igbt_hs": 55, "choke": 80})
        bc = load_ts(os.path.join(d, "dis.csv"))
        br, bf = battery(bc, 15, 1.75, 240)
        J["_img"] = plot_eff(J, os.path.join(d, "eff.png"))
        H = {"results": hr, "findings": hf, "_img": plot_heat(cols, hr, os.path.join(d, "heat.png"))}
        B = {"result": br, "findings": bf, "_img": plot_batt(bc, br, 1.75, os.path.join(d, "battery.png"))}
        with open(os.path.join(d, "WFT_report.html"), "w", encoding="utf-8") as fh:
            fh.write(html_report("見證工廠測試（WFT）與安規測試結果分析報告（示範資料）", J, H, B))
        print(f"\n示範檔案與報告：{d}/（wft.csv、safety.csv、heat.csv、dis.csv、WFT_report.html、eff.png、heat.png、battery.png）")


def _run_cli():
    """輸入錯誤（檔案、欄位、參數範圍）以一行訊息結束，不顯示程式追蹤。"""
    try:
        main()
    except (ValueError, KeyError, FileNotFoundError) as e:
        print(f"錯誤：{e}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    _run_cli()
