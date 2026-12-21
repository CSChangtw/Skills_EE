#!/usr/bin/env python3
"""
delta_ups.py — 台達電（Delta Electronics）三相 UPS 機組分析模組
（Ultron HPH／DPS、Modulon DPH 等；SNMP 卡 InsightPower、Modbus 卡）

資料來源（擇一或併用）：
  1. SNMP 快照：snmpwalk 文字輸出（數值 OID 或 MIB 名稱皆可）
       snmpwalk -v2c -c public -On <ip> .1.3.6.1.4.1.2254.2.5 > walk.txt   （DeltaUPSv5-MIB）
       snmpwalk -v2c -c public -On <ip> .1.3.6.1.4.1.2254.2.4 >> walk.txt  （舊版 DeltaUPS-MIB）
       snmpwalk -v2c -c public -On <ip> .1.3.6.1.2.1.33       >> walk.txt  （RFC 1628 標準 UPS-MIB）
  2. 趨勢紀錄 CSV：timestamp ＋ 量測欄位（本模組 poll 指令產生，或管理軟體匯出後以 --colmap 對應）
  3. 事件紀錄：SNMP 卡／管理軟體匯出之事件 CSV 或文字檔（時間＋訊息）
  4. Modbus RTU：依台達 Modbus 卡手冊第 3 章建立暫存器表 CSV（assets/delta_modbus_map_template.csv）

分析：
  • 型號辨識並比對型錄規格：輸出電壓調整率、頻率、各相負載率與不平衡、過載曲線、效率、輸入功因、
    正負電池組電壓平衡與每 cell 浮充電壓、電池溫度與壽命折減、電池更換日期、旁路同步
  • 模組式（DPH）功率模組表：故障旗標、PFC／INV 溫度離散、N+1 冗餘餘裕
  • 告警解讀：38 項 dupsAlarm 與 33 項功率模組狀態 → 可能原因／建議檢查
  • 趨勢：負載成長推估（達 80 %／100 % 之日期）、效率對負載曲線、放電事件與實測備援時間、溫度
  • 事件：分類統計、停電／電池供電持續時間、旁路切換次數、告警反覆（flapping）、事件序列
安全原則：本模組僅讀取（SNMP GET/WALK、Modbus 功能碼 0x02/0x03/0x04），不實作任何寫入或控制指令
（關機、旁路、測試、繼電器等 r/w 物件），避免誤動作影響關鍵負載。

用法：
  python delta_ups.py snapshot walk.txt [--model DPH-120K] [--modules 6] [--json out.json]
  python delta_ups.py trend log.csv [--colmap timestamp=Time out_load_pct_1=LoadR ...] [--plot trend.png]
  python delta_ups.py events events.csv [--time-col Time --msg-col Event]
  python delta_ups.py poll --host 192.168.1.50 --community public --interval 60 --count 1440 --out log.csv
  python delta_ups.py modbus --map regmap.csv --port COM3 --baud 9600 --unit 1   （或 --dump raw.csv 解碼）
  python delta_ups.py demo --outdir demo/     產生示範資料並完整分析
  python delta_ups.py selftest
"""
from __future__ import annotations
import argparse
import csv
import json
import math
import os
import re
import subprocess
import sys
import time
from collections import Counter, defaultdict
from datetime import datetime, timedelta

# ============================================================================
# 1. MIB 對照表（DeltaUPSv5-MIB / DeltaUPS-MIB / RFC 1628）
#    來源：Observium MIB 資料庫收錄之 DeltaUPSv5-MIB、DeltaUPS-MIB；IETF RFC 1628
# ============================================================================
V5 = "1.3.6.1.4.1.2254.2.5"
V4 = "1.3.6.1.4.1.2254.2.4"
RFC = "1.3.6.1.2.1.33"

OID = {}          # oid（不含 .0）→ (canonical, scale, kind)  kind: num/str/enum/alarm/pm
NAME2CANON = {}   # MIB 物件名稱 → canonical（供 MIB 名稱格式之 walk）


def _reg(oid, canon, scale=1.0, kind="num", mibname=None):
    OID[oid] = (canon, scale, kind)
    if mibname:
        NAME2CANON[mibname] = (canon, scale, kind)


_IDENT = ["Manufacturer", "Model", "UPSSoftwareVersion", "AgentSoftwareVersion", "Name", "AttachedDevices",
          "RatingOutputVA", "RatingOutputVoltage", "RatingOutputFrequency", "RatingInputVoltage",
          "RatingInputFrequency", "RatingBatteryVoltage", "LowTransferVoltUpBound", "LowTransferVoltLowBound",
          "HighTransferVoltUpBound", "HighTransferVoltLowBound", "LowBattTime", "OutletRelays", "Type"]
_IDENT_CANON = ["manufacturer", "model", "fw_ups", "fw_agent", "name", "attached", "rating_va", "rating_vout",
                "rating_fout", "rating_vin", "rating_fin", "rating_vbat", "lt_up", "lt_low", "ht_up", "ht_low",
                "low_batt_time_s", "outlet_relays", "ups_type"]
for base, ver in ((V5, "v5"), (V4, "v4")):
    for i, (n, c) in enumerate(zip(_IDENT, _IDENT_CANON), 1):
        kind = "str" if i <= 6 else ("enum" if i == 19 else "num")
        nm = "dupsIdent" + n if i <= 5 else "dups" + n
        _reg(f"{base}.1.{i}", c, 1.0, kind, nm)

# --- v5 input / output / bypass ---
_reg(f"{V5}.4.1", "in_lines", mibname="dupsInputNumLines")
for k in range(3):
    p = k + 1; b = 2 + 5 * k
    ll = ["12", "23", "31"][k]
    _reg(f"{V5}.4.{b}", f"in_f_{p}", 0.1, mibname=f"dupsInputFrequency{p}")
    _reg(f"{V5}.4.{b+1}", f"in_v_{p}", 0.1, mibname=f"dupsInputVoltage{p}")
    _reg(f"{V5}.4.{b+2}", f"in_vll_{p}", 0.1, mibname=f"dupsInputVoltage{ll}")
    _reg(f"{V5}.4.{b+3}", f"in_i_{p}", 0.1, mibname=f"dupsInputCurrent{p}")
    _reg(f"{V5}.4.{b+4}", f"in_p_{p}", 1.0, mibname=f"dupsInputPower{p}")
for i, c in zip(range(17, 21), ["in_e_1", "in_e_2", "in_e_3", "in_e_total"]):
    _reg(f"{V5}.4.{i}", c, 1.0, mibname="dupsInputEnergy" + (c[-1] if c[-1] != "l" else "Total"))
_reg(f"{V5}.4.21", "in_fail_cause", kind="enum", mibname="dupsInputLineFailCause")
_reg(f"{V5}.4.22", "in_bad_status", kind="enum", mibname="dupsInputBadStatus")
_reg(f"{V5}.5.1", "out_source", kind="enum", mibname="dupsOutputSource")
_reg(f"{V5}.5.2", "out_f", 0.1, mibname="dupsOutputFrequency")
_reg(f"{V5}.5.3", "out_lines", mibname="dupsOutputNumLines")
for k in range(3):
    p = k + 1; b = 4 + 5 * k; ll = ["12", "23", "31"][k]
    _reg(f"{V5}.5.{b}", f"out_v_{p}", 0.1, mibname=f"dupsOutputVoltage{p}")
    _reg(f"{V5}.5.{b+1}", f"out_vll_{p}", 0.1, mibname=f"dupsOutputVoltage{ll}")
    _reg(f"{V5}.5.{b+2}", f"out_i_{p}", 0.1, mibname=f"dupsOutputCurrent{p}")
    _reg(f"{V5}.5.{b+3}", f"out_p_{p}", 1.0, mibname=f"dupsOutputPower{p}")
    _reg(f"{V5}.5.{b+4}", f"out_load_pct_{p}", 1.0, mibname=f"dupsOutputLoad{p}")
_reg(f"{V5}.5.19", "out_kw", 0.1, mibname="dupsOutputTotalActivePower")
_reg(f"{V5}.5.20", "out_kva", 0.1, mibname="dupsOutputTotalApparentPower")
_reg(f"{V5}.5.21", "out_pf_pct", 1.0, mibname="dupsOutputTotalPowerFactor")
_reg(f"{V5}.5.25", "out_e_total", 1.0, mibname="dupsOutputEnergyTotal")
_reg(f"{V5}.6.1", "byp_f", 0.1, mibname="dupsBypassFrequency")
for k in range(3):
    p = k + 1; b = 3 + 4 * k; ll = ["12", "23", "31"][k]
    _reg(f"{V5}.6.{b}", f"byp_v_{p}", 0.1, mibname=f"dupsBypassVoltage{p}")
    _reg(f"{V5}.6.{b+1}", f"byp_vll_{p}", 0.1, mibname=f"dupsBypassVoltage{ll}")
    _reg(f"{V5}.6.{b+2}", f"byp_i_{p}", 0.1, mibname=f"dupsBypassCurrent{p}")
    _reg(f"{V5}.6.{b+3}", f"byp_p_{p}", 1.0, mibname=f"dupsBypassPower{p}")
_reg(f"{V5}.6.15", "sts_temp", 1.0, mibname="dupsBypassSTSTemperature")
# --- v5 battery ---
for i, (c, s, kd, nm) in enumerate([
        ("bat_condition", 1, "enum", "dupsBatteryCondition"), ("bat_status", 1, "enum", "dupsBatteryStatus"),
        ("bat_charge", 1, "enum", "dupsBatteryCharge"), ("bat_sec_on", 1, "num", "dupsSecondsOnBattery"),
        ("bat_est_min", 1, "num", "dupsBatteryEstimatedTime"), ("bat_v_pos", 0.1, "num", "dupsBatteryPosVoltage"),
        ("bat_v_neg", 0.1, "num", "dupsBatteryNegVoltage"), ("bat_i_pos", 0.1, "num", "dupsBatteryPosCurrent"),
        ("bat_i_neg", 0.1, "num", "dupsBatteryNegCurrent"), ("bat_cap_pos", 1, "num", "dupsBatteryPosCapacity"),
        ("bat_cap_neg", 1, "num", "dupsBatteryNegCapacity"), ("bat_temp", 1, "num", "dupsTemperature"),
        ("bat_last_replace", 1, "str", "dupsLastReplaceDate"), ("bat_next_replace", 1, "str", "dupsNextReplaceDate"),
        ("bat_breaker", 1, "enum", "dupsBatteryBreaker"), ("bat_cab_temp_1", 1, "num", "dupsBatteryCab1Tempurature"),
        ("bat_cab_temp_2", 1, "num", "dupsBatteryCab2Tempurature"), ("bat_cab_temp_3", 1, "num", "dupsBatteryCab3Tempurature"),
        ("bat_cab_temp_4", 1, "num", "dupsBatteryCab4Tempurature")], 1):
    _reg(f"{V5}.7.{i}", c, s, kd, nm)
_reg(f"{V5}.8.2", "test_result", kind="enum", mibname="dupsTestResultsSummary")
_reg(f"{V5}.8.3", "test_detail", kind="str", mibname="dupsTestResultsDetail")

ALARMS_V5 = ["Disconnect", "InputOutOfRange", "BatteryLow", "LoadOnBypass", "Other", "BatteryGroundFault",
             "TestInProgress", "BatteryTestFail", "FuseFailure", "OutputOverload", "InverterAbnormal", "LoadOnReserve",
             "Temperature", "BypassOutOfRange", "Standby", "ChargerFail", "FanFail", "EconomicMode", "OutputOff",
             "SmartShutdown", "EmergencyPowerOff", "UPSShutdown", "EPO", "OutVoltOverLimit", "OutVoltUnderLimit",
             "PowerModule", "OutputBreaker", "OutletBank1Breaker", "OutletBank2Breaker", "OutletBank3Breaker",
             "OutletBank4Breaker", "Summary", "RedundancyLoss", "PhaseAsynchronous", "RectifierAbnormal",
             "BypassBreakerOpen", "MainInputBreakerOpen", "ManualBypassBreaker"]
for i, n in enumerate(ALARMS_V5, 1):
    _reg(f"{V5}.9.{i}", "alarm_" + n, kind="alarm", mibname="dupsAlarm" + n)

PM_COLS = ["ID", "PFCTemp", "INVTemp", "INVTempR", "INVTempS", "INVTempT", "INVVolt1", "INVVolt2", "INVVolt3",
           "StsNotExist", "StsOff", "StsRepair", "StsFaultShutdown", "StsPFCFuseFail", "StsPFCOverTempWarning",
           "StsPFCOverTempShutdown", "StsPFCOverVoltWarning", "StsPFCOverVoltShutdown", "StsPFCUnderVoltWarning",
           "StsPFCUnderVoltShutdown", "StsPFCGeneralFault", "StsPFCFanFail", "StsPFCCurrentLimit", "StsPFCOff",
           "StsPFCInnerCommFail", "StsPFCNotCalibrated", "StsINVFuseFail", "StsINVOverTempWarning",
           "StsINVOverTempShutdown", "StsINVFanFail", "StsINVShortCircuit", "StsINVSTSFail", "StsINVCircuitFail",
           "StsINVOverVolt", "StsINVOverload", "StsINVInnerCommFail", "StsINVEPO", "StsINVParallelCommFail",
           "StsINVParallelFail", "StsINVSTSOn", "StsINVNotCalibrated", "StsChargerFail", "SummaryStatus",
           "PFCTempR", "PFCTempS", "PFCTempT"]
PM_SCALE = {"INVVolt1": 0.1, "INVVolt2": 0.1, "INVVolt3": 0.1}

# --- v4（舊版）：輸入／輸出／旁路欄位順序（單位未完整公開，以自動量級判斷）---
_reg(f"{V4}.4.1", "in_lines", mibname=None)
for k in range(3):
    b = 2 + 3 * k; p = k + 1
    _reg(f"{V4}.4.{b}", f"in_f_{p}", 0.1); _reg(f"{V4}.4.{b+1}", f"in_v_{p}", 0.0); _reg(f"{V4}.4.{b+2}", f"in_i_{p}", 0.0)
_reg(f"{V4}.5.1", "out_source", kind="enum"); _reg(f"{V4}.5.2", "out_f", 0.1)
for k in range(3):
    b = 4 + 4 * k; p = k + 1
    _reg(f"{V4}.5.{b}", f"out_v_{p}", 0.0); _reg(f"{V4}.5.{b+1}", f"out_i_{p}", 0.0)
    _reg(f"{V4}.5.{b+2}", f"out_p_{p}", 1.0); _reg(f"{V4}.5.{b+3}", f"out_load_pct_{p}", 1.0)
_reg(f"{V4}.6.1", "byp_f", 0.1)
for k in range(3):
    b = 3 + 3 * k; p = k + 1
    _reg(f"{V4}.6.{b}", f"byp_v_{p}", 0.0); _reg(f"{V4}.6.{b+1}", f"byp_i_{p}", 0.0); _reg(f"{V4}.6.{b+2}", f"byp_p_{p}", 1.0)
for i, (c, s, kd) in enumerate([("bat_condition", 1, "enum"), ("bat_status", 1, "enum"), ("bat_charge", 1, "enum"),
                                ("bat_sec_on", 1, "num"), ("bat_est_min", 1, "num"), ("bat_v", 0.1, "num"),
                                ("bat_i", 0.1, "num"), ("bat_cap", 1, "num"), ("bat_temp", 1, "num"),
                                ("bat_last_replace", 1, "str"), ("bat_next_replace", 1, "str")], 1):
    _reg(f"{V4}.7.{i}", c, s, kd)
ALARMS_V4 = ["Disconnect", "PowerFail", "BatteryLow", "LoadWarning", "LoadSeverity", "LoadOnBypass", "UPSFault",
             "BatteryGroundFault", "TestInProgress", "BatteryTestFail", "FuseFailure", "OutputOverload",
             "OutputOverCurrent", "InverterAbnormal", "RectifierAbnormal", "ReserveAbnormal", "LoadOnReserve",
             "Temperature", "OutputBad", "BypassBad", "UPSOff", "ChargerFail", "FanFail", "EconomicMode",
             "OutputOff", "SmartShutdown", "EmergencyPowerOff", "UPSShutdown", "OutputBreaker", "RedundancyLoss"]
for i, n in enumerate(ALARMS_V4, 1):
    _reg(f"{V4}.9.{i}", "alarm_" + n, kind="alarm")

# --- RFC 1628 UPS-MIB（多數 SNMP 卡同時支援）---
_reg(f"{RFC}.1.1.1", "manufacturer", kind="str", mibname="upsIdentManufacturer")
_reg(f"{RFC}.1.1.2", "model", kind="str", mibname="upsIdentModel")
_reg(f"{RFC}.1.2.1", "rfc_bat_status", kind="enum", mibname="upsBatteryStatus")
_reg(f"{RFC}.1.2.2", "bat_sec_on", mibname="upsSecondsOnBattery")
_reg(f"{RFC}.1.2.3", "bat_est_min", mibname="upsEstimatedMinutesRemaining")
_reg(f"{RFC}.1.2.4", "bat_cap", mibname="upsEstimatedChargeRemaining")
_reg(f"{RFC}.1.2.5", "bat_v", 0.1, mibname="upsBatteryVoltage")
_reg(f"{RFC}.1.2.6", "bat_i", 0.1, mibname="upsBatteryCurrent")
_reg(f"{RFC}.1.2.7", "bat_temp", 1.0, mibname="upsBatteryTemperature")
_reg(f"{RFC}.1.4.1", "rfc_out_source", kind="enum", mibname="upsOutputSource")
_reg(f"{RFC}.1.4.2", "out_f", 0.1, mibname="upsOutputFrequency")
_reg(f"{RFC}.1.6.1", "rfc_alarms_present", mibname="upsAlarmsPresent")
RFC_TABLES = {  # 表格欄（index = 相別）
    f"{RFC}.1.3.3.1.2": ("in_f", 0.1), f"{RFC}.1.3.3.1.3": ("in_v", 1.0), f"{RFC}.1.3.3.1.4": ("in_i", 0.1),
    f"{RFC}.1.3.3.1.5": ("in_p", 1.0), f"{RFC}.1.4.4.1.2": ("out_v", 1.0), f"{RFC}.1.4.4.1.3": ("out_i", 0.1),
    f"{RFC}.1.4.4.1.4": ("out_p", 1.0), f"{RFC}.1.4.4.1.5": ("out_load_pct", 1.0),
    f"{RFC}.1.5.3.1.2": ("byp_v", 1.0), f"{RFC}.1.5.3.1.3": ("byp_i", 0.1), f"{RFC}.1.5.3.1.4": ("byp_p", 1.0)}
RFC_OUT_SOURCE = {1: "other", 2: "none", 3: "normal", 4: "bypass", 5: "battery", 6: "booster", 7: "reducer"}
RFC_BAT_STATUS = {1: "unknown", 2: "batteryNormal", 3: "batteryLow", 4: "batteryDepleted"}

# ============================================================================
# 2. 型錄規格資料庫（台達官方型錄；未列者為 None，可以 --spec JSON 擴充或覆寫）
# ============================================================================
SPECS = {
    "HPH": {  # Ultron HPH 60–120 kVA（Leaflet EKACCK-03）
        "models": {"HPH-60K": 60, "HPH-80K": 80, "HPH-100K": 100, "HPH-120K": 120},
        "kw_per_kva": 1.0, "vin_range": (332, 477), "vin_derate": (229, 332), "fin_range": (40, 70),
        "pf_in_min": 0.99, "thdi_max": 3.0, "v_reg_pct": 1.0, "f_reg_hz": 0.05, "thdv_lin": 2.0, "thdv_nl": None,
        "overload": [(125, 600), (150, 60), (1e9, 1)], "eff_online": 96.0, "eff_eco": 99.0,
        "bat_nominal_pm": 240, "bat_blocks": (30, 46), "module_kw": None,
        "source": "Delta Leaflet_UPS_HPH-60-120-kVA_en-gb_EKACCK-03-ZL"},
    "DPH-S": {  # Modulon DPH 20–120 kVA（20 kW 模組；Leaflet EKACCK-01）
        "models": {"DPH-80K": 80, "DPH-120K": 120},
        "kw_per_kva": 1.0, "vin_range": (305, 477), "vin_derate": (228, 305), "fin_range": (40, 70),
        "pf_in_min": 0.99, "thdi_max": 2.0, "v_reg_pct": 1.0, "f_reg_hz": None, "thdv_lin": 1.0, "thdv_nl": 5.0,
        "overload": [(125, 600), (150, 60), (1e9, 1)], "eff_online": 96.2, "eff_eco": 99.0,
        "bat_nominal_pm": 240, "bat_range_pm": (180, 276), "bat_blocks": (30, 46), "module_kw": 20,
        "charger_max_a": {"DPH-80K": 32, "DPH-120K": 48},
        "source": "Delta Leaflet_UPS_DPH-20-120-kVA_en-gb_EKACCK-01-ZL"},
    "DPH-L": {  # Modulon DPH 50–300/500/600 kVA（50 kW 模組；Leaflet EKACCM-04）
        "models": {"DPH-300K": 300, "DPH-500K": 500, "DPH-600K": 600},
        "kw_per_kva": 1.0, "vin_range": (305, 478), "vin_derate": (229, 305), "fin_range": (40, 70),
        "pf_in_min": 0.99, "thdi_max": 3.0, "v_reg_pct": 1.0, "f_reg_hz": None, "thdv_lin": 1.0, "thdv_nl": 5.0,
        "overload": [(125, 600), (150, 60), (1e9, 1)], "eff_online": 96.5, "eff_eco": 99.0,
        "bat_nominal_pm": 240, "bat_blocks": (30, 46), "module_kw": 50,
        "charger_max_a": {"DPH-300K": 90, "DPH-500K": 135, "DPH-600K": 180},
        "source": "Delta Leaflet_UPS_DPH-50-300.500.600-kVA_en-gb_EKACCM-04-ZL"},
}


def identify(model_str, rating_va=None):
    """由型號字串（或額定 VA）辨識系列與額定。"""
    s = (model_str or "").upper().replace(" ", "")
    m = re.search(r"(HPH|DPH|DPS|DPM|NT|IPT)[-_]?(\d{2,4})K", s)
    if m:
        name = f"{m.group(1)}-{m.group(2)}K"
        for fam, sp in SPECS.items():
            if name in sp["models"]:
                return fam, name, sp["models"][name]
        return None, name, float(m.group(2))
    if rating_va:
        return None, None, rating_va / 1000
    return None, None, None


# ============================================================================
# 3. 告警知識庫：dupsAlarm / 功率模組狀態 → 意義、可能原因、建議檢查
# ============================================================================
ALARM_KB = {
    "Disconnect": ("SNMP 卡與 UPS 通訊中斷", "卡片未插妥、內部通訊線、UPS 控制板當機", "重新插拔卡片（依手冊程序）；檢查卡片韌體與 UPS 通訊協定設定"),
    "InputOutOfRange": ("市電輸入超出範圍", "市電電壓／頻率異常、發電機供電不穩、輸入斷路器跳脫", "比對輸入電壓頻率紀錄與型錄輸入範圍；檢查發電機調速"),
    "PowerFail": ("市電中斷，電池供電", "市電停電或輸入異常", "記錄電池供電時間；確認發電機啟動"),
    "BatteryLow": ("電池電壓低", "長時間停電、電池容量衰退、充電器故障", "量測每顆電池電壓與內阻；檢查放電紀錄"),
    "LoadOnBypass": ("負載由旁路供電（未受保護）", "過載轉旁路、反流器故障、手動旁路、ECO 模式", "確認原因後儘速回到線上模式；查事件紀錄前一筆告警"),
    "BatteryGroundFault": ("電池接地故障", "電池櫃絕緣劣化、漏液、電纜破皮", "停機後量測正負極對地電壓與絕緣電阻；檢查漏液（高壓危險，需合格人員）"),
    "BatteryTestFail": ("電池測試失敗", "電池容量衰退、個別電池開路、連接鬆脫", "量測各顆電池內阻與電壓；檢查端子扭力"),
    "FuseFailure": ("保險絲熔斷", "元件短路、突波", "停機檢查熔絲與上游元件；需原廠服務"),
    "OutputOverload": ("輸出過載", "負載超過額定、湧入電流、單相過載", "比對各相負載率；分散負載；依過載曲線評估可持續時間"),
    "OutputOverCurrent": ("輸出過電流", "負載短路、湧入電流", "檢查下游短路與突入負載"),
    "InverterAbnormal": ("反流器異常", "IGBT／驅動故障、過溫、感測異常", "查功率模組表故障旗標；聯絡原廠"),
    "RectifierAbnormal": ("整流器（PFC）異常", "輸入缺相、PFC 故障、過溫", "量測三相輸入；查模組 PFC 狀態旗標"),
    "LoadOnReserve": ("由備援電源供電", "旁路／備援模式", "確認主電源狀態"),
    "Temperature": ("溫度過高", "機房空調失效、濾網堵塞、風扇故障", "量測進出風溫度；清潔濾網；檢查風扇"),
    "BypassOutOfRange": ("旁路電源超出範圍", "旁路電壓／頻率異常（發電機）", "此時無法切旁路保護，避免維修操作"),
    "PhaseAsynchronous": ("反流器與旁路不同步", "旁路頻率超出同步窗、發電機頻率漂移", "比對旁路與輸出頻率；調整同步窗或發電機"),
    "Standby": ("待機（無輸出）", "UPS 尚未開機或已關機", "確認操作狀態"),
    "ChargerFail": ("充電器故障", "充電器板故障、電池斷路器開啟", "檢查電池斷路器；量測充電電流"),
    "FanFail": ("風扇故障", "風扇老化（壽命約 5–7 年，依原廠）、異物", "更換風扇；確認過溫告警"),
    "EconomicMode": ("ECO 模式運轉", "設定啟用 ECO", "ECO 模式時負載由旁路供電，評估是否適合關鍵負載"),
    "OutputOff": ("輸出關閉", "人為關機、保護動作", "查事件紀錄"),
    "SmartShutdown": ("智慧關機程序進行中", "電池低或排程關機", "確認伺服器關機狀態"),
    "EmergencyPowerOff": ("緊急停機（EPO）", "EPO 按鈕或外部 EPO 迴路動作", "確認 EPO 迴路接線與按鈕狀態"),
    "EPO": ("緊急停機（EPO）", "EPO 動作", "同上"),
    "UPSShutdown": ("UPS 關機", "保護動作或人為", "查事件紀錄"),
    "OutVoltOverLimit": ("輸出電壓過高", "感測異常、控制故障", "以校正電表量測輸出電壓"),
    "OutVoltUnderLimit": ("輸出電壓過低", "過載、控制故障", "量測輸出電壓與負載"),
    "PowerModule": ("功率模組異常", "模組故障（見模組表）", "查 dupsPMTable 各模組狀態旗標"),
    "OutputBreaker": ("輸出斷路器開啟", "人為或跳脫", "確認斷路器狀態"),
    "RedundancyLoss": ("冗餘失效（N+1 不成立）", "負載超過 N 個模組容量、模組故障或移除", "比對負載與在線模組數；補模組或降載"),
    "BypassBreakerOpen": ("旁路斷路器開啟", "維修後未復歸", "確認旁路斷路器位置"),
    "MainInputBreakerOpen": ("主輸入斷路器開啟", "維修後未復歸或跳脫", "確認主輸入斷路器"),
    "ManualBypassBreaker": ("維修旁路斷路器閉合", "維修狀態", "維修完成後依程序復歸（注意切換順序）"),
    "TestInProgress": ("電池測試進行中", "排程或手動測試", "—"),
    "Other": ("其他告警", "—", "查事件紀錄"),
    "Summary": ("綜合告警", "任一告警成立", "查其他告警項"),
}
PM_KB = {
    "StsFaultShutdown": "模組故障停機 → 原廠更換模組",
    "StsPFCFuseFail": "PFC 保險絲熔斷 → 檢查輸入側短路", "StsINVFuseFail": "INV 保險絲熔斷 → 原廠檢修",
    "StsPFCOverTempWarning": "PFC 過溫預警 → 檢查風扇與進風溫度", "StsPFCOverTempShutdown": "PFC 過溫停機",
    "StsINVOverTempWarning": "INV 過溫預警 → 檢查風扇與進風溫度", "StsINVOverTempShutdown": "INV 過溫停機",
    "StsPFCOverVoltWarning": "DC bus 過壓預警", "StsPFCOverVoltShutdown": "DC bus 過壓停機",
    "StsPFCUnderVoltWarning": "DC bus 欠壓預警", "StsPFCUnderVoltShutdown": "DC bus 欠壓停機",
    "StsPFCGeneralFault": "PFC 一般故障", "StsPFCFanFail": "PFC 風扇故障", "StsINVFanFail": "INV 風扇故障",
    "StsPFCCurrentLimit": "PFC 限流（輸入電流達上限）", "StsINVShortCircuit": "輸出短路",
    "StsINVSTSFail": "模組靜態開關故障", "StsINVCircuitFail": "反流器電路故障", "StsINVOverVolt": "反流器過壓",
    "StsINVOverload": "模組過載（均流不良或總負載過高）", "StsPFCInnerCommFail": "PFC 內部通訊失敗",
    "StsINVInnerCommFail": "INV 內部通訊失敗", "StsINVParallelCommFail": "並聯通訊失敗",
    "StsINVParallelFail": "並聯故障", "StsChargerFail": "模組充電器故障", "StsINVEPO": "EPO 動作",
    "StsPFCNotCalibrated": "PFC 未校正", "StsINVNotCalibrated": "INV 未校正", "StsRepair": "模組維修模式",
    "StsOff": "模組關閉", "StsPFCOff": "PFC 關閉", "StsINVSTSOn": "模組靜態開關導通（正常運轉狀態）",
}
PM_BENIGN = {"StsNotExist", "StsINVSTSOn", "SummaryStatus"}

ON_WORDS = {"on", "active", "alarm", "yes", "true", "fail", "abnormal", "occur", "occurred"}
OFF_WORDS = {"off", "normal", "no", "false", "inactive", "ok", "none", "clear"}


# ============================================================================
# 4. SNMP walk 解析
# ============================================================================
_LINE = re.compile(r'^\s*(?P<key>[^=]+?)\s*=\s*(?:(?P<type>[A-Za-z0-9\- ]+):\s*)?(?P<val>.*)$')


def _norm_oid(k):
    k = k.strip()
    k = re.sub(r"^iso\.", "1.", k)
    k = re.sub(r"^\.", "", k)
    return k


def _parse_value(raw):
    raw = raw.strip()
    m = re.match(r'^"(.*)"$', raw)
    if m:
        return m.group(1), None
    m = re.match(r'^([A-Za-z][\w\-]*)\((-?\d+)\)', raw)       # enum: on(1)
    if m:
        return int(m.group(2)), m.group(1)
    m = re.match(r'^(-?\d+(?:\.\d+)?)', raw)
    if m:
        v = float(m.group(1))
        return (int(v) if v.is_integer() else v), None
    m = re.match(r'^\((\d+)\)', raw)                             # Timeticks
    if m:
        return int(m.group(1)), None
    return raw, None


def parse_walk(text, alarm_on=(1,)):
    """回傳 dict：canonical → 值（已換算），以及 'pm' 模組表、'alarms'、'raw'。"""
    d = {"pm": defaultdict(dict), "alarms": {}, "raw": {}, "labels": {}, "mib": set()}
    for line in text.splitlines():
        m = _LINE.match(line)
        if not m or "No Such" in line or "No more variables" in line:
            continue
        key, val = m.group("key"), m.group("val")
        v, label = _parse_value(val)
        k = _norm_oid(key)
        canon = scale = kind = None
        idx = None
        if k[0].isdigit():
            base = re.sub(r"\.0$", "", k)
            if base in OID:
                canon, scale, kind = OID[base]
            elif base.startswith(V5 + ".10.6.1."):
                col, idx = base[len(V5) + 8:].split(".")[:2]
                canon, kind = "pm:" + PM_COLS[int(col) - 1], "pm"
            else:
                for tb, (c, s) in RFC_TABLES.items():
                    if base.startswith(tb + "."):
                        canon, scale, kind = f"{c}_{base.split('.')[-1]}", s, "num"
                        break
            if base.startswith(V5): d["mib"].add("DeltaUPSv5-MIB")
            elif base.startswith(V4): d["mib"].add("DeltaUPS-MIB")
            elif base.startswith(RFC): d["mib"].add("RFC1628 UPS-MIB")
        else:
            nm = k.split("::")[-1]
            parts = nm.split(".")
            obj = parts[0]
            if obj in NAME2CANON:
                canon, scale, kind = NAME2CANON[obj]
            elif obj.startswith("dupsPM") and obj[6:] in PM_COLS and len(parts) > 1:
                canon, kind, idx = "pm:" + obj[6:], "pm", parts[1]
            elif obj.startswith("dupsAlarm"):
                canon, kind = "alarm_" + obj[9:], "alarm"
            if "DeltaUPSv5" in k: d["mib"].add("DeltaUPSv5-MIB")
        if canon is None:
            continue
        d["raw"][canon if idx is None else f"{canon}.{idx}"] = (v, label)
        if label:
            d["labels"][canon] = label
        if kind == "pm":
            col = canon[3:]
            if isinstance(v, (int, float)):
                v = v * PM_SCALE.get(col, 1.0)
            d["pm"][int(idx)][col] = (v, label)
            continue
        if kind == "alarm":
            d["alarms"][canon[6:]] = _is_on(v, label, alarm_on)
            continue
        if kind == "num" and isinstance(v, (int, float)):
            if scale == 0.0:      # 量級自動判斷（v4 未公開單位）
                v = v * 0.1 if abs(v) > 1000 else v
            else:
                v = v * scale
        d[canon] = v
    # v5 負組電壓以 −0.1 V 表示，統一取絕對值
    for c in ("bat_v_neg", "bat_i_neg"):
        if isinstance(d.get(c), (int, float)):
            d[c] = abs(d[c])
    if "rfc_out_source" in d and "out_source" not in d:
        d["out_source_label"] = RFC_OUT_SOURCE.get(d["rfc_out_source"], str(d["rfc_out_source"]))
    elif "out_source" in d:
        lab = d["labels"].get("out_source")
        if not lab:
            rfc = RFC_OUT_SOURCE.get(d["out_source"])
            lab = f"code {d['out_source']}" + (f"（RFC 1628 對應 {rfc}；台達列舉未公開，請以 MIB 檔確認）" if rfc else "")
        d["out_source_label"] = lab
    d["pm"] = dict(d["pm"])
    d["mib"] = sorted(d["mib"])
    return d


def _is_on(v, label, alarm_on):
    if label:
        lw = label.lower()
        if lw in ON_WORDS or any(w in lw for w in ("fail", "alarm", "abnormal")):
            return True
        if lw in OFF_WORDS:
            return False
    if isinstance(v, (int, float)):
        return int(v) in alarm_on
    if isinstance(v, str):
        return v.strip().lower() in ON_WORDS
    return False


# ============================================================================
# 5. 快照評估
# ============================================================================
def _vals(d, prefix, n=3):
    return [d.get(f"{prefix}_{i}") for i in range(1, n + 1) if isinstance(d.get(f"{prefix}_{i}"), (int, float))]


def assess_snapshot(d, model=None, modules=None, spec_override=None, now=None, vnom=None):
    F = []
    now = now or datetime.now()

    def add(level, item, value, cause="—", check="—"):
        F.append({"level": level, "item": item, "value": value, "possible_causes": cause, "checks": check})

    fam, mname, kva = identify(model or d.get("model"), d.get("rating_va"))
    sp = dict(SPECS.get(fam, {}))
    if spec_override:
        sp.update(spec_override)
    info = {"series": fam, "model": mname or d.get("model"), "rating_kva": kva,
            "fw_ups": d.get("fw_ups"), "fw_agent": d.get("fw_agent"), "mib": d.get("mib"),
            "spec_source": sp.get("source")}
    if not fam:
        add("INFO", "型號", f"{d.get('model')}", "型錄資料庫未收錄此型號",
            "以 --spec 提供規格 JSON（v_reg_pct、eff_online、overload 等）")
    # ---- 輸出 ----
    vout = _vals(d, "out_v")
    vn = vnom or d.get("rating_vout")
    if vn and vn > 300:   # 額定以線電壓表示
        vn = vn / math.sqrt(3)
    vn = vn or 230.0
    reg = sp.get("v_reg_pct", 1.0)
    if vout:
        devs = [(v - vn) / vn * 100 for v in vout]
        worst = max(devs, key=abs)
        lvl = "OK" if abs(worst) <= reg else ("WARN" if abs(worst) <= 2 * reg else "FAIL")
        add(lvl, "輸出相電壓偏差", " / ".join(f"{v:.1f} V({x:+.2f}%)" for v, x in zip(vout, devs)) + f"（規格 ±{reg}%）",
            "感測校正偏差、設定值、量測位置壓降" if lvl != "OK" else "—",
            "以校正電表於 UPS 輸出端子量測比對" if lvl != "OK" else "—")
    fo = d.get("out_f"); fb = d.get("byp_f")
    if isinstance(fo, (int, float)) and sp.get("f_reg_hz") and (d.get("out_source_label", "").lower().startswith(("normal", "online", "inverter", "code 3"))):
        fnom = d.get("rating_fout") or (50 if abs(fo - 50) < 5 else 60)
        if abs(fo - fnom) > sp["f_reg_hz"] and not (isinstance(fb, (int, float)) and abs(fb - fo) < 0.1):
            add("WARN", "輸出頻率", f"{fo:.2f} Hz（規格 ±{sp['f_reg_hz']} Hz，未追蹤旁路）")
    if isinstance(fo, (int, float)) and isinstance(fb, (int, float)) and abs(fo - fb) > 0.5:
        add("WARN", "輸出與旁路頻率差", f"{fo:.2f} / {fb:.2f} Hz",
            "旁路頻率超出同步窗（發電機）", "此時切旁路為非同步切換，避免手動旁路操作")
    # ---- 負載 ----
    loads = _vals(d, "out_load_pct")
    if loads:
        mx = max(loads); imb = (mx - min(loads))
        add("OK" if mx <= 80 else ("WARN" if mx <= 100 else "FAIL"), "各相負載率",
            " / ".join(f"{x:.0f}%" for x in loads) + f"（相間差 {imb:.0f} 點）",
            "負載過高" if mx > 80 else "—", "規劃擴充或分散負載；保留 20% 以上餘裕" if mx > 80 else "—")
        if imb > 20:
            add("WARN", "三相負載不平衡", f"最大差 {imb:.0f} 個百分點", "單相負載集中於某相",
                "重新分配 PDU 迴路；不平衡會增加中性線電流與直流匯流排 2f 漣波")
        if mx > 100 and sp.get("overload"):
            for lim, sec in sp["overload"]:
                if mx <= lim:
                    add("FAIL", "過載可持續時間（型錄過載曲線）", f"{mx:.0f}% → 約 {sec:g} s 後轉旁路",
                        "負載超過額定", "立即卸載非關鍵負載")
                    break
    # 冗餘（模組式）
    mk = sp.get("module_kw")
    kw = d.get("out_kw") or (sum(_vals(d, "out_p")) / 1000 if _vals(d, "out_p") else None)
    pm_present = [i for i, r in d.get("pm", {}).items()
                  if not _is_on(*(r.get("StsNotExist", (0, None))), alarm_on=(1,))]
    nmod = modules or (len(pm_present) if pm_present else None)
    if mk and kw is not None and nmod:
        need = math.ceil(kw / mk) if kw > 0 else 1
        red = nmod - need
        add("OK" if red >= 1 else "WARN", "模組冗餘", f"負載 {kw:.1f} kW，模組 {nmod} × {mk} kW → N+{red}",
            "負載成長或模組故障" if red < 1 else "—", "補足模組以維持 N+1" if red < 1 else "—")
    # ---- 效率與輸入 ----
    pin = sum(_vals(d, "in_p")); pout = sum(_vals(d, "out_p")) or ((d.get("out_kw") or 0) * 1000)
    if pin > 0 and pout > 0 and not d.get("out_source_label", "").lower().startswith(("battery", "bypass", "code 4", "code 5")):
        eff = pout / pin * 100
        load_avg = sum(loads) / len(loads) if loads else None
        e_spec = sp.get("eff_online")
        if load_avg is not None and load_avg < 25:
            add("INFO", "效率", f"{eff:.1f}%（負載 {load_avg:.0f}% 偏低，效率本就較低，不作判定）")
        elif e_spec:
            lvl = "OK" if eff >= e_spec - 1.5 else "WARN"
            add(lvl, "線上模式效率", f"{eff:.1f}%（型錄 {e_spec}%，含充電功率與量測誤差）",
                "充電中（電池補充電）、風扇全速、元件老化" if lvl == "WARN" else "—",
                "於電池充飽後重測；比對同型機組" if lvl == "WARN" else "—")
        vin = _vals(d, "in_v"); iin = _vals(d, "in_i")
        if vin and iin and len(vin) == len(iin):
            S = sum(v * i for v, i in zip(vin, iin))
            if S > 0:
                pf = pin / S
                if pf < (sp.get("pf_in_min") or 0.99) - 0.02 and (load_avg or 100) >= 50:
                    add("WARN", "輸入功因", f"{pf:.3f}（型錄 ≥ {sp.get('pf_in_min')}）", "PFC 異常、輸入諧波", "以電力分析儀量測輸入 THDi")
    vin = _vals(d, "in_v")
    if vin and sp.get("vin_range"):
        lo, hi = sp["vin_range"]
        vll = [v * math.sqrt(3) for v in vin]
        if min(vll) < lo or max(vll) > hi:
            add("WARN", "輸入線電壓超出滿載範圍", f"{min(vll):.0f}–{max(vll):.0f} V（滿載範圍 {lo}–{hi} V）",
                "市電電壓偏離", "低於範圍時需降載運轉（型錄降額曲線）")
        if len(vin) == 3 and max(vin) - min(vin) > 0.03 * (sum(vin) / 3):
            add("WARN", "輸入電壓不平衡", f"{max(vin)-min(vin):.1f} V", "市電不平衡、上游接觸不良", "量測上游配電盤")
    # ---- 電池 ----
    vp, vng = d.get("bat_v_pos"), d.get("bat_v_neg")
    if isinstance(vp, (int, float)) and isinstance(vng, (int, float)) and vp > 0 and vng > 0:
        diff = (vp - vng) / ((vp + vng) / 2) * 100
        add("OK" if abs(diff) <= 2 else "WARN", "正負電池組電壓平衡", f"+{vp:.1f} / −{vng:.1f} V（差 {diff:+.2f}%）",
            "某組電池劣化或連接不良、充電不均" if abs(diff) > 2 else "—",
            "分別量測正負組各顆電池電壓與內阻" if abs(diff) > 2 else "—")
        nb = d.get("_bat_blocks")
        if nb:
            per_cell = (vp + vng) / nb / 6
            src = str(d.get("out_source_label", "")).lower()
            if src not in ("battery",):
                lvl = "OK" if 2.23 <= per_cell <= 2.30 else "WARN"
                add(lvl, "每 cell 浮充電壓（VRLA 典型 2.23–2.30 V，以電池原廠為準）", f"{per_cell:.3f} V/cell（{nb} 顆 12 V）",
                    "浮充設定或溫度補償不當" if lvl == "WARN" else "—", "核對電池原廠浮充電壓與溫度補償係數" if lvl == "WARN" else "—")
    for side in ("pos", "neg"):
        c = d.get(f"bat_cap_{side}")
        if isinstance(c, (int, float)) and c < 90 and str(d.get("out_source_label", "")).lower() != "battery":
            add("WARN", f"{'正' if side == 'pos' else '負'}組電池容量", f"{c:.0f}%（市電模式）", "充電未完成或電池衰退", "確認充電電流與充電時間")
    bt = d.get("bat_temp")
    temps = [x for x in [bt] + [d.get(f"bat_cab_temp_{i}") for i in range(1, 5)] if isinstance(x, (int, float)) and x > 0]
    if temps:
        tmax = max(temps)
        life = 0.5 ** ((tmax - 25) / 10) if tmax > 25 else 1.0
        add("OK" if tmax <= 25 else ("WARN" if tmax <= 30 else "FAIL"), "電池溫度",
            f"{tmax:.0f} °C；VRLA 壽命約為 25 °C 時之 {life*100:.0f}%（每升 10 °C 壽命減半之經驗法則）",
            "電池室空調不足" if tmax > 25 else "—", "電池室維持 20–25 °C" if tmax > 25 else "—")
    nr = d.get("bat_next_replace")
    if isinstance(nr, str):
        dt = _parse_date(nr)
        if dt:
            days = (dt - now).days
            if days < 0:
                add("FAIL", "電池更換日期", f"{nr}（已逾期 {-days} 天）", "—", "安排更換並先做容量測試")
            elif days < 180:
                add("WARN", "電池更換日期", f"{nr}（剩 {days} 天）", "—", "編列更換預算")
    # ---- 告警 ----
    active = [a for a, on in d.get("alarms", {}).items() if on and a not in ("Summary",)]
    for a in active:
        kb = ALARM_KB.get(a, (a, "—", "查原廠手冊"))
        lvl = "INFO" if a in ("TestInProgress", "EconomicMode", "Standby") else "FAIL"
        add(lvl, f"告警：{kb[0]}（dupsAlarm{a}）", "作用中", kb[1], kb[2])
    if d.get("alarms") and not active:
        add("OK", "告警", f"{len(d['alarms'])} 項皆未作用（判讀：數值 1 視為作用；若不符請以 --alarm-on 調整）")
    # ---- 功率模組 ----
    pm = d.get("pm", {})
    if pm:
        temps_inv, temps_pfc = {}, {}
        for i, r in sorted(pm.items()):
            if _is_on(*r.get("StsNotExist", (0, None)), alarm_on=(1,)):
                continue
            flags = [c for c, (v, lb) in r.items() if c.startswith("Sts") and c not in PM_BENIGN and _is_on(v, lb, (1,))]
            for fl in flags:
                add("WARN" if "Warning" in fl or fl in ("StsRepair", "StsOff", "StsPFCOff") else "FAIL",
                    f"功率模組 #{i}：{fl}", "作用中", PM_KB.get(fl, fl), "查模組事件紀錄；聯絡台達服務")
            if isinstance(r.get("INVTemp", (None,))[0], (int, float)):
                temps_inv[i] = r["INVTemp"][0]
            if isinstance(r.get("PFCTemp", (None,))[0], (int, float)):
                temps_pfc[i] = r["PFCTemp"][0]
        for nm, tt in (("INV", temps_inv), ("PFC", temps_pfc)):
            if len(tt) >= 2:
                avg = sum(tt.values()) / len(tt)
                hot = {i: t for i, t in tt.items() if t - avg > 8}
                add("WARN" if hot else "OK", f"模組 {nm} 溫度離散",
                    ", ".join(f"#{i}:{t:.0f}°C" for i, t in sorted(tt.items())) + f"（平均 {avg:.1f}°C）",
                    "該模組風扇老化、進風受阻或均流不良" if hot else "—",
                    "檢查高溫模組風扇與前方擋板；比對各模組輸出電流" if hot else "—")
    return {"info": info, "findings": F}


def _parse_date(s):
    s = s.strip()
    for fmt in ("%Y/%m/%d", "%Y-%m-%d", "%m/%d/%Y", "%d/%m/%Y", "%Y%m%d"):
        try:
            return datetime.strptime(s, fmt)
        except ValueError:
            pass
    return None


# ============================================================================
# 6. 趨勢分析
# ============================================================================
CANON_ALIASES = {
    "timestamp": ["timestamp", "time", "datetime", "date time", "日期時間", "時間"],
    "out_load_pct_1": ["load r", "load1", "output load 1", "loadr", "r相負載"],
    "out_load_pct_2": ["load s", "load2", "output load 2", "loads"],
    "out_load_pct_3": ["load t", "load3", "output load 3", "loadt"],
}


def load_trend(path, colmap=None):
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        raise ValueError("CSV 無資料")
    cols = list(rows[0].keys())
    m = {}
    low = {c.lower().strip(): c for c in cols}
    for canon in set(list(CANON_ALIASES) + [c for c in cols]):
        if canon in cols:
            m[canon] = canon
    for canon, al in CANON_ALIASES.items():
        for a in al:
            if a in low and canon not in m:
                m[canon] = low[a]
    for mib, (canon, sc, kd) in NAME2CANON.items():
        if mib in cols:
            m[canon] = mib
    if colmap:
        m.update(colmap)
    tcol = m.get("timestamp", cols[0])
    data = defaultdict(list)
    ts = []
    for r in rows:
        t = _parse_ts(r[tcol])
        if t is None:
            continue
        ts.append(t)
        for canon, c in m.items():
            if canon == "timestamp":
                continue
            v = r.get(c, "")
            try:
                data[canon].append(float(v))
            except ValueError:
                data[canon].append(v if v != "" else float("nan"))
    return ts, dict(data)


_TS_FMTS = ["%Y-%m-%d %H:%M:%S", "%Y/%m/%d %H:%M:%S", "%Y-%m-%dT%H:%M:%S", "%m/%d/%Y %H:%M:%S",
            "%d/%m/%Y %H:%M:%S", "%Y-%m-%d %H:%M", "%Y/%m/%d %H:%M", "%m/%d/%Y %H:%M", "%Y/%m/%d %p %I:%M:%S"]


def _parse_ts(s):
    s = (s or "").strip().replace("上午", "AM").replace("下午", "PM")
    for f in _TS_FMTS:
        try:
            return datetime.strptime(s, f)
        except ValueError:
            pass
    try:
        return datetime.fromisoformat(s)
    except ValueError:
        return None


def assess_trend(ts, data, rating_kva=None, module_kw=None, modules=None, bat_blocks=None):
    import numpy as np
    R = {"n": len(ts), "span_days": (ts[-1] - ts[0]).total_seconds() / 86400 if ts else 0}
    F = []

    def add(level, item, value, cause="—", check="—"):
        F.append({"level": level, "item": item, "value": value, "possible_causes": cause, "checks": check})

    t_days = np.array([(t - ts[0]).total_seconds() / 86400 for t in ts])
    loads = [np.array(data[f"out_load_pct_{i}"], float) for i in (1, 2, 3) if f"out_load_pct_{i}" in data]
    if loads:
        L = np.nanmax(np.vstack(loads), axis=0)
        ok = np.isfinite(L)
        R["load_max_pct"] = float(np.nanmax(L)); R["load_p95_pct"] = float(np.nanpercentile(L[ok], 95))
        if R["span_days"] >= 7 and ok.sum() > 10:
            # 以每日峰值作線性回歸（避免日夜循環影響）
            day = np.floor(t_days[ok]).astype(int)
            peaks = {}
            for dd, v in zip(day, L[ok]):
                peaks[dd] = max(peaks.get(dd, -1), v)
            xd = np.array(sorted(peaks)); yd = np.array([peaks[k] for k in xd])
            if len(xd) >= 5:
                a, b = np.polyfit(xd, yd, 1)
                R["load_growth_pct_per_month"] = float(a * 30.4)
                cur = a * xd[-1] + b
                for thr in (80, 100):
                    if a > 1e-6 and cur < thr:
                        days = (thr - cur) / a
                        R[f"date_reach_{thr}pct"] = (ts[-1] + timedelta(days=float(days))).strftime("%Y-%m-%d")
                soon = lambda k: R.get(k) and (_parse_ts(R[k] + " 00:00:00") - ts[-1]).days < 365
                lvl = "WARN" if (soon("date_reach_80pct") or soon("date_reach_100pct") or cur >= 80) else "INFO"
                add(lvl, "負載成長趨勢（每日峰值回歸）",
                    f"{R['load_growth_pct_per_month']:+.2f} 點/月；目前峰值 {cur:.0f}%" +
                    (f"；預估 {R['date_reach_80pct']} 達 80%" if R.get("date_reach_80pct") else "") +
                    (f"、{R['date_reach_100pct']} 達 100%" if R.get("date_reach_100pct") else ""),
                    "IT 負載擴充" if lvl == "WARN" else "—", "一年內達 80% 者應啟動擴容規劃" if lvl == "WARN" else "—")
        add("OK" if R["load_max_pct"] <= 80 else "WARN", "期間最大負載率", f"{R['load_max_pct']:.0f}%（P95 {R['load_p95_pct']:.0f}%）")
    # 效率對負載
    pin = [np.array(data[f"in_p_{i}"], float) for i in (1, 2, 3) if f"in_p_{i}" in data]
    pout = [np.array(data[f"out_p_{i}"], float) for i in (1, 2, 3) if f"out_p_{i}" in data]
    if pin and pout and loads:
        Pi, Po = sum(pin), sum(pout)
        src = data.get("out_source")
        okm = (Pi > 0) & (Po > 0)
        eff = np.where(okm, Po / np.where(Pi > 0, Pi, 1) * 100, np.nan)
        Lavg = np.nanmean(np.vstack(loads), axis=0)
        bins = [(0, 25), (25, 50), (50, 75), (75, 125)]
        curve = {}
        for lo, hi in bins:
            k = okm & (Lavg >= lo) & (Lavg < hi) & (eff < 100)
            if k.sum() >= 3:
                curve[f"{lo}-{hi}%"] = float(np.nanmedian(eff[k]))
        R["efficiency_by_load"] = curve
        if curve:
            add("INFO", "效率對負載（中位數）", "，".join(f"{k}: {v:.1f}%" for k, v in curve.items()))
    # 電池放電事件
    src = data.get("out_source")
    ip = np.array(data.get("bat_i_pos", [np.nan] * len(ts)), float)
    on_bat = None
    if src is not None:
        on_bat = np.array([str(s).lower() in ("battery", "5", "5.0") for s in src])
    elif np.isfinite(ip).any():
        on_bat = ip > 1.0
    events = []
    if on_bat is not None and on_bat.any():
        i = 0
        while i < len(ts):
            if on_bat[i]:
                j = i
                while j + 1 < len(ts) and on_bat[j + 1]:
                    j += 1
                ev = {"start": ts[i].strftime("%Y-%m-%d %H:%M:%S"), "duration_min": (ts[j] - ts[i]).total_seconds() / 60}
                for c in ("bat_v_pos", "bat_v_neg", "bat_cap_pos", "bat_est_min"):
                    if c in data:
                        arr = np.array(data[c], float)
                        ev[c + "_start"] = float(arr[i]); ev[c + "_end"] = float(arr[j])
                if "bat_v_pos" in ev and bat_blocks:
                    ev["v_per_cell_end"] = (ev["bat_v_pos_end"] + ev.get("bat_v_neg_end", ev["bat_v_pos_end"])) / bat_blocks / 6
                if loads:
                    ev["load_pct"] = float(np.nanmean([arr_[i:j + 1].mean() for arr_ in loads]))
                if "bat_cap_pos_start" in ev and ev["duration_min"] > 0:
                    used = ev["bat_cap_pos_start"] - ev["bat_cap_pos_end"]
                    if used > 5:
                        ev["projected_full_runtime_min"] = ev["duration_min"] * ev["bat_cap_pos_start"] / used
                events.append(ev)
                i = j + 1
            else:
                i += 1
        R["discharge_events"] = events
        for ev in events:
            txt = f"{ev['start']} 持續 {ev['duration_min']:.1f} min"
            if "v_per_cell_end" in ev:
                txt += f"，結束 {ev['v_per_cell_end']:.3f} V/cell"
            if ev["duration_min"] == 0:
                txt += "（短於取樣間隔，無法評估）"
            if "projected_full_runtime_min" in ev:
                txt += (f"，依容量下降推估於該次負載（約 {ev.get('load_pct', float('nan')):.0f}%）下可供電 "
                        f"{ev['projected_full_runtime_min']:.0f} min（UPS 容量估算為非線性，僅供趨勢參考）")
            add("INFO", "電池放電事件", txt)
    # 溫度
    for c, nm in (("bat_temp", "電池溫度"), ("sts_temp", "STS 溫度")):
        if c in data:
            arr = np.array(data[c], float)
            if np.isfinite(arr).any():
                mean = float(np.nanmean(arr)); mx = float(np.nanmax(arr))
                R[c + "_mean"] = mean
                if c == "bat_temp":
                    life = float(np.nanmean(0.5 ** (np.maximum(arr - 25, 0) / 10)))
                    add("OK" if mean <= 25 else "WARN", nm, f"平均 {mean:.1f} °C、最高 {mx:.1f} °C；壽命折減係數約 {life:.2f}",
                        "空調不足" if mean > 25 else "—", "電池室維持 20–25 °C" if mean > 25 else "—")
    # 正負組電壓差趨勢
    if "bat_v_pos" in data and "bat_v_neg" in data:
        vp = np.array(data["bat_v_pos"], float); vn = np.abs(np.array(data["bat_v_neg"], float))
        diff = (vp - vn) / ((vp + vn) / 2) * 100
        okd = np.isfinite(diff)
        if src is not None:
            okd &= np.array([str(x).lower() not in ("battery", "5", "5.0") for x in src])  # 排除放電期間
        if okd.sum() > 10 and R["span_days"] >= 14:
            a_, b_ = np.polyfit(t_days[okd], diff[okd], 1)
            R["bat_diff_slope_pct_per_month"] = float(a_ * 30.4)
            if abs(a_ * 30.4) > 0.2:   # 0.2 %/月 ≈ 一年累積 2.4 %，將超過平衡判定門檻 2 %
                weak = "負組" if a_ > 0 else "正組"
                add("WARN", "正負電池組電壓差持續擴大",
                    f"{a_*30.4:+.2f} %/月（目前 {diff[okd][-1]:+.2f} %），{weak}浮充電壓持續下降",
                    f"{weak}有電池劣化、內部短路或連接電阻上升", f"優先量測{weak}各顆電池電壓與內阻，找出偏低者")
        if np.isfinite(diff).any():
            R["bat_pos_neg_diff_pct_max"] = float(np.nanmax(np.abs(diff[okd]))) if okd.any() else float(np.nanmax(np.abs(diff)))
            if R["bat_pos_neg_diff_pct_max"] > 2:
                add("WARN", "正負電池組電壓差", f"最大 {R['bat_pos_neg_diff_pct_max']:.2f}%", "單組電池劣化", "分組量測內阻")
    # 旁路／電池切換次數
    if src is not None:
        lab = [str(s).lower() for s in src]
        trans = sum(1 for a, b in zip(lab, lab[1:]) if a != b)
        R["source_transitions"] = trans
        cnt = Counter(lab)
        add("INFO", "供電來源分布", "，".join(f"{k}: {v/len(lab)*100:.1f}%" for k, v in cnt.items()) + f"；切換 {trans} 次")
    R["findings"] = F
    return R


def plot_trend(ts, data, path, title="Delta UPS trend"):
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    panels = []
    if any(f"out_load_pct_{i}" in data for i in (1, 2, 3)):
        panels.append(("load", "Load [%]"))
    if any(f"out_v_{i}" in data for i in (1, 2, 3)):
        panels.append(("vout", "Output V [V]"))
    if "bat_v_pos" in data:
        panels.append(("bat", "Battery V [V]"))
    if "bat_temp" in data or "sts_temp" in data:
        panels.append(("temp", "Temp [°C]"))
    fig, ax = plt.subplots(len(panels), 1, figsize=(10, 2.3 * len(panels)), sharex=True)
    ax = np.atleast_1d(ax)
    cols = ["#d1495b", "#edae49", "#3b7dd8"]
    for a, (kind, yl) in zip(ax, panels):
        if kind == "load":
            for i in (1, 2, 3):
                if f"out_load_pct_{i}" in data:
                    a.plot(ts, data[f"out_load_pct_{i}"], lw=0.8, color=cols[i - 1], label=f"L{i}")
            a.axhline(80, color="k", lw=0.6, ls="--")
        elif kind == "vout":
            for i in (1, 2, 3):
                if f"out_v_{i}" in data:
                    a.plot(ts, data[f"out_v_{i}"], lw=0.8, color=cols[i - 1], label=f"V{i}")
        elif kind == "bat":
            a.plot(ts, data["bat_v_pos"], lw=0.9, color="#d1495b", label="+ string")
            if "bat_v_neg" in data:
                a.plot(ts, np.abs(np.array(data["bat_v_neg"], float)), lw=0.9, color="#3b7dd8", label="− string")
        elif kind == "temp":
            for c, colr in (("bat_temp", "#2a9d8f"), ("sts_temp", "#888")):
                if c in data:
                    a.plot(ts, data[c], lw=0.8, color=colr, label=c)
        a.set_ylabel(yl); a.grid(alpha=0.25); a.legend(frameon=False, fontsize=8, ncol=3, loc="upper left")
    ax[0].set_title(title)
    fig.autofmt_xdate(); fig.tight_layout(); fig.savefig(path, dpi=130); plt.close(fig)
    return path


# ============================================================================
# 7. 事件紀錄分析
# ============================================================================
EVENT_CATS = [  # (類別, 關鍵字)；中英文皆可，依序比對，先命中者為準
    ("power_restored", ["power restored", "ac restore", "utility restored", "return from", "市電恢復", "復電"]),
    ("power_fail", ["power fail", "ac fail", "utility fail", "input fail", "on battery", "mains fail", "市電異常", "停電", "市電中斷"]),
    ("low_battery", ["low battery", "battery low", "電池電壓低", "電池低"]),
    ("input_abnormal", ["input voltage", "input frequency", "out of range", "input abnormal", "輸入電壓", "輸入頻率", "輸入異常"]),
    ("bypass", ["bypass", "旁路"]),
    ("overload", ["overload", "over load", "過載"]),
    ("epo", ["epo", "emergency power off", "緊急停機"]),
    ("battery_test", ["battery test", "電池測試"]),
    ("temperature", ["temperature", "over temp", "overheat", "過溫", "溫度"]),
    ("fan", ["fan", "風扇"]),
    ("charger", ["charger", "充電"]),
    ("module", ["module", "pfc", "inverter", "rectifier", "模組", "反流器", "整流器"]),
    ("redundancy", ["redundan", "冗餘"]),
    ("comm", ["communication", "connection lost", "通訊"]),
    ("eco", ["eco", "economic"]),
    ("shutdown", ["shutdown", "turn off", "關機"]),
    ("fault", ["fault", "fail", "abnormal", "error", "故障", "異常"]),
]


def classify_event(msg):
    m = msg.lower()
    for cat, kws in EVENT_CATS:
        if any(k in m for k in kws):
            return cat
    return "other"


def load_events(path, time_col=None, msg_col=None):
    with open(path, encoding="utf-8-sig", errors="replace") as fh:
        text = fh.read()
    rows = []
    sniff = text[:2000]
    if "," in sniff or "\t" in sniff:
        dialect = csv.Sniffer().sniff(sniff, delimiters=",\t;")
        rd = list(csv.reader(text.splitlines(), dialect))
        hdr = rd[0]
        has_hdr = _parse_ts(hdr[0]) is None and not any(_parse_ts(f"{hdr[0]} {hdr[1]}" if len(hdr) > 1 else "") for _ in [0])
        body = rd[1:] if has_hdr else rd
        names = hdr if has_hdr else [f"c{i}" for i in range(len(hdr))]
        ti = names.index(time_col) if time_col in names else None
        mi = names.index(msg_col) if msg_col in names else None
        for r in body:
            if not r:
                continue
            t = None
            if ti is not None:
                t = _parse_ts(r[ti])
            else:
                for k in range(min(3, len(r))):
                    t = _parse_ts(r[k]) or (_parse_ts(f"{r[k]} {r[k+1]}") if k + 1 < len(r) else None)
                    if t:
                        break
            if t is None:
                continue
            if mi is not None:
                msg = r[mi]
            else:
                msg = max((c for c in r if _parse_ts(c) is None), key=len, default="")
            rows.append((t, msg.strip()))
    else:
        for line in text.splitlines():
            m = re.match(r"^\s*(\d{4}[/-]\d{2}[/-]\d{2}[ T]\d{2}:\d{2}(?::\d{2})?)\s*[-,:|]?\s*(.*)$", line)
            if m:
                t = _parse_ts(m.group(1))
                if t:
                    rows.append((t, m.group(2).strip()))
    rows.sort()
    return rows


def assess_events(rows, flap_window_min=10, flap_count=3):
    F = []

    def add(level, item, value, cause="—", check="—"):
        F.append({"level": level, "item": item, "value": value, "possible_causes": cause, "checks": check})

    cats = [(t, classify_event(m), m) for t, m in rows]
    cnt = Counter(c for _, c, _ in cats)
    R = {"n": len(rows), "span": [rows[0][0].isoformat(), rows[-1][0].isoformat()] if rows else None,
         "by_category": dict(cnt)}
    # 停電持續時間（power_fail → power_restored 配對）
    outages = []
    t0 = None
    for t, c, m in cats:
        if c == "power_fail" and t0 is None:
            t0 = t
        elif c == "power_restored" and t0 is not None:
            outages.append((t0, (t - t0).total_seconds()))
            t0 = None
    R["outages"] = [{"start": a.isoformat(), "duration_s": d} for a, d in outages]
    if outages:
        tot = sum(d for _, d in outages); mx = max(d for _, d in outages)
        add("INFO", "市電中斷", f"{len(outages)} 次，累計 {tot/60:.1f} min，最長 {mx/60:.1f} min")
        lowb = [t for t, c, _ in cats if c == "low_battery"]
        if lowb:
            add("FAIL", "停電期間出現電池低電壓", f"{len(lowb)} 次（首次 {lowb[0]:%Y-%m-%d %H:%M}）",
                "備援時間不足或電池衰退", "執行電池容量測試；比對 ups_sizing 計算之備援時間")
    nb = cnt.get("bypass", 0)
    if nb:
        add("WARN" if nb >= 3 else "INFO", "旁路相關事件", f"{nb} 次", "過載轉旁路、反流器故障、ECO 模式",
            "逐筆檢視旁路事件前一筆告警以判定根因")
    for c, nm in (("input_abnormal", "市電輸入異常"), ("overload", "過載"), ("temperature", "溫度"), ("fan", "風扇"), ("charger", "充電器"),
                  ("module", "模組／功率級"), ("epo", "EPO"), ("redundancy", "冗餘失效"), ("fault", "一般故障")):
        if cnt.get(c):
            kb = {"overload": ("負載超額或湧入電流", "比對事件時刻負載"), "temperature": ("空調或風扇", "量測進風溫度"),
                  "fan": ("風扇老化", "安排更換"), "charger": ("充電器故障", "量測充電電流"),
                  "module": ("功率模組異常", "以 snapshot 檢查模組表"), "epo": ("EPO 迴路", "檢查 EPO 接線"),
                  "redundancy": ("負載超過 N 模組容量", "檢查模組數"), "fault": ("—", "查原廠手冊"),
                  "input_abnormal": ("市電電壓或頻率超出 UPS 輸入範圍、發電機調速不穩", "以電力品質分析儀記錄市電")}[c]
            add("WARN", f"{nm}事件", f"{cnt[c]} 次", kb[0], kb[1])
    # flapping：同類事件於短時間內反覆
    by_cat = defaultdict(list)
    for t, c, m in cats:
        by_cat[c].append(t)
    flaps = []
    for c, tl in by_cat.items():
        for i in range(len(tl)):
            j = i
            while j + 1 < len(tl) and (tl[j + 1] - tl[i]).total_seconds() <= flap_window_min * 60:
                j += 1
            if j - i + 1 >= flap_count:
                flaps.append((c, tl[i], j - i + 1))
                break
    for c, t, n in flaps:
        add("WARN", "告警反覆（flapping）", f"{c}：{t:%Y-%m-%d %H:%M} 起 {flap_window_min} 分鐘內 {n} 次",
            "門檻邊界附近振盪、接觸不良、市電電壓臨界", "檢查該量測值是否在門檻附近；檢查接點與感測線")
    # 月分布
    per_month = Counter(t.strftime("%Y-%m") for t, _, _ in cats)
    R["per_month"] = dict(sorted(per_month.items()))
    R["findings"] = F
    R["_cats"] = cats
    return R


# ============================================================================
# 8. SNMP 輪詢（唯讀）與 Modbus（唯讀）
# ============================================================================
POLL_BASES = [V5 + ".4", V5 + ".5", V5 + ".6", V5 + ".7", V5 + ".9"]


def poll(host, community="public", interval=60, count=60, out="delta_log.csv", version="2c"):
    """以 net-snmp 之 snmpwalk 唯讀輪詢，寫入趨勢 CSV。需於可連線至 UPS 之電腦執行。"""
    fields = None
    with open(out, "a", newline="", encoding="utf-8") as fh:
        w = None
        for n in range(count):
            txt = ""
            for b in POLL_BASES:
                r = subprocess.run(["snmpwalk", f"-v{version}", "-c", community, "-On", "-t", "3", "-r", "1", host, b],
                                   capture_output=True, text=True)
                txt += r.stdout
            d = parse_walk(txt)
            row = {"timestamp": datetime.now().strftime("%Y-%m-%d %H:%M:%S")}
            row.update({k: v for k, v in d.items() if isinstance(v, (int, float, str)) and not k.startswith("_")})
            row["out_source"] = d.get("out_source_label", d.get("out_source", ""))
            row.update({f"alarm_{k}": int(v) for k, v in d.get("alarms", {}).items()})
            if w is None:
                fields = list(row.keys())
                w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
                if fh.tell() == 0:
                    w.writeheader()
            w.writerow(row); fh.flush()
            print(f"[{row['timestamp']}] 已記錄 {len(row)} 欄", file=sys.stderr)
            if n + 1 < count:
                time.sleep(interval)
    return out


def load_regmap(path):
    """暫存器表 CSV：func,address,name,canonical,scale,type,unit,note（# 開頭為註解）。"""
    rows = []
    with open(path, encoding="utf-8-sig") as fh:
        for r in csv.DictReader(l for l in fh if not l.lstrip().startswith("#")):
            if not r.get("address"):
                continue
            r["address"] = int(r["address"], 0)
            r["func"] = int(r.get("func") or "4", 0)
            r["scale"] = float(r.get("scale") or 1)
            rows.append(r)
    for r in rows:
        if r["func"] not in (2, 3, 4):
            raise ValueError(f"安全限制：暫存器表僅允許讀取功能碼 0x02/0x03/0x04（{r['name']} 為 {r['func']}）")
    return rows


def decode_registers(regmap, raw):
    """raw：{(func, address): 原始值}。0xFFFF 表示 UPS 不支援該位址（依台達 Modbus 卡手冊）。"""
    out = {}
    for r in regmap:
        v = raw.get((r["func"], r["address"]))
        if v is None or v == 0xFFFF:
            continue
        if r.get("type", "").lower() in ("int16", "s16") and v >= 0x8000:
            v -= 0x10000
        out[r.get("canonical") or r["name"]] = v * r["scale"]
    return out


def modbus_read(regmap, port, baud=9600, unit=1, parity="N"):
    try:
        from pymodbus.client import ModbusSerialClient
    except ImportError:
        raise SystemExit("需安裝 pymodbus（pip install pymodbus），並於連接 RS-485 轉換器之電腦執行")
    cli = ModbusSerialClient(port=port, baudrate=baud, parity=parity, stopbits=1, bytesize=8, timeout=1)
    if not cli.connect():
        raise SystemExit(f"無法開啟 {port}")
    raw = {}
    try:
        for r in regmap:
            fn = {2: cli.read_discrete_inputs, 3: cli.read_holding_registers, 4: cli.read_input_registers}[r["func"]]
            try:
                rr = fn(r["address"], count=1, slave=unit)
            except TypeError:
                rr = fn(r["address"], count=1, device_id=unit)
            if not rr.isError():
                raw[(r["func"], r["address"])] = (rr.bits[0] if r["func"] == 2 else rr.registers[0])
    finally:
        cli.close()
    return decode_registers(regmap, raw)


# ============================================================================
# 9. 報表、示範資料、自我測試
# ============================================================================
def fmt_findings(F):
    L = []
    order = {"FAIL": 0, "WARN": 1, "INFO": 2, "OK": 3}
    for f in sorted(F, key=lambda x: order.get(x["level"], 9)):
        L.append(f"[{f['level']}] {f['item']}：{f['value']}")
        if f["possible_causes"] not in ("—", None):
            L.append(f"    可能原因：{f['possible_causes']}")
        if f["checks"] not in ("—", None):
            L.append(f"    建議檢查：{f['checks']}")
    return "\n".join(L)


def snapshot_report(d, res):
    i = res["info"]
    L = ["=== 台達 UPS 快照評估 ===",
         f"型號 {i['model']}（系列 {i['series'] or '未收錄'}，額定 {i['rating_kva']} kVA）；UPS 韌體 {i['fw_ups']}；卡片韌體 {i['fw_agent']}",
         f"MIB：{', '.join(i['mib'] or [])}；供電來源 {d.get('out_source_label', '—')}；規格來源 {i['spec_source'] or '—'}"]
    vo, io, ld = _vals(d, "out_v"), _vals(d, "out_i"), _vals(d, "out_load_pct")
    if vo:
        L.append("輸出 V：" + " / ".join(f"{x:.1f}" for x in vo) + "  I：" + " / ".join(f"{x:.1f}" for x in io)
                 + "  負載：" + " / ".join(f"{x:.0f}%" for x in ld) + (f"  f={d['out_f']:.2f} Hz" if isinstance(d.get('out_f'), float) else ""))
    vi = _vals(d, "in_v")
    if vi:
        L.append("輸入 V：" + " / ".join(f"{x:.1f}" for x in vi) + (f"  旁路 f={d['byp_f']:.2f} Hz" if isinstance(d.get('byp_f'), float) else ""))
    if "bat_v_pos" in d:
        L.append(f"電池 +{d['bat_v_pos']:.1f} / −{d.get('bat_v_neg', float('nan')):.1f} V，容量 {d.get('bat_cap_pos', '—')}/{d.get('bat_cap_neg', '—')} %，溫度 {d.get('bat_temp', '—')} °C，估計備援 {d.get('bat_est_min', '—')} min")
    if d.get("pm"):
        L.append(f"功率模組：{len(d['pm'])} 槽位")
    L.append("--- 評估與診斷 ---")
    L.append(fmt_findings(res["findings"]))
    return "\n".join(L)


def demo_walk(model="DPH-120K", n_mod=5, hot=3, fault=None):
    """產生示範 snmpwalk（-On 數值格式）。故障設定：PM#hot 高溫、正負組不平衡、C 相負載偏高。"""
    L = []

    def put(oid, val, typ="INTEGER"):
        L.append(f".{oid}.0 = {typ}: {val}")
    put(f"{V5}.1.1", '"Delta Electronics"', "STRING"); put(f"{V5}.1.2", f'"{model}"', "STRING")
    put(f"{V5}.1.3", '"01.12.05"', "STRING"); put(f"{V5}.1.4", '"v01.12.40"', "STRING")
    put(f"{V5}.1.7", 120000); put(f"{V5}.1.8", 400); put(f"{V5}.1.9", 50)
    put(f"{V5}.4.1", 3)
    for k, (v, i, p) in enumerate([(2312, 1230, 27800), (2298, 1190, 26900), (2305, 1560, 35400)]):
        b = 2 + 5 * k
        put(f"{V5}.4.{b}", 500); put(f"{V5}.4.{b+1}", v); put(f"{V5}.4.{b+2}", int(v * 1.732)); put(f"{V5}.4.{b+3}", i); put(f"{V5}.4.{b+4}", p)
    put(f"{V5}.5.1", 3); put(f"{V5}.5.2", 500); put(f"{V5}.5.3", 3)
    for k, (v, i, p, ld) in enumerate([(2301, 1150, 26300, 66), (2299, 1110, 25500, 64), (2302, 1480, 34000, 85)]):
        b = 4 + 5 * k
        put(f"{V5}.5.{b}", v); put(f"{V5}.5.{b+1}", int(v * 1.732)); put(f"{V5}.5.{b+2}", i); put(f"{V5}.5.{b+3}", p); put(f"{V5}.5.{b+4}", ld)
    put(f"{V5}.5.19", 858); put(f"{V5}.5.20", 868); put(f"{V5}.5.21", 99)
    put(f"{V5}.6.1", 500); put(f"{V5}.6.15", 34)
    put(f"{V5}.7.4", 0); put(f"{V5}.7.5", 18); put(f"{V5}.7.6", 2712); put(f"{V5}.7.7", -2618)
    put(f"{V5}.7.8", 0); put(f"{V5}.7.9", 0); put(f"{V5}.7.10", 100); put(f"{V5}.7.11", 96); put(f"{V5}.7.12", 31)
    put(f"{V5}.7.14", '"2026/03/15"', "STRING")
    for i in range(1, len(ALARMS_V5) + 1):
        on = 1 if ALARMS_V5[i - 1] in ("FanFail",) else 0
        put(f"{V5}.9.{i}", on)
    for m in range(1, 7):
        for c, nm in enumerate(PM_COLS, 1):
            if nm == "ID":
                val = m
            elif nm == "StsNotExist":
                val = 0 if m <= n_mod else 1
            elif nm == "PFCTemp":
                val = 41 + (11 if m == hot else 0)
            elif nm == "INVTemp":
                val = 44 + (13 if m == hot else 0)
            elif nm.startswith("INVVolt"):
                val = 2300
            elif nm == "StsINVFanFail":
                val = 1 if m == hot else 0
            elif nm == "StsINVSTSOn":
                val = 1 if m <= n_mod else 0
            else:
                val = 0
            L.append(f".{V5}.10.6.1.{c}.{m} = INTEGER: {val}")
    return "\n".join(L)


def demo_trend(days=120, seed=3):
    import numpy as np
    rng = np.random.default_rng(seed)
    t0 = datetime(2026, 8, 1)
    rows = []
    n = days * 24
    for h in range(n):
        t = t0 + timedelta(hours=h)
        base = 52 + 0.09 * h / 24 + 6 * math.sin(2 * math.pi * (t.hour - 8) / 24)
        ld = [base + rng.normal(0, 1), base - 2 + rng.normal(0, 1), base + 14 + rng.normal(0, 1)]
        src = "normal"
        cap = 100.0
        rows.append({"timestamp": t.strftime("%Y-%m-%d %H:%M:%S"),
                     **{f"out_load_pct_{i+1}": round(ld[i], 1) for i in range(3)},
                     **{f"out_v_{i+1}": round(230 + rng.normal(0, 0.4), 1) for i in range(3)},
                     **{f"in_p_{i+1}": round(ld[i] / 100 * 40000 / 0.958, 0) for i in range(3)},
                     **{f"out_p_{i+1}": round(ld[i] / 100 * 40000, 0) for i in range(3)},
                     "bat_v_pos": round(271.0 + rng.normal(0, 0.3) - 0.004 * h / 24, 1),
                     "bat_v_neg": round(-(270.6 + rng.normal(0, 0.3) - 0.03 * h / 24), 1),
                     "bat_cap_pos": cap, "bat_temp": round(27 + 2 * math.sin(2 * math.pi * h / (24 * 365)) + rng.normal(0, 0.3), 1),
                     "out_source": src})
    # 插入一次 25 分鐘放電事件（5 分鐘取樣）
    ev = []
    ts_ev = t0 + timedelta(days=60, hours=10)
    for k in range(6):
        tt = ts_ev + timedelta(minutes=5 * k)
        ev.append({"timestamp": tt.strftime("%Y-%m-%d %H:%M:%S"),
                   **{f"out_load_pct_{i+1}": 60.0 for i in range(3)}, **{f"out_v_{i+1}": 230.0 for i in range(3)},
                   "bat_v_pos": round(258 - 2.6 * k, 1), "bat_v_neg": round(-(258 - 2.7 * k), 1),
                   "bat_cap_pos": 100 - 11 * k, "bat_temp": 27.5, "out_source": "battery"})
    rows += ev
    rows.sort(key=lambda r: r["timestamp"])
    return rows


def demo_events():
    t = datetime(2026, 9, 3, 2, 14, 5)
    E = [(t, "Power Failed"), (t + timedelta(minutes=12), "Power Restored"),
         (t + timedelta(days=12), "Load on bypass"), (t + timedelta(days=12, minutes=1), "Return from bypass"),
         (t + timedelta(days=20, hours=3), "Fan Failure (Module 3)"),
         (t + timedelta(days=33), "Power Failed"), (t + timedelta(days=33, minutes=21), "Battery Low"),
         (t + timedelta(days=33, minutes=24), "Power Restored")]
    for k in range(4):  # 輸入異常反覆
        E.append((t + timedelta(days=50, minutes=2 * k), "Input voltage out of range"))
    E.append((t + timedelta(days=51), "Output overload"))
    return [(a.strftime("%Y/%m/%d %H:%M:%S"), b) for a, b in E]


def write_demo(outdir):
    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, "walk.txt"), "w", encoding="utf-8") as fh:
        fh.write(demo_walk())
    rows = demo_trend()
    with open(os.path.join(outdir, "trend.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    with open(os.path.join(outdir, "events.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh); w.writerow(["Date Time", "Event"]); w.writerows(demo_events())
    return outdir


def selftest():
    ok = True

    def chk(name, cond):
        nonlocal ok
        ok &= bool(cond)
        print(f"[{'PASS' if cond else 'FAIL'}] {name}")
    d = parse_walk(demo_walk())
    chk("型號解析 DPH-120K", d.get("model") == "DPH-120K")
    chk("輸出電壓換算 0.1 V（230.1 V）", abs(d["out_v_1"] - 230.1) < 1e-6)
    chk("負組電壓取絕對值（261.8 V）", abs(d["bat_v_neg"] - 261.8) < 1e-6)
    chk("模組表 6 槽", len(d["pm"]) == 6)
    chk("告警 FanFail 作用", d["alarms"].get("FanFail") is True)
    named = 'DeltaUPSv5-MIB::dupsOutputVoltage1.0 = INTEGER: 2301 0.1 Volt\nDeltaUPSv5-MIB::dupsAlarmBatteryLow.0 = INTEGER: on(1)\nDeltaUPSv5-MIB::dupsIdentModel.0 = STRING: "HPH-80K"'
    d2 = parse_walk(named)
    chk("MIB 名稱格式解析", abs(d2.get("out_v_1", 0) - 230.1) < 1e-6 and d2["alarms"].get("BatteryLow") is True)
    chk("型號辨識 HPH-80K → 80 kVA", identify("HPH-80K")[2] == 80)
    rfc = ".1.3.6.1.2.1.33.1.4.1.0 = INTEGER: 5\n.1.3.6.1.2.1.33.1.4.4.1.2.1 = INTEGER: 229"
    d3 = parse_walk(rfc)
    chk("RFC 1628 輸出來源 battery 與表格欄", d3.get("out_source_label") == "battery" and d3.get("out_v_1") == 229)
    res = assess_snapshot(d, modules=None)
    items = " ".join(f["item"] for f in res["findings"])
    chk("偵測模組 #3 風扇故障", "#3" in items)
    chk("偵測正負組不平衡", "正負電池組電壓平衡" in items)
    chk("冗餘評估", "模組冗餘" in items)
    ev = assess_events([(datetime.strptime(a, "%Y/%m/%d %H:%M:%S"), b) for a, b in demo_events()])
    chk("停電配對 2 次", len(ev["outages"]) == 2)
    chk("flapping 偵測", any("flapping" in f["item"] for f in ev["findings"]))
    chk("Modbus 0xFFFF 視為不支援", decode_registers([{"func": 4, "address": 0x432, "scale": 0.1, "name": "v", "canonical": "in_v_1", "type": "u16"}],
                                                     {(4, 0x432): 0xFFFF}) == {})
    try:
        bad = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_tmp_bad.csv")
        with open(bad, "w") as fh:
            fh.write("func,address,name,canonical,scale,type,unit,note\n5,0x0201,Output Off,,1,bit,,\n")
        load_regmap(bad); chk("拒絕寫入功能碼", False)
    except ValueError:
        chk("拒絕寫入功能碼（0x05）", True)
    finally:
        if os.path.exists(bad):
            os.remove(bad)
    print("自我測試：" + ("全部通過" if ok else "有失敗項目"))
    return ok


def _kv(items):
    out = {}
    for it in items or []:
        k, v = it.split("=", 1); out[k] = v
    return out


def _dump(obj, path):
    def clean(o):
        if isinstance(o, dict):
            return {str(k): clean(v) for k, v in o.items() if not str(k).startswith("_")}
        if isinstance(o, (list, tuple, set)):
            return [clean(v) for v in o]
        if isinstance(o, datetime):
            return o.isoformat()
        return o
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(clean(obj), fh, ensure_ascii=False, indent=2, default=str)


def main():
    ap = argparse.ArgumentParser(description="台達電三相 UPS 機組分析")
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("snapshot"); s.add_argument("walk"); s.add_argument("--model"); s.add_argument("--modules", type=int)
    s.add_argument("--blocks", type=int, help="12 V 電池總顆數（正負組合計），用於每 cell 浮充電壓檢核")
    s.add_argument("--vnom", type=float); s.add_argument("--alarm-on", type=int, nargs="*", default=[1])
    s.add_argument("--spec", help="規格覆寫 JSON"); s.add_argument("--json")
    t = sub.add_parser("trend"); t.add_argument("csv"); t.add_argument("--colmap", nargs="*")
    t.add_argument("--blocks", type=int); t.add_argument("--plot"); t.add_argument("--json")
    e = sub.add_parser("events"); e.add_argument("file"); e.add_argument("--time-col"); e.add_argument("--msg-col")
    e.add_argument("--json")
    p = sub.add_parser("poll"); p.add_argument("--host", required=True); p.add_argument("--community", default="public")
    p.add_argument("--interval", type=float, default=60); p.add_argument("--count", type=int, default=60)
    p.add_argument("--out", default="delta_log.csv")
    m = sub.add_parser("modbus"); m.add_argument("--map", required=True); m.add_argument("--port")
    m.add_argument("--baud", type=int, default=9600); m.add_argument("--unit", type=int, default=1)
    m.add_argument("--parity", default="N"); m.add_argument("--dump", help="原始值 CSV：func,address,value")
    dm = sub.add_parser("demo"); dm.add_argument("--outdir", default="delta_demo")
    sub.add_parser("selftest")
    a = ap.parse_args()

    if a.cmd == "selftest":
        sys.exit(0 if selftest() else 1)
    if a.cmd == "snapshot":
        with open(a.walk, encoding="utf-8", errors="replace") as fh:
            d = parse_walk(fh.read(), tuple(a.alarm_on))
        if a.blocks:
            d["_bat_blocks"] = a.blocks
        sp = json.load(open(a.spec, encoding="utf-8")) if a.spec else None
        res = assess_snapshot(d, a.model, a.modules, sp, vnom=a.vnom)
        print(snapshot_report(d, res))
        if a.json:
            _dump({"data": d, "assessment": res}, a.json)
    elif a.cmd == "trend":
        ts, data = load_trend(a.csv, _kv(a.colmap))
        R = assess_trend(ts, data, bat_blocks=a.blocks)
        print(f"=== 趨勢分析：{R['n']} 筆，{R['span_days']:.1f} 天 ===")
        print(fmt_findings(R["findings"]))
        if a.plot:
            plot_trend(ts, data, a.plot)
        if a.json:
            _dump(R, a.json)
    elif a.cmd == "events":
        rows = load_events(a.file, a.time_col, a.msg_col)
        R = assess_events(rows)
        print(f"=== 事件紀錄分析：{R['n']} 筆（{R['span'][0][:10]} ~ {R['span'][1][:10]}） ===" if R["span"] else "無事件")
        print("分類統計：" + "，".join(f"{k} {v}" for k, v in sorted(R["by_category"].items(), key=lambda x: -x[1])))
        print(fmt_findings(R["findings"]))
        if a.json:
            _dump(R, a.json)
    elif a.cmd == "poll":
        poll(a.host, a.community, a.interval, a.count, a.out)
    elif a.cmd == "modbus":
        rm = load_regmap(a.map)
        if a.dump:
            raw = {}
            with open(a.dump, encoding="utf-8-sig") as fh:
                for r in csv.DictReader(fh):
                    raw[(int(r["func"], 0), int(r["address"], 0))] = int(r["value"], 0)
            vals = decode_registers(rm, raw)
        else:
            if not a.port:
                ap.error("需 --port 或 --dump")
            vals = modbus_read(rm, a.port, a.baud, a.unit, a.parity)
        print(json.dumps(vals, ensure_ascii=False, indent=2))
    elif a.cmd == "demo":
        out = write_demo(a.outdir)
        with open(os.path.join(out, "walk.txt"), encoding="utf-8") as fh:
            d = parse_walk(fh.read())
        d["_bat_blocks"] = 40
        print(snapshot_report(d, assess_snapshot(d, now=datetime(2026, 12, 21))))
        ts, data = load_trend(os.path.join(out, "trend.csv"))
        R = assess_trend(ts, data, bat_blocks=40)
        print(f"\n=== 趨勢分析：{R['n']} 筆，{R['span_days']:.1f} 天 ===\n" + fmt_findings(R["findings"]))
        plot_trend(ts, data, os.path.join(out, "trend.png"), "Delta DPH-120K demo trend")
        E = assess_events(load_events(os.path.join(out, "events.csv")))
        print(f"\n=== 事件紀錄分析：{E['n']} 筆 ===\n" + fmt_findings(E["findings"]))


def _run_cli():
    """輸入錯誤（檔案、欄位、參數範圍）以一行訊息結束，不顯示程式追蹤。"""
    try:
        main()
    except (ValueError, KeyError, FileNotFoundError) as e:
        print(f"錯誤：{e}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    _run_cli()
