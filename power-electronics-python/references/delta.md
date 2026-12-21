# 台達電（Delta Electronics）三相 UPS 機組分析參考

## 目錄
1. 產品系列與型錄規格（已建檔）
2. 通訊介面與資料取得
3. SNMP MIB 結構（DeltaUPSv5-MIB）
4. 台達機組特有檢查重點
5. 現場作業流程（建議）
6. 限制與待使用者補充之資料

---

## 1. 產品系列與型錄規格
三相線上式：**Ultron**（單機式：HPH、IPT、DPS、DPM、NT）與 **Modulon**（模組式：DPH）。
`delta_ups.py` 內建 `SPECS` 依官方型錄建檔：

| 系列鍵 | 型號 | 模組 | 輸出調整率 | THDv 線性／非線性 | 線上效率 | 過載 | 電池 |
|---|---|---|---|---|---|---|---|
| HPH | HPH-60/80/100/120K | 單機 | ±1% | ≤2% ／ — | >96% | ≤125% 10 min、126–150% 1 min、>150% 1 s | ±240 Vdc，12 V × 30–46 顆 |
| DPH-S | DPH-80K、DPH-120K | 20 kW | ±1% | ≤1% ／ ≤5% | 最高 96.2% | 同上 | ±180–±276 Vdc（預設 ±240），30–46 顆 |
| DPH-L | DPH-300/500/600K | 50 kW | ±1% | ≤1% ／ ≤5% | 最高 96.5% | 同上 | ±240 Vdc，30–46 顆 |

來源：Delta Leaflet HPH 60–120 kVA（EKACCK-03）、DPH 20–120 kVA（EKACCK-01）、DPH 50–300/500/600 kVA（EKACCM-04），deltapowersolutions.com。
未建檔之機種（DPS、DPM、NT、IPT、DPH Gen3 等）：以 `--spec spec.json` 提供下列鍵值：
`{"v_reg_pct":1, "eff_online":96, "thdv_lin":2, "overload":[[125,600],[150,60],[1e9,1]], "module_kw":null, "pf_in_min":0.99, "vin_range":[305,477]}`

**電池配置**：台達三相機種為正負雙電池組（±Vdc），顆數為總數，正負各半；例 40 顆 12 V → 每組 20 顆，±240 V 標稱。每 cell 電壓 = (V+ + V−) / (顆數 × 6)。

## 2. 通訊介面與資料取得
| 介面 | 取得方式 | 本模組 |
|---|---|---|
| SNMP 卡（InsightPower SNMP IPv6 等） | `snmpwalk -v2c -c <community> -On <ip> .1.3.6.1.4.1.2254.2.5`（另可加 `.2.4`、RFC 1628 `.1.3.6.1.2.1.33`） | `snapshot`（快照）、`poll`（定時唯讀輪詢 → 趨勢 CSV） |
| SNMP 卡網頁 | 事件紀錄、資料紀錄匯出（格式依韌體版本） | `events`、`trend --colmap` |
| Modbus 卡（RS-232／RS-485，Modbus RTU） | 依手冊第 3 章暫存器表；DIP 開關設定協定、ID、鮑率、同位 | `modbus`（唯讀 0x02/0x03/0x04） |
| 原廠管理軟體（InsightPower UPS Management／Central Management） | 匯出歷史資料 | `trend --colmap` 對應欄名 |

Modbus 卡要點（Delta Mini MODBUS Card 手冊）：Discrete Inputs 0x0100–0x012F（告警旗標）、Coils 0x0200–0x020F（控制）、Holding 0x0300–0x0321（設定）、Input 0x0400–0x051C（量測與狀態）；讀值 0xFFFF 表示該機種不支援。鮑率以 DIP 開關選 2400／4800／9600／19200。

## 3. SNMP MIB 結構（DeltaUPSv5-MIB，`.1.3.6.1.4.1.2254.2.5`）
| 群組 | OID | 內容（單位） |
|---|---|---|
| dupsIdent | .1 | 製造商、型號、韌體、額定 VA／電壓／頻率、型式 |
| dupsInput | .4 | 每相頻率（0.1 Hz）、相／線電壓（0.1 V）、電流（0.1 A）、功率（W）、能量（kWh）、失效原因 |
| dupsOutput | .5 | 供電來源、頻率、每相電壓、電流、功率、負載 %；總 kW／kVA（0.1）、PF % |
| dupsBypass | .6 | 頻率、每相電壓／電流／功率、STS 溫度 |
| dupsBattery | .7 | 正負組電壓（0.1 V；負組以 −0.1 V）、電流、容量 %、溫度、更換日期、電池櫃溫度 |
| dupsAlarm | .9.1–.38 | 38 項告警（InputOutOfRange、LoadOnBypass、BatteryGroundFault、RedundancyLoss、PhaseAsynchronous…） |
| dupsPMTable | .10.6.1.<col>.<模組> | 功率模組：PFC／INV 溫度、INV 電壓、33 項狀態旗標 |
| dupsParallel | .12 | 並機總額定、各相電流、功率、能量 |
| traps | .20.0.1–.65 | 65 項事件通知（PowerFail、PowerRestored、LowBattery…） |

舊版 DeltaUPS-MIB（`.2254.2.4`）欄位較少、單位未完整公開，本模組以量級自動判斷（>1000 視為 0.1 單位）。
**列舉值（供電來源、告警 on/off）之數值定義未見公開**：預設 1＝作用中；若 walk 輸出帶標籤（如 `on(1)`）則以標籤為準；供電來源另以 RFC 1628（3=normal、4=bypass、5=battery）作參考對照。請以機組隨附 MIB 檔確認。

## 4. 台達機組特有檢查重點
| 項目 | 判讀 | 依據／門檻 |
|---|---|---|
| 正負電池組電壓平衡 | 差 > 2% 警示；差值每月擴大 > 0.2% 警示 | 雙電池組結構；一年累積將超過 2% |
| 每 cell 浮充電壓 | VRLA 典型 2.23–2.30 V/cell | 以電池原廠規格為準 |
| 電池溫度 | > 25 °C 壽命折減（每 10 °C 減半之經驗法則） | VRLA 通則 |
| 模組冗餘（DPH） | N = ⌈負載 kW / 模組 kW⌉，在線模組 − N ≥ 1 | 20 kW（DPH-80/120K）、50 kW（DPH-300/500/600K） |
| 模組溫度離散 | 單一模組高於平均 8 °C 以上 | 風扇或進風問題之早期指標 |
| 效率 | 負載 ≥ 25% 時低於型錄值 1.5 點以上警示 | 充電中、風扇全速會降低效率 |
| 過載 | 依型錄過載曲線估可持續時間 | 125%/10 min、150%/1 min、>150%/1 s |
| 頻率差 | 輸出與旁路差 > 0.5 Hz | 非同步，避免手動旁路切換 |

## 5. 現場作業流程（建議）
1. 確認 SNMP 卡 IP、community（唯讀）、韌體版本；由網管電腦執行 `snmpwalk` 存檔
2. `delta_ups.py snapshot walk.txt --blocks 40` → 初步評估
3. 啟動 `poll`（例如 60 s 一筆、連續 1–4 週）建立趨勢；同時匯出事件紀錄
4. `trend` 與 `events` 分析；異常時以示波器錄波，交 `ups_analyze.py`
5. 電池容量疑慮：比對 `ups_sizing.py` 計算之備援時間與實測放電事件
6. 所有控制操作（測試、旁路、關機）一律由合格人員依原廠程序於面板或原廠軟體執行，本模組不提供

## 6. 限制與待使用者補充之資料
- Modbus 暫存器表僅預填 3 個已查證位址，其餘須依手冊第 3 章轉錄至 `assets/delta_modbus_map_template.csv`
- SNMP 卡網頁匯出之事件紀錄與資料紀錄欄位格式依韌體而異：本模組自動偵測時間欄與訊息欄，不符時以 `--time-col`、`--msg-col`、`--colmap` 指定；建議提供一份實際匯出檔以校正
- 告警與列舉值定義以機組隨附 MIB 檔為準
- 型錄規格為行銷資料，驗收判定以合約規格與原廠測試報告為準
