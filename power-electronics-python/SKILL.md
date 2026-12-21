---
name: power-electronics-python
description: 撰寫電力電子 Python 程式——DC-DC 轉換器（Buck、Boost、Buck-Boost、Flyback）設計、開關模擬、Type II/III 補償器、損失效率；以及高壓三相 UPS 之分析、評估與除錯：電池組與備援時間、DC bus、三相反流器＋LC 濾波模擬、錄波 CSV 之 THD／不平衡／DC bus 漣波／切換暫態分析、IEC 62040-3 動態性能分類、故障診斷；台達電（Delta）Ultron／Modulon（HPH、DPH 等）機組之 SNMP／Modbus／事件紀錄分析；中壓受電與變壓器（效率、K-factor、短路、熱點老化、DGA、保護協調、IEEE 519）；IGBT 損失、接面溫度與功率循環壽命；資料中心 UPS 冗餘架構、可用度、效率與碳排；資料中心高壓直流（240／336／380／800 VDC）供電鏈效率、線徑與銅量、直流短路、直流電弧、DC bus 電容與絕緣監測、母線錄波除錯；見證工廠測試（WFT／FAT）與安規測試（耐壓、絕緣電阻、接地連續性、接觸電流）結果判定、溫升與電池放電試驗分析、缺失清單與問題判識；示波器波形（讀檔、量測品質、脈波參數、振鈴、開關損失、漣波）；溫度感測器換算、校正不確定度、溫度曲線與 Zth 分析。凡提到電力電子、SMPS、轉換器、反流器、PWM、補償器、效率，或 UPS、不斷電系統、電池備援時間、示波器錄波分析、輸出 THD、靜態開關切換時間、UPS 故障排除、台達 UPS、InsightPower、SNMP MIB 2254、中壓、變壓器、DGA、油中氣體、保護協調、電驛、諧波管制、IGBT、功率模組、接面溫度、壽命、資料中心、2N、N+1、可用度、PUE、ECO 模式、高壓直流、HVDC、800 VDC、380 VDC、240 VDC、直流配電、SST、直流短路、IEC 61660、直流電弧、絕緣監測、IMD、WFT、FAT、見證測試、出廠測試、安規、耐壓、Hipot、絕緣電阻、接地連續性、接觸電流、溫升試驗、放電試驗、ITP、示波器、波形、雙脈衝、Eon、Eoff、振鈴、漣波、熱電偶、Pt100、NTC、溫度校正、測溫、溫度曲線、Zth，要用 Python 計算、模擬或分析時，即使未明說「技能」也應使用。
---

# 電力電子 Python 程式撰寫

協助以 Python 完成電力電子之**設計計算、時域模擬、控制迴路設計、損失估算**，並交付可直接執行、結果經驗證的程式與圖表。

## 為何要照這套流程

電力電子程式最常見的錯誤不是語法，而是**物理錯誤**：CCM 公式用在 DCM、相位未展開導致補償器設計反向、只在單一 Vin 下選電感、忽略 RHPZ。這些錯誤產生的數字看起來合理卻是錯的。因此本技能強調：先用已驗證的腳本取得基準值，再用獨立方法（解析解、模擬、能量守恆）交叉驗證。

## 工作流程

1. **釐清規格**（缺少者主動詢問或採保守預設並註明）：拓樸、Vin 範圍（min/max）、Vout、Iout（含輕載）、fs、漣波要求、效率目標、控制方式（電壓模式／峰值電流模式）、元件資料表參數。
2. **穩態設計** → `scripts/pe_design.py`：L、C 選值（E6 標準值）、各 Vin 工作點之 D、ΔIL、峰值／RMS 應力、CCM 判定。
3. **控制設計** → `scripts/pe_control.py`：Gvd(s)、k-factor 求 Type II/III RC 值、實得 fc／PM／GM、Bode 圖。
4. **時域驗證** → `scripts/pe_sim.py`：以開關模型驗證穩態值、漣波與負載步階響應；閉迴路時可直接套用步驟 3 的補償器。
5. **損失與熱** → `scripts/pe_loss.py`：損失分項、效率、Tj。
6. **交叉驗證並交付**（見下方「驗證清單」）。

不是每個需求都要走完六步。只問電感值 → 步驟 1–2；只要 Bode 圖 → 步驟 3。但凡輸出設計數值，至少要做一項獨立驗證。

## 腳本用法

腳本位於本技能的 `scripts/` 目錄，可 CLI 執行，也可 `sys.path.insert(0, <skill>/scripts)` 後 import。依賴僅 numpy、scipy、matplotlib。

```bash
S=<本技能路徑>/scripts
# 穩態設計（Vin 範圍給兩個值）
python $S/pe_design.py buck --vin 10 14 --vout 5 --iout 3 --fs 300e3 --ripple-i 0.3 --ripple-v 0.01 --esr 0.005
python $S/pe_design.py flyback --vin 36 72 --vout 12 --iout 2 --fs 100e3 --n 3 --vf 0.5
# 補償器（H = Vref/Vout，vm = PWM 鋸齒波峰值）
python $S/pe_control.py buck --vin 12 --vout 3.3 --R 1.1 --L 4.7e-6 --C 100e-6 --esr 0.005 \
    --fs 500e3 --vm 1 --H 0.25 --fc 40e3 --pm 55 --plot bode.png
# 時域模擬：軟啟動＋負載步階（1 ms 時 R 由 1.1 Ω 變 0.55 Ω）＋自動補償器
python $S/pe_sim.py buck --vin 12 --vout 3.3 --R 1.1 --L 4.7e-6 --C 100e-6 --esr 0.005 --fs 500e3 \
    --tend 2e-3 --soft-start 0.3e-3 --step 1e-3 0.55 --comp-from-control --vm 1 --H 0.25 --fc 40e3 \
    --csv out.csv --plot sim.png
# 損失（同步整流）
python $S/pe_loss.py buck --vin 12 --vout 3.3 --iout 3 --fs 500e3 --L 4.7e-6 --rds 8e-3 --tr 8e-9 --tf 6e-9 \
    --coss 300e-12 --qg 10e-9 --vgs 5 --sync --rds-sr 5e-3 --tdead 20e-9 --dcr 10e-3 --esr-out 5e-3 --rth 40 --ta 40
```

共通介面：
- `--json 檔名` 另存機器可讀結果（舊式 `pe_*`、`ups_sizing` 只寫 `--json` 時印在畫面）；`-h` 查看全部參數與單位。
- 頻率預設 **60 Hz**（台灣電網；`mv_system`、`ups_analyze`、`ups_inverter`、`ups_sizing`、`igbt` 範本一致），歐規設備以參數改為 50。
- 輸入錯誤（檔案、欄位、通道名稱、參數）以「錯誤：…」一行訊息結束，結束碼 1；照訊息修正後重跑，不要繞過。

函式介面：`design()`、`design_loop()`、`simulate()`、`losses()`。

腳本未涵蓋的拓樸（半橋 LLC、PFC、三相反流器、DAB 等）：自行撰寫，但沿用相同結構（參數 dataclass → 計算函式 → 報告／繪圖 → 驗證），公式查 `references/formulas.md`。

## 高壓 UPS 模組（分析・評估・除錯）

適用三相線上式雙轉換 UPS（輸出 400 V 四線、DC bus ±400 V、電池 384–600 V）。先讀 `references/ups.md`（架構、標準、公式、故障對照表、高壓量測安全、程式除錯清單）。

| 需求 | 腳本 | 重點輸出 |
|---|---|---|
| 系統與電池容量評估 | `ups_sizing.py` | 電池串聯數與電壓窗、W/cell、備援時間（放電表／Peukert／能量法）、輸入電流、DC bus 保持時間與 2f 漣波、放電時間、短路電流 |
| 反流器設計與模擬 | `ups_inverter.py` | LC 濾波選值檢核；2/3 階開關模擬（死區、DC 漣波、非線性參考負載、不平衡、步階）；自動交 `ups_analyze` 評估 |
| 錄波分析與診斷 | `ups_analyze.py` | RMS、THD 與 2–50 次諧波、DC 成分、u2、P/Q/PF、中性線電流、DC bus 漣波頻率、事件（驟降／中斷／次週期暫態）、動態性能分類、規則式「現象 → 原因 → 檢查」 |

```bash
# 電池與系統容量（W/cell 表：minutes,W_per_cell）
python $S/ups_sizing.py --kva 200 --vll 400 --runtime 15 --chem vrla --cells 240 --eod 1.67 \
    --cref 150 --wpc-table wpc.csv --vdc-min 380 --vdc-max 560 --cdc 9.4e-3 --vdc 800 --rbleed 100e3 --r-cell 0.0008
# 反流器：30 kVA、3 階、參考非線性負載、c 相半載、死區 1 µs
python $S/ups_inverter.py --kva 30 --vdc 800 --fsw 20e3 --levels 3 --load nonlinear --unbal 1 1 0.5 --td 1e-6 --tend 0.4 --plot inv.png
# 現場錄波（示波器 CSV；探棒倍率以 --scale 輸入）
python $S/ups_analyze.py rec.csv --map t=Time va=CH1 vb=CH2 vc=CH3 vdc=CH4 --scale va=100 vb=100 vc=100 vdc=200 \
    --vnom 230 --window 0 0.2 --t-event 0.25 --plot report.png --json result.json
python $S/ups_analyze.py --demo --plot demo.png     # 含故障之合成波形示範
python $S/ups_analyze.py --selftest                  # 修改分析程式後之回歸測試
```

UPS 工作要點：
- **錄波分析**：先確認通道對應、探棒倍率、電流方向、相序，再看結果；穩態窗避開事件與啟動（`--window`、`--ignore-before`）。已知事件時刻（切換命令、步階）用 `--t-event`。
- **診斷是假說，不是結論**：每個 WARN/FAIL 都列出「建議檢查」，交付時請使用者以量測驗證，不要把可能原因寫成確定故障。
- **除錯比較法**：以 `ups_inverter.py` 開關特定因子（`--td`／`--td-comp`、`--no-amp-loop`、`--vdc-ripple`、`--harmonics`、`--unbal`）重現現場現象，比對錄波，縮小原因範圍。
- **標準數值**：`ups_analyze.ENVELOPES`（IEC 62040-3 分類包絡）及參考非線性負載公式為近似或舊版值，正式判定須以使用者提供之標準原文覆寫；`LIMITS` 依合約規格調整（`--limit`）。
- **高壓安全**：凡建議現場量測，一併提醒停電、上鎖掛牌、以電表確認匯流排放電、使用差動探棒。

## 台達電機組分析模組（`delta_ups.py`）

適用台達三相 UPS：Ultron HPH、Modulon DPH（20/50 kW 模組）等，資料來自 SNMP 卡、Modbus 卡或匯出紀錄。先讀 `references/delta.md`（型錄規格、MIB 結構、介面、特有檢查重點、作業流程、限制）。

| 子指令 | 輸入 | 輸出 |
|---|---|---|
| `snapshot walk.txt --blocks 40` | snmpwalk 文字（數值 OID 或 MIB 名稱；DeltaUPSv5／DeltaUPS／RFC 1628） | 型號辨識與型錄比對、輸出調整率、負載與不平衡、過載可持續時間、效率、正負電池組平衡、每 cell 浮充電壓、電池溫度與更換日期、告警解讀、功率模組故障與溫度離散、N+1 冗餘 |
| `trend log.csv --plot t.png` | 趨勢 CSV（`poll` 產生或匯出檔 `--colmap`） | 負載成長回歸與達 80／100% 日期、效率對負載、放電事件、溫度壽命折減、正負組電壓差漂移 |
| `events ev.csv` | 事件紀錄 CSV／文字 | 分類統計、停電配對與持續時間、停電中電池低電壓、旁路／過載／風扇事件、告警反覆 |
| `poll --host IP` | 網管電腦（需 net-snmp） | 唯讀定時輪詢 → 趨勢 CSV |
| `modbus --map regmap.csv` | 暫存器表（`assets/delta_modbus_map_template.csv`，依手冊第 3 章補齊） | 唯讀讀取或 `--dump` 解碼 |
| `demo` / `selftest` | — | 示範資料完整分析／15 項解析與規則測試 |

台達工作要點：
- **唯讀原則**：模組只做 SNMP GET/WALK 與 Modbus 讀取；使用者要求關機、旁路、電池測試等控制時，說明應由合格人員於面板或原廠軟體依程序執行，不撰寫寫入指令。
- **列舉值不確定**：台達 MIB 之列舉數值未公開，報告中標示判讀假設（預設 1＝作用中），請使用者以機組 MIB 檔確認（`--alarm-on`）。
- **實際匯出檔優先**：事件／資料紀錄格式依韌體而異，使用者提供檔案時先檢視欄名再指定 `--time-col`／`--msg-col`／`--colmap`。
- **未建檔機種**：以 `--spec` JSON 補型錄值；不可自行假設規格數值。
- **與其他模組串接**：放電事件與 `ups_sizing.py` 備援時間比對；波形異常交 `ups_analyze.py`。

## 中壓受電與變壓器模組

適用 UPS 上游之 11.4／22.8 kV 受電、配電變壓器（油浸式與乾式）。先讀 `references/mv_transformer.md`。

| 腳本／子指令 | 功能 |
|---|---|
| `transformer.py rating` | 額定電流、效率曲線與最高效率點、電壓調整率、FHL／K-factor 與 IEEE C57.110 降額、低壓側短路（IEC 60909，含 KT、κ、ip）、斷路器 Icu 檢核、年損失電能與 TOC |
| `transformer.py thermal` | IEC 60076-7 動態熱點模型（負載曲線 CSV）、老化率與壽命損失、指定環境溫度下之連續負載上限 |
| `transformer.py dga` | Duval 三角形 1（IEC 60599:2022 邊界）、IEC 三比值、CO2/CO、產氣速率；`--limits` 設典型值 |
| `transformer.py insulation` | PI、DAR、tanδ、繞組電阻相間差、變壓比偏差 |
| `transformer.py parallel` | 並聯負載分配、最大總負載、變比差環流 |
| `mv_system.py fault` | 中壓受電點與經電纜之故障電流 |
| `mv_system.py relay` | IEC／IEEE 反時限曲線協調：CTI、湧入電流點、變壓器 2 s 短路耐受、靈敏度；TCC 圖（`--template` 產生設定範本） |
| `mv_system.py pcc` | IEEE 519-2022 TDD 與個別諧波、電壓 THD 估算；UPS 前端預設譜（6pulse／12pulse／igbt-pfc） |
| `mv_system.py resonance`／`vdrop` | 電容器諧振與去諧電抗器；饋線壓降 |

中壓工作要點：
- **輸入資料先問清楚**：台電受電點短路容量與 X/R、變壓器銘牌與試驗報告（uk、P0、Pk、溫升）、既有電驛設定；缺值時明確標示假設，不自行編造。
- **熱模型參數**以溫升試驗報告覆寫預設值（`--set d_or=… d_hr=… R=…`）。
- **DGA** 先以濃度或產氣速率判定是否異常，再看 Duval 分類；不可單憑三角形區域下結論。
- **保護設定**屬專業簽證範疇：本模組產出檢核與建議，實際設定由電機技師依台電核定值決定。
- **串接**：UPS 輸入諧波（`ups_analyze.py` 量測或台達型錄 THDi）→ `transformer.py rating --harm` 與 `mv_system.py pcc`；`ups_sizing.py` 之輸入電流 → 變壓器負載率。

## IGBT 與資料中心 UPS 性能模組

先讀 `references/igbt_dc.md`（拓樸與應力、損失與熱模型、Semikron Danfoss 壽命模型與係數、壽終判定、效率與架構、可用度模型、限制）。

| 腳本／子指令 | 功能 |
|---|---|
| `igbt.py loss --config inv.json` | 2 階／NPC／TNPC 逐點數值積分之元件導通與切換損失、Foster 熱網路平均 Tj 與 ΔTj 漣波、半導體效率、電壓利用率與突波；`--set pf=-1` 為整流（PFC）模式；`--template` 產生設定範本 |
| `igbt.py life --profile mission.csv` | 基本頻率熱循環＋任務曲線雨流計數＋Miner 累積 → B15 壽命 |
| `igbt.py health --data vce.csv` | VCE(on)／Rth 劣化百分比、壽終外推 |
| `dc_ups_perf.py fit` | 效率點 → 損失模型（固定／比例／平方項）與最高效率點 |
| `dc_ups_perf.py compare` | N、N+1、2N、2(N+1)、DR3 之負載率、效率、損失、冷卻、電費、碳排、局部 PUE、可用度、冗餘餘裕、ECO 節電 |
| `dc_ups_perf.py avail`／`eco` | 單一架構可用度；ECO 模式節能與風險 |

IGBT 與資料中心工作要點：
- **元件參數只取自使用者提供之資料表**：範本與 demo 為示意值，交付時須提醒以實際模組資料替換；不可編造特定型號數值。
- **壽命結果須附適用範圍說明**：ΔTj 低於 30 K 屬外插；結果為 B15 統計值，不是保證壽命。
- **效率點**取製造商依 IEC 62040-3 之 25/50/75/100% 效率或現場實測（`delta_ups.py trend` 之效率對負載）。
- **可用度**為簡化穩態模型，與 Uptime Tier 認證不同；高冗餘架構結果受共因 β 主導時要明說。
- **串接**：`delta_ups.py trend` 負載成長率 → `compare --growth`；`ups_analyze.py` 實測效率 → `fit`；`igbt.py` 半導體損失 → 整機效率拆解。

## 高壓直流（HVDC）配電模組（`hvdc.py`）

先讀 `references/hvdc.md`（電壓等級與標準、效率鏈、線徑、IEC 61660-1 短路方法、保護選用、NFPA 70E 直流電弧、保持時間與脈動負載、不平衡電橋絕緣量測、錄波故障對照、須由使用者提供之資料）。

| 子指令 | 功能 |
|---|---|
| `arch --load-kw 1000 --length 60 --drop 1` | AC UPS、240／380 VDC、800 VDC（SST）供電鏈效率、配電線損、年損失、電費、冷卻、碳排；`--template`／`--config` 以型錄值覆寫 |
| `cable --p-kw --v --length --drop [--compare]` | 直流饋線電流、迴路電阻、壓降、線損、標稱截面；54 VDC／415 VAC／240／380／800 VDC 銅量比較 |
| `fault --battery E,R,L --cap C,R,L,V0 --rect I,tr` | 部分短路電流疊加之數值解：ip、tp、Ik、τ1、τ2、di/dt、I²t、L/R；對照斷路器 Icu、額定時間常數、熔絲 I²t |
| `arc --v --ibf --t [--box 3]` | NFPA 70E Annex D 最大功率法入射能量與電弧閃絡邊界 |
| `holdup` | 保持時間電容、AI 脈動負載緩衝能量、負載步階 dV/dt |
| `imd --u --v1 --v2 --ra [--rb]` | 不平衡電橋兩次量測反解正負極對地絕緣電阻、判定劣化極性 |
| `log --data bus.csv --vnom 800` | DC bus 漣波、欠壓／過壓、負載步階壓降與恢復、對地電壓不對稱趨勢 |

高壓直流工作要點：
- **級效率、電池內阻、整流器限流值、斷路器 DC 額定只取自使用者資料或型錄**；預設值為示意，交付時明說。
- **短路先看電容器組**：峰值常在 µs–ms 內由電容主導，機械式斷路器來不及動作；斷路器須同時核對 DC 遮斷容量與額定時間常數（L/R）。
- **直流電弧之最大功率法為保守上限**，報告須寫明方法、工作距離、清除時間與箱體倍率。
- **接地方式先確認**（浮接、中點高阻、單極接地），它決定故障路徑與對地電壓判讀。
- **串接**：`fault` 之 Ik → `arc --ibf`、電纜短路熱穩定；`log` 對地不對稱 → `imd` 量化；效率點可先用 `dc_ups_perf.py fit` 建模。

## 見證工廠測試（WFT）與安規測試模組（`wft.py`）

先讀 `references/wft.md`（測試範圍、紀錄 CSV 欄位、判定規則與缺失等級、資料完整性檢核、溫升與電池判讀、問題判識對照、見證作業要點）。

| 子指令 | 功能 |
|---|---|
| `template --kind wft／safety／heatrun／battery` | 產生紀錄範本 CSV |
| `judge --data wft.csv --data safety.csv [--rule guarded]` | 逐項 PASS／MARGINAL／FAIL／INVALID；效率重算與損失模型、三相差異、IEC 62040-3 Class、耐壓程序與漏電流、絕緣 PI、接地 V/I 重算與測試電流、校正逾期、疑抄錄；缺失清單（Critical／Major／Minor）附可能原因與下一步、整體結論 |
| `heatrun --data heat.csv --limit 測點=K` | 溫升、穩定判據、未穩定時指數外插終值 |
| `battery --data dis.csv --required-min --end-v --cells` | 備援時間、容量 %（溫度修正係數）、弱電池 |
| `report --judge --heatrun --battery --html` | 單一 HTML 報告（圖表 base64 內嵌） |

WFT／安規工作要點：
- **限值只取自核定 ITP、合約規格或標準條文**；範本與 demo 限值為示意，不可代入正式判定。耐壓電壓、絕緣與接觸電流限值依設備與絕緣等級而異，不自行推算。
- **安規 FAIL 或程序無效一律 Critical**，整體結論不得為接受。
- **資料效力先於數值**：校正逾期、效率重算不符者判 INVALID，須重測而非解釋。
- 本工具判讀紀錄，不取代見證人員現場確認；交付時列出需調閱之原始資料。
- **串接**：動態錄波用 `ups_analyze.py` 判 Class；效率點同時餵 `dc_ups_perf.py fit`；溫升超限可用 `igbt.py` 拆解損失。

## 示波器波形分析模組（`scope.py`）

先讀 `references/scope.md`（支援格式、量測品質檢核、IEEE 181 參數定義、振鈴與寄生參數、IEC 60747-9 積分界限與 deskew、漣波量測條件）。

| 子指令 | 功能 |
|---|---|
| `info` | 讀 Tektronix（CSV、ISF）、Keysight、Rigol、LeCroy、Yokogawa、一般 CSV |
| `check --bw --probe-bw` | 削波、量化階、邊緣取樣點、系統頻寬限制、混疊、時間軸 |
| `meas --ch` | 狀態位準、振幅、頻率、工作週期、上升／下降時間（含頻寬修正）、過衝、安定時間 |
| `ring --ch --c` | 振鈴頻率、阻尼比、Q，由已知 C 推寄生 L |
| `switch --v --i [--vg] --deskew` | Eon／Eoff、dv/dt、di/dt、電壓過衝、電流尖峰、deskew 敏感度 |
| `ripple --ch --bwl --fsw`／`fft --f0` | 限頻漣波、開關漣波與尖峰分離、頻譜、THD |

示波器工作要點：
- **先 `check` 再量測**：削波、取樣不足或頻寬受限時，先要求重測，不要硬算。
- **開關能量必須說明積分界限與 deskew**；與型錄比較時確認製造商定義一致。
- UPS 三相錄波改用 `ups_analyze.py`；長時 DC bus 錄波改用 `hvdc.py log`。

## 溫度量測模組（`temp.py`）

先讀 `references/temperature.md`（NIST ITS-90 熱電偶、IEC 60751 CVD、NTC、允差等級、比較法校正與 GUM 不確定度、曲線品質與分析、Zth）。

| 子指令 | 功能 |
|---|---|
| `convert --sensor K/J/T/E/N/R/S/B/PT100/NTC` | 讀值 ↔ 溫度、冷接點補償、塞貝克係數、允差等級 |
| `shfit` | NTC Steinhart–Hart 擬合 |
| `cal --data --model` | 比較法校正：誤差、修正式（offset／linear／quad／CVD）、不確定度預算、PASS／FAIL／UNDECIDED |
| `curve --data [--pair A:B:限值]` | 資料品質（斷線、尖峰、凍結、缺口）、升降溫率、到達與穩定時間、一階外插、成對溫差、均勻度、套用校正 |
| `zth --data --power [--cooling]` | 加熱／冷卻曲線擬合 Foster 網路，輸出可填入 `igbt.py` |

溫度工作要點：
- **允差與限值依標準或專案規定**；巨積混凝土溫差、升溫率限值以施工規範為準。
- **校正結論須附不確定度**；接近允差時判 UNDECIDED，不可直接判合格。
- **串接**：`cal --save-coef` → `curve --cal`；`curve` 之溫升 → `wft.py heatrun`；`zth` → `igbt.py`。

## 撰寫新程式的準則

- **單位一律 SI**（H、F、Hz、s），輸出時才轉工程前綴；變數名帶物理意義（`dIL`、`Vsw_pk`）。
- **Vin 範圍掃描**：電感依最嚴苛條件決定（buck 在 Vin_max；boost 漣波極值在 D≈1/3，須掃描整個範圍）。
- **CCM/DCM 自動判定**：ΔIL/2 ≥ IL 時切換 DCM 公式，不可默默沿用 CCM 結果。
- **相位一律展開（np.unwrap）**：沿頻率從低頻掃到目標頻率再取相位。只用 `np.angle()` 單點計算，在 LC 諧振後會折返成正值，導致補償器設計錯誤。
- **開關模擬**：每週期至少 200 步；二極體截止須在零電流交越點內插（見 `pe_sim.py`），否則 DCM 電壓誤差可達數 %。RC 時間常數長時，模擬時間須 ≥ 5τ 才算穩態。
- **元件參數不虛構**：Rds(on)、Qg、Coss、DCR 等由使用者提供或註明「假設值，請以資料表替換」。
- **效能**：純 Python 迴圈約 1 µs/步；超過約 10⁷ 步時，改用 numba、降低 spp 或以平均模型先行。
- **圖表**：matplotlib `Agg` 後端存 PNG；波形圖含 vo、iL、d 三軸；Bode 圖標示 fc、PM、GM。

## 驗證清單（交付前逐項確認）

| 檢查 | 方法 |
|---|---|
| 轉換比 | 模擬穩態 Vo 與 M(D) 比對（CCM 或 DCM 公式） |
| 漣波 | 模擬 ΔIL 與 (V·D)/(L·fs) 比對，誤差應 < 3 % |
| 能量守恆 | Pin ≈ Pout + Ploss |
| 迴路穩定 | PM ≥ 45°、GM ≥ 6 dB；閉迴路步階模擬無持續振盪 |
| 物理合理 | D ∈ (0, Dmax)；fc ≤ fs/10；fc ≤ f_RHPZ/5 |
| 元件額定 | 電壓裕度 1.2–1.5 倍；電感 Isat ≥ 1.2·IL_pk |

驗證結果寫進交付說明，例如：「模擬 ΔIL = 1.04 A，與解析值 1.02 A 差 2 %」。

## 交付格式

- 程式檔（`.py`）：檔頭 docstring 說明用途、公式來源、用法範例；可獨立執行。
- 結果摘要：規格 → 選定元件 → 關鍵數值表 → 驗證 → 注意事項。
- 圖檔：波形圖、Bode 圖。
- 引用公式時註明來源（如 Erickson & Maksimović 3rd ed. Ch.8；TI SLVA477B）。

## 參考文件（需要時再讀）

- `references/formulas.md`：轉換比、DCM 邊界、選值公式、小信號模型、k-factor、PCM、損失模型、反流器 PWM/Clarke/Park/THD，附文獻清單。撰寫腳本未涵蓋之計算前先查此檔。
- `references/libraries.md`：PySpice/ngspice、spicelib/PyLTSpice、python-control、motulator 等外部套件的適用時機與安裝注意事項。需要 SPICE 級或馬達驅動模擬時讀此檔。
- `references/scope.md`：示波器檔案格式、量測品質、IEEE 181 參數、振鈴、IEC 60747-9 開關能量與 deskew、漣波量測。凡示波器波形分析先讀此檔。
- `references/temperature.md`：熱電偶／Pt100／NTC 換算、允差、比較法校正與不確定度、溫度曲線分析、Zth 擬合。凡溫度量測或校正工作先讀此檔。
- `references/wft.md`：見證工廠測試與安規測試之項目、紀錄格式、判定規則（含 ILAC-G8 保護帶）、缺失等級、資料完整性、溫升與電池判讀、問題判識對照。凡 WFT／FAT、出廠測試或安規測試紀錄分析先讀此檔。
- `references/hvdc.md`：資料中心高壓直流（240／336／380／800 VDC）之標準、效率鏈、線徑、IEC 61660-1 直流短路、保護選用、直流電弧、DC bus 電容、絕緣監測與錄波故障對照。凡高壓直流工作先讀此檔。
- `references/igbt_dc.md`：UPS 功率級拓樸與 IGBT 應力、損失與熱模型、Semikron Danfoss 功率循環模型係數與適用範圍、壽終判定、資料中心效率模型、可用度模型、ECO 與碳排。凡 IGBT 或資料中心 UPS 性能工作先讀此檔。
- `references/mv_transformer.md`：中壓受電架構、變壓器公式、IEC 60076-7 熱模型與老化、DGA（Duval／IEC 比值）、試驗參考值、保護協調原則、IEEE 519 與電容器諧振、須由使用者提供之資料。凡中壓或變壓器工作先讀此檔。
- `references/delta.md`：台達三相 UPS 型錄規格、SNMP MIB（企業號 2254）結構、Modbus 卡位址區段、雙電池組與模組冗餘等特有檢查、現場流程與限制。凡台達機組工作先讀此檔。
- `references/ups.md`：UPS 架構、IEC 62040-3／61000-2-2／IEEE 1184 要點、容量與濾波公式、故障現象對照表、高壓量測安全、Python 分析程式除錯清單。凡 UPS 相關工作先讀此檔。
