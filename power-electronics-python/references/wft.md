# 見證工廠測試（WFT／FAT）與安規測試：結果分析與問題判識

`scripts/wft.py` 之依據、紀錄格式、判定邏輯與判識知識。凡 UPS、整流器、HVDC 電源、變頻器等設備之出廠見證測試或安規（例行）測試紀錄分析，先讀此檔。

## 目錄
1. 名詞與測試範圍
2. 常見見證測試項目
3. 安規測試項目
4. 紀錄 CSV 格式
5. 判定規則與整體結論
6. 資料完整性檢核
7. 溫升試驗與電池放電試驗
8. 問題判識對照
9. 見證作業要點
10. 參考文獻

---

## 1. 名詞與測試範圍

- **WFT（Witnessed Factory Test）／FAT（Factory Acceptance Test）**：設備出廠前，於製造廠由業主或其代表見證之測試。內容依合約與核定之**測試程序書（ITP, Inspection and Test Plan）**，通常包括目視檢查、穩態測試（輸入輸出穩定度、諧波、效率）、動態測試（運轉模式切換、過載）、故障模擬（電池故障、市電中斷），並查核合約義務。
- IEC 62040-3 將測試區分為例行（routine）、見證（witness）與型式（type）測試；見證測試項目由買賣雙方議定。
- **安規測試**：UPS 安全依 IEC 62040-1（2017 年版起與 IEC 62477-1 電力電子轉換器安全規範整合）；IEC 62477-1:2022 適用額定系統電壓不超過 1 000 V AC 或 1 500 V DC 之電力電子轉換系統（含獨立式 UPS、低壓穩壓直流電源）。生產線例行安規測試以**保護接地連續性**與**耐電壓（electric strength）**為主（ICT 設備見 IEC 62911）。

## 2. 常見見證測試項目

| 類別 `category` | 項目 | 常見判定量 | 串接工具 |
|---|---|---|---|
| `efficiency` | 25／50／75／100% 負載效率（線上模式） | %；附 Pin、Pout 可重算 | `dc_ups_perf.py fit` |
| `vreg` | 輸出電壓穩態（各相、各負載） | V | `ups_analyze.py` |
| `thd_v`／`thd_i` | 輸出電壓 THD（線性／非線性負載）、輸入電流 THD | % | `ups_analyze.py` |
| `pf_in` | 輸入功率因數 | — | |
| `unbalance` | 100% 不平衡負載下電壓不平衡 | % | `ups_analyze.py` |
| `freq` | 頻率（自由振盪、同步） | Hz | |
| `transient` | 步階負載（0→100%、50→100% 等）、旁路切換、市電中斷 | 最大偏差 % ＋ 持續 ms → IEC 62040-3 Class | `ups_analyze.py` |
| `transfer` | 反流器↔旁路切換時間 | ms | |
| `overload` | 過載耐受時間 | s | |
| `sharing` | 並機均流 | A（各機） | |
| `battery` | 電池放電（備援時間）、市電中斷與恢復 | min | `wft.py battery` |
| `heatrun` | 長時滿載溫升（合約常要求 8–24 h） | K | `wft.py heatrun` |
| `alarm` 等 | 告警、乾接點、通訊、顯示 | PASS／FAIL | |

## 3. 安規測試項目

| 類別 | 內容 | 檢核重點 |
|---|---|---|
| `hipot` | 耐電壓（AC 或 DC） | 施加電壓與時間不得低於程序要求（否則試驗無效）；無閃絡擊穿；漏電流不超過設定 |
| `ir` | 絕緣電阻 | 不低於下限；有 1 min、10 min 讀值時計算 PI = R10/R1（< 2 列觀察） |
| `ground_bond` | 保護接地連續性 | 由 V/I 重算電阻；測試電流不得低於要求；電阻不超過限值 |
| `touch_current` | 接觸電流 | 不超過限值；多台共用 PE 需評估總和 |
| `safety_func` | EPO、連鎖、門開關、標示 | 功能確認 PASS／FAIL |

- 接地連續性：大電流法常見限值為 **0.1 Ω**（以 25 A 測試時即 2.5 V 壓降），部分標準對大電流額定或固定接線產品允許較高壓降。IEC 62911 之例行測試施加電流 1–4 s，量得電阻不得超過 0.1 Ω；含電源線時可扣除其保護導體電阻。
- **耐壓、絕緣、接觸電流之限值與試驗電壓依設備類型、工作電壓、過電壓類別、絕緣等級而異，一律取自核定 ITP 或適用標準條文**；本工具不自行推算。
- 耐壓前依程序斷開 SPD、EMI 濾波 Y 電容、量測電路者，未斷開即會出現漏電流偏高或誤判；判識時先查此項。

## 4. 紀錄 CSV 格式

以 `wft.py template --kind wft|safety|heatrun|battery` 產生範本。

**判定紀錄**（`wft.csv`、`safety.csv` 可分檔，多個 `--data` 合併判定）：

| 欄位 | 說明 |
|---|---|
| `id` | 測試編號（唯一；重測請另編號並於 note 註明） |
| `category` | 見第 2、3 節 |
| `item`、`condition`、`phase` | 項目、條件（效率寫 `load=50%`）、相別或機號 |
| `value`、`unit` | 量測值與單位（mΩ／Ω、MΩ／GΩ、mA／A、ms／s 會自動換算）；功能項可填 PASS／FAIL |
| `min`、`max` | ITP 限值（單邊時另一欄留空） |
| `uncert` | 擴充量測不確定度（同單位；`--rule guarded` 時使用） |
| `pin_kw`、`pout_kw` | 效率重算用 |
| `dur_ms`、`req_class` | 動態：偏差持續時間、要求之 IEC 62040-3 Class |
| `test_v`、`req_test_v`、`dur_s`、`req_dur_s`、`breakdown` | 耐壓 |
| `ir_1min`、`ir_10min` | 絕緣 PI |
| `v_test`、`i_test`、`req_i_test` | 接地連續性 |
| `instrument`、`cal_due`、`date` | 儀器、校正到期日、測試日（逾期即判 INVALID） |

**溫升** `heat.csv`：`t_min`、`ambient`、各測點溫度（°C）。**放電** `dis.csv`：`t_min`、`v_string`、`cell1…cellN`（可只記錄代表單體）。

## 5. 判定規則與整體結論

- `simple`：限值內 PASS、外 FAIL。接近限值列 MARGINAL：效率、THD 以絕對差（0.2 個百分點；PF 0.005），其餘以相對限值 2%（`--guard`）。
- `guarded`：依 ILAC-G8 保護帶觀念，以不確定度 u 收窄接受區：v 在 [下限+u, 上限−u] 內 PASS；超出 [下限−u, 上限+u] FAIL；其間為 MARGINAL（無法判定符合，須由合約約定之判定規則決定）。
- 缺失等級：
  - **Critical**：安規項目 FAIL 或程序無效、安規儀器校正逾期。
  - **Major**：性能項目 FAIL、性能資料無效（校正逾期、效率重算不符）、溫升超限、備援時間不足。
  - **Minor**：MARGINAL、疑抄錄、PI 偏低、單位或編號問題、溫升未穩定但外插未超限。
  - **Observation**：其他備註。
- 整體結論：有 Critical → **不接受**；有 Major → **有條件接受**（出廠前改善並重測，或業主書面同意）；僅 Minor → **接受並附待辦清單**。

## 6. 資料完整性檢核

| 檢核 | 判定 |
|---|---|
| 儀器校正到期日早於測試日 | 該列 INVALID |
| 報告效率與 Pout/Pin 重算差 > 0.1 個百分點 | INVALID＋Major |
| 效率高於合理上限（線上雙轉換預設 97.5%，`--eff-max`） | Major，確認運轉模式與量測 |
| 中載以下效率隨負載上升而下降 | Minor，量測未穩定 |
| 三相（≥3 點）非整數數值完全相同 | Minor，疑抄錄，調閱原始紀錄 |
| 接地連續性 V/I 重算與報告值不符 | Minor |
| 編號重複、單位無法辨識、數值空白 | Minor／Major |

## 7. 溫升試驗與電池放電試驗

**溫升（`heatrun`）**
- 溫升 = 測點溫度 − 環境溫度。
- 穩定判據：最後 `--window-min` 分鐘內變化不超過 `--stable-k` K。預設 60 min／1 K，須改為 ITP 規定之判據。
- 未穩定時以三等距點法外插一階指數終值，R(t) = R_f − (R_f − R_0)·e^(−t/τ)。外插超限列 Major，未超限列 Minor（待確認）。
- 環境溫度變化 > 5 K 時提示判讀風險。

**電池放電（`battery`）**
- 備援時間：電池組電壓降至 終止電壓 × 單體數 之時間（線性內插）。
- 容量百分比：實際時間 ÷ 要求時間 × 溫度修正係數 `--kt`。係數依電池製造商或 IEEE 450 表，本工具不內建。
- 弱電池判定：放電末端單體電壓低於中位數超過門檻。2 V 單體預設 50 mV，12 V 監測塊依電壓等比放大。
- 放電前確認充電狀態（浮充時間與電流）；未充飽是備援不足最常見的非設備因素。

## 8. 問題判識對照

腳本內建知識表（`KB`），每筆缺失附「可能原因」與「下一步」。重點：

| 現象 | 優先懷疑 | 先做 |
|---|---|---|
| 輕載效率低 | 固定損失（風扇、控制電源、鐵損） | 核對風扇策略、型錄 25% 效率 |
| 重載效率低 | 導通損失、溫度、接點 | 量模組與接點溫度；`igbt.py` 拆損失 |
| 效率重算不符 | 抄錄、功率計設定（CT 比、相位補償） | 調閱功率分析儀原始檔 |
| 輸入 THDi 超限 | PFC、輸入濾波、電源背景失真 | 先量輸入電壓 THD 與不平衡 |
| 動態 Class 不足 | 電壓迴路頻寬、DC bus 電容、步階條件 | 錄波以 `ups_analyze.py` 判 Class |
| 均流偏差 | 均流校正、電纜阻抗、韌體版本 | 核對韌體與電纜長度 |
| 耐壓漏電流高 | SPD／Y 電容未斷開、受潮 | 核對 ITP 斷開項目 |
| 耐壓閃絡 | 沿面／空間距離、污染、絕緣破損 | 定位放電點；修復前不得放行 |
| 接地連續性高 | 塗漆、缺齒形墊圈、跨接線遺漏、未鎖緊 | 逐段量測定位 |
| 接觸電流高 | Y 電容總量、PE 未接 | 確認 PE；核對濾波器 |
| 溫升超限或未穩定 | 風扇、風路、TIM、環境溫度 | 熱像掃描、延長試驗 |
| 備援不足 | 未充飽、低溫、弱電池、放電功率偏高 | 查充電紀錄；`battery` 找弱電池 |

## 9. 見證作業要點

- 測前：核對 ITP 版本、儀器清單與校正證書、待測物序號與韌體版本、負載設備（電阻、RL、非線性參考負載）。
- 測中：記錄原始讀值與條件（負載率、PF、電源電壓），重要波形存檔（示波器檔名對應測試編號）；重測保留兩次紀錄。
- 測後：以本工具判讀、產出缺失清單；Critical 未關閉前不得簽署出廠；Major 須有改善與重測紀錄或業主書面同意。

## 10. 參考文獻

- IEC 62040-1:2017+AMD1:2021, Uninterruptible power systems (UPS) – Part 1: Safety requirements.
- IEC 62040-3:2021, UPS – Part 3: Method of specifying the performance and test requirements（6.1 routine／witness／type tests）.
- IEC 62477-1:2022, Safety requirements for power electronic converter systems and equipment – Part 1: General.
- IEC 62911:2025, Audio, video and information technology equipment – Routine electrical safety testing in production.
- ILAC-G8:09/2019, Guidelines on Decision Rules and Statements of Conformity.
- IEEE 450, Recommended Practice for Maintenance, Testing, and Replacement of Vented Lead-Acid Batteries（容量試驗與溫度修正）.
- Riello UPS, "What Is A UPS Factory Witness Test?"; Mitsubishi Electric Power Products, UPS Testing.
