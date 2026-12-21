# 溫度量測：感測器換算、校正與溫度曲線分析

`scripts/temp.py` 之依據、公式與判讀。凡熱電偶／Pt100／NTC 換算、溫度計校正與不確定度、資料記錄器溫度曲線、巨積混凝土測溫、溫升穩定判定、暫態熱阻抗擬合，先讀此檔。

## 1. 感測器換算（`convert`、`shfit`）

**熱電偶**
- 參考函數：NIST ITS-90（NIST SRD 60）多項式，Type B、E、J、K、N、R、S、T；IEC 60584-1:2013 採相同參考函數，並將 Type K 範圍限至 1 300 °C。
- 係數轉錄自 thermocouples_reference（public domain），已以 NIST 表值驗證：K 100 °C = 4.096 mV、K 1000 °C = 41.276 mV、J 500 °C = 27.393 mV、T 100 °C = 4.279 mV 等（selftest）。
- 反算溫度以二分法解參考函數；Type B 於 250 °C 以下 EMF 非單調，限 250 °C 以上。
- **冷接點補償**：E_total = E_measured + E(t_cj)，再反解溫度。塞貝克係數（µV/°C）可評估冷接點量測誤差之影響。

**鉑電阻（IEC 60751）**
- Callendar–Van Dusen：R(t) = R₀[1 + A·t + B·t² + C·(t − 100)·t³]（C 項僅 t < 0）；A = 3.9083×10⁻³、B = −5.775×10⁻⁷、C = −4.183×10⁻¹²。
- 驗證：Pt100 於 100 °C = 138.5055 Ω、−100 °C = 60.2558 Ω。

**NTC**
- β 模型：1/T = 1/T₂₅ + ln(R/R₂₅)/β（T 以 K）。
- Steinhart–Hart：1/T = a + b·ln R + c·(ln R)³；三點以上最小平方擬合（`shfit`），比 β 模型在寬溫度範圍準確。

## 2. 允差等級

| 感測器 | 等級 | 允差 |
|---|---|---|
| Pt100（IEC 60751:2008） | AA／A／B／C | ±(0.1 + 0.0017·\|t\|)／±(0.15 + 0.002·\|t\|)／±(0.3 + 0.005·\|t\|)／±(0.6 + 0.01·\|t\|) |
| K、N（IEC 60584-1） | 1／2／3 | ±1.5 °C 或 ±0.004·\|t\|（−40～1000 °C）／±2.5 °C 或 ±0.0075·\|t\|（−40～1200 °C）／±2.5 °C 或 ±0.015·\|t\|（−200～40 °C） |
| J | 1／2 | ±1.5 °C 或 ±0.004·\|t\|（−40～750 °C）／±2.5 °C 或 ±0.0075·\|t\|（−40～750 °C） |
| T | 1／2／3 | ±0.5 °C 或 ±0.004·\|t\|（−40～350 °C）／±1.0 °C 或 ±0.0075·\|t\|／±1.0 °C 或 ±0.015·\|t\|（−200～40 °C） |
| E | 1／2／3 | ±1.5 °C 或 ±0.004·\|t\|（−40～800 °C）／±2.5 °C 或 ±0.0075·\|t\|（−40～900 °C）／±2.5 °C 或 ±0.015·\|t\| |

熱電偶取兩者之大者。Pt100 各等級之適用溫度範圍依線繞或薄膜元件而異，超出範圍時等級不適用。

## 3. 比較法校正（`cal`）

**流程**：待校感測器與參考溫度計置於恆溫槽同一位置，各校正點穩定後重複讀取 n 次。

**紀錄**：CSV 欄位 `point, ref, dut`。dut 可為 °C，或原始值（Pt100 Ω、熱電偶 mV，以 `--sensor` 換算）。

**修正模型**
- `offset`：t = 讀值 + c₀
- `linear`：t = c₀ + c₁·讀值
- `quad`：再加二次項
- `cvd`：以 Ω 讀值直接擬合該支 Pt100 之 R₀、A、B，作為個別化特性曲線

**不確定度（GUM）**：各分量為標準不確定度。

| 分量 | 估計 |
|---|---|
| 重複性 u_A | s/√n |
| 參考溫度計 | U_ref/k_ref（證書值） |
| 解析度 | res/√12 |
| 恆溫槽穩定度、均勻度 | 半寬/√3（矩形分布） |
| 擬合殘差 | √(Σr²/(n−p)) |

u_c = √(Σuᵢ²)，U = k·u_c（預設 k = 2）。

**判定**（ILAC-G8 觀念）：|誤差| + U ≤ 允差為 PASS；|誤差| − U > 允差為 FAIL；其間為 UNDECIDED。允差取等級（`--class`）或最大容許誤差（`--mpe`）。

修正係數以 `--save-coef ch.json` 存檔，`curve --cal ch=ch.json` 套用於現場紀錄。

## 4. 溫度曲線分析（`curve`）

**輸入**：時間欄可為 `t`（秒）、`t_min`、`t_h`，或日期時間字串；其餘欄為各通道 °C。

**資料品質**
| 項目 | 判定 |
|---|---|
| 缺值與時間缺口 | 間隔 > 3 倍中位數 |
| 超範圍 | > 1300 °C 或 < −200 °C，熱電偶斷線典型值；該通道不納入均勻度 |
| 尖峰 | 與 11 點中值相差 > 8 倍 MAD 且 > 2 °C；分析一律使用中值濾波後序列 |
| 凍結 | 連續 ≥ 30 筆完全相同，而該通道其他時段有變化 |

**每通道分析**
- 極值、平均、終值。
- 最大升降溫率（以 1 min 差分，`--max-rate` 限值）。
- 到達設定值 ±band 之時間與超越量。
- 穩定時刻：之後每個 `--window-min` 視窗內變化 ≤ `--stable-c`。
- 一階擬合 T(t) = T∞ − (T∞ − T₀)·e^(−t/τ)；未穩定時以 T∞ 外插。
- 對環境溫升（`--ambient`）。

**跨通道分析**
- **成對溫差** `--pair A:B:限值`：例如巨積混凝土核心－表面溫差。限值依規範或施工計畫，常見 20 °C；ACI 207 以 35 °F（約 20 °C）為一般指引，實際以專案規定為準。輸出最大值、發生時刻與超限累計時數。
- **均勻度**：同時刻最高與最低通道差，適用於恆溫槽、烘箱、試驗室。

## 5. 暫態熱阻抗（`zth`）

- 加熱曲線：Z_th(t) = (T(t) − T(0))/P；冷卻曲線（JESD51-14 觀念）：Z_th(t) = (T(0) − T(t))/P，P 為切斷前之穩態損失。
- 擬合 Foster 網路 Z_th(t) = Σ Rᵢ(1 − e^(−t/τᵢ))：於對數時間軸重取樣，以最小平方求 (Rᵢ, τᵢ)，Rth = ΣRᵢ。結果可直接填入 `igbt.py` 設定之 `zth`。
- 曲線末端未達穩態時 Rth 為外插值。量測接面溫度通常以 VCE(T) 溫敏參數法，校正曲線須另行建立。

## 6. 參考文獻

- NIST ITS-90 Thermocouple Database（NIST SRD 60）。
- IEC 60584-1:2013, Thermocouples – Part 1: EMF specifications and tolerances.
- IEC 60751:2008, Industrial platinum resistance thermometers and platinum temperature sensors.
- JCGM 100:2008（GUM）, Evaluation of measurement data – Guide to the expression of uncertainty in measurement.
- ILAC-G8:09/2019, Guidelines on Decision Rules and Statements of Conformity.
- JEDEC JESD51-14, Transient Dual Interface Test Method for the Measurement of the Thermal Resistance Junction-to-Case.
- ACI 207.1R, Guide to Mass Concrete（溫差控制）.
