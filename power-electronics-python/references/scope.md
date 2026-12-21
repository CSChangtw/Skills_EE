# 示波器波形分析

`scripts/scope.py` 之依據、定義與量測注意事項。凡示波器 CSV／ISF 分析、上升時間、過衝、振鈴、雙脈衝開關損失、輸出漣波量測，先讀此檔。UPS 三相輸出錄波（THD、不平衡、IEC 62040-3 動態）改用 `ups_analyze.py`；DC bus 長時錄波改用 `hvdc.py log`。

## 1. 支援格式

| 格式 | 辨識方式 |
|---|---|
| Tektronix 新式 CSV（MSO／DPO／MDO／TBS） | 前導資訊列後接 `TIME,CH1,…`；型號字串辨識 |
| Tektronix 舊式 CSV | 每列 5 欄：標頭名、值、空欄、時間、數值（含 Record Length 等） |
| Tektronix ISF 二進位 | ASCII 前導（BYT_NR、BN_FMT、BYT_OR、XINCR、XZERO、PT_OFF、YMULT、YZERO、YOFF）＋ `#<n><len>` 資料 |
| Keysight InfiniiVision CSV | 名稱列＋單位列（second、Volt） |
| Rigol CSV | `X,CH1,…,Start,Increment`，時間 = Start + 序號 × Increment |
| LeCroy、Yokogawa、一般 CSV | 自動找連續數值列為資料起點，上一列為通道名 |

- 探棒衰減未在示波器設定時，以 `--scale 通道=倍率` 補上。
- 其他二進位格式（Keysight .bin、Rigol .wfm）請先在示波器或廠商軟體轉成 CSV。

## 2. 量測品質（`check`）

| 檢核 | 判定與處置 |
|---|---|
| 削波 | 波形最大或最小值連續 ≥ 5 點相同且佔比顯著 → ADC 飽和，峰值與能量不可信 |
| 垂直解析度 | 訊號佔用量化階 < 64（約 6 bit）→ V/div 過大，小訊號（漣波、導通壓降）誤差大 |
| 邊緣取樣點 | 最快邊緣（10–90%）取樣點 < 5 → 提高取樣率，建議每邊緣 5–10 點以上 |
| 系統頻寬 | 系統上升時間 t_sys = √(Σ(0.35/BWᵢ)²)；量得邊緣 < 3·t_sys 時結果受頻寬限制 |
| 混疊 | Nyquist 附近 10% 頻帶能量 > 1% → 提高取樣率或開頻寬限制 |
| 時間軸 | 取樣間隔不等距（拼接、分段記錄） |

上升時間修正（高斯響應近似）：t_true ≈ √(t_meas² − t_sys²)；僅在 t_meas 明顯大於 t_sys 時有意義。

## 3. 脈波參數（`meas`，依 IEEE 181-2011 觀念）

- **狀態位準**：直方圖眾數法，分上下半各取眾數為低、高狀態。
- **參考位準**：10／50／90%（`--ref 20-80` 可改）；上升／下降時間取所有邊緣之中位數。
- **頻率／週期**：相鄰上升邊緣 50% 交越間隔；**工作週期**：正脈寬／週期。
- **過衝／前衝**：第一個上升邊緣後至下一邊緣前之最大值超過高狀態之百分比。
- **安定時間**：自 50% 交越至最後一次離開 ±2% 振幅帶之時間（`--settle`）。
- 驗證：一階 RC 步階 10–90% = τ·ln 9；二階系統過衝 = exp(−πζ/√(1−ζ²))（selftest）。

## 4. 振鈴（`ring`）

- 只分析振鈴明顯高於雜訊之區段（門檻取首段峰值 2% 與 5 倍雜訊 RMS 之大者），以遲滯過零計數避免雜訊誤觸。
- 振鈴頻率 f_d 由過零間隔；衰減率 σ 由峰值對數線性擬合；阻尼比 ζ = σ/√(σ² + ω_d²)；Q = 1/(2ζ)。
- 給已知電容 C（如 Coss、吸收電容）推寄生電感 L = 1/(ω₀²C)，並推等效電阻 R = 2ζ√(L/C)；給 L 則推 C。
- 關斷電壓振鈴常見來源：換流迴路雜散電感與元件輸出電容；推得 L 可與佈局目標值比較。

## 5. 開關損失（`switch`）

**積分界限**

| 有 VGE 通道（IEC 60747-9） | 無 VGE（常用替代） |
|---|---|
| Eon：VGE 上升至 10% → VCE 降至 2% VCC | Eon：IC 上升至 10% → VCE 降至 2% |
| Eoff：VGE 下降至 90% → IC 降至 2% | Eoff：VCE 上升至 10% → IC 降至 2% |

- 型錄比較時，須確認製造商所用之界限；不同界限可使 Eon／Eoff 差數個百分點。
- **探棒時間差（deskew）**：電壓與電流探棒傳播延遲不同，奈秒級誤差即顯著改變 E。報告附 ±2 ns 敏感度；每 1 ns 變化 > 5% 時提示以夾具實測校正（以電阻性負載或專用 deskew 夾具）。
- 速率：dv/dt、di/dt 以 10–90% 計；搜尋自積分起點附近開始，避免第一脈衝電流斜坡誤觸。
- 關斷電壓峰值超過元件額定 80% 列警告（`--v-rating`）。
- 驗證：線性斜坡解析解（selftest，誤差 < 1%）。

**量測要點**：電流量測優先選同軸分流器（頻寬高、延遲固定）或高頻寬 Rogowski；電壓用高壓差動探棒並注意共模抑制比；探棒接地線越短越好。

## 6. 漣波與頻譜（`ripple`、`fft`）

- 漣波量測預設 20 MHz 頻寬限制（常見電源規格量測條件，依規格書覆寫 `--bwl`）。
- `--fsw` 時以 10·fsw 低通分離「開關頻率漣波（含低次諧波）」與「高頻尖峰」。尖峰成分大於開關漣波時，多為探棒接地迴路拾取或共模雜訊，應改用彈簧接地針在輸出電容端點直接量測後再判定。
- `fft`：flat-top 窗量測諧波振幅，THD = √(Σ_{h≥2} A_h²)/A₁。

## 7. 參考文獻

- IEEE 181-2011, IEEE Standard for Transitions, Pulses, and Related Waveforms.
- IEC 60747-9:2019, Semiconductor devices – Part 9: Discrete devices – IGBTs（6.3.11、6.3.17 開關能量量測）.
- Keysight PD1000A 說明文件, IEC 60747-9 parameter extraction.
- Semikron Danfoss, Application Note "Determining switching losses of SEMIKRON IGBT modules".
- Tektronix, ISF file format; Rigol, CSV export format（Start、Increment）.
