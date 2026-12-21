# Python 電力電子相關函式庫選用指引

先判斷需求層級，再決定是否引入外部套件。純 numpy/scipy/matplotlib 能完成者，不額外安裝。

| 需求 | 建議工具 | 安裝 | 備註 |
|---|---|---|---|
| 穩態設計、元件應力、損失 | 本技能 `scripts/`（numpy） | — | 零外部依賴 |
| 平均模型、小信號、Bode、根軌跡 | `scipy.signal`；或 `python-control` | `pip install control` | control 提供 `margin()`、`feedback()`、`c2d()` |
| 理想開關時域模擬 | 本技能 `pe_sim.py`；或自寫分段線性 ODE | — | 大量步數時可改 numba 或以 C 撰寫內迴圈 |
| SPICE 級模擬（含元件模型、寄生） | **PySpice + ngspice** | `pip install PySpice`；系統需安裝 ngspice（`apt install ngspice` / `libngspice0`） | 雲端沙箱可用；Windows 需另設 ngspice DLL |
| LTspice 批次與 .raw 解析 | **spicelib / PyLTSpice** | `pip install spicelib` | 執行模擬需本機安裝 LTspice；僅解析 .raw 時不需要 |
| 馬達驅動、併網變流器（含 FOC、PLL） | **motulator**（Aalto University） | `pip install motulator` | 離散時間控制器＋連續時間被控體，MIT 授權 |
| 電力潮流、短路（系統層級） | pandapower、PyPSA | `pip install pandapower` | 非電力電子元件層級 |
| 磁性元件設計 | FEMMT（Paderborn LEA）、OpenMagnetics MAS | 依專案說明 | FEMMT 需 ONELAB/GetDP |
| 資料表參數擷取 | 自行解析 CSV／數位化曲線 | — | 勿虛構元件參數；缺值時請使用者提供資料表 |

## 使用注意
- 雲端沙箱（claude.ai）網路採白名單，pip 通常可用，但下載模擬器二進位檔可能被阻擋；無法安裝時退回 numpy/scipy 自建模型，並在結果中註明。
- PySpice 開關元件建議用 `VSWITCH`（S 元件）搭配 `.model sw SW(Ron=10m Roff=1Meg Vt=0.5)`，並設定 `max_step = Ts/200` 以免漏抓切換邊緣。
- 以 FFT 計算 THD 或漣波頻譜時，擷取整數個基本週期並先移除 DC。
- motulator 範例結構：`model`（被控體）＋`control`（控制器）＋`Simulation(...).simulate(t_stop)`；API 隨版本變動，撰寫前先 `pip show motulator` 確認版本並查閱官方文件。
