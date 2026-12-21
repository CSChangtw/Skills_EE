<p align="center"><img src="assets/icon/icon-192.png" width="128" alt="EE Python 圖標"></p>

# Skills_EE

電力電子工程技能庫。`power-electronics-python` 是給 Claude 與 Gemini 使用的技能包：16 支 Python 腳本與 10 份參考文件，處理 DC-DC 設計、UPS 系統與台達電機組、中壓與變壓器、IGBT、資料中心 UPS、240／380／800 VDC 高壓直流配電的計算、模擬與診斷，見證工廠測試與安規測試結果判定，以及示波器波形與溫度量測分析。

- 首頁：[index.html](index.html)（GitHub Pages：<https://cschangtw.github.io/Skills_EE/>）
- 操作手冊：[manual.html](manual.html)

## 下載

| 檔案 | 平台 | 壓縮結構 |
|---|---|---|
| [dist/power-electronics-python.zip](dist/power-electronics-python.zip) | Claude 網頁版、桌面版、手機版、Claude Code | 第一層為 `power-electronics-python/` 資料夾 |
| [dist/power-electronics-python.skill](dist/power-electronics-python.skill) | Claude（同上，副檔名不同） | 同上 |
| [dist/power-electronics-python-gemini.zip](dist/power-electronics-python-gemini.zip) | Gemini 網頁版、Gemini Enterprise、Gemini CLI | `SKILL.md` 在根目錄，另含 Gemini 執行環境說明 |

## 模組

| 模組 | 腳本 | 內容 |
|---|---|---|
| DC-DC 設計 | `pe_design` `pe_control` `pe_sim` `pe_loss` | 選值、補償器、時域模擬、損失 |
| UPS 系統 | `ups_sizing` `ups_inverter` `ups_analyze` | 電池與備援時間、反流器模擬、錄波分析與診斷 |
| 台達電機組 | `delta_ups` | SNMP 快照、趨勢、事件紀錄、Modbus 讀取 |
| 中壓與變壓器 | `transformer` `mv_system` | 效率、短路、熱點老化、DGA、保護協調、IEEE 519 |
| IGBT | `igbt` | 元件損失、接面溫度、功率循環壽命、健康監測 |
| 資料中心 UPS | `dc_ups_perf` | 冗餘架構、可用度、ECO 模式、碳排 |
| 高壓直流 | `hvdc` | 240／380／800 VDC 效率鏈、線徑與銅量、直流短路（IEC 61660-1）、直流電弧（NFPA 70E）、DC bus 電容、絕緣量測、母線錄波 |
| WFT 與安規測試 | `wft` | 見證工廠測試與安規測試紀錄判定、溫升與電池放電、缺失清單與問題判識、HTML 報告 |
| 示波器波形 | `scope` | 各廠牌檔案讀取、量測品質、脈波參數、振鈴、開關損失（IEC 60747-9）、漣波與頻譜 |
| 溫度量測 | `temp` | 熱電偶／Pt100／NTC 換算與允差、比較法校正與不確定度、溫度曲線分析、Zth 擬合 |

## 快速安裝

**Claude Code**

```bash
unzip dist/power-electronics-python.zip -d ~/.claude/skills/
pip install numpy scipy matplotlib
```

**Gemini CLI**

```bash
mkdir power-electronics-python
unzip dist/power-electronics-python-gemini.zip -d power-electronics-python
gemini skills install ./power-electronics-python
```

Claude 網頁版、Gemini 網頁版與 Gemini Enterprise 的上傳步驟見操作手冊。

## 自我測試

```bash
cd power-electronics-python/scripts
python ups_analyze.py --selftest
python delta_ups.py selftest
python transformer.py selftest
python mv_system.py selftest
python igbt.py selftest
python dc_ups_perf.py selftest
python hvdc.py selftest
python wft.py selftest
python scope.py selftest
python temp.py selftest
```

## 注意

- 連線功能（SNMP、Modbus）只讀取，不寫入。
- 內建示範參數（IGBT、效率曲線、熱模型溫升等）皆為示意值，正式評估以資料表與試驗報告替換。
- 直流匯流排與電池為危險電壓，量測前停電、上鎖掛牌並以電表確認放電。
- 保護設定、驗收判定與簽證由電機技師負責；腳本結果是工程判斷的輔助。
