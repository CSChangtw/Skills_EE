# 電力電子設計公式速查（CCM 為主）

本檔供撰寫程式時核對公式及引用來源。符號：D 工作週期、Ts = 1/fs、R 負載、r = ΔIL/IL 漣波比。

## 目錄
1. 穩態轉換比與 CCM/DCM 邊界
2. 電感與電容選值
3. 元件應力（RMS／峰值）
4. 小信號模型（電壓模式）
5. 補償器（Type II／III，k-factor）
6. 峰值電流模式（PCM）要點
7. 損失模型
8. 三相反流器與 PWM
9. 主要參考文獻

---

## 1. 穩態轉換比與 CCM/DCM 邊界
（Erickson & Maksimović, *Fundamentals of Power Electronics*, 3rd ed., 2020, Ch.2、Ch.5）

| 拓樸 | M(D) = Vo/Vin（CCM） | K = 2L/(R·Ts) 臨界值 K_crit | DCM 轉換比 |
|---|---|---|---|
| Buck | D | 1 − D | M = 2 / (1 + √(1 + 4K/D²)) |
| Boost | 1/(1−D) | D(1−D)² | M = (1 + √(1 + 4D²/K)) / 2 |
| Buck-Boost（反相） | −D/(1−D) | (1−D)² | M = −D/√K |
| Flyback | (D/(1−D))·(Ns/Np) | (1−D)²（一次側換算） | M = D/√K ·(Ns/Np) |

K > K_crit 為 CCM。

## 2. 電感與電容選值
- Buck：L = (Vin_max − Vo)·Vo / (Vin_max·fs·r·Io)；ΔVo = ΔIL/(8·fs·C) + ΔIL·ESR  
  （TI SLVA477B, *Basic Calculation of a Buck Converter's Power Stage*）
- Boost：L = Vin·D / (fs·ΔIL)，於 Vin 範圍內取最大值（極值約在 D = 1/3）；ΔVo = Io·D_max/(fs·C) + IL_pk·ESR  
  （TI SLVA372C, *Basic Calculation of a Boost Converter's Power Stage*）
- 反相 Buck-Boost：L = Vin·D/(fs·ΔIL)；ΔVo = Io·D/(fs·C)（TI SLVA721）
- Flyback：反射電壓 Vr = n(Vo+Vf)；D = Vr/(Vin+Vr)；Vds_max = Vin_max + Vr + 漏感尖峰

## 3. 元件應力
- 梯形電流於導通比 δ 之 RMS：I_rms = √(δ·(I² + ΔI²/12))
- Buck 輸入電容 RMS：≈ Io·√(D(1−D))（D = 0.5 時最大）
- Boost 輸出電容 RMS：≈ Io·√(D/(1−D))
- 額定裕度（業界慣例）：MOSFET Vds ≥ 1.2–1.5 × 峰值；電感 Isat ≥ 1.2 × IL_pk；電容檢核 RMS 額定及 DC 偏壓降額（陶瓷 X7R/X5R）

## 4. 小信號模型（電壓模式，CCM）
（Erickson Ch.7–8；R. D. Middlebrook & S. Ćuk, PESC 1976 狀態空間平均法）

G_vd(s) = G_d0 · (1 − s/ω_RHPZ)(1 + s·ESR·C) / (1 + s/(Q·ω0) + s²/ω0²)

| 拓樸 | G_d0 | ω0 | ω_RHPZ |
|---|---|---|---|
| Buck | Vin | 1/√(LC) | 無 |
| Boost | Vo/(1−D) | (1−D)/√(LC) | (1−D)²R/L |
| Buck-Boost | Vin/(1−D)² | (1−D)/√(LC) | (1−D)²R/(D·L) |

Q = R·√(C/Le)，Le = L（buck）或 L/(1−D)²。PWM 增益 Fm = 1/Vm；迴路 T = Gc·Fm·H·Gvd。
設計準則：fc ≤ fs/10；有 RHPZ 時 fc ≤ f_RHPZ/5；PM 45°–60°；GM ≥ 6–10 dB。

## 5. 補償器 k-factor 法
（H. D. Venable, *The K Factor*, Powercon 10, 1983）

相位提升 φ_boost = PM − 90° − ∠P(fc)（∠P 需沿頻率展開，不可只取 atan2）
- Type II：k = tan(φ/2 + 45°)；fz = fc/k，fp = fc·k；φ < 90°
  - C2 = 1/(2π·fc·G·k·R1)、C1 = C2(k² − 1)、R2 = k/(2π·fc·C1)
- Type III：k = tan²(φ/4 + 45°)；雙零點 fc/√k、雙極點 fc·√k；φ < 180°
  - C2 = 1/(2π·fc·G·R1)、C1 = C2(k − 1)、R2 = √k/(2π·fc·C1)、R3 = R1/(k − 1)、C3 = 1/(2π·fc·√k·R3)
- G = 1/|Fm·H·Gvd(j2πfc)|
- 選用：ESR 零點低於 fc 之電解電容 → Type II；陶瓷電容（無 ESR 零點）之 LC 雙極點 → Type III

## 6. 峰值電流模式（PCM）要點
（R. B. Ridley, "A New Continuous-Time Model for Current-Mode Control," IEEE TPEL, 1991）
- 斜率補償：D > 0.5 時須加 Se ≥ ½·Soff（Soff 為電感電流下降斜率）以避免次諧波振盪
- 功率級近似為單極點 + 於 fs/2 之取樣雙極點（Q = 1/(π(mc·D′ − 0.5))，mc = 1 + Se/Sn）
- 通常以 Type II 補償

## 7. 損失模型
（Infineon AN *MOSFET Power Losses Calculation Using the Datasheet Parameters*, 2006；TI SLPA009A；Erickson Ch.4）
- 導通：Isw_rms²·Rds(on)·k_T（k_T ≈ 1.3–1.6 @ 100 °C，查資料表 Rds(on) vs Tj 曲線）
- 硬切換：½·V·I·(tr + tf)·fs；Coss：½·Coss(tr)·V²·fs；閘極：Qg·Vgs·fs
- 二極體：Vf·Iavg + rd·Irms² + Qrr·Vr·fs
- 磁性元件鐵損：Steinmetz Pv = k·f^α·B^β（iGSE 適用於非正弦波；Venkatachalam et al., COMPEL 2002）
- 接面溫度：Tj = Ta + P·Rθja（或 Tc + P·Rθjc）

## 8. 三相反流器與 PWM
- SPWM 線性區：V_LL,rms = (√3/(2√2))·ma·Vdc ≈ 0.612·ma·Vdc
- SVPWM／三次諧波注入：線性區最大 V_LL,peak = Vdc（ma 可至 1.155）
- Clarke（等幅值）：vα = (2va − vb − vc)/3，vβ = (vb − vc)/√3；Park：vd = vα cosθ + vβ sinθ，vq = −vα sinθ + vβ cosθ
- 死區造成之電壓誤差：ΔV ≈ td·fs·Vdc·sign(i)
- THD = √(Σ_{h≥2} V_h²)/V_1，以 FFT 計算時須取整數基本週期並加窗或同步取樣
- 參考：Mohan, Undeland & Robbins, *Power Electronics*, 3rd ed., Wiley 2003, Ch.8；Holmes & Lipo, *Pulse Width Modulation for Power Converters*, IEEE Press 2003

## 9. 主要參考文獻
1. R. W. Erickson, D. Maksimović, *Fundamentals of Power Electronics*, 3rd ed., Springer, 2020.
2. N. Mohan, T. M. Undeland, W. P. Robbins, *Power Electronics: Converters, Applications, and Design*, 3rd ed., Wiley, 2003.
3. H. D. Venable, "The K Factor: A New Mathematical Tool for Stability Analysis and Synthesis," Powercon 10, 1983.
4. R. B. Ridley, "A New, Continuous-Time Model for Current-Mode Control," IEEE Trans. Power Electron., 6(2), 1991.
5. Texas Instruments, SLVA477B / SLVA372C / SLVA721 Power-Stage Calculation Application Reports.
6. D. G. Holmes, T. A. Lipo, *Pulse Width Modulation for Power Converters*, IEEE Press/Wiley, 2003.
