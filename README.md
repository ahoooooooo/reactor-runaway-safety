# ReactorLab｜化學反應器熱失控安全評估工具

**以 T2 Laboratories 事故探討冷卻失效與恢復時機**

[安裝與啟動](#3-安裝與使用方式) · [兩組控制變因實驗](#兩組控制變因實驗) · [程式架構](#5-程式架構說明) · [開發與個人貢獻](DEVELOPMENT.md#我的判斷與取捨) · [AI 協作紀錄](AI_USAGE.md)

**冷卻系統修好了，槽溫就會下降嗎？** 在 Fogler 的 T2 教材模型中，同一套冷卻系統若在失冷後第 2 小時恢復，槽溫開始下降。等到第 3.5 小時才恢復，反應產熱已超過移熱能力的兩倍，壓力仍在第 3.685 小時達到模型上限。

要回答這個問題，得先分清楚兩個時間。完全失冷時，模型約在 **3.634 h** 停止。若希望在 24 h 觀察期內避開停止條件，以本例的冷卻能力，恢復界線早在 **3.36 h** 左右。兩者相差約 16 分鐘。

![T2 完全失冷試算。上方列出整次模擬結果，右側顯示游標時刻的設備讀值](docs/figures/app_t2.png)

圖中游標停在約 2.30 h，右側壓力仍為 4.40 atm。上方的 3.634 h 是整條軌跡的停止時刻。把游標移到末端，就能看到兩個時刻的差別。

> 本工具用於比較指定假設下的教學案例。模擬時間從教材初始狀態起算，不能當作事故現場的應變期限或設備設計依據。

### 從問題開始試算

| 想知道什麼 | 如何操作 | 核對結果 |
|---|---|---|
| 修好冷卻後，槽溫會立刻下降嗎？ | 在 T2 頁比較失冷後 2 h 和 3.5 h 恢復。 | [切換後的升降溫速率](#恢復瞬間的熱平衡)分別約為 −6.23 和 +9.74 K/h。 |
| 槽溫讀到 488.94 ± 0.10 K，還來得及嗎？ | 用同一組冷卻能力[搜尋恢復界線](#搜尋恢復界線)，再輸入讀值和誤差。 | [剩餘時間區間](#從槽溫反推剩餘時間)跨過零，單靠這次量測無法判定。 |
| 進料時間能直接四捨五入嗎？ | 在半批次頁固定總量 1 m³ 和上限 373.15 K，重新計算 1.13 h 和 1.15 h。 | [兩次代回](#進料時間的取整)顯示前者超限 0.092 K，後者低於上限 0.378 K。 |

**文件目錄**　[功能與目的](#1-程式功能與目的) · [理論與方程式](#2-主要原理與理論依據) · [安裝與使用](#3-安裝與使用方式) · [執行成果](#4-執行成果展示) · [程式架構](#5-程式架構說明) · [參考資料](#6-參考資料來源) · [聲明](#7-授權與聲明)

---

## 1. 程式功能與目的

### 1.1 要解決的問題

2007 年 12 月 19 日，美國佛州 Jacksonville 的 T2 Laboratories 在生產 MCMT 時發生反應器爆炸，造成 4 人死亡、32 人受傷。[美國化學安全委員會（CSB）的調查](https://www.csb.gov/userfiles/file/t2%20final%20report.pdf)指出，冷卻系統失效使反應失控，公司也未充分辨識反應危害。

放熱反應會使槽溫上升，升溫又會加快反應。在濃度暫時固定的近似下，產熱率隨 Arrhenius 速率常數增加，移熱率則與槽溫和冷卻介質的溫差成正比。當反應物逐漸消耗、冷卻恢復或原料持續加入時，兩者的大小關係會隨時間改變。

ReactorLab 用 Python、SciPy 和 Dash 將四個問題做成六個操作頁。每次固定其餘條件，改一項設定，就能在同一尺度上比較結果。

1. **臨界冷卻條件**　固定濃度求切點，再讓濃度隨時間變化，觀察溫度峰值有何不同。
2. **最晚恢復時刻**　比較三種冷卻歷程。若只知道一次槽溫讀值與誤差，估算剩餘時間的範圍，判斷是否還來得及。
3. **操作邊界與分級**　先找出最高溫度對參數最敏感的位置，再依另一組指定的溫度基準判讀熱風險。
4. **半批次進料**　比較相同總量在 30 分鐘和 2 小時加完的差異，檢查搜尋所得的交點在介面上能否直接採用。

T2 採用 [Fogler 例題 13-6](#模型與理論) 的雙反應模型。Semenov、批次與操作邊界共用另一組教學動力學參數。分級頁採篩選數據，半批次頁另用 A 與 B 的反應。各頁用來回答不同問題，不能把六頁的溫度串成同一次事故。

### 1.2 主要功能

啟動後可從頂部切換頁面。表中路徑接在終端機顯示的本機網址後方，安裝步驟見[第 3 節](#3-安裝與使用方式)。

| 功能 | 輸入 | 輸出 |
|---|---|---|
| ① Semenov 分析 `/semenov` | 動力學參數、反應熱、濃度、 $`UA/V`$ | 臨界冷卻溫度 $T_{c,\mathrm{crit}}$、臨界溫升、穩態點、Semenov 數 $\psi$、Semenov 圖 |
| ② 批次反應器模擬 `/batch` | 同上，加上起始溫度、模擬時間 | $T(t)$、轉化率 $X(t)$、絕熱溫升 |
| ③ Stoessel 分級 `/stoessel` | 製程溫度、反應熱、比熱、 $`\mathrm{MTT}`$、分解反應參數 | $\Delta T_{\mathrm{ad}}$、 $`\mathrm{MTSR}`$、 $`T_{D24}`$、 $`\mathrm{TMR}_{\mathrm{ad}}`$、危險度等級、溫度階層圖 |
| ④ 安全操作邊界 `/map` | $(T_c, C_0)$ 掃描範圍 | $T_{\max}-T_c$ 溫升熱圖、正規化敏感度曲線、臨界邊界表 |
| ⑤ T2 事故重建 `/t2` | 冷卻 $UA$、破裂片設定壓力、恢復時間、槽溫與誤差 | 濃度／溫度／壓力／產熱曲線、停止事件、切換後熱平衡、搜尋試算表、 $`T_{D24}`$、Stoessel 等級、距恢復界線的時間區間 |
| ⑥ 半批次安全進料 `/semibatch` | 動力學、進料量與濃度、夾套溫度、 $`\mathrm{MTT}`$、 $`T_{D24}`$、進料時間 | $T(t)$、 $`\mathrm{MTSR}(t)`$、累積度 $X_{\mathrm{ac}}(t)$、危險度等級、進料流率交點、四捨五入與滑桿取整的代回表 |

表內連結需先[啟動本機服務](#3-安裝與使用方式)。不啟動伺服器也可直接閱讀[六頁實際截圖](#41-互動介面)及[試算結果](docs/verification.json)。

---

## 2. 主要原理與理論依據

### 2.1 反應速率：Arrhenius 式

```math
k(T)=A\,\exp\!\left(-\frac{E}{RT}\right),\qquad \frac{dk}{dT}=k(T)\,\frac{E}{RT^{2}}\qquad(1)
```

| 符號 | 意義 | 單位 |
|---|---|---|
| $A$ | 頻率因子 | 依反應級數而定（一階為 1/s） |
| $E$ | 活化能 | J/mol |
| $R$ | 氣體常數 8.314 | $`\mathrm{J/(mol\,K)}`$ |
| $T$ | 絕對溫度 | K |

### 2.2 Semenov 熱爆炸理論

反應器視為溫度均勻（集總）的系統。產熱速率 $Q_g$ 與移熱速率 $Q_r$ 為：

```math
Q_g(T)=(-\Delta H)\,V\,k(T)\,C^{n},\qquad Q_r(T)=UA\,(T-T_c)\qquad(2)
```

| 符號 | 意義 | 單位 |
|---|---|---|
| $-\Delta H$ | 反應熱（放熱為正值） | J/mol |
| $V$ | 反應體積 | $\mathrm{m^3}$ |
| $C$, $n$ | 反應物濃度、反應級數 | $\mathrm{mol/m^3}$、– |
| $U$, $A$ | 總熱傳係數、熱傳面積 | $`\mathrm{W/(m^2\,K)}`$、 $`\mathrm{m^2}`$ |
| $T_c$ | 冷卻介質溫度 | K |
| $T_{\mathrm{cr}}$ | 臨界（相切）時的反應器溫度 | K |
| $T_{c,\mathrm{crit}}$ | 臨界冷卻溫度： $`T_c`$ 高於此值就沒有低溫穩態 | K |

穩態點滿足 $Q_g=Q_r$。 $`Q_r`$ 直線與 $Q_g$ 曲線**相切**時是臨界狀態，此時兩個條件同時成立：

```math
Q_g(T_{\mathrm{cr}})=UA\,(T_{\mathrm{cr}}-T_c),\qquad \left.\frac{dQ_g}{dT}\right|_{T_{\mathrm{cr}}}=Q_g\,\frac{E}{RT_{\mathrm{cr}}^{2}}=UA\qquad(3)
```

兩式相除得到 $T_{\mathrm{cr}}-T_c = RT_{\mathrm{cr}}^2/E$，這是 $T_{\mathrm{cr}}$ 的二次方程式，取物理上合理的根：

```math
T_{\mathrm{cr}}=\frac{E}{2R}\left(1-\sqrt{1-\frac{4RT_c}{E}}\right)\;\approx\;T_c+\frac{RT_c^{2}}{E}\qquad(4)
```

定義 Semenov 數 $\psi$。在 Frank-Kamenetskii 近似下，臨界值為 $\psi_{\mathrm{cr}}=1/e\approx0.368$：

```math
\psi=\frac{(-\Delta H)\,V\,k(T_c)\,C^{n}\,E}{UA\,R\,T_c^{2}},\qquad \psi<\psi_{\mathrm{cr}}\ \Rightarrow\ \text{存在穩定的低溫穩態}\qquad(5)
```

### 2.3 批次反應器的質量與能量平衡

```math
\frac{dC}{dt}=-k(T)\,C^{n},\qquad
\rho c_p\,\frac{dT}{dt}=(-\Delta H)\,k(T)\,C^{n}-\frac{UA}{V}\,(T-T_c)\qquad(6)
```

| 符號 | 意義 | 單位 |
|---|---|---|
| $t$ | 時間 | s |
| $C$, $C_0$ | 反應物濃度、初始濃度 | $\mathrm{mol/m^3}$ |
| $T_0$ | 起始溫度（安全邊界掃描時令 $T_0=T_c$） | K |
| $\rho c_p$ | 單位體積熱容量 | $`\mathrm{J/(m^3\,K)}`$ |
| $UA/V$ | 單位體積的熱傳能力 | $`\mathrm{W/(m^3\,K)}`$ |
| $X$ | 轉化率 $1-C/C_0$ | – |

完全絕熱（ $`UA=0`$）且反應完全時的溫升為：

```math
\Delta T_{\mathrm{ad}}=\frac{(-\Delta H)\,C_0}{\rho c_p}\qquad(7)
```

這組 ODE 以 `scipy.integrate.solve_ivp` 求解，預設使用隱式 Radau 法並提供解析 Jacobian（ $`\mathbf y=[C,\,T]^{\mathsf T}`$）：

```math
\mathbf J=\frac{\partial \dot{\mathbf y}}{\partial \mathbf y}=\begin{bmatrix}-\,n k C^{n-1} & -\,\dfrac{dk}{dT}C^{n}\\[2mm]
\dfrac{(-\Delta H)\,n k C^{n-1}}{\rho c_p} & \dfrac{(-\Delta H)\dfrac{dk}{dT}C^{n}-UA/V}{\rho c_p}\end{bmatrix}\qquad(8)
```

### 2.4 Stoessel 危險度分級與 $\mathrm{TMR}_{\mathrm{ad}}$

**$\mathrm{MTSR}$**（Maximum Temperature of the Synthesis Reaction）指冷卻失效時，累積的未反應物全部反應後可達的最高溫度：

```math
\mathrm{MTSR}=T_p+X_{\mathrm{ac}}\,\Delta T_{\mathrm{ad}}\qquad(\text{批次反應 }X_{\mathrm{ac}}=1)\qquad(9)
```

**$\mathrm{TMR}_{\mathrm{ad}}$**（Time to Maximum Rate under adiabatic conditions）採零階近似：

```math
\mathrm{TMR}_{\mathrm{ad}}(T_0)=\frac{R\,T_0^{2}}{E\,\left(\dfrac{dT}{dt}\right)_{T_0}},\qquad
\left(\frac{dT}{dt}\right)_{T}=\left(\frac{dT}{dt}\right)_{T_{\mathrm{ref}}}\exp\!\left[-\frac{E}{R}\left(\frac1T-\frac1{T_{\mathrm{ref}}}\right)\right]\qquad(10)
```

**$T_{D24}$** 是使 $\mathrm{TMR}_{\mathrm{ad}}=24$ h 的溫度。取對數讓函數在搜尋區間內變化平緩，再以 `brentq` 求根：

$$
f(T)=\ln\mathrm{TMR}_{\mathrm{ad}}(T)-\ln(24\ \mathrm h)=0\ \Rightarrow\ T=T_{D24}\qquad(11)
$$

**$\mathrm{MTT}$**（Maximum Temperature for Technical reasons）為技術上的溫度上限，例如溶劑在設計壓力下的沸點。

| 符號 | 意義 | 單位 |
|---|---|---|
| $T_p$ | 製程（操作）溫度 | K |
| $X_{\mathrm{ac}}$ | 冷卻失效當下未反應物的累積度（0–1） | – |
| $E$ | 分解反應的活化能（ $`\mathrm{TMR}_{\mathrm{ad}}`$、 $`T_{D24}`$ 用） | J/mol |
| $(dT/dt)_T$ | 溫度 $T$ 時的絕熱自熱速率，可由 DSC／ARC 篩選試驗量得 | K/min 或 K/h |
| $T_{\mathrm{ref}}$ | 量到自熱速率的參考溫度 | K |
| $\mathrm{TMR}_{\mathrm{ad}}(T_0)$ | 從 $T_0$ 開始，絕熱下到達最大反應速率所需時間 | min 或 h |

製程溫度 $T_p$ 進入式 (9)。程式按下列三個溫度的順序分級，等於門檻時算作已達。這項篩選不包含事故機率或防護設備效能。

| 等級 | 程式判定條件 | 解讀 |
|---|---|---|
| 1 | $\mathrm{MTSR}<\mathrm{MTT}<T_{D24}$ | 兩項基準皆未達，技術上限較低 |
| 2 | $\mathrm{MTSR}<T_{D24}\le\mathrm{MTT}$ | 兩項基準皆未達，分解指標較低或相等 |
| 3 | $\mathrm{MTT}\le\mathrm{MTSR}<T_{D24}$ | 只達到技術上限 |
| 4 | $\mathrm{MTT}<T_{D24}\le\mathrm{MTSR}$ | 兩項皆已達，技術上限較低 |
| 5 | $T_{D24}\le\min(\mathrm{MTT},\mathrm{MTSR})$ | 已達分解指標，且該指標不高於技術上限 |

$\mathrm{MTT}$ 以 Antoine 式由壓力反算沸點：

```math
\log_{10}\!\left(\frac{P}{\text{bar}}\right)=A-\frac{B}{T+C}\ \Rightarrow\ T_b=\frac{B}{A-\log_{10}P}-C\qquad(12)
```

diglyme 的常數見 [NIST Chemistry WebBook](https://webbook.nist.gov/cgi/cbook.cgi?ID=C111966&Mask=4#Thermo-Phase)， $`A=4.87223`$、 $`B=1922.137`$、 $`C=-38.063`$，適用範圍 286–433 K。

### 2.5 Morbidelli–Varma 廣義參數敏感度準則

對參數 $\varphi$（本程式取冷卻溫度 $T_c$）定義正規化敏感度：

```math
s(T_{\max};\varphi)=\frac{\varphi}{T_{\max}}\,\frac{\partial T_{\max}}{\partial \varphi},\qquad T_{\max}(\varphi)=\max_{t}\,T(t;\varphi)\qquad(13)
```

$T_{\max}$ 是式 (6) 在參數 $\varphi$ 下整段模擬的最高溫度。程式對每個 $C_0$ 重算 $T_{\max}(T_c)$，再以 `numpy.gradient` 算出式 (26) 的差分。連接各列內部敏感度峰值的位置 $T_c^*$，得到操作邊界圖的紅線。若最大值在掃描端點，或整列幾乎平坦，就保留缺口。這條線標出結果對設定最敏感的位置，無法保證任一側的操作安全。

### 2.6 T2 事故模型（Fogler 5e Example 13-6）

反應式、動力學參數、排放關係與停止條件以 Fogler 第 5 版 [Living Example Problem 13-6](#模型與理論) 為基準。事故建模背景見 [Willey、Fogler 與 Cutlip（2011）](https://api.crossref.org/works/10.1002/prs.10431)。下列平衡式沿用教材的變數與單位，分段恢復冷卻、記錄破裂片狀態及搜尋恢復界線則由本專題加入。

| 反應 | 化學式 | 速率式 (14) |
|---|---|---|
| 1. metalation | $`\mathrm{A\,(MCP) + B\,(Na) \rightarrow C + \tfrac{1}{2}\,D\,(H_2)}`$ | $-r_{1A}=k_{1A}C_AC_B$， $`k_{1A}=4\times10^{14}e^{-128000/RT}`$ $`\mathrm{dm^3/(mol\,h)}`$ |
| 2. diglyme 分解 | $`\mathrm{S \rightarrow 3\,D} + \cdots`$ | $-r_{2S}=k_{2S}C_S$， $`k_{2S}=10^{84}e^{-800000/RT}`$ 1/h |

質量平衡：

$$
\frac{dC_A}{dt}=\frac{dC_B}{dt}=r_{1A},\qquad \frac{dC_S}{dt}=r_{2S}\qquad(15)
$$

頂部氣相體積 $V_H$ = 5000 $\mathrm{dm^3}$。式 (16) 沿用教材近似，只計入氣體莫耳數變化造成的壓力變化。若對定容理想氣體式完整微分，還會有 $`(P/T)\,dT/dt`$ 項。此處為了比對原模型而保持原式。

$$
\frac{dP}{dt}=\left(F_D-F_{\mathrm{vent}}\right)\frac{RT}{V_H},\qquad F_D=\left(-\tfrac12 r_{1A}-3r_{2S}\right)V_0\qquad(16)
$$

排放流率：

```math
F_{\mathrm{vent}}=\begin{cases}F_D, & \text{破裂片未開且 } F_D<11400\ \text{mol/h（壓力控制閥可維持定壓）}
\\(P-1)\,C_{v1}, & \text{破裂片未開且 } F_D\ge11400
\\(P-1)\,(C_{v1}+C_{v2}), & \text{破裂片已破}\end{cases}\qquad(17)
```

能量平衡：

```math
\frac{dT}{dt}=\frac{V_0\left[r_{1A}\,\Delta H_{1}+r_{2S}\,\Delta H_{2}\right]-UA\,(T-T_a)}{\sum N_iC_{p,i}}\qquad(18)
```

| 符號 | 意義 | 數值／單位 |
|---|---|---|
| $C_A$, $C_B$, $C_S$ | MCP、Na、diglyme（溶劑）濃度；起始 4.3、5.1、3.0 | $\mathrm{mol/dm^3}$ |
| $r_{1A}$, $r_{2S}$ | 反應 1（以 A 計）、反應 2（以 S 計）的生成速率，消耗時為負 | $`\mathrm{mol/(dm^3\,h)}`$ |
| $t$ | 自冷卻失效起算的時間； $`t=0`$ 時 $T_0$ = 422 K、 $`P_0`$ = 4.4 atm | h |
| $P$ | 反應器頂部氣相壓力（絕對壓力） | atm |
| $V_0$, $V_H$ | 液相體積 4000、頂部氣相空間 5000 | $\mathrm{dm^3}$ |
| $F_D$, $F_{\mathrm{vent}}$ | 氣體（ $`\mathrm{H_2}`$ 與分解氣體）生成流率、排放流率 | mol/h |
| $C_{v1}$, $C_{v2}$ | 1 吋排放管 3360、4 吋破裂片管線 53600 | $`\mathrm{mol/(atm\,h)}`$ |
| $\Delta H_1$, $\Delta H_2$ | 反應熱 −45.4、−320 | kJ/mol |
| $\sum N_iC_{p,i}$ | 整批反應物料的總熱容量 $1.26\times10^{7}$ | J/K |
| $UA$, $T_a$ | 冷卻能力（冷卻失效時為 0）、冷卻水溫度 373.15 | $`\mathrm{J/(h\,K)}`$、K |
| $R$ | 式 (14) 速率常數用 8.31 $`\mathrm{J/(mol\,K)}`$，式 (16) 壓力變化用 0.082 $`\mathrm{atm\,dm^3/(mol\,K)}`$ | – |

教材採 28.2 atm 的破裂片設定。介面以 $P_{\mathrm{abs}}=1+P_{\mathrm{psig}}/14.696$ 換算，400 psig 約為 28.218 atm。破裂片開啟後持續洩壓。容器達到 $P\ge45$ atm 或 $T\ge600$ K 時停止模擬。470 K 只供標記升溫進程。

由此模型可推得兩個安全指標：

- **Metalation 的 $\mathrm{MTSR}$**： $`\Delta T_{\mathrm{ad},1}=(-\Delta H_1)\,C_{A0}V_0/\sum N_iC_p`$。
- **diglyme 分解的 $T_{D24}$**：分解的絕熱自熱速率為 $`(dT/dt)_2=(-\Delta H_2)k_{2S}C_{S0}V_0/\sum N_iC_p`$，代入 §2.4 的 $\mathrm{TMR}_{\mathrm{ad}}$ 式求解。

**平台附近的熱平衡估算**　第一反應接近完成時，取平台溫度 $T_p^{*}$，忽略殘餘第一反應的放熱，並假設溶劑濃度仍近似初始值。以第二反應放熱率 $Q_{g2}$ 和移熱率相等估計臨界冷卻能力。

```math
UA_{\mathrm{crit}}\approx\frac{(-\Delta H_2)\,k_{2S}(T_p^{*})\,C_{S0}V_0}{T_p^{*}-T_a}\qquad(19)
```

### 2.7 半批次反應器與反應物累積（Stoessel）

工業上常把放熱反應改為半批次操作：反應物 A 先放在槽內，B 以體積流率 $q$ 慢慢加入，藉由進料速度控制放熱速率。反應 $\mathrm{A + B \rightarrow P}$，速率 $`r=k(T)\,C_AC_B`$。以莫耳數 $n_i$ 與液量 $V$ 寫出平衡式（ $`0\le t<t_{\mathrm{feed}}`$ 時 $q=V_{\mathrm{feed}}/t_{\mathrm{feed}}$，之後 $q=0$）：

$$
\frac{dn_A}{dt}=-rV,\qquad \frac{dn_B}{dt}=qC_{B,f}-rV,\qquad \frac{dV}{dt}=q\qquad(20)
$$

```math
\rho c_p V\frac{dT}{dt}=q\,\rho c_p\,(T_f-T)+(-\Delta H)\,rV-\frac{UA}{V}\,V\,(T-T_c)\qquad(21)
```

| 符號 | 意義 | 單位 |
|---|---|---|
| $n_A$, $n_B$ | 槽內 A、B 的莫耳數 | mol |
| $q$, $t_{\mathrm{feed}}$ | 進料體積流率、進料時間 | $\mathrm{m^3/s}$、s |
| $C_{B,f}$, $T_f$ | 進料中 B 的濃度、進料溫度 | $\mathrm{mol/m^3}$、K |
| $UA/V$ | 單位液量的熱傳能力（夾套面積隨液量增加） | $`\mathrm{W/(m^3\,K)}`$ |

若在時間 $t$ 冷卻失效並同時停止進料，槽內已累積、尚未反應的限量反應物 $\min(n_A,n_B)$ 會全部絕熱反應。因此 §2.4 的 $\mathrm{MTSR}$ 推廣為隨時間變化的量：

```math
X_{\mathrm{ac}}(t)=\frac{\min(n_A,n_B)}{n_{\mathrm{lim}}},\qquad
\mathrm{MTSR}(t)=T(t)+\frac{(-\Delta H)\,\min(n_A,n_B)}{\rho c_p\,V(t)}\qquad(22)
```

其中 $`n_{\mathrm{lim}}=\min(n_{A0},\,C_{B,f}V_{\mathrm{feed}})`$ 為整批的限量反應物量， $`V_{\mathrm{feed}}`$ 為進料總體積。

兩個解析極限可用來檢驗程式：

- 進料極快：B 尚未反應就全部加入， $`X_{\mathrm{ac}}\to1`$， $`\mathrm{MTSR}\to T_{\mathrm{mix}}+\Delta T_{\mathrm{ad}}`$，等同批次操作。 $`T_{\mathrm{mix}}`$ 為冷進料與槽內液體的混合溫度。
- 反應極快：B 一進來就被消耗， $`X_{\mathrm{ac}}\to0`$， $`\mathrm{MTSR}\to T`$。

**最大安全進料速率**：在整個操作期間要求 $\max_t \mathrm{MTSR}(t)\le T_{\mathrm{limit}}$，其中 $T_{\mathrm{limit}}=\min(\mathrm{MTT},T_{D24})$。搜尋容許峰值等於上限，Stoessel 1–2 級則要求嚴格低於上限。把最大 $\mathrm{MTSR}$ 看成進料時間的函數，求它與上限的交點：

```math
g(t_{\mathrm{feed}})=\max_{t}\,\mathrm{MTSR}(t;\,t_{\mathrm{feed}})-T_{\mathrm{limit}}=0\ \Rightarrow\ t_{\mathrm{feed},\min},\qquad q_{\max}=\frac{V_{\mathrm{feed}}}{t_{\mathrm{feed},\min}}\qquad(23)
```

程式在 1 分鐘至 48 小時之間取 25 個對數等距點，從最短時間起找出第一個符合上限的點。如果前一點超限，便在這兩點之間以 `brentq` 求出 $g=0$ 的進料時間估計值 $t_{\mathrm{feed},\min}$。之所以先掃描，是因為溫度過低時累積反而增加， $`\max\mathrm{MTSR}`$ 不保證隨進料時間單調遞減。若最短取樣已符合限制，只能回報搜尋下限。若樣本全部超限，也不能排除兩點之間有較窄的可行區間。

### 2.8 數值方法

以上模型多數沒有解析解，程式用以下五種數值方法求解，各自對應第 5.1 節的函數。

**(a) 常微分方程式初值問題**：式 (6)、(15)–(18)、(20)–(21) 都寫成 $\dot{\mathbf y}=\mathbf f(t,\mathbf y)$，以 `solve_ivp` 積分。積分器以狀態分量的誤差尺度調整步長

$$
w_i= \mathrm{atol}_i+\mathrm{rtol}\cdot|y_i|\qquad(24)
$$

其中 $w_i$ 用來縮放第 $i$ 個狀態變數 $y_i$ 的局部誤差估計。整段軌跡的誤差仍需另外檢查。 $`\mathrm{atol}_i`$、 $`\mathrm{rtol}`$ 是絕對與相對容許誤差。

隱式法（Radau）每一步要解非線性方程組，批次反應器提供式 (8) 的解析 Jacobian，T2 與半批次使用數值近似。

**(b) 事件偵測**：破裂片破裂、反應器破裂、溫度到 470 K 都寫成事件函數 $g(t,\mathbf y)=0$，例如破裂片為 $g=P-P_{\mathrm{set}}$。積分器在 $g$ 變號的步內，以 dense output 內插求根，直接定位事件時間 $`t^{*}`$；破裂片事件後以新的排放條件從 $`\mathbf y(t^{*})`$ 重新積分。

**(c) 求根與二分法**　切點 (3)、 $`T_{D24}`$ (11) 和進料交點 (23) 都以 `brentq` 解單變數方程式。T2 則用指定觀察期內是否觸發容器停止條件做二分搜尋。令 $F(x)$ 為已完成試算的事件判定， $`x`$ 可以是恢復時刻或冷卻能力。假設搜尋區間內判定只切換一次，且兩端結果不同。

$$
F(x_{\mathrm{lo}})\ne F(x_{\mathrm{hi}}),\qquad x_{\mathrm{mid}}=\tfrac12(x_{\mathrm{lo}}+x_{\mathrm{hi}})\qquad(25)
$$

每輪用中點替換與它判定相同的端點，直到 $x_{\mathrm{hi}}-x_{\mathrm{lo}}\le\varepsilon$。 $`\varepsilon`$ 與搜尋變數同單位。搜尋恢復時刻時，兩端結果相同就回報缺少哪一側的界線。積分失敗時停止搜尋，以免把數值錯誤誤判為事故事件。

**(d) 有限差分**　式 (13) 的導數以 `numpy.gradient` 計算。式 (26) 適用於等間距網格的內部點，端點使用單側差分。

$$
\left.\frac{\partial T_{\max}}{\partial\varphi}\right|_{j}\approx\frac{T_{\max,j+1}-T_{\max,j-1}}{\varphi_{j+1}-\varphi_{j-1}}\qquad(26)
$$

**(e) 穩態點搜尋**　預設在 $`[T_c,\,T_c+400\ \text{K}]`$ 取 4,000 點計算 $h(T)=Q_g-Q_r$，另插入臨界切點以免漏掉不變號的重根。介面上限取臨界冷卻溫度加 120 K。在每個變號區間用 `brentq` 求根，再比較兩條曲線的斜率判斷穩定性。

```math
h(T_j)\,h(T_{j+1})<0\ \Rightarrow\ \text{區間 }[T_j,T_{j+1}]\text{ 內至少有一個 }Q_g=Q_r\text{ 的根}\qquad(27)
```

### 2.9 單次槽溫讀值與恢復界線

只在**初始條件固定、全程失冷、溫度嚴格遞增**的基準曲線上做反推。讀值為 $\theta$ K，已知絕對誤差不超過 $\delta$ K。取最後一個不高於 $\theta-\delta$ 的樣本時刻 $t_a$ 與第一個不低於 $\theta+\delta$ 的樣本時刻 $t_b$。令 $L$ 為二分搜尋最後一個未觸發的恢復時刻， $`H`$ 為最早觸發的恢復時刻。上述時間以小時計。

```math
t_{\mathrm{obs}}\in[t_a,t_b],\qquad
\Delta t_{\mathrm{min}}\in[60(L-t_b),\;60(H-t_a)]\qquad(28)
```

$\Delta t_{\mathrm{min}}$ 表示距模型恢復界線的分鐘數。區間含零代表資料不足以判定界線在哪一側。讀值含誤差超出曲線、曲線不單調、或搜尋只找到單側結果時，程式停止反推。取樣寬度與搜尋寬度都包含在區間內。物性偏差、感測器延遲及未知冷卻歷程未納入。

---

## 3. 安裝與使用方式

### 3.1 執行環境

實測環境為 Windows、CPython 3.13 和 Chrome。套件範圍見 [requirements.txt](requirements.txt)。[constraints-tested.txt](constraints-tested.txt) 固定本次實測的 NumPy、SciPy、Matplotlib、Dash、Dash Mantine Components、Plotly、Werkzeug、pytest 版本。其他作業系統尚未實測。

### 3.2 安裝

可從本頁的 **Code → Download ZIP** 下載並解壓縮，或用下面的 Git 指令取得程式。接著進入含有 `app.py` 的專案根目錄。

```bash
git clone https://github.com/ahoooooooo/reactor-runaway-safety.git
cd reactor-runaway-safety
```

**Windows PowerShell** 可直接呼叫虛擬環境內的 Python，無須變更執行原則。

```powershell
py -3.13 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt -c constraints-tested.txt
.\.venv\Scripts\python.exe -m pip check
.\.venv\Scripts\python.exe app.py
```

**macOS 或 Linux**

```bash
python3.13 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt -c constraints-tested.txt
python app.py
```

### 3.3 使用

保持終端機開啟，複製 `ReactorLab` 後方顯示的完整網址。預設為 `http://127.0.0.1:8050/t2`。若 8050 已被占用，程式會自動選用另一個本機連接埠。請以本次啟動顯示的網址為準，避免開到仍在執行的舊版。

進入 T2 事故重建後按「情境比較」，再按「比較三種情境並搜尋界線」。預設條件下應看到三列結果，第一列的停止時刻約 3.634 h。根路徑 `/` 預設進入 Semenov 分析。

Windows 後續可雙擊 [Start-Reactor.cmd](Start-Reactor.cmd) 啟動。按 Ctrl+C 停止服務。下表的 `python` 指虛擬環境內的直譯器，Windows 可用 `.\.venv\Scripts\python.exe`。測試可在另一個終端機從同一目錄執行。

| 目的 | 指令 |
|---|---|
| 啟動本機介面，開啟終端機顯示的網址 | `python app.py` |
| 執行 83 項測試（含介面測試，約 1 分鐘） | `python -m pytest -q` |
| 重算四組實驗，四項 `PASS` 後更新 [verification.json](docs/verification.json) | `python scripts/verify_project.py` |
| 重新產生靜態科學圖（介面截圖另取）與 `docs/results.json`（耗時依硬體而異，需 xelatex 與 pdftocairo／ghostscript 才會得到與 README 相同的 LaTeX 排版，沒有時自動退回 matplotlib mathtext 近似排版） | `python scripts/make_figures.py` |
| 只重算某一部分（例如半批次） | `python scripts/make_figures.py semibatch` |

**操作方式**

1. 從頂部選擇分析頁面。窄螢幕可從選單開啟頁面，再用「參數」修改設定。
2. 單次試算會隨參數更新。掃描、搜尋與情境比較需按相應按鈕，修改比較條件後請重新執行。
3. 「④ 安全操作邊界」需按下「計算安全邊界」按鈕， $`46\times6`$ 個格點約需 20 秒。
4. 「⑤ T2 事故重建」可設定冷卻 $UA$，輸入 0 代表冷卻失效。也可設定破裂片壓力，以及冷卻在第幾小時恢復、恢復後的 $UA$。
5. 「⑥ 半批次安全進料」拖動進料時間即可看到 $\mathrm{MTSR}$ 與累積度的變化。「計算最大安全進料速率」的耗時約為 5–10 秒。

**從 Python 呼叫模型**　以下使用教材預設的 28.2 atm 破裂片設定。要重現互動範例的 400 psig，請用下方[恢復瞬間的熱平衡](#恢復瞬間的熱平衡)範例。

```python
from runaway import t2
res = t2.simulate_t2(t2.T2Params(UA=0.0))
print(res.t_rupture, res.T.max())      # 3.634 h, 538.8 K
print(t2.critical_UA(t2.T2Params()))   # ≈ 9.46e4 J/(h·K)

from runaway.demo import DEMO_SEMIBATCH
from runaway.semibatch import max_safe_feed_rate
fs = max_safe_feed_rate(DEMO_SEMIBATCH, T_limit=373.15)
print(fs.t_feed_min_h, fs.q_max_m3_per_h)  # 約 1.133825 h, 0.881970 m³/h
```

---

## 4. 執行成果展示

下面先重現兩組控制變因實驗，再說明六頁介面和延伸分析。[verification.json](docs/verification.json) 保留四組驗算、每次二分試算的終點、切換熱平衡和進料代回結果。[results.json](docs/results.json) 保留靜態圖使用的參數與數值。兩者各自有重算指令，見[使用方式](#33-使用)。

### 兩組控制變因實驗

使用各頁預設值。若先前改過參數，可按右上角「重設」，再依下列步驟操作。

#### 恢復時機

開啟 T2 事故重建 `/t2`，按「情境比較」→「比較三種情境並搜尋界線」。比較區固定初始 UA 為 0 和三個冷卻情境。保留恢復後 UA = 1,000,000 J/(h·K)、破裂片設定 400 psig。單次試算最多跑 4 h，這裡的三組比較各自觀察至 24 h 或容器停止事件。

| 恢復時刻 | 最高槽溫 (K) | 最高絕對壓力 (atm) | 24 h 觀察結果 |
|---|---:|---:|---|
| 不恢復 | 538.79 | 45.00 | 3.63365 h 達到壓力上限 |
| 2 h | 484.25 | 4.40 | 未達停止條件 |
| 3.5 h | 538.72 | 45.00 | 3.68454 h 達到壓力上限 |

切到「3–4 h」可見兩次到達壓力上限的時刻相差約 3.05 分鐘。延至 3.5 h 恢復只延緩了升壓。切到「全程 24 h」可觀察第 2 小時恢復後的降溫。

#### 恢復瞬間的熱平衡

展開比較表下方的「恢復瞬間的升降溫速率」即可檢查兩次切換。由式 (18)，冷卻恢復後的瞬間溫度變化率等於淨產熱率除以整批熱容量 12.6 MJ/K。切換當下，三個濃度、壓力與溫度都連續，改變的是移熱率。

| 恢復時刻 | 槽溫 (K) | 產熱 (MJ/h) | 移熱 (MJ/h) | 恢復後瞬間的溫度變化率 |
|---|---:|---:|---:|---:|
| 2 h | 484.25 | 32.6 | 111.1 | −6.23 K/h |
| 3.5 h | 490.76 | 240.4 | 117.6 | +9.74 K/h |

兩次槽溫只差約 6.5 K，第二反應的產熱率卻對溫度非常敏感。較晚恢復的那一組即使開始移熱，淨產熱率仍為正。這個符號說明當下的升降方向，後續有沒有觸發事件仍要積分到觀察期結束。

![T2 恢復時的瞬間熱平衡。2 h 恢復時移熱較多，3.5 h 恢復時產熱較多](docs/figures/app_t2_balance.png)

例如 3.5 h 這列，(240.38 − 117.61) ÷ 12.6 ≈ +9.74 K/h。直接拿圖上跨過切換點的兩個樣本估斜率，會混進切換前的狀態。

<details>
<summary>用 Python 重算兩列的產熱、移熱和溫度變化率</summary>

[程式中的 `heat_rates()`](runaway/t2.py) 以 J/h 回傳兩項熱流率。分段積分保留恢復時刻，取該點就能讀到切換後的移熱率。

```python
from runaway import t2

p = t2.T2Params(P_set=t2.psig_to_atm_abs(400), UA_restore=1e6)
for h in (2.0, 3.5):
    r = t2.simulate_t2(p.with_(t_restore=h), t_end=24, max_step=0.05)
    i = r.t.searchsorted(h)
    assert not r.diverged and i < len(r.t) and r.t[i] == h
    gen, rem = r.heat_rates()
    slope = (gen[i] - rem[i]) / p.sum_NCp
    print(f"{h:g} h  {gen[i]/1e6:.1f}  {rem[i]/1e6:.1f}  {slope:+.2f} K/h")
```

</details>

#### 搜尋恢復界線

展開「查看二分搜尋過程」，按「下載二分試算 CSV」取得 `T2-search.csv`。在延後恢復不會改善判定的假設下，先試 0 h 和 4 h，再試 12 個中點。第 13、14 次將界線縮到約 3.52 秒寬。這個寬度只說明搜尋解析度。

- **第 2 次**要求第 4 h 恢復，但模型在約 3.634 h 就因壓力停止，這次沒有發生切換。
- **第 13 次**在 3.361328125 h 恢復，到第 **5.013 h** 才達停止條件。只看前 4 h 會漏判。
- **第 14 次**早約 3.52 秒恢復，觀察到第 24 h 都未觸發。試算先後與要求恢復時間的大小順序不同。

<details>
<summary>查看預設條件下 14 次試算的實際畫面</summary>

![搜尋明細的要求恢復時刻、實際終點與停止原因](docs/figures/app_t2_trials.png)

</details>

再把「恢復後的冷卻能力」改為 2,000,000 J/(h·K)，重新按比較按鈕。固定其餘條件，會得到下列兩個區間。

| 恢復後 UA（J/(h·K)） | 最晚一個未觸發的試算 (h) | 最早一個觸發的試算 (h) | 在 3.5 h 恢復時的停止時刻 (h) |
|---:|---:|---:|---:|
| 1,000,000 | 3.3603515625 | 3.361328125 | 3.685 |
| 2,000,000 | 3.498046875 | 3.4990234375 | 4.093 |

比較兩個區間的中點，恢復界線延後約 **8.3 分鐘**。即使 UA 加倍，這組模型在 3.5 h 恢復仍會觸發停止條件。兩列均可用 [`restore_window`](runaway/t2.py) 重算。若立即恢復仍觸發，或到搜尋上限仍未觸發，程式會說明哪個端點不存在。

#### 從槽溫反推剩餘時間

把恢復後 UA 改回 **1,000,000 J/(h·K)** 並重新比較。在「量測槽溫」依序輸入下表三個數值，「讀值誤差」固定為 0.10 K。式 (28) 算出距恢復界線的時間區間，顯示時向外取整。

| 槽溫（各 ±0.10 K） | 可能已失冷的時間 (h) | 距恢復界線 (min) | 解讀 |
|---|---:|---:|---|
| 484.00 K | 1.8799 至 1.9500 | +84.62 至 +88.89 | 區間在界線前 |
| 488.94 K | 3.3449 至 3.3750 | −0.88 至 +0.99 | 可能落在任一側 |
| 490.00 K | 3.4449 至 3.4650 | −6.28 至 −5.01 | 區間在界線後 |

例如 490 K 時，失冷基準尚未達到 45 atm，恢復界線卻已經過去。這解釋了為何只看「離破裂還有幾分鐘」會高估模型中恢復冷卻的時間。若不知道起始狀態或中途曾改變冷卻，單一溫度不足以還原歷程。

![T2 三條曲線與搜尋界線](docs/figures/app_overview.png)

#### 同量進料比較

開啟 ⑥ 半批次安全進料 `/semibatch`，按「情境比較」→「比較兩種進料策略」。兩組都加入 1 m³，觀察 4 h。將 2 h 縮為 0.5 h，流率變成四倍，最大累積度由 20.9% 升至 28.2%，最高 MTSR 由 365.4 K 升至 407.7 K，分級由 1 變為 4。兩者的峰值未必發生在同一時刻。可用「最大累積」和「最高 MTSR」分別定位，再看槽溫和累積度。

![半批次同量進料對照](docs/figures/app_dosing.png)

#### 進料時間的取整

在半批次頁按「計算最大安全進料速率」。固定進料體積 1 m³，取設備或製程溫度上限 MTT = 373.15 K 與分解指標 $T_{D24}=400$ K 兩者中較低的溫度為上限。程式得到交點約 **1.133825 h**，流率約 0.881970 m³/h。

**我會選 1.15 h。** 交點取到小數第二位是 1.13 h，方向卻是縮短時間。固定總量下，進料就會更快。畫面上的滑桿每格 0.05 h，交點往上第一格是 1.15 h。程式把兩個時間各自代回式 (20)–(22) 檢查。1.13 h 和 1.15 h 相差 72 秒。

| 時間 | 怎麼取得 | 流率 (m³/h) | 最大 MTSR (K) | 上限減去峰值 (K) | 判定 |
|---|---|---:|---:|---:|---|
| 1.13 h | 把交點四捨五入，程式自動代回 | 0.884956 | 373.242 | −0.092 | 超限，Class 3 |
| 1.15 h | 滑桿可選，另跑一次模擬 | 0.869565 | 372.772 | +0.378 | 未超限，Class 1 |

按「下載代回 CSV」可取得 `feed-checks.csv`，每列包含原始參數、流率、峰值和距上限的差。正值代表低於上限，程式用未取整的峰值判定。

滑桿無法直接設定 1.13 h 或 1.14 h。兩次試算只支持表中的兩個結果，無法保證所有更長的進料時間都符合限制。0.378 K 也不能當作實廠的安全裕度。

![半批次頁同時顯示兩筆代回、峰值距離及進料時間對最大 MTSR 的曲線](docs/figures/app_feed_checks.png)

<details>
<summary>用 Python 重現交點兩側的試算</summary>

以下採用 [驗證程式的進料案例](scripts/verify_project.py)，兩組都從起點觀察 4 h。函數輸入用秒，輸出依序為進料時間、最大 MTSR 及距上限的差值。

```python
from runaway.demo import DEMO_SEMIBATCH as reactor
from runaway.semibatch import simulate_semibatch

for h in (1.13, 1.15):
    r = simulate_semibatch(reactor, h*3600, t_post=(4-h)*3600,
                           n_eval=1600, rtol=1e-9)
    print(f"{h:.2f} h  {r.MTSR_max:.3f} K  {373.15 - r.MTSR_max:+.3f} K")
```

</details>

單次試算與流率搜尋使用預設反應期，進料結束後再模擬至少 2 h，或延續一段與進料等長的時間，取兩者中較長者。上方驗算固定總觀察時間為 4 h。這組設定下，1.15 h 兩種算法的峰值取至小數第三位相同。

**剛好等於上限時怎麼判讀？** 進料搜尋把「峰值不超過上限」視為符合條件。Stoessel 分級記錄是否已達門檻。以這組 MTT = 373.15 K、TD24 = 400 K 為例，若峰值剛好等於 373.15 K，兩者會同時得到「未超限」及「已達 MTT，第 3 級」。此時距上限為零。顯示到小數第二位相同，也不代表原始數值恰好相等。

**匯出曲線**　兩個實驗都能按「下載曲線 CSV」。`T2.csv` 內含槽溫與壓力，`feed.csv` 內含累積度及 MTSR。兩檔都有情境、時間與條件欄。跨情境時請依時間欄對齊，避免直接比較相同行號。容器達停止條件後不再外推。 `feed.csv` 的條件欄另列起始液量、進料體積、兩種濃度、三個溫度、動力學、反應熱、體積熱容、冷卻能力及兩項限制。

**改參數後要重新計算。** 安全操作邊界與進料上限都需要按鈕啟動。試著在進料搜尋期間把 MTT 從 373.15 改為 370 K。先前的 372.772 K 已不符合新上限，舊表格與下載連結會一起失效。變更後請再按計算。

### 4.1 互動介面

從頂部切換分析模型，在左欄調整參數。展開「模型原理與假設」查閱方程式，或按「專注模式」把圖表放大。右上角有操作說明。安全操作邊界頁先預覽掃描點，計算後以熱圖表示最高溫升。若敏感度峰值落在取樣端點，請擴大範圍。

時間快選、曲線和比較圖的範圍都可用左右鍵、Home 或 End 切換。改動滑桿會同步更新快選。時間游標上的左右鍵按時間移動，按住 Shift 再用左右鍵可以逐個積分點檢查。

**讀取 T2 與半批次的模擬過程**

1. 選擇時間快選，或拖曳參數滑桿。上方數值呈現整次試算的結果，設備旁的讀值則對應目前時間。冷卻與進料狀態依設定切換，設備剖面、液位和指針是示意圖。
2. 按播放、點擊曲線、拖曳時間軸，或選取時間軸後按方向鍵。按住 Shift 搭配方向鍵可逐一查看求解器的積分點。播放採壓縮時間，曲線讀值取最接近的實際樣本。
3. T2 達停止條件時，可按「最後 1 秒」再跳到「破裂片開啟」。橫軸顯示距離模擬終點的秒數，右側仍顯示從起點算起的小時數。其餘情境可用「末段放大」檢視最後五分之一。
4. 按「完整趨勢圖」查看各物理量的 Plotly 圖，或按「情境比較」執行對照實驗。窄螢幕會將多張圖上下排列，較寬的資料表可以水平捲動。

介面以 [Dash](https://github.com/plotly/dash) 與 [Dash Mantine Components](https://github.com/snehilvj/dash-mantine-components)（MIT 授權，包裝 Mantine 8 元件庫）建立，完整圖表用 Plotly，動態主圖由瀏覽器以 SVG 繪製。曲線以顏色和線型區分，狀態欄搭配文字說明。

| ① Semenov 分析 | ② 批次反應器 |
|---|---|
| ![介面：Semenov 分析頁](docs/figures/app_semenov.png) | ![介面：批次反應器頁](docs/figures/app_batch.png) |
| 拖動冷卻溫度，看產熱曲線與移熱直線何時只剩切點。 | 同時比較多個冷卻溫度的溫度與轉化率曲線。 |

| ③ Stoessel 分級 | ④ 安全操作邊界 |
|---|---|
| ![介面：Stoessel 分級頁](docs/figures/app_stoessel.png) | ![介面：安全操作邊界頁](docs/figures/app_safety_map.png) |
| 輸入篩選數據，依 $T_p$、 $`\mathrm{MTSR}`$、 $`\mathrm{MTT}`$、 $`T_{D24}`$ 的高低順序分成 1–5 級。 | 掃描 ($T_c$, $C_0$) 網格，以敏感度極大值畫出臨界邊界。 |

| ⑤ T2 事故重建 | ⑥ 半批次安全進料 |
|---|---|
| ![介面：T2 事故重建頁](docs/figures/app_t2.png) | ![介面：半批次安全進料頁](docs/figures/app_semibatch.png) |
| 查看教材案例從失冷到停止的溫度與壓力曲線，切換恢復時刻。 | 拖動進料時間看 $\mathrm{MTSR}(t)$ 與累積度，再求符合限制的流率。 |

#### 互動介面與靜態圖的參數差異

半批次頁的預設頻率因子為 3,000,000 m³/(mol·s)，其常用對數約為 6.4771。滑桿每格 0.01，手動調到 6.48 會改變動力學參數。要重現 1.13 h 與 1.15 h 的代回比較，請按「重設」並保留精確預設值。

互動介面採用 $\log_{10}A=11.3$。靜態圖和 `verify_project.py` 則使用 [`DEMO_REACTOR`](runaway/demo.py) 的設定。固定 $T_0=T_c$，模擬 5 h，在批次頁只勾選 330 和 345 K 即可重現本組比較。

| 設定 | 頻率因子 $A$（1/s） | 臨界冷卻溫度 (K) | 切點溫升 (K) | 330 K 起始的峰值 (K) | 345 K 起始的峰值 (K) |
|---|---:|---:|---:|---:|---:|
| 互動介面 | $10^{11.3}$ | 331.42 | 9.6729 | 333.79 | 425.46 |
| 靜態圖用的參數 | $2\times10^{11}$ | 331.40 | 9.6715 | 333.80 | 425.53 |

互動介面的兩組起始溫度差 15 K，最高槽溫差約 91.7 K。切點取自固定濃度模型，峰值來自反應物會被消耗的批次模型，兩種溫度意義不同。

[查看精確切點畫面](docs/figures/app_semenov_tangent.png)　勾選「使用精確臨界冷卻溫度」後，程式把求得的臨界值直接代入熱平衡，對應的槽溫約 341.09 K。畫面顯示的 331.42 K 已經取整，手動設定不一定能重現相切。取消勾選即可繼續移動滑桿。

#### 掃描與分級

- **操作邊界**　按「計算安全邊界」。預設掃描 1,000 至 3,000 mol/m³ 的 6 組濃度，每組試 315 至 360 K 的 46 個溫度，共 276 次模擬。紅線只連接確認有內部敏感度峰值的濃度。§4.4 的靜態圖採更細的網格。
- **危險度分級**　保留預設的 217 kJ/kg、2.51 kJ/(kg·K) 和累積度 1，絕熱溫升約 86.5 K。把製程溫度從 80 改成 30 °C，MTSR 由 166.5 降至 116.5 °C，跨過 $T_{D24}\approx126.0$ °C。MTT 固定為 180.4 °C，依 §2.4 由第 5 級降為第 2 級。
- **驗證方式**　[示範測試](tests/test_demo_scenarios.py) 核對示範情境的 5 → 2 級。`verification.json` 的 `sensitivity_and_class` 另用 T2 參數，固定 MTSR、改變 MTT，得到 4 → 5 級。兩個實驗改動的量不同。

### 4.2 Semenov 圖（示範反應： $`E`$ = 100 kJ/mol、 $`-\Delta H`$ = 100 kJ/mol、 $`C`$ = 2000 $\mathrm{mol/m^3}$、 $`UA/V`$ = 2000 $`\mathrm{W/(m^3\,K)}`$）

![Semenov diagram](docs/figures/semenov.png)

| 項目 | 數值 |
|---|---|
| 臨界冷卻溫度 $T_{c,\mathrm{crit}}$ | 331.40 K |
| 切點溫度 $T_{\mathrm{cr}}$ | 341.07 K |
| 臨界溫升，精確解 | 9.67 K |
| 臨界溫升，近似 $RT_c^2/E$ | 9.13 K |
| 臨界點的 $\psi$ | 0.378（理論值 $1/e$ = 0.368，相差 2.8%） |

藍線（ $`T_c`$ = 325.4 K）與 $Q_g$ 有兩個交點：低溫交點是穩定穩態，高溫交點是不穩定穩態。橘線在臨界點與 $Q_g$ 相切。綠線（ $`T_c`$ 比臨界值高 6 K）在圖示範圍內與 $Q_g$ 沒有交點，定濃度模型預測升溫。

### 4.3 批次反應器的峰值

![batch profiles](docs/figures/batch_profiles.png)

靜態圖另外列出 335 K 起始的曲線。比較 335 和 345 K，兩次模擬的最高槽溫約為 344 和 426 K。若要找出峰值變化最快的區段，可對整段溫度範圍計算式 (13) 的敏感度。

### 4.4 安全操作邊界

![safety map](docs/figures/safety_map.png)
![sensitivity](docs/figures/sensitivity.png)

[靜態圖的計算紀錄](docs/results.json) 使用 11 組濃度和 91 個溫度，共 1,001 次 ODE 求解。下表節錄其中 5 組濃度。

| $C_0$ ($\mathrm{mol/m^3}$) | 1000 | 1600 | 2000 | 2400 | 3000 |
|---|---|---|---|---|---|
| Morbidelli–Varma 臨界 $T_c$ (K) | 351.5 | 343.5 | 339.5 | 336.0 | 332.5 |
| Semenov 臨界 $T_c$，不考慮反應物消耗 (K) | 338.2 | 333.6 | 331.4 | 329.6 | 327.5 |

這組參數下，固定濃度的 Semenov 模型得到較低的臨界冷卻溫度。批次反應器會消耗反應物，其敏感度峰值落在較高的溫度。兩種準則都顯示初始濃度越高，特徵溫度越低。

### 4.5 T2 事故重建

![T2 reconstruction](docs/figures/t2_reconstruction.png)

[教材比對測試](tests/test_validation.py) 以相同初始條件和 28.2 atm 破裂片設定，對照兩種求解方式。教材基準將原方程式與 SW1 開關交給 `odeint`，每 0.001 h 讀一次。專題版以 `solve_ivp` 定位事件。將兩者取到小數第三位，都是 **3.634 h**。

| 項目 | Fogler 方程式重算（odeint） | 專題版（solve_ivp） | 測試容許差 |
|---|---:|---:|---:|
| 容器停止時刻 | 3.634 h | 3.633650 h | 0.002 h |
| 最高槽溫 | 538.79 K | 538.79 K | 0.5 K |

介面的 400 psig 換成絕對壓力約為 28.2183 atm。兩個事件相距約 4 毫秒，指同一次模擬中破裂片開啟至容器停止的時間差。積分器之間的誤差另見 §4.8。

**模型給出的安全指標**

| 指標 | 數值 | 說明 |
|---|---|---|
| Metalation $\Delta T_{\mathrm{ad}}$ | 62.0 K | 限量反應物 MCP，4.3 $\mathrm{mol/dm^3}$ |
| $\mathrm{MTSR}$ | 484.0 K（210.8 °C） | $T_0$ = 422 K 加上 $\Delta T_{\mathrm{ad}}$ |
| diglyme 分解 $T_{D24}$ | 477.9 K（204.7 °C） | CSB 密閉測試中，第二放熱反應在 198.9 °C 以上出現，此為實驗觀察，與 24 h 指標的定義不同 |
| 溫度到達 470 K 的時間 | 1.17 h | 只標示升溫進程，第二反應速率由式 (14) 連續計算 |

**與公開資料的對照**

| 比對項目 | 文獻值 | 本程式 |
|---|---|---|
| CCPS RAST：150 °C 的 $\mathrm{TMR}$（ $`E`$ = 25 kcal/mol，150 °C 下 0.2 K/min） | 71.1 min | 71.16 min |
| CCPS RAST：180 °C 的 $\mathrm{TMR}$ | 11.4 min | 11.40 min |
| CCPS RAST：100 °C 的 $\mathrm{TMR}$ | 2.1 days | 2.06 days |
| diglyme 正常沸點（NIST） | 約 435 K | 433.0 K（Antoine 式） |
| 第二放熱反應起始溫度（CSB，僅供背景對照） | 198.9 °C | $T_{D24}$ = 204.7 °C |

### 4.6 What-if 分析（本專題新增）

**(1) 從起點就有冷卻時，需要多大的冷卻能力？** 用二分法搜尋 24 h 內未觸發容器停止條件的最小 $UA$。

![critical cooling](docs/figures/t2_critical_cooling.png)

| 項目 | 數值 |
|---|---|
| 二分法得到的臨界 $UA$ | 94,604 $`\mathrm{J/(h\,K)}`$ |
| 取 $1.001$ 倍臨界 $UA$ 時的最高槽溫 | 483.0 K |
| Semenov 估計 $Q_{g2}/(T-T_a)$ | 95,796 $`\mathrm{J/(h\,K)}`$，與二分法相差 1.3% |

式 (19) 在平台溫度附近以分解放熱和冷卻移熱相等估算所需的 $UA$。這裡沒有要求兩條曲線斜率相同。二分法回報的是 24 h 觀察期內未觸發的一端，搜尋寬度小於 1,000 J/(h·K)。

**(2) 若一開始完全失冷，恢復後的冷卻能力會如何改變時間界線？**

![restore](docs/figures/t2_restore.png)

| 恢復後 $UA$ ($`\mathrm{J/(h\,K)}`$) | $1.14\times10^{5}$ | $3.48\times10^{5}$ | $1.07\times10^{6}$ | $3.26\times10^{6}$ | $1.0\times10^{7}$ |
|---|---|---|---|---|---|
| 最晚恢復時間 (h) | 1.07 | 2.84 | 3.38 | 3.55 | 3.61 |

在表列範圍內，增加冷卻能力會延後界線，但延後的幅度逐漸縮小。上表的 1.07 × 10⁶ 與互動實驗的 1.00 × 10⁶ 不同，因此界線也略有差異。

**(3) 改變估算沸點所用的壓力，會如何影響 Stoessel 分級？**

![stoessel](docs/figures/t2_stoessel.png)

| 情境 | 壓力 (bar) | $\mathrm{MTT}$（diglyme 沸點, K） | 等級 |
|---|---|---|---|
| 開放容器（0 psig） | 1.01 | 433.0 | 4 |
| 正常操作（50 psig） | 4.46 | 493.2 | 5 |
| 破裂片 75 psig | 6.18 | 509.1 | 5 |

[CSB 調查報告第 33、64 頁](https://www.csb.gov/userfiles/file/t2%20final%20report.pdf#page=33) 討論了較低設定壓力下排放帶走熱量的可能性。這裡的 Stoessel 表只改變估算沸點，未計算蒸發速率、混合物汽液平衡與排放能力。介面會標記外插結果。50、75 和 400 psig 的估計溫度都超出 [NIST Antoine 係數的 286–433 K 適用範圍](https://webbook.nist.gov/cgi/cbook.cgi?ID=C111966&Mask=4#Thermo-Phase)，僅供排列比較。

### 4.7 半批次反應器：最大安全進料速率（本專題新增）

這組[教學參數](runaway/demo.py)以 3 m³ 槽液和 1 m³ 進料為例。初始槽液含 6,000 mol 的 A，溫度為 323.15 K。進料含 6,000 mol 的 B，溫度為 298.15 K。取 $-\Delta H$ = 200 kJ/mol、 $`E`$ = 80 kJ/mol、 $`UA/V`$ = 1,500 $`\mathrm{W/(m^3\,K)}`$、 $`T_c`$ = 318.15 K。比較 $\mathrm{MTT}$ = 373.15 K 和 $T_{D24}$ = 400 K，採較低者為本例上限。

![semi-batch profiles](docs/figures/semibatch_profiles.png)
![feed safety](docs/figures/semibatch_feed_safety.png)

| 進料時間 | 最大 $\mathrm{MTSR}$ (K) | 正常操作最高溫度 (K) | 最大累積度 $X_{\mathrm{ac}}$ | Stoessel 等級 |
|---|---|---|---|---|
| 批次（全部一次加入） | 466.9 | — | 1 | 4 |
| 0.25 h | 440.7 | 437.4 | 0.459 | 4 |
| 1 h | 376.9 | 374.2 | 0.178 | 3 |
| **約 1.133825 h（求得的交點）** | **373.15** | 369.9 | 0.164 | 1 與 3 的分界 |
| 4 h | 360.6 | 334.7 | 0.231 | 1 |

[進料時間的取整](#進料時間的取整)說明交點與介面可選時間的差別。上表還顯示，接近交點時，兩項溫度峰值只差約 3.3 K。進料延長至 4 h 時，槽溫峰值下降，最大累積度卻變高。由式 (22) 可知，未反應的物料仍會在失冷後放熱。

**夾套溫度的影響**　固定進料時間為 2 h，只改變夾套溫度。

| 夾套溫度 $T_c$ (K) | 298.15 | 303.15 | 308.15 | 318.15 | 328.15 | 338.15 | 348.15 |
|---|---|---|---|---|---|---|---|
| 最大 $\mathrm{MTSR}$ (K) | 410.9 | 378.7 | 364.9 | 365.4 | 366.5 | 371.2 | 377.9 |
| 最大累積度 $X_{\mathrm{ac}}$ | 0.663 | 0.321 | 0.273 | 0.209 | 0.134 | 0.090 | 0.062 |

夾套設在 298.15 K 時，反應較慢，最大累積度達 0.663。若此時失冷並立即停料，這批未反應原料可能繼續放熱。整段模擬的最大 MTSR 達 410.9 K，超過 400 K 的分解指標，屬 Class 4。因此不能只憑較低的正常操作槽溫判斷失冷後的溫升。

### 4.8 在相同排放模型下比較積分器

執行 `python scripts/make_figures.py solver`。三者都從教材的 28.2 atm 破裂片設定出發，定位破裂片開啟事件，再以增加後的排放能力繼續積分到容器停止事件。設定 `rtol=1e-6`、`atol=1e-8`，不設最大步長。因開啟後的時間尺度極短，重啟第一步均取 $10^{-8}$ h。後續由積分器自行調節。

| 方法 | 右端函數呼叫數 | 接受的步數 | 破裂片開啟 (h) | 容器停止 (h) |
|---|---:|---:|---:|---:|
| RK45 | 861 | 89 | 3.633652315 | 3.633653471 |
| Radau | 2065 | 238 | 3.633649327 | 3.633650482 |
| BDF | 1047 | 325 | 3.633365083 | 3.633366238 |

兩段的 [SciPy 回傳值](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.solve_ivp.html) 分別加總，步數不重複計入每段的初值。[原始結果](docs/results.json) 同時記錄耗時。這次 RK45 的右端函數呼叫數最少。BDF 和 Radau 的停止時間相差約 1.02 秒，遠大於同一次計算中兩事件相距的約 0.004 秒。小數位有助於看出事件順序，不能當作現場時間精度。函數呼叫數也無法單獨判定問題的剛性或總運算成本。

**批量減半的反例**　液體體積改為 2,000 L、總熱容量減半、氣相體積改為 7,000 L 時，Radau 最後能解析的狀態約為 32.75 atm、575.83 K。兩者皆未達停止門檻。此時結果標成 `diverged=true`、`t_rupture_h=null`。積分提早中斷，無法對後續是否破裂下結論。

### 4.9 模型限制

- **沒有蒸發冷卻**：Fogler 模型不含溶劑蒸發的潛熱，因此 75 psig 破裂片情境的模擬仍會破裂。本程式**無法**驗證 CSB「75 psig 可能避免事故」的推論，只能從 Stoessel 分級的角度討論。
- **$\mathrm{MTT}$ 是近似值**： $`\mathrm{MTT}`$ 用純 diglyme 的 Antoine 式計算，而 50／75／400 psig 已超出 433 K 的適用範圍（外插）。實際混合物含 MCPD 等成分，沸點與純 diglyme 不同，因此 $`\mathrm{MTT}`$ 只是估計值。
- **批量與頂部氣相空間**　等比例減少反應物與熱容量時，絕熱溫升不變。壓力歷程還受氣相空間影響，無法由溫升相同推出停止時間相同。見 §4.8。
- **集總模型**：所有模型都假設反應器溫度均勻，不考慮攪拌失效或局部熱點。
- **沒有和事故當天的時鐘時間比對**：模型的 $t=0$ 是「溫度 422 K、冷卻失效」的時刻，公開資料中找不到能可靠對應到這一刻的時間點，因此本專題只比對 Fogler 原始程式的破裂時間與 CSB 測得的第二放熱反應溫度，不宣稱重現事故當天的時間軸。

---

## 5. 程式架構說明

箭頭表示呼叫方向。單頁試算與情境比較共用同一組模型，圖表與 CSV 使用求解後的資料。

```mermaid
flowchart LR
    A["app.py<br/>Dash 回呼"] --> B["app_views.py<br/>單頁試算"]
    A --> C["experiments.py<br/>情境比較與反推"]
    A --> F["app_figures.py<br/>Plotly 圖表"]
    B --> F
    B --> M["runaway/<br/>物理模型與求解器"]
    C --> M
    D["scripts/verify_project.py<br/>四組實驗"] --> C
    D --> M
    E["scripts/make_figures.py<br/>靜態圖與數值"] --> M
    E --> P["runaway/plots.py<br/>Matplotlib"]
```

**一次「情境比較」如何變成三條曲線**

| 步驟 | 程式入口 | 本次操作發生的事 |
|---|---|---|
| 1. 收集設定 | [`app.compare_recovery`](app.py#L842-L850) | 讀取恢復後的 UA 和破裂片表壓。修改這兩項設定會要求重新比較。 |
| 2. 建立實驗 | [`experiments.recovery`](experiments.py#L51-L91) | 把表壓換成絕對壓力，用 `restore_window` 搜尋界線，另算不恢復、2 h 和 3.5 h 恢復三組曲線。 |
| 3. 推進狀態 | [`t2._rhs`](runaway/t2.py#L74-L87) · [`simulate_t2`](runaway/t2.py#L140-L213) | 依式 (14)–(18) 更新三項濃度、壓力及溫度。到恢復時刻保留這五個值再切換 UA。破裂片一旦開啟，後續各段都沿用開啟狀態。 |
| 4. 畫圖與匯出 | [`app.experiment_result`](app.py#L364-L413) · [`Experiment.csv`](experiments.py#L40-L47) | 回呼把同一組 `curves` 交給 `app_figures.comparison` 和 CSV 輸出。縮放畫面不會裁掉匯出資料。 |
| 5. 判讀一次量測 | [`experiments.infer_time`](experiments.py#L162-L186) · [`app.inverse_view`](app.py#L820-L836) | 從已存的完全失冷曲線取出式 (28) 的外側樣本，再與二分法的兩個端點相減。 |

半批次頁的「比較兩種進料策略」呼叫 [`experiments.dosing`](experiments.py#L101-L126)。另一個按鈕「計算最大安全進料速率」由 [`app_views.feed_rate`](app_views.py#L298-L329) 呼叫 [`max_safe_feed_rate`](runaway/semibatch.py#L200-L243)，找交點，再由 [`check_feed_settings`](runaway/semibatch.py#L263-L286) 重算兩種取整結果。兩個按鈕回答不同的問題。

曲線以外，[二分試算](experiments.py#L31-L38)從 `RestoreWindow.observations` 取得每次積分的實際終點。[進料代回](experiments.py#L146-L159)直接匯出顯示表格用的 `FeedCheck` 物件，保留未取整的數值。

<details>
<summary>專案檔案與各測試模組</summary>

```
reactor-runaway-safety/
├── Start-Reactor.cmd         Windows 啟動捷徑，使用專案內的 .venv
├── app.py                    Dash 介面：主題、模型導覽、六頁版面與 callbacks
├── experiments.py            固定控制變因、比較兩組實驗、匯出 CSV
├── app_views.py              每頁的計算：呼叫 runaway/，回傳讀值、狀態與圖（不含版面）
├── app_figures.py            Plotly 互動圖（介面專用）
├── assets/                   介面樣式 app.css、互動 workspace.js、圖示及設備 SVG、MathJax 設定 tex.js，以及本地附帶的 MathJax 4（mathjax/，Apache-2.0）
├── runaway/                  核心套件
│   ├── _checks.py            共用輸入檢查，排除缺值、非有限數字與不合法的範圍
│   ├── kinetics.py           Arrhenius 速率常數與 dk/dT
│   ├── semenov.py            Semenov 切點、穩態點、ψ
│   ├── batch.py              批次反應器 ODE、Jacobian、積分器比較
│   ├── stoessel.py           ΔT_ad、MTSR、TMR_ad、TD24、危險度分級、Antoine
│   ├── sensitivity.py        T_max 格點掃描、正規化敏感度、安全邊界
│   ├── t2.py                 T2 事故模型、事件偵測、臨界 UA、恢復時間
│   ├── semibatch.py          半批次 ODE、累積度、MTSR(t)、最大安全進料速率
│   ├── demo.py               示範參數與 CCPS 篩選數據
│   └── plots.py              matplotlib 繪圖函式（README 的靜態圖）
├── scripts/
│   ├── verify_project.py     四組實驗與殘差檢查，寫入 docs/verification.json
│   └── make_figures.py       產生 docs/figures/*.png 與 docs/results.json
├── tests/
│   ├── test_validation.py    18 項：解析解、文獻值、Fogler 原始程式比對
│   ├── test_semibatch.py     5 項：守恆關係與兩個解析極限
│   ├── test_demo_scenarios.py 4 項：README引用的示範情境數值
│   ├── test_experiments.py   13 項：搜尋端點、對照實驗、時間游標與錯誤輸入
│   ├── test_boundaries.py    11 項，停止事件、積分器、溫度反推及資料檔
│   ├── test_app.py           6 項，以各頁預設值直接呼叫 Dash callbacks
│   ├── test_reproduction.py  13 項，切點、切換熱平衡、試算匯出與參數變更
│   └── test_regressions.py   13 項，輸入、時間軸、搜尋端點、取整、CSV 和啟動
├── constraints-tested.txt    本次驗證的直接套件版本
├── requirements.txt
└── docs/                     操作截圖、靜態圖表與驗算數據
```

</details>

### 5.1 模組、函數與原理對照

「方程式」欄的編號對應第 2 章的式 (1)–(28)。

| 原理（章節） | 方程式 | 模組.函數 | 實作方式 |
|---|---|---|---|
| Arrhenius 式（§2.1） | (1) | `kinetics.Arrhenius.k`, `.dk_dT` | 直接計算 $Ae^{-E/RT}$ 與 $`k\,E/RT^2`$；frozen dataclass |
| $Q_g$、 $`Q_r`$（§2.2） | (2) | `semenov.SemenovSystem.q_gen`, `.q_rem` | 向量化 numpy 運算 |
| 穩態點 $Q_g=Q_r$ | (2)、(27) | `SemenovSystem.steady_states` | 4000 個格點另插入切點，保留重根並找變號，再以 `scipy.optimize.brentq` 精確求根 |
| 切點條件 | (3) | `SemenovSystem.critical_point` | 當 UA > 0 時，在由活化能決定的低溫分支內以 `brentq` 解 $Q_gE/RT^2-UA=0$ 得 $T_{\mathrm{cr}}$，再由 $T_{\mathrm{cr}}-RT_{\mathrm{cr}}^2/E$ 得 $T_{c,\mathrm{crit}}$ |
| 臨界溫升精確解／近似解 | (4) | `semenov.exact_critical_rise`, `approx_critical_rise` | 二次方程式公式解；作為測試的解析解比對 |
| Semenov 數 | (5) | `SemenovSystem.semenov_number` | $\psi$ 的定義式 |
| 批次 ODE（§2.3） | (6)、(8) | `batch.BatchReactor.rhs`, `.jac` | 質量與能量平衡；解析 Jacobian 提供給隱式法 |
| 絕熱溫升 | (7) | `BatchReactor.dT_ad` | 公式計算；測試以絕熱模擬的終溫驗證 |
| ODE 求解 | (6)、(24) | `batch.simulate` | `solve_ivp`（Radau，dense output），回傳 `BatchResult` |
| 積分器比較 | (24) | `batch.compare_solvers` | 同一問題比較 RK45／Radau／BDF／LSODA 的 nfev 與時間 |
| $\Delta T_{\mathrm{ad}}$、 $`\mathrm{MTSR}`$（§2.4） | (7)、(9) | `stoessel.adiabatic_temperature_rise`, `mtsr` | 公式計算 |
| $\mathrm{TMR}_{\mathrm{ad}}$、外推自熱速率 | (10) | `stoessel.tmr_ad`, `self_heat_rate` | 零階近似；Arrhenius 外推 |
| $T_{D24}$ | (11) | `stoessel.td24` | `brentq` 解 $\ln\mathrm{TMR}_{\mathrm{ad}}-\ln24\text{h}=0$（取對數以改善數值條件） |
| 危險度分級 | §2.4 等級表 | `stoessel.criticality_class`, `assess` | 依 $\mathrm{MTSR}$、 $`\mathrm{MTT}`$、 $`T_{D24}`$ 的大小關係判斷 1–5 級 |
| Antoine 沸點 | (12) | `stoessel.antoine_boiling_point` | 反解 Antoine 式 |
| 敏感度準則（§2.5） | (6)、(13) | `sensitivity.t_max_grid` | 雙層迴圈掃描 $(C_0,T_c)$，每點呼叫 `simulate` 取 $T_{\max}$ |
| | (13)、(26) | `sensitivity.normalized_sensitivity` | $`s=(\varphi/T_{\max})\,\partial T_{\max}/\partial\varphi`$，以 `np.gradient` 做中央差分 |
| | (13) | `sensitivity.critical_parameter`, `safety_boundary` | 取 $s$ 最大的內部點。峰值在端點或全線近乎平坦時回報未確認 |
| T2 模型（§2.6） | (14) | `t2.T2Params.k1`, `.k2` | 原模型參數集中在 frozen dataclass；`with_()` 產生 what-if 參數組 |
| | (15)–(18) | `t2._rhs` | 兩反應的質量平衡、氣相壓力、分段排放 $F_{\mathrm{vent}}$、能量平衡 |
| | (24)、事件 §2.8(b) | `t2.simulate_t2` | 分段 `solve_ivp`。事件包括：破裂片破裂（終止後以 `disk_open=True` 重啟）、反應器破裂、 $`T`$ = 470 K； $`UA`$ 在 `t_restore` 切換；未收斂則保留末點並中止判定 |
| 臨界 $UA$ | (25) | `t2.critical_UA` | 以「是否破裂」為判斷依據的二分法 |
| 最晚恢復時間 | (25) | `t2.restore_window`、`t2.latest_restore_time` | 前者保留兩端及每次試算的要求時刻、終點與停止原因。後者供靜態圖取未觸發的一端。沒有可行時刻時回傳 NaN |
| 讀值反推 | (25)、(28) | `experiments.infer_time`、`app.inverse_view` | 以二分定位兩個外側樣本，計算時間差區間並向外取整 |
| 平台熱平衡 | (19) | `t2.semenov_UA_estimate` | $`Q_{g2}(T_p^*)/(T_p^*-T_a)`$ |
| T2 安全指標 | (7)、(9)–(11) | `t2.metalation_dT_ad`, `decomposition_self_heat_rate`, `decomposition_td24` | 由模型參數計算 $\mathrm{MTSR}$ 與 $T_{D24}$ |
| 半批次平衡式（§2.7） | (20)、(21) | `semibatch.SemiBatchReactor.rhs` | $n_A$、 $`n_B`$、 $`V`$、 $`T`$ 四條 ODE；`with_()` 產生 what-if 參數組 |
| | (24) | `semibatch.simulate_semibatch` | 進料期與進料後分兩段 `solve_ivp`（Radau），避開進料停止的不連續 |
| 累積度、 $`\mathrm{MTSR}(t)`$ | (22) | `SemiBatchResult.accumulation`, `.MTSR` | $\min(n_A,n_B)/n_{\mathrm{lim}}$ 與 §2.7 的 $\mathrm{MTSR}$ 式，向量化計算 |
| 進料流率交點與代回 | (22)、(23) | `semibatch.max_safe_feed_rate`、`check_feed_settings`、`app_views.feed_rate` | 對數間距取 25 點。若第一個符合上限的點有前一超限點，則在兩點間用 `brentq` 求交點。分別檢查四捨五入與滑桿向上取整的時間，超出滑桿範圍時不提供該候選值 |
| 視覺化 | — | `plots.*`、`app_figures.*` | 靜態圖用 matplotlib pgf backend 交 XeLaTeX 排版（Times New Roman、標楷體、TeX Gyre Termes Math，數學式全用直立體），找不到 xelatex 時退回 Agg；介面用 Plotly 互動圖，數學式由 MathJax 以直立體排版 |

### 5.2 驗證測試（83 項全數通過）

在專案根目錄執行 `python -m pytest -q`。在 Windows、Python 3.13 上通過 83 項。自動測試檢查方程式、邊界條件和介面回呼。另在 Chrome 操作六個頁面，檢查圖表、參數變動和四種 CSV 下載。瀏覽器操作不計入這 83 項。這些檢查各有用途，無法驗證事故當天的精確時間軸。

[83 項測試一覽](DEVELOPMENT.md#6-驗證總結)依八個測試檔列出目的與數量。其中 [11 項邊界測試](tests/test_boundaries.py) 涵蓋初始狀態、數值失敗、短觀察期、三種積分器、切點和分級等號、拒絕外插及 JSON 相容性。[13 項重現測試](tests/test_reproduction.py)另查圖表與表格的穩態點、切換後的熱平衡、搜尋終點、兩種進料取整及參數修改後的結果。

另有 [13 項回歸測試](tests/test_regressions.py)。例如，進料後觀察時間設成 0 時，曲線應恰好停在進料終點且不重複取樣。設成負值就必須拒絕計算。分級遇到缺失值、搜尋沒有完整界線或積分失敗時，畫面會清除無效的判讀。

另以 [四組實驗驗證程式](scripts/verify_project.py) 檢查完整軌跡與數值收斂。[這次的結果](docs/verification.json) 包括以下檢核。

- T2 絕熱模擬用式 (15)–(18) 的積分形式核算。 $`T-T_0+V_0[\Delta H_1(C_{A0}-C_A)+\Delta H_2(C_{S0}-C_S)]/\sum N_i C_{p,i}`$ 的最大絕對殘差約 $2.2\times10^{-12}$ K。
- 半批次式 (20) 消去反應項後應滿足 $n_A-n_B=n_{A0}-C_{Bf}(V-V_0)$。四組進料案例的最大絕對殘差均低於 $4\times10^{-9}$ mol。
- 恢復搜尋的最大步長由 0.05 h 減至 0.02 h 後，兩端的判定維持一致。反推基準的最大步長由 0.005 h 減至 0.001 h，利用細網格內插的三組時間都落在原區間內。兩項複核均將相對容許誤差收緊到 $10^{-9}$。

另有 [13 項實驗測試](tests/test_experiments.py) 核對恢復界線兩端、4 h 和 24 h 觀察的差異、初始壓力高於設定、切點重根、非單調進料、CSV 與游標位置。

<details>
<summary>展開其餘 33 項測試的函數名稱與比對基準</summary>

[模型與文獻驗證](tests/test_validation.py)（18 項）

| 測試 | 比對基準 |
|---|---|
| `test_tmr_matches_ccps_rast` $\times3$ | CCPS RAST 報告的 $\mathrm{TMR}$（150 °C、180 °C、100 °C），誤差 < 3% |
| `test_criticality_classes` $\times6$ | Stoessel 1–5 級的六組溫度排列 |
| `test_antoine_normal_boiling_point_of_diglyme` | 文獻沸點 435.2 K ± 3 K |
| `test_semenov_tangency_matches_exact_formula` | 數值切點與解析公式的相對誤差 < $10^{-6}$ |
| `test_semenov_number_near_one_over_e` | $\psi_{\mathrm{cr}}\approx 1/e$（誤差 5% 內） |
| `test_semenov_steady_state_count` | 臨界以下有 2 個穩態、臨界以上沒有穩態 |
| `test_adiabatic_batch_energy_balance` | 絕熱終溫 = $T_0+\Delta T_{\mathrm{ad}}$，轉化率 = 1 |
| `test_t2_reproduces_fogler_lep` | 與依教材方程式建立的 `odeint` 基準比對停止時間（±0.002 h）和最高槽溫（±0.5 K） |
| `test_t2_td24_close_to_csb_second_exotherm` | 檢查 $T_{D24}$ 落在 465–485 K。CSB 第二放熱起始溫度約為 472 K，僅用來對照溫度量級 |
| `test_t2_critical_UA_agrees_with_semenov_estimate` | 二分法與 Semenov 估計相差 < 5% |
| `test_rupture_disk_stays_open` | 停掉反應，壓力跌破設定值並重新啟動積分後，仍符合開啟排放的指數衰減解析解 |

[半批次守恆與極限](tests/test_semibatch.py)（5 項）

| 測試 | 比對基準 |
|---|---|
| `test_mass_balance` | 消耗的 A 等於消耗的 B（莫耳守恆） |
| `test_adiabatic_energy_invariant` | 絕熱且 $T_f=T_0$ 時， $`\rho c_pV(T-T_0)=(-\Delta H)n_P`$ 在每個時間點成立（相對誤差 $10^{-5}$） |
| `test_batch_limit` | 進料 1 s 時最大 $\mathrm{MTSR}$ 接近 $T_{\mathrm{mix}}+\Delta T_{\mathrm{ad}}$，溫差容許值為絕熱溫升的 1%。最大累積度為 $1\pm0.01$ |
| `test_fast_reaction_limit` | 反應速率常數放大 $10^{4}$ 倍時 $X_{\mathrm{ac}}<0.01$ |
| `test_max_safe_feed_rate` | 求得的進料時間使最大 $\mathrm{MTSR}$ 等於上限；進料時間縮短 10% 即超限，另測 1.5、3、10 倍時間均未超限 |

[README 的示範情境](tests/test_demo_scenarios.py)（4 項）

| 測試 | 檢查內容 |
|---|---|
| `test_stoessel_tab_defaults_class5_and_lower_Tp_class2` | 介面 ③ 預設值： $`T_{D24}`$ = 126.0 °C、 $`\mathrm{MTSR}`$ = 166.5 °C、Class 5；製程溫度降到 30 °C 變成 Class 2 |
| `test_t2_cooling_restored_at_2h_survives_but_3p5h_ruptures` | T2 冷卻在第 2 h 以 $UA=10^{6}$ $`\mathrm{J/(h\,K)}`$ 恢復可避免破裂；第 3.5 h 恢復仍破裂 |
| `test_semibatch_feed_time_changes_class` $\times2$ | 半批次進料 2 h：最大 $\mathrm{MTSR}$ 365.4 K、Class 1；0.5 h：407.7 K、Class 4 |

[Dash 介面回呼](tests/test_app.py)（6 項）。從版面讀取預設值後直接呼叫回呼函數，這一組不需要瀏覽器。

| 測試 | 檢查內容 |
|---|---|
| `test_every_page_routes_and_ids_are_unique` | 六個網址都能產生頁面、選單只亮一項，且同一頁沒有重複的元件 id |
| `test_semenov_and_batch` | 臨界溫度 331.42 K、狀態為穩定；批次頁警示「3 個溫度超過 Semenov 臨界值」 |
| `test_stoessel` | 預設篩選數據為 Class 5 |
| `test_semibatch_and_feed_rate` | 半批次 Class 1；搜尋得約 1.133825 h，另代回滑桿 1.15 h 驗算 |
| `test_safety_map_button` | 「計算安全邊界」產生邊界表； $`C_0`$ 只由掃描範圍決定 |
| `test_t2_rupture_and_cooling` | 預設於 3.634 h 觸發停止條件。冷卻 $UA$ 改成 100,000 J/(h·K) 後，4 h 內未觸發。另測 2、3.5 和 4 h 恢復時的狀態與時間陣列 |

</details>

---

## 6. 參考資料來源

### 事故調查與案例

1. U.S. Chemical Safety and Hazard Investigation Board. [T2 Laboratories, Inc. Runaway Reaction](https://www.csb.gov/userfiles/file/t2%20final%20report.pdf), Report No. 2008-3-I-FL, September 2009. [調查頁](https://www.csb.gov/t2-laboratories-inc-reactive-chemical-explosion/)收錄事故事實與調查結論。
2. CCPS (AIChE). [RAST 示範案例，T2 Industries](https://www.aiche.org/sites/default/files/docs/book-pages/case_study_-_runaway_reaction_t2_industries.pdf), March 2020. 另見 [2022 年版案例](https://www.aiche.org/sites/default/files/docs/book-pages/4_rast_case_study_-_runaway_reaction_t2_laboratories_0.pdf)。[三組 TMR 對照值及計算](tests/test_validation.py#L16-L24)。
3. University of Michigan SAFEChE. [Reaction Engineering Module 1 — T2 Laboratories](https://safeche.engin.umich.edu/wp-content/uploads/2021/07/344ReactionEngrModule1PS-T2.pdf). 反應工程案例背景。

### 模型與理論

4. H. S. Fogler, *Elements of Chemical Reaction Engineering*, 5th ed., Prentice Hall, 2016. Chapter 13, Example 13-6, *T2 Lab Explosion*（`LEP-13-6.py`）。原教材目錄 `public.websites.umich.edu/~elements/5e/13chap/live.html` 可能要求瀏覽器驗證。可直接查閱[校方案例教材](https://safeche.engin.umich.edu/wp-content/uploads/2021/07/344ReactionEngrModule1PS-T2.pdf)，並以本庫的[教材參數](runaway/t2.py#L38-L62)、[原式對照試算](tests/test_validation.py#L75-L101)及[分段求解](runaway/t2.py#L140-L213)核對。教材內容與本專題延伸功能分列於[開發紀錄](DEVELOPMENT.md#5-參考資料來源與原創貢獻)。
5. R. J. Willey, H. S. Fogler, M. B. Cutlip. [The integration of process safety into a chemical reaction engineering course: Kinetic modeling of the T2 incident](https://api.crossref.org/works/10.1002/prs.10431). *Process Safety Progress* 30(1), 39–44 (2011). DOI `10.1002/prs.10431`。連結為 Crossref 書目。
6. F. Stoessel, *Thermal Safety of Chemical Processes: Risk Assessment and Process Design*. Wiley-VCH, [2008](https://www.wiley-vch.de/en/areas-interest/engineering/thermal-safety-of-chemical-processes-978-3-527-31712-7), [2nd ed., 2020](https://www.wiley-vch.de/en/areas-interest/engineering/thermal-safety-of-chemical-processes-978-3-527-33921-1). 分級、半批次累積度與 MTSR 的理論來源。 DOI 依序為 `10.1002/9783527621606`、`10.1002/9783527696918`。
7. F. Stoessel, “What is your thermal risk?”, *Chemical Engineering Progress* 89(10), 68–75 (1993).
8. M. Morbidelli, A. Varma. [A generalized criterion for parametric sensitivity: Application to thermal explosion theory](https://doi.org/10.1016/0009-2509%2888%2987129-X). *Chemical Engineering Science* 43, 91–102 (1988).
9. A. Varma, M. Morbidelli, H. Wu. [*Parametric Sensitivity in Chemical Systems*](https://doi.org/10.1017/CBO9780511721779). Cambridge University Press, 1999.
10. Semenov 熱爆炸理論與 Frank-Kamenetskii 近似的推導依據見 [6]、[9]。

### 物性數據

11. NIST Chemistry WebBook, SRD 69. [Diethylene glycol dimethyl ether（CAS 111-96-6）](https://webbook.nist.gov/cgi/cbook.cgi?ID=C111966&Mask=4#Thermo-Phase)，Antoine 常數與沸點。

### 研究主題時參考的 GitHub 與教學資源（未複製程式碼，比較方式見 DEVELOPMENT.md）

12. J. C. Kantor, *CBE 30338 Chemical Process Control*（Exothermic CSTR notebooks）. https://jckantor.github.io/cbe30338-book/notebooks/02.07-Exothermic-CSTR.html
13. crema-lida, *Dynamic-Simulation-of-CSTR*. https://github.com/crema-lida/Dynamic-Simulation-of-CSTR
14. Gurupranesh006, *exothermic-reactor-analysis*. https://github.com/Gurupranesh006/exothermic-reactor-analysis

### 軟體

15. SciPy (`solve_ivp`, `brentq`), NumPy, Matplotlib, Plotly, Dash, pytest.
16. snehilvj, *dash-mantine-components*（Mantine 8 的 Dash 元件，MIT 授權）. https://github.com/snehilvj/dash-mantine-components
17. MathJax 4（介面數學式排版，Termes 字型；Apache-2.0 授權，原檔與授權書在 `assets/mathjax/`）. https://www.mathjax.org/

---

介面參考 [Aspen Plus 的模型導覽](https://solutions.aspentech.com/-/media/aspentech/home/resources/self-guided-demo/pdfs/fy17/sizing-hx-in-aspen-plus.pdf?sc_lang=zh-cn#page=30)、[DWSIM 的物件編輯方式](https://dwsim.org/files/ENG438_Aula02_DWSIM_rev0.pdf#page=46) 與 [COMSOL 的模型、設定和圖形分區](https://www.comsol.com/chemical-reaction-engineering-module)。反應器剖面以 SVG 自行繪製。新版的版面取捨與圖表設計參考見 [開發紀錄](DEVELOPMENT.md#9-reactorlab-介面改版)。

### 介面控制與可讀性

按鈕採用 [Mantine Button](https://mantine.dev/core/button/) 及原生 HTML。分段切換、操作層級與鍵盤提示分別參考 [Radix Themes](https://www.radix-ui.com/themes/docs/components/segmented-control)、[GitHub Primer](https://primer.style/product/components/button/) 和 [React Aria](https://react-spectrum.adobe.com/react-aria/Button.html)。[WCAG 文字](https://www.w3.org/WAI/WCAG22/Understanding/contrast-minimum.html)及[非文字對比](https://www.w3.org/WAI/WCAG22/Understanding/non-text-contrast.html)用於抽查字色、控制項和線條。實作與檢查範圍見 [開發過程](DEVELOPMENT.md)。

## 7. 授權與聲明

模型參數取自上列公開文獻。計算結果僅供教學使用，不可作為實際製程安全設計的依據。

隨附的 MathJax 元件及字型依各自的授權條款使用。這些第三方條款適用於相應資源。本專案未另行指定整庫的開源授權。
