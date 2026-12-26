# 以哈伯製氨法為例之工業化學反應操作條件多目標最佳化系統

**Multi-objective Optimization of Operating Conditions for Industrial Chemical Reactions: A Case Study of the Haber–Bosch Process**

## 1. 專題簡介

本專題以哈伯製氨法（Haber–Bosch Process）為案例，使用 Python 建立簡化的反應模擬與多目標最佳化系統。程式以反應溫度與壓力為操作變數，分析氨單程生成量與單位氨產量估算能耗之間的取捨，並以 Pareto optimality 篩選非支配操作條件。

反應式：

$$
\mathrm{N_2(g)+3H_2(g)\rightleftharpoons 2NH_3(g)}
$$

最佳化目標：

1. **最大化氨單程生成量**（mol NH₃ per feed basis）。
2. **最小化單位氨產量估算能耗**（kJ/mol NH₃）。

> **模型範圍聲明：** 本程式為課程專題使用的簡化數值模型，並非經工業數據驗證的完整製程模擬器。模型採理想氣體假設、固定熱容量近似及現象式接近平衡動力學；動力學參數為示範值。能源模型只估算理想等溫可逆壓縮功與進料顯熱，未納入實際壓縮機效率、反應熱回收、循環氣體、設備散熱及完整流程配置。因此結果適合用於比較此模型設定下的操作趨勢，不應直接作為工廠設計或操作依據。

## 2. 功能總覽

- **化學平衡：** 以反應商與平衡常數相等的條件，數值求解平衡反應進度。
- **溫度修正：** 使用 Kirchhoff 關係，以固定反應熱容量變化近似修正反應焓與熵，再計算溫度相關的平衡常數。
- **反應動力學：** 使用 Arrhenius 有效速率常數及一階接近平衡模型，估算有限停留時間下的出口反應進度。
- **能源估算：** 計算理想等溫可逆壓縮功、進料顯熱及單位氨產量能耗。
- **多目標最佳化：** 對溫度與壓力進行網格搜尋，並以 Pareto 支配關係找出非支配解。
- **結果輸出：** 產生完整操作條件 CSV、Pareto 解 CSV、Pareto 圖及操作條件圖。

## 3. 模型基礎與方程式

### 3.1 物料基準與反應進度

以 1 mol 氮氣及 3 mol 氫氣作為進料基準，初始不含氨。令反應進度為 ξ（mol reaction）：

$$
n_{\mathrm{N_2}}=1-\xi
$$

$$
n_{\mathrm{H_2}}=3-3\xi
$$

$$
n_{\mathrm{NH_3}}=2\xi
$$

總莫耳數為：

$$
n_{\mathrm{total}}=4-2\xi
$$

因此氮氣單程轉化率為 100ξ%，氨生成量為 2ξ mol。此處的氨生成量是以指定進料基準計算，並非每莫耳總進料的產率。

### 3.2 化學平衡模型

假設氣體為理想氣體，各成分分壓為：

$$
p_i=y_iP
$$

其中 yᵢ 為成分 i 的莫耳分率，P 為系統總壓力。

以標準壓力 P° = 1 bar 為基準，平衡常數採無因次形式：

$$
K_p=
\frac{(p_{\mathrm{NH_3}}/P^\circ)^2}
{(p_{\mathrm{N_2}}/P^\circ)(p_{\mathrm{H_2}}/P^\circ)^3}
$$

反應商 Qₚ 使用相同的分壓定義：

$$
Q_p=
\frac{(p_{\mathrm{NH_3}}/P^\circ)^2}
{(p_{\mathrm{N_2}}/P^\circ)(p_{\mathrm{H_2}}/P^\circ)^3}
$$

在化學平衡狀態下：

$$
Q_p(\xi,P)=K_p(T)
$$

反應標準焓與標準熵的溫度修正採固定 ΔCₚ 近似：

$$
\Delta C_p=
2C_{p,\mathrm{NH_3}}
-C_{p,\mathrm{N_2}}
-3C_{p,\mathrm{H_2}}
$$

$$
\Delta H^\circ(T)=
\Delta H^\circ(T_{\mathrm{ref}})
+\Delta C_p(T-T_{\mathrm{ref}})
$$

$$
\Delta S^\circ(T)=
\Delta S^\circ(T_{\mathrm{ref}})
+\Delta C_p\ln\left(\frac{T}{T_{\mathrm{ref}}}\right)
$$

再由下式計算平衡常數：

$$
\ln K_p(T)=
\frac{\Delta S^\circ(T)}{R}
-\frac{\Delta H^\circ(T)}{RT}
$$

其中 R = 8.314462618 J/(mol·K) 為氣體常數。

程式使用的熱化學參考值如下：

| 參數 | 數值 |
|---|---:|
| Tᵣₑ𝒻 | 298.15 K |
| ΔH°(Tᵣₑ𝒻) | −91880 J/mol reaction |
| ΔS°(Tᵣₑ𝒻) | −198.11 J/(mol reaction·K) |
| Cₚ,N₂ | 29.1 J/(mol·K) |
| Cₚ,H₂ | 28.8 J/(mol·K) |
| Cₚ,NH₃ | 35.1 J/(mol·K) |

因此，反應熱容量變化為：

$$
\begin{aligned}
\Delta C_p
&=2(35.1)-29.1-3(28.8)\\
&=-45.30\ \mathrm{J/(mol\ reaction\cdot K)}
\end{aligned}
$$

上述熱容量採近似常數，程式並未使用完整的溫度相關熱容量函數。熱化學參考值可追溯至 NIST Chemistry WebBook 所列氣相標準生成焓、標準熵與熱容量資料；本程式使用的是簡化及四捨五入後的參數，不是完整 Shomate 溫度函數 [1–3]。

程式使用數值求根方法，求解符合下式的平衡反應進度：

$$
Q_p(\xi,P)-K_p(T)=0
$$

求得的 ξₑᵩ 代表指定進料基準下的平衡反應進度。

### 3.3 簡化反應動力學

Arrhenius 有效速率常數：

$$
k(T)=A_{\mathrm{eff}}
\exp\left(-\frac{E_{a,\mathrm{eff}}}{RT}\right)
$$

接近平衡的現象模型：

$$
\frac{d\xi}{dt}=k(T)(\xi_{\mathrm{eq}}-\xi)
$$

在停留時間 τ 下，出口反應進度為：

$$
\xi_{\mathrm{out}}=
\xi_{\mathrm{eq}}\left(1-e^{-k\tau}\right)
$$

其中各參數定義如下：

| 參數 | 定義 | 數值或單位 |
|---|---|---|
| Aₑ𝒻𝒻 | 有效指前因子 | 1.0 × 10⁶ s⁻¹ |
| Eₐ,ₑ𝒻𝒻 | 有效活化能 | 100000 J/mol |
| k | 有效速率常數 | s⁻¹ |
| τ | 停留時間 | 60 s |
| ξₑᵩ | 平衡反應進度 | mol reaction |
| ξₒᵤₜ | 出口反應進度 | mol reaction |

上述 Aₑ𝒻𝒻、Eₐ,ₑ𝒻𝒻 及 τ 為本專題的示範設定。此模型用於描述反應進度逐漸接近平衡的現象，並非已驗證的工業鐵觸媒完整速率式；這些有效參數不可解讀為實際工業觸媒的實驗常數。

出口氨生成量為：

$$
n_{\mathrm{NH_3,out}}=2\xi_{\mathrm{out}}
$$

氮氣單程轉化率為：

$$
X_{\mathrm{N_2}}=100\xi_{\mathrm{out}}\%
$$

### 3.4 能源估算模型

**（1）理想等溫可逆壓縮功**

$$
W_{\mathrm{comp}}=
n_{\mathrm{feed}}RT_{\mathrm{in}}
\ln\left(\frac{P}{P_{\mathrm{in}}}\right)
$$

其中：

| 參數 | 定義 | 數值或單位 |
|---|---|---|
| n_feed | 總進料莫耳數 | 4 mol |
| T_in | 進料入口溫度 | 298.15 K |
| P_in | 進料入口壓力 | 1 bar |
| P | 操作壓力 | bar |
| R | 氣體常數 | 8.314462618 J/(mol·K) |

其中 n_feed = 4 mol 是由 1 mol 氮氣及 3 mol 氫氣的進料基準相加而得。

**（2）進料顯熱**

程式使用固定熱容量近似，計算氮氣與氫氣進料由入口溫度升至反應溫度所需的熱量：

$$
Q_{\mathrm{heat}}=
\left(
n_{\mathrm{N_2,feed}}C_{p,\mathrm{N_2}}
+
n_{\mathrm{H_2,feed}}C_{p,\mathrm{H_2}}
\right)
(T-T_{\mathrm{in}})
$$

其中：

- n_N₂,feed = 1 mol。
- n_H₂,feed = 3 mol。
- Cₚ,N₂ = 29.1 J/(mol·K)。
- Cₚ,H₂ = 28.8 J/(mol·K)。
- T 為反應溫度，單位為 K。

此處計算的是進料升溫熱負荷，未考慮熱回收。

**（3）單位氨產量估算能耗**

$$
E_{\mathrm{specific}}=
\frac{W_{\mathrm{comp}}+Q_{\mathrm{heat}}}
{n_{\mathrm{NH_3,out}}}
\times10^{-3}
$$

其中分子以 J 為單位，結果換算為 kJ/mol NH₃。若氨生成量為零，該能耗無定義，程式會拒絕進行除法。

### 3.5 多目標最佳化與 Pareto 解

本專題同時最大化氨生成量、最小化單位氨能耗。

若某一操作條件的氨生成量不低於另一條件，且單位能耗不高於另一條件，並至少有一項嚴格較佳，則前者支配後者（dominates）。

未被其他條件支配的操作條件構成 Pareto 解集合。

Pareto 解並非唯一的絕對最佳答案，而是呈現不同目標間取捨的候選操作條件。若解落在搜尋範圍邊界，代表目前網格搜尋的結果受到範圍限制，不能據此認定為真實工業最佳條件。

## 4. 程式架構

```text
Term-Project-main/
├── main.py
├── requirements.txt
├── README.md
├── DEVELOPMENT.md
├── AI_USAGE.md
├── MODEL_NOTES.md
├── .gitignore
├── models/
│   ├── __init__.py
│   ├── reaction.py
│   ├── kinetics.py
│   ├── energy.py
│   ├── optimization.py
│   └── visualization.py
├── optimization_results.csv
├── pareto_results.csv
├── operating_map.png
└── pareto_front.png
```

| 檔案 | 功能 | 對應模型／工作 |
|---|---|---|
| `main.py` | 設定搜尋範圍、整合模組、執行完整流程及輸出檔案 | 主程式入口 |
| `models/reaction.py` | 計算反應熱化學性質、平衡常數及平衡反應進度 | 化學平衡 |
| `models/kinetics.py` | 計算 Arrhenius 有效速率常數及出口反應進度 | 反應動力學 |
| `models/energy.py` | 計算壓縮功、進料顯熱及單位能耗 | 能源估算 |
| `models/optimization.py` | 網格搜尋、評估操作條件及篩選 Pareto 解 | 多目標最佳化 |
| `models/visualization.py` | 繪製 Pareto Front 與操作條件圖 | 結果視覺化 |
| `optimization_results.csv` | 所有搜尋條件的計算結果 | 數值結果 |
| `pareto_results.csv` | 非支配操作條件 | 最佳化結果 |
| `operating_map.png` | 溫度、壓力與氨生成量的關係圖 | 結果視覺化 |
| `pareto_front.png` | 氨生成量與單位能耗的取捨圖 | 最佳化結果 |

## 5. 安裝與執行

### 5.1 環境需求

- Python 3
- NumPy
- SciPy
- pandas
- Matplotlib

在專案根目錄開啟終端機，安裝套件：

```bash
python -m pip install -r requirements.txt
```

### 5.2 執行完整專題

```bash
python main.py
```

程式會依序執行 441 組操作條件計算、Pareto 解篩選、CSV 輸出及圖表繪製。執行完成後，輸出檔案會存放在專案根目錄，並在終端機顯示 Pareto 解及搜尋邊界提醒。

也可以個別測試模型模組：

```bash
python -m models.reaction
python -m models.kinetics
python -m models.energy
```

## 6. 執行設定與測試結果

### 6.1 最佳化搜尋設定

| 參數 | 設定值 |
|---|---:|
| 溫度範圍 | 600–800 K |
| 溫度網格 | 21 點 |
| 壓力範圍 | 100–300 bar |
| 壓力網格 | 21 點 |
| 總操作條件 | 441 組 |
| 停留時間 τ | 60 s |
| Aₑ𝒻𝒻 | 1.0 × 10⁶ s⁻¹ |
| Eₐ,ₑ𝒻𝒻 | 100000 J/mol |

### 6.2 能源模型單點測試

測試條件：T = 700 K、P = 200 bar、τ = 60 s，並使用上述示範動力學參數。執行 `python -m models.energy` 的結果如下：

| 指標 | 結果 |
|---|---:|
| Compression work | 52,537.2043 J |
| Heating duty | 46,413.6750 J |
| Total energy | 98,950.8793 J |
| Ammonia produced | 0.767454 mol |
| Specific energy | 128.9339 kJ/mol NH₃ |

### 6.3 完整最佳化測試

執行 `python main.py`，結果如下：

- 總計算條件：441 組
- Pareto 解：2 組

| Temperature (K) | Pressure (bar) | Ammonia produced (mol) | Nitrogen conversion (%) | Specific energy (kJ/mol NH₃) |
|---:|---:|---:|---:|---:|
| 700 | 300 | 0.901771 | 45.088529 | 114.188026 |
| 710 | 300 | 0.911705 | 45.585245 | 114.210641 |

兩組 Pareto 解都位於本次搜尋壓力上限 300 bar。這只能說明在目前模型、目標函數與搜尋範圍下，非支配解出現在壓力上界；不能推論 300 bar 是實際工業最佳壓力。

完整數據可查看 `optimization_results.csv` 及 `pareto_results.csv`。

## 7. 模型假設與限制

1. 氣體採理想氣體假設，未使用高壓下的逸度係數修正。
2. 熱容量使用固定近似值，反應熱容量變化亦視為常數；未使用完整溫度相關熱容量函數。
3. 動力學採接近平衡的現象模型，且有效參數未經實驗擬合或工業數據驗證。
4. 能源估算僅含理想等溫可逆壓縮功與進料顯熱，未含壓縮機效率、反應放熱與熱回收、壓降、冷卻、循環與排放等項目。
5. 最佳化使用有限網格搜尋；結果會受到搜尋範圍及網格解析度影響。
6. 模型以單程反應及指定進料基準進行計算，不代表完整工業製氨廠的物料與能量平衡。

## 8. 參考資料

[1] National Institute of Standards and Technology (NIST). *NIST Chemistry WebBook, SRD 69: Ammonia (CAS 7664-41-7).* Gas-phase thermochemistry and heat-capacity data.  
https://webbook.nist.gov/cgi/cbook.cgi?ID=C7664417

[2] National Institute of Standards and Technology (NIST). *NIST Chemistry WebBook, SRD 69: Nitrogen (CAS 7727-37-9).* Gas-phase thermochemistry and heat-capacity data.  
https://webbook.nist.gov/cgi/cbook.cgi?ID=C7727379

[3] National Institute of Standards and Technology (NIST). *NIST Chemistry WebBook, SRD 69: Hydrogen (CAS 1333-74-0).* Gas-phase thermochemistry and heat-capacity data.  
https://webbook.nist.gov/cgi/cbook.cgi?ID=C1333740

[4] Fogler, H. S. (2016). *Elements of Chemical Reaction Engineering* (5th ed.). Pearson.（反應工程與動力學基本概念。）

[5] Smith, J. M., Van Ness, H. C., Abbott, M. M., & Swihart, M. T. (2018). *Introduction to Chemical Engineering Thermodynamics* (8th ed.). McGraw-Hill Education.（化學平衡、熱力學性質與能量衡算基本概念。）

---

本 README 對應的模型程式及測試輸出以 2026-12-26 提供的 `Term-Project-main.zip` 版本為基礎。模型參數、假設與限制均應與實際程式版本一併閱讀。