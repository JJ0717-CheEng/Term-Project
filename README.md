# 以哈伯製氨法為例之工業化學反應操作條件多目標最佳化系統

**Multi-objective Optimization of Operating Conditions for Industrial Chemical Reactions: A Case Study of the Haber–Bosch Process**

GitHub Repository: <https://github.com/JJ0717-CheEng/Term-Project>

## 1. 專題目的與簡介

本專題以哈伯製氨法（Haber–Bosch Process）為案例，使用 Python 建立一套可調整操作條件的簡化反應模擬與多目標最佳化系統。使用者可以設定反應溫度、操作壓力、溫度搜尋間隔、壓力搜尋間隔及反應停留時間，程式會逐一計算各組條件下的氨生成量與單位氨產量估算能耗，再利用 Pareto 支配關係找出非支配操作條件。

哈伯製氨反應為可逆放熱反應：

$$
\mathrm{N_2(g)+3H_2(g)\rightleftharpoons 2NH_3(g)}
$$

溫度與壓力會同時影響反應平衡、反應速率及能源需求。降低溫度在熱力學上有利於放熱反應生成氨，但可能使反應速率下降；提高壓力有利於平衡往氣體莫耳數較少的氨生成方向移動，卻會增加進料壓縮功。因此，本專題將兩項互相牽制的指標納入分析：

1. **最大化氨單程生成量**（mol NH3，以指定進料基準計算）。
2. **最小化單位氨產量估算能耗**（kJ/mol NH3）。

本程式提供的是課程專題使用的簡化數值模型，並非經工業數據驗證的完整製程模擬器。結果用於比較模型假設下的操作趨勢，不應直接作為工廠設計或實際操作依據。

## 2. 主要功能

- **化學平衡計算：** 以理想氣體分壓及無因次反應商建立平衡條件，數值求解平衡反應進度。
- **溫度修正：** 使用固定反應熱容量變化 $\Delta C_p$ 的 Kirchhoff 近似，計算不同溫度下的反應焓、反應熵及平衡常數。
- **反應動力學估算：** 使用 Arrhenius 有效速率常數與一階接近平衡模型，估算指定停留時間下的出口反應進度。
- **能源估算：** 計算理想等溫可逆壓縮功及進料顯熱，並換算為單位氨產量估算能耗。
- **多目標搜尋：** 對溫度與壓力建立網格，計算所有條件，再以 Pareto 支配關係篩選非支配解。
- **結果輸出：** 產生完整計算結果 CSV、Pareto 解 CSV、Pareto 前緣圖及操作條件圖。
- **互動式輸入：** 執行 `main.py` 後可自行輸入溫度、壓力範圍與間隔，以及停留時間；直接按 Enter 可使用預設值。

## 3. 理論原理與數學模型

### 3.1 進料基準與反應進度

以 1 mol 氮氣及 3 mol 氫氣作為進料基準，初始不含氨。令反應進度為 $\xi$（mol reaction），則：

$$
n_{N_2}=1-\xi,\qquad n_{H_2}=3-3\xi,\qquad n_{NH_3}=2\xi
$$

總莫耳數為：

$$
n_{total}=4-2\xi
$$

因此，氨生成量為 $2\xi$ mol，氮氣單程轉化率為 $100\xi\%$。請注意：氨生成量是以 1 mol 氮氣及 3 mol 氫氣作為進料基準計算，並不是總進料中的氨莫耳分率。

### 3.2 化學平衡模型

假設氣體符合理想氣體行為，成分分壓為：

$$
p_i=y_iP
$$

其中 yᵢ 為成分 i 的莫耳分率，P 為總壓力。以標準壓力 P° = 1 bar 定義無因次平衡常數：

$$
K_p=\frac{(p_{NH_3}/P^\circ)^2}{(p_{N_2}/P^\circ)(p_{H_2}/P^\circ)^3}
$$

反應商 $Q_p$ 使用相同定義。平衡時：

$$
Q_p(\xi,P)=K_p(T)
$$

程式使用數值求根方法（`scipy.optimize.brentq`）求解符合上述條件的平衡反應進度 $\xi_{eq}$。

反應焓及反應熵的溫度修正採固定 $\Delta C_p$ 近似：

$$
\Delta C_p=2C_{p,NH_3}-C_{p,N_2}-3C_{p,H_2}
$$

$$
\Delta H^\circ(T)=\Delta H^\circ(T_{ref})+\Delta C_p(T-T_{ref})
$$

$$
\Delta S^\circ(T)=\Delta S^\circ(T_{ref})+\Delta C_p\ln\left(\frac{T}{T_{ref}}\right)
$$

再計算平衡常數：

$$
\ln K_p(T)=\frac{\Delta S^\circ(T)}{R}-\frac{\Delta H^\circ(T)}{RT}
$$

主要熱化學參數如下：

| 參數 | 程式採用值 |
|---|---:|
| 參考溫度 $T_{ref}$ | 298.15 K |
| $\Delta H^\circ(T_{ref})$ | −91,880 J/mol reaction |
| $\Delta S^\circ(T_{ref})$ | −198.11 J/(mol reaction·K) |
| $C_{p,N_2}$ | 29.1 J/(mol·K) |
| $C_{p,H_2}$ | 28.8 J/(mol·K) |
| $C_{p,NH_3}$ | 35.1 J/(mol·K) |
| $\Delta C_p$ | −45.30 J/(mol reaction·K) |
| 氣體常數 $R$ | 8.314462618 J/(mol·K) |

### 3.3 簡化反應動力學

程式以 Arrhenius 關係式計算有效速率常數：

$$
k(T)=A_{eff}\exp\left(-\frac{E_{a,eff}}{RT}\right)
$$

再使用一階接近平衡模型描述反應進度隨時間接近平衡值的現象：

$$
\frac{d\xi}{dt}=k(T)(\xi_{eq}-\xi)
$$

在停留時間 $\tau$ 下，出口反應進度為：

$$
\xi_{out}=\xi_{eq}\left(1-e^{-k\tau}\right)
$$

因此：

$$
n_{NH_3,out}=2\xi_{out},\qquad X_{N_2}=100\xi_{out}\%
$$

預設示範參數為 Aeff = 1.0 × 10^6 s⁻¹、Eaeff = 100000 J/mol，預設停留時間為 60 s。有效動力學參數是示範設定，並非由本專題實驗擬合，也不是經驗證的工業鐵觸媒完整速率式。

### 3.4 能源估算模型

**（1）理想等溫可逆壓縮功**

$$
W_{comp}=n_{feed}RT_{in}\ln\left(\frac{P}{P_{in}}\right)
$$

其中總進料 $n_{feed}=4$ mol、入口溫度 $T_{in}=298.15$ K、入口壓力 $P_{in}=1$ bar。

**（2）進料顯熱**

$$
Q_{heat}=\left(n_{N_2,feed}C_{p,N_2}+n_{H_2,feed}C_{p,H_2}\right)(T-T_{in})
$$

其中氮氣進料量為 1 mol、氫氣進料量為 3 mol，熱容量採固定近似值。

**（3）單位氨產量估算能耗**

$$
E_{specific}=\frac{W_{comp}+Q_{heat}}{n_{NH_3,out}}\times10^{-3}
$$

分子以 J 計算，結果換算為 kJ/mol NH3。若氨生成量為零，單位氨能耗沒有定義，程式會避免進行除以零的計算。

### 3.5 多目標最佳化與 Pareto 解

本專題使用溫度及壓力作為決策變數，對設定範圍進行網格搜尋。每一組操作條件均計算：

- 氨生成量（越大越好）。
- 單位氨產量估算能耗（越小越好）。

若條件 A 的氨生成量不低於條件 B，且 A 的單位能耗不高於 B，並且至少一項嚴格較佳，則稱 A 支配 B。未被其他條件支配的條件即為 Pareto 非支配解。Pareto 解呈現產量與能耗之間的取捨，不代表只有一個絕對最佳答案。

## 4. 程式架構

```text
Term-Project/
├── main.py
├── requirements.txt
├── README.md
├── DEVELOPMENT.md
├── AI_USAGE.md
├── docs/
│   └── MODEL_NOTES.md
├── .gitignore
├── models/
│   ├── __init__.py
│   ├── reaction.py
│   ├── kinetics.py
│   ├── energy.py
│   ├── optimization.py
│   └── visualization.py
└── results/
    ├── baseline/
    │   ├── baseline_optimization_results.csv
    │   ├── baseline_pareto_results.csv
    │   ├── baseline_operating_map.png
    │   └── baseline_pareto_front.png
    └── latest/
        ├── optimization_results.csv
        ├── pareto_results.csv
        ├── operating_map.png
        └── pareto_front.png
```

| 檔案 | 主要功能 | 對應原理或工作 |
|---|---|---|
| `main.py` | 讀取使用者設定、呼叫各模組、輸出資料與圖表 | 主程式流程整合與輸入檢查 |
| `models/reaction.py` | 計算反應焓變（ΔH°）、反應熵變（ΔS°）、平衡常數（Kp）、反應商（Qp）及平衡反應進度 | 化學熱力學、平衡及數值求根 |
| `models/kinetics.py` | 計算 Arrhenius 有效速率常數及出口反應進度 | 反應動力學近似 |
| `models/energy.py` | 計算壓縮功、進料顯熱及單位氨能耗 | 能量衡算與理想氣體壓縮 |
| `models/optimization.py` | 評估每組溫度、壓力條件並篩選 Pareto 解 | 網格搜尋及非支配解判斷 |
| `models/visualization.py` | 繪製 Pareto 前緣（含局部放大）及操作條件圖 | Matplotlib 資料視覺化 |
| `docs/MODEL_NOTES.md` | 集中記錄模型假設、方程式及限制 | 模型規格備忘 |

## 5. 安裝與使用方式

### 5.1 環境需求

- Python 3
- NumPy
- SciPy
- pandas
- Matplotlib

在專案根目錄開啟終端機，安裝必要套件：

```bash
python -m pip install -r requirements.txt
```

### 5.2 執行程式

在專案根目錄執行：

```bash
python main.py
```

程式會依序詢問下列參數。直接按 Enter 可使用方括號內的預設值。

| 輸入項目 | 預設值 | 單位 | 說明 |
|---|---:|---|---|
| 最低溫度 | 600 | K | 搜尋溫度下限 |
| 最高溫度 | 800 | K | 搜尋溫度上限 |
| 溫度間隔 | 0.5 | K | 相鄰溫度測試點的間隔 |
| 最低壓力 | 100 | bar | 搜尋壓力下限 |
| 最高壓力 | 300 | bar | 搜尋壓力上限 |
| 壓力間隔 | 5 | bar | 相鄰壓力測試點的間隔 |
| 停留時間 | 60 | s | 反應器停留時間 |

輸入範圍必須合理且可由指定間隔整除；溫度需不低於能源模型的入口溫度 298.15 K，壓力需不低於 1 bar，間隔及停留時間需為正值。程式會檢查數值格式、範圍順序及間隔是否可整除；若輸入低於能源模型可計算範圍，模型會回報錯誤。有效動力學參數 $A_{eff}$ 與 $E_{a,eff}$ 目前固定為程式內的示範值，不由使用者輸入。

預設搜尋會建立 401 個溫度點及 41 個壓力點，共：

$$
401\times41=16,441\text{ 組操作條件}
$$

搜尋點數會隨使用者設定改變；間隔越小，計算量通常越大。

### 5.3 輸出檔案

程式執行完成後會在 `results/latest/` 資料夾產生或更新：

| 檔案 | 內容 |
|---|---|
| `results/latest/optimization_results.csv` | 所有溫度與壓力組合的計算結果 |
| `results/latest/pareto_results.csv` | 所有非支配操作條件 |
| `results/latest/pareto_front.png` | 氨生成量與單位能耗的整體關係，以及 Pareto 區域局部放大圖 |
| `results/latest/operating_map.png` | 溫度、壓力與氨生成量的等高填色圖 |

**注意：** 每次執行會覆寫 `results/latest/` 中的四個輸出檔。初期基準資料保存在 `results/baseline/`，不會被主程式覆寫。

## 6. 執行結果與分析

### 6.1 預設設定

目前預設設定為：溫度 600–800 K、間隔 0.5 K；壓力 100–300 bar、間隔 5 bar；停留時間 60 s。此設定共計 16,441 組操作條件。以目前專案輸出的 `results/latest/optimization_results.csv` 與 `results/latest/pareto_results.csv` 核對，完整搜尋資料有 16,441 筆，Pareto 解有 9 筆。

### 6.2 Pareto 解

下表列出目前預設設定下的 9 組非支配解。氨生成量以 1 mol 氮氣及 3 mol 氫氣的進料基準表示。

| 溫度 (K) | 壓力 (bar) | 氨生成量 (mol) | 氮氣轉化率 (%) | 單位能耗 (kJ/mol NH3) |
|---:|---:|---:|---:|---:|
| 705.0 | 300 | 0.909791 | 45.489525 | 113.816204 |
| 705.5 | 300 | 0.910250 | 45.512523 | 113.822136 |
| 706.0 | 300 | 0.910650 | 45.532478 | 113.835670 |
| 706.5 | 300 | 0.910988 | 45.549409 | 113.856748 |
| 707.0 | 300 | 0.911267 | 45.563339 | 113.885311 |
| 707.5 | 300 | 0.911486 | 45.574291 | 113.921302 |
| 708.0 | 300 | 0.911646 | 45.582288 | 113.964662 |
| 708.5 | 300 | 0.911747 | 45.587356 | 114.015334 |
| 709.0 | 300 | 0.911790 | 45.589520 | 114.073259 |

目前 9 組 Pareto 解的壓力都位於搜尋上限 300 bar。這表示在目前模型、目標函數及搜尋範圍內，非支配解出現在壓力上界；**不能將 300 bar 解讀為真實工業製程的最佳壓力**。理想氣體假設、簡化動力學及能源模型均會影響結果。

### 6.3 圖表

**Pareto 前緣與局部放大圖**

![Pareto front](results/latest/pareto_front.png)

**操作條件圖**

![Operating map](results/latest/operating_map.png)

## 7. 模型假設與限制

1. **理想氣體假設：** 使用理想氣體分壓近似，未以逸度係數修正高壓下的非理想性。
2. **熱容量近似：** 使用固定熱容量及固定 $\Delta C_p$，沒有使用完整的溫度相關熱容量函數。
3. **動力學簡化：** 使用一階接近平衡的現象模型；有效指前因子與有效活化能為示範參數，未經實驗擬合或工業數據驗證。
4. **能源範圍有限：** 只估算理想等溫可逆壓縮功及進料顯熱，未納入壓縮機效率、反應熱回收、冷卻負荷、壓降、循環氣體、排放及完整設備流程。
5. **單程模型：** 以指定進料基準計算單程反應，未模擬工業製程中的未反應氣體回收與循環。
6. **有限網格搜尋：** Pareto 解會受到搜尋上下限及網格間隔影響；搜尋邊界上的結果不能直接視為實際製程最佳操作條件。

因此，本專題適合用於教學、模型比較及操作趨勢分析，不應作為工業設備設計、安全評估或現場操作設定的依據。

## 8. 參考資料

[1] National Institute of Standards and Technology (NIST). *NIST Chemistry WebBook, SRD 69: Ammonia (CAS 7664-41-7).* Gas-phase thermochemistry and heat-capacity data. <https://webbook.nist.gov/cgi/cbook.cgi?ID=C7664417>

[2] National Institute of Standards and Technology (NIST). *NIST Chemistry WebBook, SRD 69: Nitrogen (CAS 7727-37-9).* Gas-phase thermochemistry and heat-capacity data. <https://webbook.nist.gov/cgi/cbook.cgi?ID=C7727379>

[3] National Institute of Standards and Technology (NIST). *NIST Chemistry WebBook, SRD 69: Hydrogen (CAS 1333-74-0).* Gas-phase thermochemistry and heat-capacity data. <https://webbook.nist.gov/cgi/cbook.cgi?ID=C1333740>

[4] Fogler, H. S. (2016). *Elements of Chemical Reaction Engineering* (5th ed.). Pearson.（反應工程與動力學基本概念。）

[5] Smith, J. M., Van Ness, H. C., Abbott, M. M., & Swihart, M. T. (2018). *Introduction to Chemical Engineering Thermodynamics* (8th ed.). McGraw-Hill Education.（化學平衡、熱力學性質與能量衡算基本概念。）

---

本文件所列的數值結果對應目前專案內的預設輸出資料。若更改使用者輸入的搜尋範圍、間隔或停留時間，輸出數據及 Pareto 解也會隨之改變。
