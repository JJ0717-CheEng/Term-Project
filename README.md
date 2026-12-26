# 以哈伯製氨法為例之工業化學反應操作條件多目標最佳化系統

**Multi-objective Optimization of Operating Conditions for Industrial Chemical Reactions: A Case Study of the Haber–Bosch Process**

## 1. 專題簡介

本專題以哈伯製氨法（Haber–Bosch Process）為案例，建立一套以 Python 開發的簡化數值模擬與多目標最佳化系統。程式分析反應溫度與壓力對氨生成量及能源需求的影響，並以帕累托最佳解（Pareto optimal solutions）呈現產量與單位產氨能耗之間的取捨。

反應式：

\[
\mathrm{N_2(g)+3H_2(g)\rightleftharpoons 2NH_3(g)}
\]

本專題目前的兩項最佳化目標為：

1. 最大化氨的單程生成量。
2. 最小化單位氨產量的估算能源消耗。

> **模型範圍聲明：** 目前程式是用於課程專題的簡化模型，不是經工業數據驗證的完整製程模擬器。動力學參數目前使用示範值；能源模型只計算理想等溫可逆壓縮功與進料顯熱，尚未納入實際壓縮機效率、反應熱回收、設備散熱、循環氣體及完整流程配置。因此結果適合用來展示模型與最佳化方法，不應直接視為工廠設計數據。

## 2. 目前功能

- **化學平衡模型：** 依溫度計算平衡常數，並以數值方法求解平衡反應進度。
- **反應動力學模型：** 以簡化的「接近平衡」模型估算有限停留時間下的出口反應進度。
- **能源估算模型：** 計算理想等溫可逆壓縮功、進料升溫熱負荷及單位氨產量能耗。
- **多目標最佳化：** 掃描溫度與壓力組合，並以非支配解篩選找出 Pareto 解。
- **結果輸出與視覺化：** 輸出 CSV 結果，並繪製操作條件與最佳化結果圖。

## 3. 模型基礎與方程式

### 3.1 物料基準與反應進度

以 1 mol 氮氣及 3 mol 氫氣作為進料基準，令反應進度為 \(\xi\)：

\[
n_{N_2}=1-\xi,\qquad n_{H_2}=3-3\xi,\qquad n_{NH_3}=2\xi
\]

總莫耳數：

\[
n_{total}=4-2\xi
\]

因此，在此進料基準下，氮氣轉化率可用 \(\xi\) 表示，而氨生成量為 \(2\xi\) mol。氮氣轉化率與氨的莫耳分率是不同概念。

### 3.2 化學平衡

理想氣體假設下，分壓為：

\[
p_i=y_iP
\]

平衡常數以無因次形式表示：

\[
K_p=
\frac{(p_{NH_3}/P^\circ)^2}
{(p_{N_2}/P^\circ)(p_{H_2}/P^\circ)^3}
\]

目前程式使用定反應焓與定反應熵的 van't Hoff 近似：

\[
\ln K_p(T)=\frac{\Delta S^\circ}{R}
-\frac{\Delta H^\circ}{RT}
\]

其中 \(R\) 為氣體常數，\(\Delta H^\circ\) 與 \(\Delta S^\circ\) 為反應標準焓變及標準熵變的近似參數。程式再以數值求根方式尋找滿足 \(Q_p=K_p\) 的平衡反應進度。

### 3.3 簡化反應動力學

Arrhenius 關係式：

\[
k(T)=A_{\mathrm{eff}}\exp\left(-\frac{E_{a,\mathrm{eff}}}{RT}\right)
\]

目前採用一階接近平衡的現象模型：

\[
\frac{d\xi}{dt}=k(T)(\xi_{eq}-\xi)
\]

在停留時間 \(\tau\) 下：

\[
\xi_{out}=\xi_{eq}\left(1-e^{-k\tau}\right)
\]

其中 \(A_{\mathrm{eff}}\) 與 \(E_{a,\mathrm{eff}}\) 是有效動力學參數。此式是用來描述反應進度逐漸接近平衡的簡化模型，並非已驗證的工業鐵觸媒完整速率式。目前程式中的參數值僅供功能測試，後續應以文獻資料、合理參數範圍或敏感度分析加以改善。

### 3.4 能源估算

**理想等溫可逆壓縮功：**

\[
W_{comp}=n_{feed}RT_{in}\ln\left(\frac{P}{P_{in}}\right)
\]

本模型以 1 mol \(N_2\) 加 3 mol \(H_2\)，故 \(n_{feed}=4\) mol。

**進料顯熱：**

\[
Q_{heat}=\sum_i n_iC_{p,i}(T-T_{in})
\]

目前以常數定壓莫耳熱容量近似，使用氮氣與氫氣的固定 \(C_p\) 值。

**單位氨產量能耗：**

\[
E_{specific}=
\frac{W_{comp}+Q_{heat}}{2\xi_{out}}
\]

程式將 J/mol 換算為 kJ/mol NH\(_3\)。當氨生成量為零或非正值時，應避免進行除法並將該條件視為無效。

## 4. 程式架構

```text
Haber-Bosch-Optimization/
│
├── main.py
├── .gitignore
├── requirements.txt
├── README.md
├── DEVELOPMENT.md
├── AI_USAGE.md
│
├── models/
│   ├── __init__.py
│   ├── reaction.py
│   ├── kinetics.py
│   ├── energy.py
│   └── optimization.py
│
├── optimization_results.csv
└── pareto_results.csv
```

| 檔案 | 功能 | 對應模型 |
|---|---|---|
| `models/reaction.py` | 計算 \(K_p\)、反應商及平衡反應進度 | 化學平衡 |
| `models/kinetics.py` | 計算 Arrhenius 速率常數與出口反應進度 | 反應動力學 |
| `models/energy.py` | 計算壓縮功、加熱需求與單位能耗 | 能源估算 |
| `models/optimization.py` | 掃描操作條件、計算目標值、篩選 Pareto 解 | 多目標最佳化 |
| `main.py` | 預計整合各模組並作為程式入口 | 系統整合 |

## 5. 安裝與執行

### 5.1 環境需求

- Python 3
- NumPy
- SciPy
- pandas
- Matplotlib（若執行繪圖功能）

安裝依賴套件：

```bash
python -m pip install -r requirements.txt
```

### 5.2 執行各模組

請在專案根目錄開啟終端機，使用模組方式執行：

```bash
python -m models.reaction
python -m models.kinetics
python -m models.energy
python -m models.optimization
```

使用 `python -m models.<module>` 可讓模組內的 `from models...` 匯入路徑保持一致。

## 6. 目前測試結果

以下為目前已在開發環境中實際執行並回報的測試結果。

### 6.1 能源模型測試

測試條件：\(T=700\) K、\(P=200\) bar、\(\tau=60\) s，示範動力學參數 \(A_{eff}=10^6\)、\(E_{a,eff}=100000\) J/mol。

| 指標 | 結果 |
|---|---:|
| Compression work | 52,537.2043 J |
| Heating duty | 46,413.6750 J |
| Total energy | 98,950.8793 J |
| Ammonia produced | 1.0134 mol |
| Specific energy | 97.6419 kJ/mol NH\(_3\) |

### 6.2 多目標最佳化測試

搜尋範圍：溫度 600–800 K、壓力 100–300 bar，各取 21 個等距點，共 441 組條件。停留時間為 60 s，動力學參數仍為示範值。

- 總計算條件：441 組
- 目前找到的 Pareto 解：2 組

| Temperature (K) | Pressure (bar) | Ammonia produced (mol) | Nitrogen conversion (%) | Specific energy (kJ/mol NH\(_3\)) |
|---:|---:|---:|---:|---:|
| 710 | 300 | 1.167747 | 58.387351 | 89.168629 |
| 720 | 300 | 1.179116 | 58.955783 | 89.288443 |

程式會輸出：
- `optimization_results.csv`：所有搜尋條件的結果。
- `pareto_results.csv`：Pareto 解集合。

目前兩個 Pareto 解都位於搜尋壓力上限 300 bar，表示結果可能受到搜尋邊界影響。後續需檢查搜尋範圍、模型假設及參數敏感度，不宜直接將此結果解讀為實際工業最佳操作壓力。

## 7. Pareto 解的判斷方式

本專題最大化氨生成量，同時最小化單位氨能耗。若某一操作條件在氨生成量上不低於另一條件，且能耗不高於另一條件，並至少有一項嚴格較佳，則前者支配後者（dominates）。未被其他條件支配的解構成 Pareto 解集合。

Pareto 解不代表只有一個絕對最佳答案，而是提供不同產量與能耗取捨的候選操作策略。

## 8. 後續改進方向

1. 將定 \(\Delta H^\circ\)、定 \(\Delta S^\circ\) 的平衡近似，升級為考慮熱容量隨溫度變化的模型。
2. 為動力學參數尋找可追溯的文獻依據，或執行參數敏感度分析，避免將示範值當成真實動力學常數。
3. 改善能源模型，逐步考慮壓縮效率、反應熱、熱回收及更完整的流程能量平衡。
4. 檢查 Pareto 解集中壓力落在搜尋邊界的現象，並進行搜尋範圍與網格解析度測試。
5. 整合 `main.py`，讓使用者可以調整操作範圍並自動產生圖表及結果檔。

## 9. 參考資料

目前模型使用的反應式、平衡關係、Arrhenius 關係、理想氣體壓縮功及顯熱估算屬於化工熱力學與反應工程的基礎概念。正式提交前，應補上實際採用之教科書、資料庫或文獻的完整書目資訊，尤其是 \(\Delta H^\circ\)、\(\Delta S^\circ\)、\(C_p\) 及動力學參數的來源。

> 本 README 記錄截至 2026-12-26 的開發狀態。程式架構與功能仍在持續更新。
