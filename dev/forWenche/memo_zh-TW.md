# 給 Wenche 的備忘錄：用有限頻率核做 Vp、Vs 層析成像

**Nobuaki Fuji，與 Claude（Anthropic 的 AI 助理）合寫**

版本：2026-12-22。法文版：[memo_fr.md](memo_fr.md)（內容相同）。

這份備忘錄說明如何在你自己的叢集上計算層析成像的矩陣 $A$：走時和振幅、Vp 和 Vs、Z、R、T 三個分量。程式在 flexOPT 的 `dev/forWenche/`。第 8 節（解析度與層析濾波）主要是寫給 Frédéric 的。我們沒有用你的資料做任何計算。

## 1. 整體流程

![工作流程](figures/fig1_workflow_zh-TW.png)

*圖 1：工作流程。虛線框是你的資料和選擇；藍色是 flexOPT；綠色是反演和解析度分析。全部都用 Julia。*

1. **量測**：用互相關量測走時差 $d$（和振幅），並為每個「地震–測站–分量–震相」準備一個時間窗。
2. **選擇**濾波器、一維模型和體素，全部寫在同一個設定檔裡。
3. **計算 SGT**（應變格林張量）。需要的最高頻率取決於你的濾波器。
4. **即時（on the fly）計算 $A$**：算出每筆資料的香蕉甜甜圈核，對體素積分，然後丟掉核。只保留 $A$，每個地震一個 HDF5 檔。
5. **反演**，再計算**解析度**。這兩步不再需要 SGT。

$$d_i=\sum_j A_{ij}\,m_j,\qquad A_{ij}=\int_{V_j}K_i(\mathbf r)\,dV$$

- $i$：一筆量測（地震、測站、分量、震相、走時或振幅）
- $j$：體素 × 參數（$\delta\ln V_p$ 或 $\delta\ln V_s$）
- $d_i = T_{obs}-T_{ref}$，**觀測比參考波形晚到為正**；振幅則是 $d_i=\ln(A_{obs}/A_{ref})$

## 2. 從波形的 Fréchet 導數到走時的香蕉甜甜圈核

很多人熟悉其中一個，但不清楚兩者的關係。其實走時核就是**波形核對時間的加權積分**。

![從波形核到走時核](figures/fig2_waveform_to_traveltime_zh-TW.png)

*圖 2：用 flexOPT 在 PREM 上算出的真實例子（S 波，T 分量，震源深度 600 km，震央距 60°，週期 ≥ 50 秒，$\delta\ln V_s$）。(a) 參考波形和權重 $J(t)$。(b) 三個時刻的波形核（大圓剖面）。(c) 對時間加權積分之後的走時核。(d) 走時核在路徑中點的橫切面。(e)、(f) (d) 圖中圓圈（射線上）和方塊（射線外）兩點的波形核，與權重 $J$ 比較；每條曲線各自除以時間窗內的最大值。藍色表示速度變快時波提早到達。灰色區域是時間窗，虛線是射線。*

1. **波形核** $K_u(\mathbf r,t)$：在 $\mathbf r$ 點有一個小的速度異常時，波形在時間 $t$ 的變化。每個 $\mathbf r$ 點都對應一條隨時間變化的波形。

   $$\delta u(t)=\int K_u(\mathbf r,t)\,\delta\ln V_s(\mathbf r)\,dV$$

2. **互相關走時差**在擾動很小時，是 $\delta u$ 的線性加權（$W$ 是你的時間窗，$\dot u$ 是參考波形的時間導數）：

   $$\delta T=\int J(t)\,\delta u(t)\,dt,\qquad J(t)=-\frac{W(t)\,\dot u(t)}{\int W\,\dot u^2\,dt}$$

   檢查：如果波形整個晚到 $\tau$，則 $\delta u\approx-\tau\,\dot u$，代入得到 $\delta T=\tau$。

3. 把兩式合併，每個 $\mathbf r$ 點就只剩一個數字，這就是香蕉甜甜圈核：

   $$K_T(\mathbf r)=\int J(t)\,K_u(\mathbf r,t)\,dt$$

**為什麼中間有洞？** 射線上的散射波和直達 S 波同時到達，形狀接近 $\ddot u$，和 $\dot u$ 正交，正負互相抵消，所以積分很小：它主要改變振幅，不太改變走時。離開射線一點，散射波稍微晚到，就和 $\dot u$ 有重疊，積分變大。在這個例子裡，射線上的值大約是方塊那一點的五分之一；它不是剛好為零，因為週期很長，而且時間窗是有限的。

圖 (d) 底部、靠近 CMB 的藍色區域也不是錯誤：ScS 大約在 1080 秒到達，有一部分進入了這個時間窗。**時間窗裡有什麼波，核就對什麼敏感。**

**實際的意義：**

- 你的濾波器和時間窗會進入 $u$、$W$、$J$，因此**直接改變核的形狀**。
- 振幅核用的是**同一個** $K_u$，只是把權重換成 $J_A=W\,u/\int W\,u^2\,dt$。加上振幅不需要額外的 SGT。

## 3. 請你決定的事項

請複製 `dev/forWenche/config_example.jl` 再修改。檔案裡標有 `[SGT]` 的值，改了就必須重算 SGT；其他的值，改了只需要重算 $A$。

| 選擇 | 設定檔中的名稱 | 我們的建議 |
|---|---|---|
| **a. 濾波器** | `filter`：種類、轉角頻率、極點數、單向或來回濾波 | 必須和資料用的**完全相同**。`poles` 就是 `scipy.signal.butter` 的 N、ObsPy 的 `corners`、SAC 的 `n`，指單向濾波一次的值 |
| **b. 參考波形** | `stf`、`record`、`attenuation` | 震源時間函數、訊號種類（位移、速度或加速度）和 Q，都要和你的合成波形相同 |
| **c. 一維模型** | `model` | 和 $T_{ref}$ 用同一個模型。PREM 可以直接使用（沒有海洋層） |
| **d. 算子** | `scheme`、`h` | 週期 ≥ 20 秒時，用 OPT5 和 `h = 10.0`（見第 4 節） |
| **e. 時間窗** | CSV 的欄位、`ramp` | 從發震時刻起算的秒數（如果 `stf` 以矩心時間為中心，就從矩心時間起算） |
| **f. 體素** | `layers`、`dlat`、`quadKm` | 見第 5 節 |
| **g. 振幅** | `amplitude = true` | 可以一起計算，但反演請先只用走時：振幅還受 Q、震源強度和測站增益影響 |
| **h. $C_d$、$C_m$、平滑、地震與測站修正項** | 反演時才決定 | 可以之後再選（見第 7 節） |

開始計算之前，請確認三件事：

- 如果你的資料是**兩個測站之間的差**（多測站互相關）或兩個震相之間的差（ScS−S），$A$ 的那一列就是兩列相減：請把兩筆量測都放進 CSV，算完之後再相減。
- 請列出**已經做過的修正**（橢率、地殼、地形、重新定位），避免重複修正。程式假設地球是球形，測站都在地表。
- 全球只用一個一維模型最一致。如果要用幾個區域的一維模型，每個模型都要一套 SGT，而且 $T_{ref}$ 必須和核用同一個模型計算。

### 資料表格

一個 CSV 檔，每筆量測一列，格式見 [pairs_template.csv](pairs_template.csv)（裡面的數字是虛構的）：

- **地震**：編號、發震時刻、緯度、經度、深度、矩張量六個分量，順序是 $M_{rr}, M_{tt}, M_{pp}, M_{rt}, M_{rp}, M_{tp}$（GCMT 慣例，單位 N·m）
- **測站**：台網、站名、緯度、經度、高程
- **量測**：分量（Z、R 或 T）、震相、時間窗起點與終點、走時差、$\sigma$、互相關係數、$\delta\ln A$ 和它的 $\sigma$（沒有就留空）、分組名稱

## 4. 從濾波器到 SGT

**為什麼 SGT 取決於濾波器？** Butterworth 濾波器不是突然截斷的，轉角頻率以上還有能量通過，所以 SGT 必須算到更高的頻率。程式會把最高頻率定在濾波器降到 2 % 的地方。例如 0.01–0.04 Hz（25–100 秒）、4 個極點、來回濾波，SGT 要算到 0.062 Hz（16 秒）。極點數更少，或只做單向濾波，就要算到更高。

濾波器本身**不是**加在 SGT 上，而是加在權重 $J$ 和 $J_A$ 上。所以只要最高頻率足夠（這時請固定 `sgtFmax`），你可以用同一套 SGT 試不同的濾波器、時間窗或震源時間函數，只要重做 w2。

**需要計算什麼？** 在一維模型裡，SGT 只取決於震源深度、半徑和角距離。所以需要：

- 一份接收端 SGT（作用在地表的力），所有測站、所有分量共用；
- 每個**不同的震源深度**一份震源端 SGT。`depthStep = 5.0` 會把深度四捨五入到 5 km，減少份數。

SGT 的儲存量大約和最高頻率的**三次方**成正比，所以請選你真正需要的最短週期。

合成波形的精度（PREM，彈性，週期 ≥ 20 秒，震源深度 500 km，與參考解的相對誤差）：

| 算子 | 徑向間隔 | P-SV 誤差 | SH 誤差 | 單核 CPU 時間 |
|---|---|---|---|---|
| OPT3 | 5 km | 7.2 % | 0.13 % | 264 s |
| OPT5 | 10 km | 0.58 % | 0.027 % | 180 s |
| OPT5 | 5 km | 0.047 % | 0.0006 % | 356 s |

只要用到 Z 或 R 分量，就應該選 OPT5。只用 T 分量的 S 波時，OPT3 就夠了。

## 5. 體素

5° × 5° 的體素太大：5° 在 CMB 是 300 km，在地表附近是 550 km，而 25 秒 S 波在 CMB 的波長只有 180 km。我們建議**最下面 1000 km 用 2°（在 CMB 是 120 km），上面用 4°**，這就是範例設定檔的設定。每個體素的面積幾乎相同，不會在兩極變小。

只要反演時有平滑，體素比解析度小並沒有問題。反過來就不行：**計算之後可以合併體素，但永遠不能再細分**。核的計算時間和體素大小關係不大，因為積分點的間隔（`quadKm`）是由波長決定的；變大的主要是 $A$ 的檔案。

$N=2\times$ 體素數（Vp 和 Vs）。$A$ 用單精度，下表是**一種**觀測量的大小（如果也保留振幅就乘以 2）。$G=A^TC_d^{-1}A$ 用雙精度，只存對稱的一半：

| 範圍 | 體素 | $N$ | $A$，10 萬筆資料 | $A$，100 萬筆資料 | $G$ |
|---|---|---|---|---|---|
| CMB 以上 500 km，10 層 | 2° | 206 240 | 82 GB | 825 GB | 170 GB |
| 地函，23 層 | 5° | 75 992 | 30 GB | 304 GB | 23 GB |
| **地函，23 層** | **下 2°，上 4°** | **273 216** | **109 GB** | **1.1 TB** | **299 GB** |
| 地函，23 層 | 全部 2° | 474 352 | 190 GB | 1.9 TB | 900 GB |

用這樣的體素，我們保留 $A$，用 LSQR 反演，不形成 $G$。但是 $G$ 的所有**非對角項**（體素之間、Vp 和 Vs 之間的取捨）都有考慮到，因為 LSQR 用的是完整的 $A$。

![體素與射線](figures/fig3_voxels_zh-TW.png)

*圖 3：S（黑色實線）和 ScS（橘色虛線）在 PREM 中的射線，震源深度 600 km，震央距 65°。網格只是示意。*

**即使你只關心 CMB 附近，也請在整個地函都放體素。** 上方地函的異常也會影響你的資料；如果沒有體素吸收它們，就會被錯誤地投影到 CMB 附近。否則，就必須先用已有的三維模型修正資料。差分走時（ScS−S、PcP−P）可以減少這個影響，但不能完全消除。

## 6. 執行計算

請先安裝 flexOPT（第 10 節）。所有指令都在 `flexOPT` 資料夾裡執行。

### 步驟 w0：檢查計算的大小

```sh
cp dev/forWenche/config_example.jl my_config.jl      # 然後修改 pairsFile、outDir、filter 等
julia +1.12 --project=. -t 4 dev/forWenche/run.jl w0 --config=my_config.jl
```

`w0` 會顯示最高頻率、SGT 和 $A$ 的大小、需要的記憶體，以及 SGT（`disks`）和地震（`events`）的編號清單。它也會準備求解器的矩陣，所以在送出平行的 job **之前，請先執行一次**。設定檔裡的 `pairsFile` 和 `outDir` 請寫完整路徑。

### 步驟 w1：SGT

```sh
julia +1.12 --project=. -t 32 dev/forWenche/run.jl w1 --config=my_config.jl            # 全部
julia +1.12 --project=. -t 32 dev/forWenche/run.jl w1 --config=my_config.jl --job=1    # 只算第 1 個
```

每個頻率寫成一個獨立的檔案。如果 job 中斷，再執行同一個指令，就會從中斷的地方繼續。

### 步驟 w2：即時計算 $A$

```sh
julia +1.12 --project=. -t 32 dev/forWenche/run.jl w2 --config=my_config.jl --job=1    # 第 1 個地震
```

對每個積分點 $\mathbf r$、每個頻率 $\omega_k$、每筆量測 $i$：

1. 由 SGT 內插和旋轉，得到震源產生的應變 $\varepsilon^S$，以及在測站施力產生的應變 $\varepsilon^R$（互易性）；
2. 把兩者組合成波形核 $K(\mathbf r,\omega_k)=-\varepsilon^R:\delta C:\varepsilon^S$，其中 $\delta C$ 對應 $\delta\ln V_p$ 或 $\delta\ln V_s$（另一個速度和密度固定不變）；
3. 對頻率和體素內的點求和：

$$A_{ij}=\mathrm{Re}\sum_k c_{ik}\int_{V_j}K(\mathbf r,\omega_k)\,dV,\qquad c_{ik}\propto F(\omega_k)\int J_i(t)\,e^{i\omega_k t}\,dt$$

$F$ 包含濾波器和震源時間函數。$J_i$ 是第 2 節的權重，用於走時或振幅。Z、R、T 分量的差別只在於測站施力的方向。

### 在叢集上（Slurm）

請在 `dev/forWenche/slurm/submit.sh` 裡修改分割區、記憶體和時間，再填入 `w0` 給的兩個數字：

```sh
export JULIA_DEPOT_PATH=/你的大磁碟/julia_depot
bash dev/forWenche/slurm/submit.sh my_config.jl SGT的數目 地震的數目
```

每份 SGT 一個 job，然後每個地震一個 job。我們沒有機會在真正的叢集上測試這個腳本，請先用一個地震試試看。

**計算時間的估計**（由我們的小型測試外推，請用你的第一個地震確認）：以範例設定來說，每份 SGT 需要幾個核心小時；w2 對每個測站的每個分量，大約需要一個核心分鐘。10 萬筆量測大約是 2000 核心小時。同一個測站、同一個分量的多個震相，只比一個震相多一點點時間。

### 檔案內容

| 檔案 | 名稱 | 內容 |
|---|---|---|
| `A/<地震>.h5` | `A_dT`、`A_dlnA` | 資料筆數 × $N$，單精度，**未加權**；單位是秒和無單位，對應 $\delta\ln V=1$ |
| | `dT_s`、`sigma_dT_s`、`dlnA`、`sigma_dlnA` | 你的量測（沒有就是 NaN） |
| | `net`、`sta`、`component`、`phase`、`group`、`window_s` | 每一列的說明 |
| `voxels.h5` | `bounds`、`volume_km3` | 每個體素的半徑、緯度、經度範圍，以及體積 |
| | `parameter`、`voxel` | 第 $j$ 個未知數：1 = $\delta\ln V_p$，2 = $\delta\ln V_s$；體素編號 |
| | `config`、`commit` | 你的設定和 flexOPT 的版本 |

未知數的順序是：先是全部的 $\delta\ln V_p$，再來是全部的 $\delta\ln V_s$。用 Julia 讀取：

```julia
using JLD2
A, d = jldopen(f -> (f["A_dT"], f["dT_s"]), "A/EXAMPLE_1.h5")      # A：（N, 資料筆數）
```

所以在 Julia 裡，每一**直行**（column）是一筆量測。用 Python（h5py）讀同樣的檔案時，方向相反：（資料筆數, $N$）。

## 7. 反演

$$\hat m=\left(A^TC_d^{-1}A+C_m^{-1}+\lambda^2D^TD\right)^{-1}A^TC_d^{-1}d$$

`invert_and_filter.jl` 用 LSQR 解這個系統，不會形成 $A^TC_d^{-1}A$：

```sh
julia +1.12 --project=. -t 32 dev/forWenche/invert_and_filter.jl invert 資料夾 \
      --sigma-m=0.01 --lam=100 --out=model.h5
```

- 「資料夾」就是你的 `outDir`。`--sigma-m` 是 $\delta\ln V$ 的先驗標準差（$C_m=\sigma_m^2 I$），`--lam` 是相鄰體素差 $D$ 的權重 $\lambda$。上面的數值只是例子，請畫 L 曲線來選擇。
- $C_d=\mathrm{diag}(\sigma_i^2)$ 來自 CSV。$\sigma_i$ 可以由訊噪比、互相關係數或鄰近測站的一致性估計。
- 每個地震一個修正項（發震時刻、位置），每個測站也有一個修正項，會同時反演。加上 `--event-term=0 --station-term=0` 就可以去掉。
- `--observable=` 可以選 `dT`、`dlnA` 或 `both`。
- **記憶體**：$A$ 不必整個放進記憶體。放得下的部分由系統留在記憶體裡，其餘的在每次疊代時從磁碟重新讀取。在我們 4 核心、15 GB 記憶體的機器上，用範例網格，10 GB 的 $A$ 全部在記憶體裡時，每次疊代大約 0.3 秒；20 GB 的 $A$ 要從磁碟重讀時，大約 13 秒。通常需要幾百次疊代，所以請盡量用記憶體大於 $A$ 的節點。

**不必重算 $A$ 就能改變的**：$C_d$、刪除壞資料、各震相的權重、地震與測站修正項、$C_m$、平滑。**必須重算 $A$ 的**：濾波器、時間窗、震源時間函數、一維模型、更細的體素。

## 8. 解析度與層析濾波（給 Frédéric）

得到的模型不是真實的地球，而是透過層析成像看到的地球。把第 7 節公式裡的 $d$ 換成 $A\,m_{true}$ 加上雜訊 $n$：

$$\hat m=R\,m_{true}+A^{\dagger}n,\qquad R=A^{\dagger}A,\qquad A^{\dagger}=\left(A^TC_d^{-1}A+C_m^{-1}+\lambda^2D^TD\right)^{-1}A^TC_d^{-1}$$

$R$ 就是**解析度矩陣**。要拿一個三維模型（例如地球動力學模型）和層析成像比較，必須先過濾它：應該比較 $\hat m$ 和 $R\,m_{3D}$，而不是 $m_{3D}$（Ritsema et al., 2007）。

**不需要真的算出 $R$。** $N\approx270\,000$ 時，它大約佔 600 GB。只要先算出合成資料 $d_{syn}=A\,m_{3D}$，再用**和真實資料完全相同的方式**反演，結果就是 $R\,m_{3D}$。

```sh
julia +1.12 --project=. -t 32 dev/forWenche/invert_and_filter.jl filter 資料夾 \
      --input=m3d.h5 --sigma-m=0.01 --lam=100 --out=filtered.h5
```

- `m3d.h5` 裡有一個向量 `m`：$N$ 個數值，先 $\delta\ln V_p$ 再 $\delta\ln V_s$，是每個體素內的平均值，而且**必須相對於核所用的同一個一維模型**。程式裡的 `voxelAverage` 函數可以計算這個平均（例子見下面）。
- $C_d$、$\sigma_m$、$\lambda$、地震與測站修正項都要和真正的反演相同，因為 $R$ 取決於所有這些選擇。
- `--noise` 會加上標準差為 $\sigma_i$ 的高斯雜訊。用不同的 `--seed` 重複幾次，就能看出過濾後的哪些構造不受雜訊影響（Freissler et al., 2020）。

如果有兩個函數 `dlnVp(r, lat, lon)` 和 `dlnVs(r, lat, lon)`（單位是 km 和度），可以這樣準備 `m3d.h5`：

```julia
include(abspath("dev/forWenche/invert_and_filter.jl"))
b = readData("資料夾/voxels.h5", "bounds")
jldsave("m3d.h5"; m = vcat(voxelAverage(dlnVp, b), voxelAverage(dlnVs, b)))
```

另外兩種用法：

- `spike 資料夾 --lat=0 --lon=180 --radius=3600 --par=Vs`：只有一個體素有異常時的結果（$R$ 的一個直行，column）。可以看到它往哪些方向擴散，以及有多少 Vs 漏到 Vp。
- `matrix 資料夾`：完整的 $R$，只適合小網格（大約 30 000 個未知數以下）。

**限制**：這個濾波假設計算 $A$ 的理論是正確的（在一維模型附近的線性擾動），不包含強烈三維不均勻性造成的誤差。要評估這種誤差，需要三維合成地震圖，並用和資料相同的方法量測。

## 9. 已經檢查的項目

測試 `w3` 把 $A$ 的一列對某個區域的所有體素求和，再和直接量測的結果比較：在這個區域把 Vp（或 Vs）改變 0.1 %，重新計算地震圖，然後量測。設定：含 Q 的 PREM，OPT5，徑向間隔 10 km，0.005–0.02 Hz（50–200 秒）、4 個極點、來回濾波，震源深度 500 km，震央距 60°。

| 區域 | 資料，參數 | 互相關 $\delta T$ (s) | 線性公式 $\delta T$ (s) | 由 $A$ 得到的 $\delta T$ (s) | $A$ 與線性公式的差 | $\delta\ln A$ 的差 |
|---|---|---|---|---|---|---|
| 3630–5600 km | P，Z 分量，Vp | −0.416 | −0.430 | −0.430 | 0.1 % | 0.8 % |
| 3630–5600 km | P，R 分量，Vp | −0.430 | −0.435 | −0.435 | 0.1 % | 0.1 % |
| 3630–5600 km | S，R 分量，Vs | −0.611 | −0.615 | −0.619 | 0.6 % | 1.8 % |
| 3630–5600 km | S，T 分量，Vs | −0.744 | −0.747 | −0.747 | 0.1 % | 5.1 % |
| 3630–5600 km | S，Z 分量，Vs | −0.214 | −0.189 | −0.163 | 14 % | 10 % |
| 整個地函 | P，Z 分量，Vp | −0.532 | −0.554 | −0.551 | 0.5 % | 45 % |
| 整個地函 | P，R 分量，Vp | −0.547 | −0.559 | −0.551 | 1.4 % | 37 % |
| 整個地函 | S，R 分量，Vs | −0.912 | −0.918 | −0.908 | 1.0 % | 44 % |
| 整個地函 | S，T 分量，Vs | −1.005 | −1.008 | −1.010 | 0.2 % | 53 % |
| 整個地函 | S，Z 分量，Vs | −0.725 | −0.678 | −0.710 | 4.7 % | 37 % |

- **走時**：P 波和 S 波在主要分量上，$A$ 和第 2 節的線性公式相差在 1.5 % 以內。Z 分量的 S 波比較差（5 到 14 %），因為它很弱，而且時間窗裡混有其他波。
- **請選乾淨的時間窗。** 對孤立的震相，互相關和線性公式相差 0.3 到 4 %；對 Z 分量的 S 波則相差 7 到 13 %。
- **振幅**：在下部地函很好（0.1 到 10 %），但是**如果包含震源所在的體素就不正確**（總和相差 37 到 53 %），因為那裡的應變是奇異的。去掉震源所在的那一層，Z 分量的 P 波就回到 0.4 %。所以在每一列振幅資料裡，請把該地震震源周圍體素的值設為零。
- 交叉影響（Vs 對 P 波、Vp 對 T 分量的 S 波）非常小，它們的相對值不可靠。
- 從 CSV 到 $A$ 的 HDF5 檔的完整流程，已經用一個小例子跑過。濾波器和 `scipy` 的結果相同。在一個 624 個未知數的合成問題上，用 LSQR 做的層析濾波和直接算出的 $R\,m$ 相差 $3\times10^{-5}$。

**還沒有檢查的**：比 50 秒更短的週期、ScS、繞射波（Pdiff、Sdiff）、Slurm 腳本、macOS 和 Windows。在正式計算之前，請先在你的機器上執行 `w3`，再用你的頻帶計算一個地震，`quadKm` 取兩個值（例如 100 和 60）：$A$ 應該幾乎不變。

```sh
julia +1.12 --project=. -t 4 dev/forWenche/run.jl w3      # 第一次大約需要一小時
```

## 10. 安裝 flexOPT

### 筆電（macOS 或 Linux）

```sh
curl -fsSL https://install.julialang.org | sh      # 安裝 juliaup，之後重新開啟終端機
juliaup add 1.12
git clone https://github.com/seismobassoon/flexOPT.jl flexOPT
cd flexOPT
julia +1.12 --project=. -e 'using Pkg; Pkg.instantiate()'
julia +1.12 --project=. dev/spherical1DelasticKernel/run.jl k1     # 測試
```

請用 Julia **1.12**。第一次安裝要下載並編譯很多套件，需要大約 6 GB 磁碟空間；我們在 4 核心的 Linux 機器上，光編譯就花了 17 分鐘。測試 `k1` 會在 PREM 上檢查 SGT（互易性、內插精度），大約需要 4 分鐘；`reciprocity ... worst relative difference` 應該在 $10^{-10}$ 左右。

如果你以前下載過 flexOPT，請先 `git pull`：2026-12-17 到 2026-12-22 之間的版本，在全新安裝的電腦上會出錯；而且 `dev/forWenche/` 的程式是 12 月 22 日才加入的。

沒有螢幕的機器（例如叢集）在編譯時會顯示 `GLMakie` 失敗，這裡的計算不需要它，可以忽略。我們的測試機器上 `GMT` 也編譯失敗，同樣不影響這個計算。

Windows 請使用 WSL2，再照 Linux 的步驟做（我們沒有測試過 Windows）。

如果想用 Jupyter notebook，再執行 `julia +1.12 scripts/install_notebook_kernel.jl`。

### 叢集（Slurm）

1. 在**可以連上網路的登入節點**安裝 juliaup、`git clone`，並下載套件。如果家目錄空間小，先把套件目錄放到別的磁碟：

   ```sh
   export JULIA_DEPOT_PATH=/你的大磁碟/julia_depot     # 也要寫進 job 腳本
   JULIA_PKG_PRECOMPILE_AUTO=0 julia +1.12 --project=. -e 'using Pkg; Pkg.instantiate()'
   ```

2. 編譯和計算都在計算節點上做，不要在登入節點上做：

   ```sh
   #!/bin/bash
   #SBATCH --job-name=flexopt-k1
   #SBATCH --partition=你的分割區
   #SBATCH --ntasks=1
   #SBATCH --cpus-per-task=4
   #SBATCH --mem=16G
   #SBATCH --time=04:00:00
   export JULIA_DEPOT_PATH=/你的大磁碟/julia_depot
   cd /你的路徑/flexOPT
   julia +1.12 --project=. -e 'using Pkg; Pkg.precompile()'
   julia +1.12 --project=. dev/spherical1DelasticKernel/run.jl k1
   ```

這個計算只用 CPU，不需要 GPU。正式的計算見第 6 節。

使用 flexOPT 的結果發表時，請依照 repository 的 `README.md` 引用，並註明 commit（寫在 `voxels.h5` 裡）。

## 參考文獻

- Zhao, L. & Chevrot, S. (2011), *Geophys. J. Int.* 185, 922：核的計算方法。
- Ritsema, J., McNamara, A. K. & Bull, A. L. (2007), Tomographic filtering of geodynamic models: Implications for model interpretation and large-scale mantle structure, *J. Geophys. Res.* 112, B01, [doi:10.1029/2006JB004566](https://doi.org/10.1029/2006JB004566).
- Freissler, R., Zaroli, C., Lambotte, S. & Schuberth, B. S. A. (2020), Tomographic filtering via the generalized inverse: a way to account for seismic data uncertainty, *Geophys. J. Int.* 223, 254–269, [doi:10.1093/gji/ggaa231](https://doi.org/10.1093/gji/ggaa231).

有問題請隨時問 Nobu。
