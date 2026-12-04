# Solving flow review（2026-12-04，branch `gp-init`）

本文件記錄目前整個 Problem C 的求解流程，以及到 M6（GP seed）為止碰到的問題，作為下一階段討論的基礎。
數字若無特別註明：top-24 驗證 case（76–99，佔總分權重約 86%），400 moves/block，官方 cost（RF = 1）。

## 1. 目前的 solving flow

入口：`my_optimizer.py` → pybind11 模組 `fpcore` → C++ `fp::solve`（`src/solver.cpp`）。

### 1.1 前處理：把限制變成結構（soft constraint 盡量靠結構保證 V = 0）

| 限制 | 處理方式 | 程式 |
|---|---|---|
| fixed / preplaced | fixed 形狀固定；preplaced 當障礙物 | `shape_model.*`, `packing.*` |
| MIB | 同組共用一個形狀變數 | `shape_model.*` |
| grouping（cluster） | island：自己的子 B*-tree + clamp 規則，保證連通 | `packing.*` (`pack_island`) |
| boundary L / B | LB 樹根的 column / row 鏈 | `tree_moves.*` (`Req`) |
| boundary R / T | RT 樹（兩軸鏡像）的 column / row 鏈 | 同上 |
| BL / TR | LB / RT 樹根（locked） | 同上 |
| TL / BR | 釘在外框角落，當兩棵樹的障礙物 | `sa.cpp` |
| 含 preplaced 的 cluster | anchored island（M5a） | `sa.cpp` |
| R/T 碼的 preplaced | 固定 W / H（pinned outline） | `sa.cpp` |

### 1.2 初始化

1. 外框 = Σa × 1.15，長寬比 1；隨機 forest；隨機遊走估計 t0。
2. **GP seed（M6，`global_place.*`）**：
   1. soft block 先變成正方形。
   2. WA 線長 + 兩兩重疊懲罰 + 外框 / 貼邊懲罰，用 Adam 跑 400 步。
   3. 依對角線把 item 分給 LB / RT 兩棵樹。
   4. `build_by_insertion` 逐一插入：每個 item 試 8 個候選位置，各自試 pack，取最佳。
   5. SA 從 0.003·t0 開始，避免把 seed 打散。

### 1.3 SA + 外框迴圈（`Annealer::run`）

- 14 個 phase，每個 phase 的外框 W×H 固定。
- **cost**：HPWL/H_ref + area/A_ref + μ·（溢出 + LB/RT 重疊）/A_ref + 結構上無法避免的 boundary 違規（每個 ≈ 4/N_soft）。
- **move**：forest swap / move、soft reshape、island 內部、corner-fit。所有 move 都保持 boundary 要求。
- **外框調整**：phase 可行 → 縮小外框（二分）；不可行 → 放大並重新加溫（0.05·t0）。

### 1.4 收尾與保底

- 從各外框的最佳可行解中，用「線長 + 面積 + 違規」挑出最好的一個。
- 都找不到可行解時，依序退回：只用 LB 樹重跑 → shelf pack → stack。保證永遠輸出合法 placement。

## 2. 現況數字

| 項目 | 我們 | 參考 |
|---|---|---|
| top-24 分數（8 seeds） | 1.474（GP）；1.451（GP + `gp_edge_fill` 0.7） | 無 GP 1.543 |
| top-24 HPWL gap | ~0.52 | GP 位置本身 0.31 |
| top-24 area gap | ~0.27 | GT 空白率 3.6%，我們 ~37% |
| V_rel | ~0.02（×1.04） | GT 本身有違規（平均 cost 1.11） |
| 全部 100 case 分數 / 時間 | ~1.46 / 36 s | 冠軍 0.75 / 28 s（hidden set） |

冠軍的 quality × violation ≤ 1.071；我們的 quality ≈ 1.40。**差距主要在 quality（線長 + 面積），不在違規。**

## 3. 碰到的問題

### 3.1 改進幅度與差距不成比例

GP seed 帶來約 0.09 的進步；之後三種轉換器改法加上 edge fill，總共約 0.02。和冠軍差 0.3 以上。細修轉換器不會追上，需要架構層面的改變。

### 3.2 面積：空白率 ~37%（GT 3.6%）

來源有四個：

- LB / RT 兩棵樹之間的接縫。
- island 內部的空洞。
- 邊界鏈撞上障礙物（見 3.3）。
- 外框迴圈收得不夠緊：只有 14 個 phase、二分搜尋，SA 一直在「擠進外框」和「優化線長」之間拉扯。

面積 gap 0.27 本身就值 0.14 quality，而且版面鬆散也會拉長線長。

### 3.3 GP → B*-tree 的轉換會溢出外框（本階段的診斷）

轉換後的 seed bbox 約為 baseline 的 2.2–2.7 倍。下表是每棵樹從自己的角落延伸到外框的倍數：

| 條件 | LB x | LB y | RT x | RT y |
|---|---|---|---|---|
| 轉換器現狀 | 1.10 | 1.32 | 1.19 | 1.15 |
| 拿掉障礙物 | 0.95 | 1.10 | 0.87 | 0.98 |
| 拿掉 boundary 要求 | 0.96 | 0.96 | 0.98 | 0.92 |
| 兩者都拿掉 | 0.92 | 0.95 | 0.85 | 0.91 |
| GP 位置（參考） | 0.89 | 0.89 | 0.86 | 0.89 |
| GP 位置直接壓緊（不經過樹） | 0.94 | 0.93 | 0.88 | 0.90 |

- **pack 順序本身幾乎不造成膨脹。** 溢出來自「邊界鏈 × 障礙物」。
- 不讓沒有 boundary 要求的 item 進鏈，幾乎沒改善（1.32 → 1.29）。
- **主因一：邊長不夠。** 必須貼邊的 block 若都是正方形，排成一列的總長（平均）：左 0.99 H（11/24 case > 1）、下 0.77 W、右 0.76 H、上 0.67 W。左邊根本排不下。
  修法：`gp_edge_fill` 把貼邊的 soft block 壓扁（長寬比 ≤ 3），使每條邊的總長 ≤ 該比例。0.7 時 LB y 降到 1.12、seed 面積 gap 從 1.28 降到 0.98，分數 1.474 → 1.451（8 seeds）。不過最終 HPWL gap 沒改善（0.518 → 0.527），進步來自面積。
- **主因二：鏈尾的障礙物。** TL / BR 角落 block 與邊上的 preplaced block 擋在鏈的尾端，鏈一碰到就整段被抬過或推過。壓扁之後再拿掉障礙物，LB y 降到 1.00、RT x 降到 0.80。
- 三種轉換器改法（HPWL 評分插入、tree-aware GP、legalize + 壓緊 + 精確轉樹）都沒有勝過預設。詳見 `CLAUDE.md` M6。

### 3.4 Boundary 當硬限制的代價可能被低估

把每個 boundary block 強制放在連續的邊界鏈上，限制了整個解空間（邊長不夠、障礙物卡鏈）。GT 本身也會違反 R/T 的 boundary。每個違規在大 case 只要約 ×1.034，有時讓 1–2 個 block 不貼邊、換取緊很多的版面反而划算；目前的架構沒辦法做這種取捨。**這是對設計原則的改變，需要團隊決定。**

### 3.5 搜尋效率與 runtime

- 每個 move 都完整重新 pack、重算完整 HPWL，約 45 µs。
- 400 → 1600 moves/block 時 quality 約好 0.1，表示 SA 仍未收斂，**move 速度直接就是分數**。
- runtime 也計分：我們 36 s，冠軍約 28 s。

### 3.6 最好的線長出現在 GP

GP 位置的 HPWL gap 是 0.31，比最終結果 0.52 好。轉換成樹時就流失一部分，SA 又在低溫下修補溢出，把剩下的優勢抹平。

### 3.7 量測方法

單次 run 的分數隨 seed 跳動 ±0.04，**至少要 8 個 seed 平均**才分得出 0.02 的差異。早期部分結論（M5 各步、M6 溫度掃描）只用 2–4 個 seed，小於 0.03 的差異可能是雜訊。

## 4. 建議方向（依預期效益排序）

1. **讓 SA 從放得進外框的狀態開始**：SA 第一個外框直接用 seed 自己的大小，或先做一段只修溢出的步驟，讓 SA 的預算花在線長上。
2. **boundary 改為可付費違反**：允許 SA 以官方價格（每個 ≈ 4/N_soft）把邊界 block 移出邊界鏈。這同時處理邊長不夠和障礙物卡鏈。需要團隊決定。
3. **加快 move**：incremental HPWL、只重新 pack 有變動的那棵樹。同時能改善 runtime factor。
4. **面積階段**：面積和線長是綁在一起的，1 和 2 的結果會直接影響它的起點。

## 5. 重現

- 診斷開關：`SolveOptions.gp_diag`（1 = 轉換時不放障礙物，2 = 忽略 boundary 要求，4 = 沒有 boundary 要求的 item 不進邊界鏈）。
- `solve_detailed` 會輸出：`diag_ext`（GP / 壓緊 / 壓緊 + 障礙物 / 轉換後的樹延伸比例）、`seed_positions`、`gp_positions`、`seed_tree_of`。
- 預設行為與 M6 相同（`gp_edge_fill = 0`、`gp_convert = 0`、`gp_diag = 0`）。
