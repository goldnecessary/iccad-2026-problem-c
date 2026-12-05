# Our results vs the ICCAD 2026 Problem C winners

## 最新比較：M5 / M6 / M7a vs 前三名（2026-12-05，commit 149780a）

不計 runtime factor（RF = 1）。分數越低越好。

| 方法 | score（亂數seed 0 / 1） | 平均 | quality | 違規倍率 | 加權 HPWL gap | 加權 area gap | 總 runtime（100 case） | k ≥ 101 平均每個 case |
|---|---|---|---|---|---|---|---|---|
| 做到 M5 | 1.620 / 1.531 | 1.575 | 1.488 | ×1.058 | 0.617 | 0.359 | 27.3 s | 0.68 s |
| 做到 M6 | 1.393 / 1.411 | 1.402 | 1.353 | ×1.036 | 0.442 | 0.264 | 29.1 s | 0.71 s |
| **做到 M7a（M6 + compaction）** | 1.368 / 1.374 | **1.371** | 1.325 | ×1.034 | 0.418 | 0.233 | 29.1 s | 0.71 s |
| 第 1 名 cadc1087 | 正式分數 0.7495 | **≤ 1.071** | – | – | – | – | 28.20 s | 約 0.3 s |
| 第 2 名 cadc1088 | 正式分數 0.7530 | **≤ 1.076** | – | – | – | – | 25.17 s | – |
| 第 3 名 cadc1052 | 正式分數 0.7573 | **≤ 1.082** | – | – | – | – | 31.07 s | – |

**我們的數字：**
- 驗證集 100 個 case，400 moves/block，亂數seed 0 和 1。
- gap、quality、違規倍率都用官方的 e^(n/12) 權重加權。
- runtime 是每個 case 依序求解（不平行）的時間加總，在本 repo 的工作站上量測。
- 設定：
  - M5 = `gp_init=0 reheat_on_fail=0.05 grow_mode=0 gp_edge_fill=0 gp_edge_obs=0 compact=0`
  - M6 = `compact=0`
  - M7a = 預設值
- 重現：`.venv/bin/python analysis/method_comparison.py`。原始結果在 `analysis/data/method_comparison/`。

**前幾名不含 runtime factor 的分數只能推算：**
- 正式分數 = quality × 違規倍率 × max(0.7, RF^0.3)，前兩項都 ≥ 1。所以不含 runtime 的分數介於 1.0 和「正式分數 ÷ 0.7」之間，表中寫的是這個上限。
- 他們很可能剛好在 0.7 的下限，所以真實值大概就在 1.07 左右。
- 他們的分數是隱藏 test set、主辦方的機器；我們是驗證集、自己的工作站。兩者不能直接一對一比較。

**解讀：**
1. **M5 → M6（GP + 外框處理）：** 1.575 → 1.402（少了 0.173），是目前最大的一步。
2. **M6 → M7a（compaction）：** 1.402 → 1.371（少了 0.031），runtime 幾乎不變。
3. **跟前幾名的差距幾乎都在 quality**（1.325 vs 約 1.07），違規倍率只有 ×1.034。加權 HPWL gap 0.42 的影響大約是 area gap 0.23 的兩倍。
4. **runtime 已經和前三名在同一個量級**（29 s vs 25–31 s），所以之後要在不增加時間的前提下提高 quality。
5. **正式評分粗估：** 假設 runtime 中位數總共約 90 s（從前幾名推算），我們的 RF 約 0.32，正式分數約 1.371 × 0.71 ≈ 0.97。這個估計很粗略：中位數和比賽機器都不知道。

---

## Earlier analysis (as of M5d, commit 346a0ab)

Reproduce: the sweep commands in the docstring of `analysis/contest_comparison.py`, then
`.venv/bin/python analysis/contest_comparison.py` (prints the tables below, writes
`figures/contest_budget_sweep.png`).

**Source of the official numbers:** the organizers' Problem C award slides (uploaded
2026-11-12, linked from iccad-contest.org/2026/Problems.html). Only the scores and
statistics were read. Nothing about any team's method was looked at (ground rule: no
other contestants' solutions).

## 中文摘要

- 冠軍在隱藏 test set 上的分數是 **0.7495**，100 個 case 總共跑 **28 秒**。分數要低於 1，只能靠時間因子打折，而時間因子最多打 7 折，所以冠軍的 quality × 違規懲罰**最多是 1.071**。
- 我們用差不多的時間（400 moves/block，30 秒）跑出 **1.575**（RF = 1）。差距幾乎都在 quality：top-24 的 HPWL gap 0.58、area gap 0.34。違規懲罰只有 ×1.06。
- **光靠多跑 move 追不上冠軍。** 跑 3200 moves/block 要 235 秒、時間是 8 倍，分數也只有 1.334；每多跑一倍，分數大約只少 0.07。而且在正式評分下，跑得越久時間懲罰越重：1600 moves/block 的正式分數，估計比 400 還差。
- **84% 的落差來自 101–120 blocks 的 case**，因為它們在加權裡占 81%。下一步要針對大 case，讓 packing 排得更緊、線長更短，同時把每個 move 的計算成本降下來。

## Official results (hidden 100-case test set)

| rank | team | score | total runtime | quality × violation (upper bound) |
|---|---|---|---|---|
| 1st | cadc1087 | 0.7495 | 28.20 s | ≤ 1.071 |
| 2nd | cadc1088 | 0.7530 | 25.17 s | ≤ 1.076 |
| 3rd | cadc1052 | 0.7573 | 31.07 s | ≤ 1.082 |

- 82 valid final submissions. In beta (78 valid teams), 52 teams were feasible on all 100
  cases, only 9 scored under 1.03, and 32 scored worse than 3.
- Per-case cost = quality × exp(2 V_rel) × max(0.7, RF^0.3), where quality and the
  violation factor are both ≥ 1. A score below 1 therefore comes only from the runtime
  factor, which bottoms out at 0.7 when RF ≤ 0.31 of the per-case median runtime. That is
  why **score / 0.7 is an upper bound** on the winners' quality × violation, i.e. their
  layouts are within ~7% of ground truth, at ~0.3 s per case.

## Our budget sweep (validation set, RF = 1, mean of seeds 0 and 1)

| moves/block | score (RF=1) | total runtime (s) | k=120 (s) | weighted quality | violation factor | top-24 HPWL gap | top-24 area gap |
|---|---|---|---|---|---|---|---|
| 100 | 2.198 | 9.6 | 0.31 | 1.726 | 1.270 | 0.940 | 0.512 |
| 200 | 1.682 | 17.0 | 0.62 | 1.611 | 1.044 | 0.748 | 0.471 |
| **400 (default)** | **1.575** | **30.1** | 1.16 | 1.488 | 1.058 | 0.578 | 0.341 |
| 800 | 1.467 | 62.1 | 2.33 | 1.410 | 1.039 | 0.514 | 0.291 |
| 1600 | 1.400 | 122.1 | 4.59 | 1.351 | 1.037 | 0.426 | 0.258 |
| 3200 | 1.334 | 234.6 | 9.42 | 1.292 | 1.032 | 0.393 | 0.172 |

Weighted quality and the violation factor use the official e^(n/12) weights. Runtimes are
per-case wall times summed over 100 cases, run on this repo's workstation with 100 cases in
parallel. That is ~8% slower than serial (k = 120 at 1600: 4.32 s serial vs 4.66 s parallel).
Note: `MyOptimizer()`, which the evaluator calls without arguments, uses the **400** default.

![budget sweep](figures/contest_budget_sweep.png)

## Estimated official score

The official RF uses a separate cross-submission median runtime for each case. Neither the
medians nor the contest machine are known. As a rough model, assume one uniform
RF = our total runtime / median total runtime:

| moves/block | median 60 s | median 90 s | median 150 s |
|---|---|---|---|
| 100 | 1.539 (RF 0.16) | 1.539 (RF 0.11) | 1.539 (RF 0.06) |
| 200 | 1.178 (RF 0.28) | 1.178 (RF 0.19) | 1.178 (RF 0.11) |
| 400 | 1.281 (RF 0.50) | 1.134 (RF 0.33) | 1.103 (RF 0.20) |
| 800 | 1.482 (RF 1.03) | 1.312 (RF 0.69) | 1.126 (RF 0.41) |
| 1600 | 1.733 (RF 2.04) | 1.535 (RF 1.36) | 1.317 (RF 0.81) |
| 3200 | 2.009 (RF 3.91) | 1.779 (RF 2.61) | 1.526 (RF 1.56) |

The 90 s column matches the winners being at the 0.7 floor: 28 s / 0.31 ≈ 90 s. Under
this model:
- **The best official budget is ~200–400 moves/block (≈ 1.13–1.28).** 1600 moves/block,
  the budget used for the M2–M5 tables in CLAUDE.md, is probably *worse* officially
  (≈ 1.5) than the default 400, because the runtime penalty (RF^0.3, uncapped) grows faster
  than quality improves.
- When comparing variants, report the total runtime too, not just the RF = 1 score.

## Where the score is lost

By size bucket at 400 moves/block (seed mean). "Share of excess" is each bucket's share of
the weighted Σ (cost − 1):

| blocks | weight share | mean cost | HPWL gap | area gap | V_rel | runtime/case (s) | share of excess |
|---|---|---|---|---|---|---|---|
| 21–40 | 0.001 | 1.288 | 0.253 | 0.196 | 0.024 | 0.04 | 0.00 |
| 41–60 | 0.005 | 1.368 | 0.369 | 0.294 | 0.013 | 0.10 | 0.00 |
| 61–80 | 0.029 | 1.390 | 0.430 | 0.261 | 0.016 | 0.21 | 0.02 |
| 81–100 | 0.153 | 1.538 | 0.543 | 0.306 | 0.030 | 0.41 | 0.14 |
| 101–120 | 0.811 | 1.562 | 0.603 | 0.350 | 0.025 | 0.75 | **0.84** |

The 1600 moves/block split is nearly the same (0.83 from 101–120; cost 1.396 there,
HPWL gap 0.44, area gap 0.26).

## Conclusions

1. **The gap is quality, not violations or feasibility.** We are feasible on 100/100
   validation cases, and the violation factor is ~1.04–1.06, about 12% of the excess at 400.
   Weighted quality at ~30 s is 1.49, vs ≤ ~1.07 for the winners.
2. **More moves alone will not close it.** From 400 to 3200 moves/block, each doubling buys
   ~0.07–0.08 of score while doubling the runtime. Reaching ~1.07 by budget alone would take
   many more doublings, and the runtime factor punishes that. Two things are needed: much
   cheaper moves (re-pack only the touched island, incremental HPWL, faster contour) **and**
   structurally tighter, better-connected layouts.
3. **Focus on 101–120 blocks.** That bucket is 81% of the weight and 84% of the excess. There
   the area gap is 0.35 at 400 moves (GT whitespace is ~3%; we need ~15–20%), and the
   HPWL gap is 0.60.
4. **The budget should be picked by the official model, not RF = 1.** The current default of
   400 moves/block is near the estimated optimum; 1600 likely costs score officially.

## Caveats

- Validation set vs hidden test set: same generator and size range, but the numbers are not
  directly comparable.
- The RF model is crude: medians are per case and unknown, the machine is unknown, and the
  0.7 floor applies per case. The 90 s median is inferred only from the winners presumably
  sitting at the floor.
- 2 seeds per budget. Seed spread is large (e.g. 1600: 1.418 / 1.383; CLAUDE.md reports
  1.36–1.41 over 4 seeds).
