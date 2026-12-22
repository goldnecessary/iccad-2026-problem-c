# How the floorplanner works

A plain-language walkthrough of the final solver (2026-12-22: M7a + exact LP compaction).
Design notes per stage: [`GP_SEED.md`](GP_SEED.md), [`COMPACTION.md`](COMPACTION.md),
[`LP_COMPACTION.md`](LP_COMPACTION.md). How we got here: [`DEVELOPMENT_LOG.md`](DEVELOPMENT_LOG.md).

## 1. The problem in one paragraph

Each case gives 21–120 rectangular blocks. We output an `(x, y, w, h)` for every block.
Some blocks have a fixed shape, some have a fixed position (**preplaced**), the rest are
**soft**: any shape with the right area (±1%). Blocks must not overlap. We are scored on
**wirelength** (HPWL of weighted nets between block centers and pins), **bounding-box area**,
and three **soft constraints**:

| soft constraint | meaning |
|---|---|
| grouping (cluster) | blocks of a cluster must form one connected piece (shared edges) |
| MIB | blocks of an MIB group must all have the same shape |
| boundary | a block must touch the left / right / top / bottom edge (or a corner) of the final bounding box |

Cost per case ≈ (1 + 0.5 × (HPWL gap + area gap)) × e^(2 × violations ratio), compared with
a reference layout. Big cases count far more (the 24 largest carry 86% of the score).
Lower is better; 1.0 = as good as the reference with no violations.

## 2. The big idea

Instead of punishing violations after the fact, we **build the layout so the constraints
hold automatically**. Then the optimizer (simulated annealing, SA) only has to care about
wirelength and area. Violations that cannot be avoided (real conflicts in the input) are
allowed but charged at their real price.

### Background: B\*-trees, HB\*-trees and MP-trees

Our representation combines two known extensions of the B\*-tree. Neither is used exactly
as published.

**B\*-tree** (Chang et al., DAC 2000). A binary tree that encodes a packing toward the
bottom-left corner. The root sits at (0, 0). A node's **left child** is placed immediately
to its right, and its **right child** directly above it, at the same x. Each block then drops
down until it rests on the blocks already placed (tracked with a "contour", the skyline of
the layout so far). Any tree gives a layout with no overlaps, and SA explores layouts by
editing the tree: swap two nodes, move a node, reshape a soft block.

```
     tree               layout
      A                 +---+
     / \                | C |
    B   C               +---+---+
                        | A | B |
                        +---+---+
  (B = left child of A: right of A;  C = right child of A: above A)
```

A plain B\*-tree has two gaps for this contest. It packs everything toward one corner, so
nothing can be required to touch the right or top edge. And nothing keeps a cluster's blocks
together.

**HB\*-tree** (hierarchical B\*-tree; Lin, Chang, Lin, TCAD 2009). It was made for analog
placement, where groups of devices must stay together, there as symmetric groups. Each group
is packed by **its own small B\*-tree** into one rigid shape, an "island", and the island
then sits as **one node** in the top-level tree. Moves either rearrange the top-level tree
(the island moves as a whole) or rearrange inside one island.
- **How we use it:** every cluster (grouping constraint) becomes an island.
- **What we changed:** the original guarantees symmetry, not connectivity, and a plain
  B\*-tree can leave a gap inside an island. A block placed to the right of its parent can
  drop to the floor below the parent's bottom edge and touch nothing. Our **clamp rule**
  (`src/packing.cpp`) lifts such a block to the parent's bottom edge, so every block shares
  an edge with an earlier one. Every island is therefore one connected piece **by
  construction**, which the contest checks exactly.

**MP-tree** (Chen et al., DAC 2007). It was made for mixed-size macro placement. It uses
**several B\*-trees, each packing toward a different corner** of the chip, so the macros
hug the chip edges and leave the center free.
- **How we use it:** two corner trees. **LB** packs toward the bottom-left corner and
  **RT** toward the top-right; RT is the same packer in a mirrored frame. With two corners,
  blocks can reach all four edges.
- **Boundary codes become tree positions:**
  - In each tree, the chain of left children from the root runs along one edge: the bottom
    edge for LB, the top edge for RT.
  - The chain of right children runs along another: the left edge for LB, the right edge
    for RT.
  - A block that must touch an edge is only ever placed on the matching chain. Every SA
    move keeps this rule, so boundary constraints also hold by construction.
- **The other two corners:** blocks that need the top-left or bottom-right corner are
  pinned there, and both trees pack around them.
- **What it costs:** the two trees can overlap where they meet in the middle. This overlap
  is the one thing the SA has to remove with a penalty.

Together: MP-tree corner trees handle the **boundary** constraints, HB\*-tree islands with
the clamp rule handle **grouping**, and one shared shape per group handles **MIB**.

## 3. Vocabulary

| term | meaning |
|---|---|
| **B\*-tree** | a binary tree that describes a packing: a block's *left child* goes right next to it, its *right child* goes on top of it. Reading the tree and dropping blocks onto a "skyline" gives a layout without overlaps. |
| **LB tree / RT tree** | two B\*-trees. LB packs toward the bottom-left corner; RT packs toward the top-right corner (same code, mirrored). |
| **row / column** | in each tree, the chain of left children from the root is a row along the bottom edge (top edge for RT); the chain of right children is a column along the left edge (right edge for RT). |
| **item** | what a tree node holds: one block, or one **island** |
| **island** | a whole cluster packed by its own small B\*-tree, then placed as one rigid piece |
| **outline** | the target box W × H that SA tries to fit into; the outer loop grows / shrinks it |
| **frame** | a coordinate system that packs toward one corner (LB, RT, TL, BR); all are mirror images of each other |
| **GP** | global placement: a quick continuous optimization of positions that puts strongly connected blocks near each other |

```
   y = H  +-----------------------------+
          | TL corner        RT row --> | RT root (TR corner)
          | block   +----+      +-------|
          |         |    |  RT  | RT    |
          |   LB    | .. | tree | column|
          | column  |    +------+       |
          |   |     |   (seam)          |
          |   v  LB tree                |
          | LB root ---> LB row  BR corner block
   y = 0  +-----------------------------+
         x = 0                         x = W
```

## 4. The pipeline, step by step

Entry point: `fp::solve_detailed` (`src/solver.cpp`) → `Annealer` (`src/sa.cpp`).

```
constraints → structure → start outline → GP seed → trees → SA + outline loop
            → constraint-graph compaction → LP compaction → (fallbacks)
```

### Step 1 — Turn the constraints into structure (once per case)

- **Shapes** (`src/shape_model.*`): fixed and preplaced blocks keep their shape. Each MIB group
  gets **one shared shape variable**, so MIB can never be violated. Soft blocks get a width on a
  fine grid (multiples of 1/1024) and a height from their area, at 99.15% of the target area
  (still inside the 1% tolerance, slightly less area).
- **Islands**: every cluster becomes an island. Inside an island, blocks are packed with the
  **clamp rule** (a block placed to the right of its parent may never drop below the parent's
  bottom), which guarantees the island is connected.
- **Where each block / island may go**, from its boundary code:

| needs | goes to |
|---|---|
| left edge | LB column |
| bottom edge | LB row |
| right edge / top edge | RT column / RT row |
| bottom-left / top-right corner | root of LB / RT (locked) |
| top-left / bottom-right corner | pinned to that corner of the outline; both trees pack around it |
| nothing | anywhere in either tree |

  Clusters use the same table with the sides their members need. If two things want the same
  corner, one gives up a side (a priced violation).
- **Clusters with a preplaced block** become **anchored islands**: they grow out of the fixed
  block in one of four directions (SA can switch it), if that doesn't cost boundary contacts.

### Step 2 — Start outline

Area = 1.15 × total block area, square, but any width / height fixed by preplaced blocks on
the right / top edge is respected.

### Step 3 — Global placement seed (`src/global_place.*`, details: [`GP_SEED.md`](GP_SEED.md))

1. Soft blocks start square; blocks that must touch an edge are flattened if the edge would
   otherwise be too short for all of them (`gp_edge_fill`, minus obstacles on that edge).
2. Every item gets a position by minimizing a smooth wirelength + overlap + "stay inside the
   outline" + "pull toward your edge" objective (400 gradient steps, milliseconds).
3. Free items go to the LB tree if they sit in the bottom-left half, otherwise to RT.

### Step 4 — Convert the seed into the two trees (`build_by_insertion` in `src/sa.cpp`)

Items are inserted one by one (closest to the tree's corner first). Each tries the 8 nearest
legal spots in the tree, packs the tree for each, and keeps the one that moves things least
and overflows least. Result: a legal tree layout that roughly follows the GP arrangement.

### Step 5 — Simulated annealing with an outline loop

- **Moves**: swap two items, move an item elsewhere in the forest, rearrange inside an island
  (15%), reshape a soft block / MIB group, switch an anchored island's direction, and a
  "corner fit" reshape for blocks squeezed into a corner (5%). Every move keeps all placement
  requirements by construction (`src/tree_moves.*`).
- **Each move is scored** by packing both trees (`src/packing.*`) and computing:
  `HPWL / best HPWL so far + area / estimated reference area + penalty × (overflow + overlap)
  + 4/N_soft per unavoidable violation`.
- **Outline loop** (14 phases): SA runs at a fixed outline. If it finds a layout that fits, the
  outline shrinks (and is bisected once a too-small size is known). If not, the outline grows
  5% on the side that overflowed. Temperature restarts low (0.003 × start) every phase so the
  GP arrangement is not scrambled.
- The best feasible layout of each phase is kept; the final pick trades HPWL against area.

### Step 6 — Compaction (`src/compaction.*`, details: [`COMPACTION.md`](COMPACTION.md))

The final layout is pushed toward the bottom-left (x, then y) while keeping block order,
preplaced blocks, cluster contacts and right / top edge contacts. Kept only if the estimated
cost improves. Saves ~1.7% area and shortens nets.

### Step 7 — LP compaction (`src/lp_compact.*`, details: [`LP_COMPACTION.md`](LP_COMPACTION.md))

With the block order fixed, every pair of blocks is kept apart along one axis, so the problem
splits into an x-LP and a y-LP that minimize weighted wirelength exactly (HiGHS, warm-started;
~30 ms on a large case). Cluster contacts, preplaced blocks and edge contacts are kept, the
bounding box may not grow, and coordinates land on the 2^-11 grid so abutments stay exact.
Kept only if the estimated cost improves. Shortens wires; area is unchanged.

### Step 8 — Safety net

If something goes wrong, the solver falls back to a single-tree run with a loose outline,
then a shelf packer, then a plain stack. **Every case always gets a legal answer.**

## 5. Where the numbers stand

All 100 validation cases, 400 moves/block, RF = 1, **8 seeds** on one machine (eda38);
runtime = one case at a time, summed over the 100 cases. Full tables:
[`analysis/FINAL_EVAL.md`](../analysis/FINAL_EVAL.md).

| version | adds | score (mean ± s.e.) | runtime |
|---|---|---|---|
| M5 | B\*-trees + constraints by construction (random start) | 1.597 ± 0.052 | 40.1 s |
| M6 | GP seed, gentler outline loop | 1.419 ± 0.015 | 43.4 s |
| M7a | constraint-graph compaction | 1.395 ± 0.014 | 43.4 s |
| **final** | **exact LP compaction (default)** | **1.378 ± 0.014** | **44.9 s** |
| (not adopted) | net-aware moves (T2) on M7a | 1.394 ± 0.011 | 43.1 s |
| contest top 3 | (equivalent at RF = 1, hidden test set) | ≤ 1.071–1.082 | 25–31 s |

Contest numbers: the organizers' Problem C award slides give official scores 0.7495 / 0.7530 /
0.7573 at 28.2 / 25.2 / 31.1 s. Official score = quality × violation factor × max(0.7, RF^0.3)
with the first two ≥ 1, so score / 0.7 is an upper bound on their RF = 1 score. Only the
published scores were used, nothing about any team's method. Different machine and test set,
so the comparison is rough.

![Score and runtime per configuration](../analysis/figures/final_scores.png)

Where our remaining cost comes from: **wirelength and area, not violations.** HPWL gap 0.41,
area gap 0.22 (our bounding box is ~22% larger than the reference's); violations only cost
×1.05. Every case is feasible on every seed; the fallback was used once (M5, seed 1, case 91).

![HPWL gap, area gap and violations per configuration](../analysis/figures/final_breakdown.png)

The gain is largest on the big cases, which decide the score. The figure below shows every
validation case as the mean of 8 seeds:

![Per-case cost by case size, M5 vs final](../analysis/figures/final_by_size.png)

LP compaction, paired by seed: each step improves every one of the 8 seeds.

![LP compaction paired by seed, 24 largest cases](../analysis/figures/final_lp_paired.png)

**Is the representation itself worth it?** Every row above already uses it, so it needs its
own test: remove its parts from the final solver, one at a time
([`analysis/ABLATION.md`](../analysis/ABLATION.md), `scripts/ablation.py`; run on a laptop, so
compare these rows only with each other). Without islands, grouping is ignored by the SA;
without the chains or the second tree, boundary codes are only priced in the SA cost.

| configuration | score | quality | violation factor |
|---|---|---|---|
| **final solver** | **1.370** | 1.316 | **×1.04** |
| no islands | 1.756 | 1.191 | ×1.47 |
| no boundary chains | 2.086 | 1.380 | ×1.48 |
| one tree (no right-top tree) | 2.626 | 1.328 | ×1.95 |
| plain B\*-tree | 3.469 | 1.234 | ×2.80 |

Every ablated configuration is worse on every one of the 100 cases. The representation is the
largest single effect (−2.1, vs −0.22 for everything from M5 to final), and its cost is visible
too: the unconstrained versions pack tighter (quality 1.19–1.23), which is part of our gap to the
top teams. The penalties were not tuned for these variants, so the gaps are upper bounds.

![Ablation of the representation](../analysis/figures/ablation.png)

Figures: `.venv/bin/python analysis/plot_final_eval.py` (reads `analysis/data/final_eval/` and
`analysis/data/ablation/`).

## 6. How to run and measure

```bash
.venv/bin/cmake --build build                                   # build the C++ core
.venv/bin/python scripts/run_parallel.py --label test           # all 100 cases, official scoring
.venv/bin/python scripts/run_parallel.py --cases 76-99 --seed 3 # 24 largest, another seed
.venv/bin/python scripts/viz.py 93 --gt                         # look at a layout
.venv/bin/python tests/test_pipeline.py                         # tests (check the exit code!)
.venv/bin/python scripts/final_eval.py --report                 # rebuild analysis/FINAL_EVAL.md
```

- Judge changes on **8 seeds** of the 24 largest cases; one run varies by ±0.04.
- Always report **total runtime** with a score: the official score charges for runtime.

## 7. Code map

| file | role |
|---|---|
| `my_optimizer.py` | evaluator entry point (`MyOptimizer`) → C++ module `fpcore` |
| `src/solver.cpp` | top level: anneal → compaction → LP compaction → fallbacks |
| `src/sa.cpp` | the annealer: items, requirements, outline loop, moves, GP conversion |
| `src/global_place.*` | GP seed |
| `src/packing.*` | packs trees / islands into coordinates (frames, obstacles, clamp) |
| `src/bstar.*`, `src/tree_moves.*` | B\*-tree data structure; requirement-preserving moves |
| `src/shape_model.*` | soft / fixed / MIB shapes |
| `src/compaction.*` | post-SA constraint-graph compaction |
| `src/lp_compact.*` | post-SA LP compaction (coordinate descent + exact HiGHS) |
| `src/metrics.*`, `src/feasibility.*` | official cost and hard-constraint checks (match the evaluator exactly) |
| `scripts/` | parallel runner, final evaluation (`final_eval.py`), result summary, viewer |
| `analysis/` | validation-set statistics (`FINDINGS.md`), clamp experiment, final evaluation results |
| `docs/` | this file, per-stage design notes, development log |
