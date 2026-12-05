# How the floorplanner works

A plain-language walkthrough of the solver as of 2026-12-05 (`main`, "M7a").
For the history of how we got here, see `docs/DEVELOPMENT_LOG.md`.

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

### Step 3 — Global placement seed (`src/global_place.*`)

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

### Step 6 — Compaction (`src/compaction.*`)

The final layout is pushed toward the bottom-left (x, then y) while keeping block order,
preplaced blocks, cluster contacts and right / top edge contacts. Kept only if the estimated
cost improves. Saves ~1.7% area and shortens nets.

### Step 7 — Safety net

If something goes wrong, the solver falls back to a single-tree run with a loose outline,
then a shelf packer, then a plain stack. **Every case always gets a legal answer.**

## 5. Where the numbers stand (all 100 validation cases, 400 moves/block, RF = 1)

| version | score | total runtime |
|---|---|---|
| M5 (`main`): trees + constraints | 1.575 | 27 s |
| M6: + GP seed and gentler outline loop | 1.402 | 29 s |
| **M7a: + compaction** | **1.371** | 29 s |
| contest top 3 (equivalent at RF = 1) | ≤ 1.07–1.08 | 25–31 s |

Where our remaining cost comes from: **wirelength and area, not violations.** On the 24
largest cases the HPWL gap is ~0.43 and the area gap ~0.23 (our bounding box is ~23% larger
than the reference's, which wastes only ~3% of its area). Violations only cost ~×1.03.

## 6. How to run and measure

```bash
.venv/bin/cmake --build build                                   # build the C++ core
.venv/bin/python scripts/run_parallel.py --label test           # all 100 cases, official scoring
.venv/bin/python scripts/run_parallel.py --cases 76-99 --seed 3 # 24 largest, another seed
.venv/bin/python scripts/viz.py 93 --gt                         # look at a layout
.venv/bin/python tests/test_pipeline.py                         # tests (check the exit code!)
```

- Judge changes on **8 seeds** of the 24 largest cases; one run varies by ±0.04.
- Always report **total runtime** with a score: the official score charges for runtime.

## 7. Code map

| file | role |
|---|---|
| `my_optimizer.py` | evaluator entry point (`MyOptimizer`) → C++ module `fpcore` |
| `src/solver.cpp` | top level: anneal → compaction → fallbacks |
| `src/sa.cpp` | the annealer: items, requirements, outline loop, moves, GP conversion |
| `src/global_place.*` | GP seed |
| `src/packing.*` | packs trees / islands into coordinates (frames, obstacles, clamp) |
| `src/bstar.*`, `src/tree_moves.*` | B\*-tree data structure; requirement-preserving moves |
| `src/shape_model.*` | soft / fixed / MIB shapes |
| `src/compaction.*` | post-SA compaction |
| `src/metrics.*`, `src/feasibility.*` | official cost and hard-constraint checks (match the evaluator exactly) |
| `scripts/` | parallel runner, result summary, viewer |
| `analysis/` | data studies and write-ups (GP: `M6_GP.md`, compaction: `COMPACTION.md`, flow review: `FLOW_REVIEW.md`, contest comparison) |
