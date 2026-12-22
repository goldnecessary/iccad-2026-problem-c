# LP compaction (task T4)

The last step of the solver. After SA and the constraint-graph compaction
([`COMPACTION.md`](COMPACTION.md)), it re-optimizes the block coordinates with a linear
program that minimizes wirelength, **keeping the relative order of the blocks fixed**.
Shapes never change, so MIB, soft areas and fixed shapes stay valid automatically.

- Code: `src/lp_compact.{hpp,cpp}`; called by `post_lp_compact` in `src/solver.cpp`.
- Options (`SolveOptions`): `lp_compact` (on by default), `lp_exact` (on by default: solve with
  HiGHS; off: the approximate coordinate-descent solver alone).
- HiGHS 1.16.1 is fetched by CMake (`FetchContent`) at configure time, so the first configure
  needs internet access. No license is needed.

## 1. Why, and what it gives

The constraint-graph compaction pushes blocks to the lower-left. Most of its gain turned out to
be *shorter wires*, not area. For the same fixed order of blocks, an LP can minimize the
wirelength directly and find the exact optimum.

Final evaluation (`analysis/FINAL_EVAL.md`: eda38, 8 seeds, 400 moves/block, RF = 1):

| | 24 largest cases | all 100 cases | serial runtime, 100 cases |
|---|---|---|---|
| M7a (no LP) | 1.3978 | 1.3952 | 43.4 s |
| LP, coordinate descent (`lp_exact=0`) | 1.3857 | 1.3829 | 44.3 s |
| **LP, exact with HiGHS (default)** | **1.3805** | **1.3776** | 44.9 s |

- Exact vs. coordinate descent: −0.0052 ± 0.0007 on the 24 largest cases. It is better on all
  8 seeds.
- The LP step itself takes about 31 ms (median) on a large case.
- **Area does not change** (area gap 0.220 with and without the LP). Blocks that touch the
  right / top edge are held there, and the chains behind them are tight, so the bounding box
  cannot shrink. The area weight λ (section 2.2) made no difference in the prototype either.
  This is a wirelength polish, not an area tool.

## 2. The formulation

Input: a feasible placement `(x, y, w, h)` per block.

### 2.1 One separation axis per pair → two independent 1-D LPs

For every pair of blocks (i, j), decide once, from the current placement, along which axis
they stay separated:

- their y-ranges overlap (length > 0) → separated in **x**, keeping the current left/right order;
- else their x-ranges overlap → separated in **y**, keeping the current below/above order;
- else (diagonal, or touching only at a corner) → the axis with the larger relative gap
  (gap / bbox side).

Every pair now has exactly one constraint, in one axis, and the wirelength
`sum w·(|dx| + |dy|)` separates by axis. So the problem splits into an **x-LP** and a
**y-LP**, solved independently. The x-LP is below. The y-LP is the same, with y / h /
bottom / top in place of x / w / left / right.

### 2.2 The x-LP

Variables: `x_i` per block, one auxiliary `t_e` per net, and the right edge `W`.

Minimize `sum over nets  w_e · t_e  +  λ · W`

subject to:

| constraint | meaning |
|---|---|
| `t_e ≥ ±((x_i + w_i/2) − (x_j + w_j/2))` | t_e = |center distance| (block-block net) |
| `t_e ≥ ±((x_j + w_j/2) − pin_x)` | block-pin net |
| `x_j ≥ x_i + w_i` | pairs assigned to x, i currently left of j (kept order) |
| `x_i = x0_i` | preplaced blocks |
| `x_i = 0` | blocks with an L code that currently touch the left edge |
| `x_i + w_i = W` | blocks with an R code that currently touch the right edge |
| `0 ≤ x_i`, `x_i + w_i ≤ W ≤ W0` | stay inside the current bounding box (never grow) |
| cluster contacts, see 2.3 | keep every cluster connected |

Only edge contacts that **currently hold** are enforced. A block that already violates its
code stays free; it is priced anyway.

λ (area weight): the official cost trades `dHPWL / HPWL_base` against `dArea / Area_base`,
and `dArea ≈ H0 · dW`. So `λ_x = HPWL_est · H0 / Area_est` and `λ_y = HPWL_est · W0 / Area_est`,
where `HPWL_est` = current HPWL and `Area_est` = Σ block area / 0.97 (as in
`estimate_baseline`). `SolveOptions::area_weight` scales both.

### 2.3 Keeping clusters connected

Grouping is checked **exactly**: a shared edge of length > 0, with no tolerance. For each
cluster, take a spanning tree of its current exact edge contacts (union-find over member pairs
that abut with positive shared length). For each tree edge:

- abutting along this axis (e.g. `x_i + w_i == x_j` in the x-LP): keep it exactly,
  `x_j = x_i + w_i`;
- stacked across this axis (abutting in y, sharing an x-interval): keep a shared length
  `≥ δ = max(1 grid step, half the current shared length)`:
  `x_j ≤ x_i + w_i − δ` and `x_i ≤ x_j + w_j − δ`.

This is the same rule the constraint-graph compaction uses.

### 2.4 Exactness: snap to the half grid

All block sizes are multiples of 2^-10, but net terms use **centers** (`x + w/2`), so the
LP's constants are multiples of 2^-11. The constraint matrix is a difference-constraint
(network) matrix, so an optimal **vertex** is made of sums of those constants: every
coordinate is a multiple of **2^-11**.

- The solver's output is snapped to the nearest multiple of 2^-11. This removes solver
  tolerance. Rounding is monotone and shift-invariant by grid multiples, so orders and
  abutments survive.
- Do **not** snap to 2^-10. The prototype did that first and broke abutments by one grid step
  (14 of 24 results overlapped).
- 2^-11 is still dyadic, so abutting blocks stay bit-exact.
- This needs a vertex solution: simplex, or interior point with crossover.

### 2.5 Acceptance

`post_lp_compact` keeps the LP result only if `check_feasibility` passes and the estimated
official cost is not worse. Both costs are scored against the same `estimate_baseline`.
Otherwise the input placement is kept, the same rule as the constraint-graph compaction.

## 3. Implementation (`src/lp_compact.cpp`)

Shared by both solvers: `pair_axes` (section 2.1) and `cluster_tree` (section 2.3), computed
once from the input placement; then the x-LP, then the y-LP.

**Coordinate descent (`solve_axis`, used alone when `lp_exact=0`).**
- Equalities (cluster abutments, edge contacts) merge blocks into rigid classes. An offset
  union-find tracks `x_i = x_root + δ_i`.
- Cyclic coordinate descent moves one class at a time to the exact weighted median of its net
  terms, clamped to the window that its difference constraints allow.
- Free roots are snapped to 2^-11, and the offsets propagate exactly.
- It is fast and feasible, but it can stop at a non-optimal point. Coordinate descent on a
  non-smooth objective can stall.

**Exact (`solve_axis_exact`, the default).** It builds the LP of section 2.2 for HiGHS:
- Parallel nets are merged into one term with the summed weight: the same block pair, or the
  same block with the same pin coordinate on this axis. This is exact.
- Kept-order constraints are reduced to their **transitive reduction**. Sizes are positive,
  so the path `u → k → v` already implies `u → v`, and the feasible set stays the same. This
  removes most of the k² pair constraints.
- **Warm start:** the coordinate-descent point is feasible and close to optimal. Crossover
  from it gives a starting basis, and primal simplex finishes. This is about 4× faster than
  a cold solve and reaches the same optimum.
- Single-threaded, so it does not compete with the case-level parallelism of
  `scripts/run_parallel.py`.

`tests/test_pipeline.py` (`test_lp_compact`, `test_lp_exact`) checks, on every 7th validation
case, that each result stays feasible, that all coordinates lie on the 2^-11 grid, and that clusters without a preplaced
member stay one piece.

## 4. History

- The idea came out of the compaction analysis ([`COMPACTION.md`](COMPACTION.md) section 4).
- A Python / SciPy prototype was run on the 24 largest cases (400 moves/block, compaction
  already applied). It gained −0.016 on both seeds, and 24 / 24 results were accepted. It took
  ~1 s per large case. It was removed in the final cleanup and can be found in git history
  (`analysis/lp_compaction_prototype.py` at commit `618d4e0`).
- C++ version: first the coordinate-descent solver (`LP` in the final evaluation), then HiGHS
  with the warm start (`LPX`). LPX became the default on 2026-12-22.
- The original task description also suggested these. None is part of the final evaluation:
  - LP *instead of* the constraint-graph compaction;
  - re-deriving the pair axes from the new placement and solving again;
  - choosing the other axis for the diagonal pairs that bind the most.

## 5. Pitfalls

- The bbox lower-left must stay at (0, 0). Blocks touching x = 0 / y = 0 with an L / B code
  are fixed there, and the LP only allows coordinates ≥ 0.
- Preplaced blocks are fixed in both LPs, including when they pin W or H.
- A pair touching only at a corner has no overlap in either axis. Treat it as diagonal.
- Use equality constraints on R / T contacts only for blocks that touch the far edge *now*.
- The LP can only improve the given order. It cannot fix a bad arrangement, or shrink the
  bounding box past tight chains.
