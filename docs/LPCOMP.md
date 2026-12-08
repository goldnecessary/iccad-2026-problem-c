# LP compaction — task description

**Goal:** after SA (and after the existing compaction), re-optimize the exact block
coordinates with a linear program that minimizes wirelength, keeping the relative order of
the blocks fixed. Implement it in C++ as an option of the solver, and keep it only if it
wins over 8 seeds.

Read `docs/HOW_IT_WORKS.md` first for the solver overview. A working Python prototype is in
`analysis/lp_compaction_prototype.py`.

## 1. Why, and what to expect (prototype results)

The existing compaction (`src/compaction.cpp`) pushes blocks to the lower-left. Most of its
gain turned out to be *shorter wires*, not area. An LP can minimize the wirelength directly
for the same fixed order of blocks, and finds the exact optimum.

The prototype was run on the current `main` results (400 moves/block, compaction already
applied), 24 largest cases:

| | before | after LP | change | accepted |
|---|---|---|---|---|
| seed 0 | 1.3502 | 1.3346 | −0.0156 | 24 / 24 |
| seed 1 | 1.3985 | 1.3827 | −0.0158 | 24 / 24 |

- The HPWL gap drops in **every** case, by 0.01–0.07.
- **Area does not change.** The LP's area weight (0, 1 or 3) makes no difference: blocks
  that touch the right / top edge are held there and the chains behind them are tight, so
  the bounding box cannot shrink. Treat this as a wirelength polish, not an area tool.
- Expected effect on all 100 cases: roughly −0.015, i.e. about the size of the existing
  compaction's gain. Small but consistent, and it stacks with the other next steps.
- **Runtime is the main risk:** the Python prototype takes ~1 s per large case (24 s for the
  24 largest), close to the whole 29 s budget of the solver. The C++ version must be much
  faster (target: < 50 ms per large case; see section 4).

## 2. The formulation

Input: a feasible final placement `(x, y, w, h)` per block. Shapes never change, so MIB,
soft areas and fixed shapes stay valid automatically.

### 2.1 One separation axis per pair → two independent 1-D LPs

For every pair of blocks (i, j), decide once, from the current placement, along which axis
they stay separated:

- their y-ranges overlap (length > 0) → separated in **x**, keep the current left/right order;
- else their x-ranges overlap → separated in **y**, keep the current below/above order;
- else (diagonal, or touching only at a corner) → the axis with the larger relative gap
  (gap / bbox side).

Every pair now has exactly one constraint, in one axis, and the wirelength
`sum w·(|dx| + |dy|)` separates by axis. So the problem splits into an **x-LP** and a
**y-LP**, solved independently. Below, the x-LP; the y-LP is the same with y / h /
bottom / top.

### 2.2 The x-LP

Variables: `x_i` per block, one auxiliary `t_e` per net, the right edge `W`.

Minimize `sum over b2b nets  w_e · t_e  +  sum over pin nets  w_e · t_e  +  λ · W`

subject to:

| constraint | meaning |
|---|---|
| `t_e ≥ ±((x_i + w_i/2) − (x_j + w_j/2))` | t_e = |center distance| (block-block net) |
| `t_e ≥ ±((x_j + w_j/2) − pin_x)` | block-pin net |
| `x_j ≥ x_i + w_i` | pairs assigned to x, i currently left of j (kept order) |
| `x_i = x0_i` | preplaced blocks |
| `x_i = 0` | blocks with an L code that currently touch the left edge |
| `x_i + w_i = W` | blocks with an R code that currently touch the right edge (preplaced too) |
| `0 ≤ x_i`, `x_i + w_i ≤ W ≤ W0` | stay inside the current bounding box (never grow) |
| cluster contacts, see 2.3 | keep every cluster connected |

Only edge contacts that **currently hold** are enforced; a block that already violates its
code stays free (it is priced anyway). Use the same rule for the y-LP with B / T.

λ (area weight): the official cost trades `dHPWL / HPWL_base` against `dArea / Area_base`,
and `dArea ≈ H0 · dW`, so `λ_x = HPWL_est · H0 / Area_est` and `λ_y = HPWL_est · W0 / Area_est`
with `HPWL_est` = current HPWL, `Area_est` = Σ block area / 0.97 (as in `estimate_baseline`).
In the prototype λ had no effect (see section 1), but keep it in.

### 2.3 Keeping clusters connected

Grouping is checked **exactly** (shared edge of length > 0, no tolerance). For each cluster,
take a spanning tree of its current exact edge contacts (union-find over member pairs that
abut with positive shared length). For each tree edge:

- abutting along this axis (e.g. `x_i + w_i == x_j` in the x-LP): keep it exactly,
  `x_j = x_i + w_i`;
- stacked across this axis (abutting in y, sharing an x-interval): keep a shared length
  `≥ δ = max(1 grid, half the current shared length)`:
  `x_j ≤ x_i + w_i − δ` and `x_i ≤ x_j + w_j − δ`.

This is the same rule the existing compaction uses (`src/compaction.cpp`).

### 2.4 Exactness: snap to the half grid

All block sizes are multiples of 2^-10, but net terms use **centers** (`x + w/2`), so the
LP's constants are multiples of 2^-11. The constraint matrix is a difference-constraint
(network) matrix, so the optimal vertex is made of sums of those constants: every coordinate
is a multiple of **2^-11**.

- Snap the solver's output to the nearest multiple of 2^-11 (removes solver tolerance).
- Do **not** snap to 2^-10: the prototype did that first and broke abutments by one grid
  step (14 / 24 results overlapped).
- 2^-11 is still dyadic, so abutting blocks stay bit-exact.
- The solver must return a **vertex** (simplex, or interior point with crossover).

### 2.5 Acceptance

Keep the LP result only if `check_feasibility` passes and the estimated official cost
(`score` with the same `estimate_baseline` for both) is not worse. Otherwise keep the input.
This is exactly what `post_compact` in `src/solver.cpp` does; reuse it.

## 3. Where it goes in the code

- New `src/lp_compact.hpp / .cpp`: `Placement lp_compact(const Problem&, const Placement&,
  const LPCompactOptions&)`.
- `src/solver.cpp`: call it after `post_compact` (try also *instead of* it, see section 5),
  behind a new `SolveOptions` field `lp_compact` (default **false** until it wins), exposed in
  `bindings/module.cpp` and `scripts/run_parallel.py` (`--lp-compact`).
- Tests: add to `tests/test_pipeline.py` a run with `lp_compact=True`: all cases feasible, all
  coordinates multiples of 2^-11, clusters without preplaced members still one piece.

## 4. Making it fast enough (the main work)

The prototype builds ~7,000 pair constraints and up to ~10,000 net terms per axis for a
120-block case, and needs ~1 s in Python / SciPy. Options, in order:

1. **Fewer pair constraints.** Most of the k² pair constraints are implied by others. Keep
   only pairs that "see" each other along the axis (nothing in between, the usual
   constraint-graph visibility edges), or the transitive reduction. Typically O(k) edges
   instead of O(k²).
2. **A network-flow solver instead of a general LP.** Each 1-D problem (difference
   constraints + weighted |·| terms) is the dual of a min-cost flow problem (a "min-cost
   tension" problem). A network simplex solves it exactly, fast, and always returns a
   vertex. Options: LEMON's `NetworkSimplex` (C++, permissive license), or our own.
3. **A general LP solver**, if 2 takes too long to get right: HiGHS (C++, MIT, add it with
   CMake `FetchContent`). Good enough if 1 is done.

**Gurobi:** fine for prototyping on the lab server, but the final code must build and run
without a license (grading, demos). Do not add it as a dependency.

Target: < 50 ms per 120-block case, so the total runtime grows by < 5%.

## 5. Experiments to run (8 seeds, 24 largest cases, same machine)

1. `lp_compact` after the existing compaction (the prototype's setting). Expect ≈ −0.015.
2. `lp_compact` *instead of* the existing compaction.
3. Iterate: LP → re-derive the pair axes from the new placement → LP again (2–3 rounds).
4. Diagonal pairs: both axis choices are valid; trying the other choice for the pairs that
   bind the most may free more wirelength.
5. Report total runtime with every score (the official score charges runtime).

Merge only if 1 (or 2) wins over the 8 seeds and the tests pass.

## 6. Pitfalls (all hit or checked in the prototype)

- `fpdev.load_cases()` changes the working directory: resolve file paths before calling it.
- The bbox lower-left must stay at (0, 0): blocks touching x = 0 / y = 0 with an L / B code
  are fixed there; the LP only allows coordinates ≥ 0.
- Preplaced blocks are fixed in both LPs (also when they pin W or H).
- A pair touching only at a corner has no overlap in either axis: treat it as diagonal.
- Equality constraints on R / T contacts only for blocks that touch the far edge *now*.
- The LP can only improve the given order; it cannot fix a bad arrangement or shrink the
  bounding box past tight chains.

## 7. Reproduce the prototype

```bash
.venv/bin/python scripts/run_parallel.py --cases 76-99 --seed 0 --label base_s0
.venv/bin/python analysis/lp_compaction_prototype.py results/<..._base_s0.json> --cases 76-99
#   options: --area-weight X (scales λ)
```
Needs SciPy (`uv pip install --python .venv/bin/python scipy`; it bundles HiGHS).
