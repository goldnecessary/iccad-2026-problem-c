# Development log (archived CLAUDE.md)

This is the full `CLAUDE.md` as it stood at commit b129d45 (branch `gp-init`, 2026-12-05),
kept verbatim: design rationale, every milestone (M1–M7a) with its experiments and
numbers, and the decisions taken along the way. Some parts are outdated (e.g. "Known
problems as of M4"); the current state is in `docs/HOW_IT_WORKS.md`. What happened after
2026-12-05 (net-aware moves, LP compaction, final evaluation, cleanup) is appended at the end:
[After the archive](#after-the-archive-2026-12-05--12-22).

Some files named below were removed or moved in the final cleanup (2026-12-22). The removed
ones are in git history at commit `618d4e0`:
- moved: `analysis/M6_GP.md` → `docs/GP_SEED.md`, `analysis/COMPACTION.md` →
  `docs/COMPACTION.md`, `docs/LPCOMP.md` → `docs/LP_COMPACTION.md`;
- removed: `analysis/FLOW_REVIEW.md`, `analysis/CONTEST_COMPARISON.md` (its conclusions are
  summarized at the end), `analysis/quality_gap.py`, `analysis/method_comparison.py`,
  `analysis/contest_comparison.py`, `analysis/lp_compaction_prototype.py`, old figures;
- options removed from the code because they were never adopted: `continuous_schedule`,
  `pin_patience`, `PackMode::kSequential`, `grow_mode` 1 / 3 (`grow_cap`, `grow_min`),
  `gp_convert`, `gp_ov_weight`, `gp_corner_pull`, `gp_whitespace`, `gp_fit_outline`,
  `gp_diag`, and the seed diagnostics in `solve_detailed`.

---

## ICCAD 2026 CAD Contest — Problem C (FloorSet Challenge): Final Project

## Ground rules
- Classical (non-ML) approach: B*-tree-family representations + simulated annealing (SA).
- Do NOT look at, search for, or reuse other contestants' solutions or code.
  Official organizer materials (spec PDF, README, evaluator, `optimizer_template.py`)
  and published academic papers are fine.
- Official repo: https://github.com/IntelLabs/FloorSet (folder `iccad2026contest/`).
  The spec PDF there is the source of truth; verify details against it.

## Problem summary
Inputs per case (k = 21..120 blocks):
- Block target areas a_i; fixed terminals (pins) with (x, y).
- Block-to-block nets: edge list `[i, j, weight]`. Block-to-pin nets: `[pin, block, weight]`.
- Constraint tensor `[k, 5]`: `[fixed, preplaced, mib_id, cluster_id, boundary_code]`.
- Target positions `[k, 4]` = `(x, y, w, h)`; -1 for free values.
Output: `(x, y, w, h)` per block, lower-left origin, floats allowed.

Hard constraints (violation => infeasible, cost M = 10):
1. Soft blocks: |w*h - a_i| / a_i <= 0.01, any aspect ratio.
2. No overlap (touching edges is OK).
3. Fixed-shape blocks: (w, h) exactly as given. Never rotate unless square.
4. Preplaced blocks: (x, y, w, h) exactly as given.

Soft constraints (normalized V_rel in [0, 1]):
- Grouping (cluster_id): group must be ONE connected component via shared edges of
  nonzero length. Violation = (#components - 1).
- MIB (mib_id): all members identical (w, h). Violation = (#distinct shapes - 1).
- Boundary bitmask relative to the solution's OWN bounding box:
  1 = left, 2 = right, 4 = top, 8 = bottom (corners combine, e.g. 9 = bottom-left).
- No fixed outline. Area is scored via bounding-box area only.

Cost per case:
  min( (1 + 0.5*(HPWL_gap + Area_gap)) * exp(2*V_rel) * max(0.7, RF^0.3), 10 - 1e-6 )
- HPWL: weighted, block centroids (block-block and block-pin).
- Gaps are relative to the ground-truth baseline (optimal by construction) and are
  clamped at 0, so beating the baseline earns nothing.
- RF = runtime / median runtime of all submissions (local evaluator uses RF = 1).
- Total score: weighted average with weight ~ exp(n/12). The 12 largest cases carry
  ~63% of the weight, the top 24 ~86%. Prioritize large-case feasibility and quality.

Useful commands (from the official README):
- `python iccad2026_evaluate.py --baseline --output baselines.json`
- `python iccad2026_evaluate.py --visualize --test-id N`
- `optimizer_template.py` = organizer's basic B*-tree SA skeleton (ignores all
  fixed/preplaced/MIB/grouping/boundary constraints). Use for the I/O interface only.

## Framework (current design)

**Principle: all three soft constraints are enforced HARD, by construction or by move
rejection.** The search only visits states with V = 0 (or a constant unavoidable V, see
"Special cases"), so the SA cost is area + wirelength only.

### Representation
- **Two MP-tree style corner trees: left-bottom (LB) and right-top (RT).** The LB tree
  packs toward the (0, 0) corner, so its branches give left / bottom contact. The RT
  tree packs toward the (W, H) corner, giving right / top contact, and moves with the
  outline when it is expanded or contracted. The two trees use separate contours and
  CAN overlap; any LB/RT overlap means "outline too small" (handled by the outer loop).
- **Groups -> islands (HB*-tree idea).** Each group (cluster_id) is packed by its own
  sub-B*-tree, then treated as one rigid node in an LB or RT tree. Contour nodes expose
  the island's irregular profile to neighbors.
- **Grouping is HARD by construction (lower-contour clamp).** Plain B*-tree packing of an
  island can disconnect in exactly one way: a left child (right-adjacent) dropping to the
  empty island floor beside a raised parent (right children always rest on a member;
  left children resting on a nonzero contour do too). Rule for a left child:
  `y = top_contour(x, x+w); if (y == island_floor && h <= parent.y) y = parent.y;`
  i.e. never let it float free below its parent. By induction every island is connected,
  so every tree is legal and no move is rejected for grouping. Random-tree test
  (`analysis/clamp_experiment.py`, 20k trees per size): standard packing disconnects 4% / 10% / 13% /
  17% of islands of size 3 / 5 / 7 / 10; clamp 0. Best-of-300 whitespace unchanged
  (0.116 vs 0.116 at size 5, 0.229 vs 0.231 at size 10).
- **DSU is an assertion, plus a guard on paths the proof does not cover.** The proof
  assumes an island is packed in isolation from its root and then moved rigidly
  (translate / mirror). Anything that moves individual members afterwards (shifting an
  anchored island's members around obstacles, the corner-pinned member of a TL/BR
  island) must either apply the same clamp logic or be DSU-checked/rejected. Simplest:
  make the anchored member the island root, so the island is still packed from its root.
  Connectivity follows the evaluator EXACTLY (`edge_connected`, no epsilon; corner-only
  contact does not connect).
- **Boundary is HARD by construction.** L/B-coded blocks go on LB-tree boundary
  branches, R/T-coded on RT-tree boundary branches. Boundary members inside islands
  must sit on the island's outer profile, with the island on the matching branch.
- **TL / BR corner blocks are corner-anchored obstacles.** Neither tree reaches both
  sides of a TL (left + top) or BR (right + bottom) corner, so these blocks are pinned
  to the outline corners, TL at (0, H - h) and BR at (W - w, 0), move with the outline,
  and both trees pack around them like preplaced blocks. A cluster containing one
  becomes a corner-anchored island (~20% of TL / ~24% of BR blocks are in a cluster).
  BL / TR corner blocks are simply the LB / RT tree roots (≤ 1 per corner code per case).
- **A group is never split across trees.** Placement by the sides the group needs
  (360 validation clusters):
  | needs | clusters | placement |
  |---|---|---|
  | none | 96 | either tree (moving an island between trees is an SA move) |
  | L / B / LB | 45 / 34 / 21 | LB tree (an LB island is the LB root) |
  | R / T / RT | 40 / 30 / 36 | RT tree (an RT island is the RT root) |
  | LT / RB | 28 / 29 | corner-anchored obstacle island at TL / BR (like TL/BR blocks) |
  | T+B | 1 | special case | 
  | L+R | 0 | - |
  LT/RB islands are packed in the corner's frame (e.g. mirrored in y for TL) so L members
  land in the island's x = 0 column and T members in its top row; the corner block, if in
  the group (20/28 LT, 24/29 RB), is the island root. 57 corner-obstacle islands (~0.6 per
  case, up to 10 blocks) eat into the LB left column / RT top row: measure the overhead in
  milestone 4; splitting such islands across trees (with a DSU check) is the fallback.
- **Preplaced blocks:** fixed blockages that packing routes around (MP-tree style:
  shift a colliding block until clear; shift along the boundary so contact is kept).
  An island containing one is anchored (PARSAC-style anchored nodes).
- **Soft blocks:** aspect-ratio variable per block within the 1% area tolerance.
- **MIB is HARD by construction:** one shared shape variable per MIB group.
- **Islands:** mirroring moves always allowed; 90-degree rotation only if the island
  contains no non-square fixed-shape block.

### Search
- SA moves: move/swap nodes (within and across sub-trees), reshape soft blocks,
  mirror islands, intra-island moves. Grouping needs no rejection (clamp); reject only
  moves that break boundary placement rules (and DSU-guarded paths, see above).
- **SA cost = wirelength + area only**, normalized by proxies, because `solve()` never
  sees the baseline: e.g. `HPWL / H_ref + λ · Area / Σa` (H_ref from the initial
  solution). No violation terms, no exp, no runtime factor (runtime is controlled by the
  iteration budget, not the cost), no 10 - 1e-6 cap.
- A full violation count (DSU + boundary + MIB, all cheap) runs as an ASSERTION in debug
  builds / tests to catch construction bugs, not as a cost term.

### Outline control (outer loop, NOT an SA move)
1. Start loose: total block area + ~15% whitespace (W/H free unless pinned, see below).
2. Run SA at a fixed outline.
3. On failure (LB/RT overlap or overflow stalls N iterations): expand a step, brief reheat.
4. On success with slack: shrink a step. Converges toward the tightest feasible outline.
Rationale: an "expand" SA move is uphill immediately and only pays off later, so at
low temperature it is never accepted; shrink/expand would also be asymmetric.
- **Pinned dimensions.** A preplaced block with an R bit (codes 2, 6, 10) cannot move, so
  W must equal its x + w exactly: wider leaves it short of the edge, narrower makes it
  stick out so every RT-tree R block misses the edge. Likewise a preplaced T-bit block
  (codes 4, 5, 6) pins H to its y + h. The loop adjusts only free dimensions.
  Preplaced blocks with no code or with L/B codes (always at x = 0 / y = 0) pin nothing.

### Special cases (first three involve preplaced blocks WITH boundary codes)
| issue | validation cases | handling |
|---|---|---|
| R-coded preplaced block pins W / T-coded pins H | 29 W, 28 H | adjust only the free dimension |
| Both W and H pinned | 9 (4 of the top-24: k = 90, 109, 110, 120) | brute force: run (a) pinned outline and (b) expanded outline accepting 1 violation; keep the better. Whitespace inside the pinned W×H is 1–4%; case 31 is −0.6% (cannot fit even with 1% soft shrink) |
| Two preplaced R (or T) blocks with different edges | 4 (3 R, 1 T) | pin to the outer edge (max); the other is 1 unavoidable, constant violation |
| Cluster needing both T and B (not preplaced) | 1 (case 0, k = 21, codes TR + B) | brute force: drop the T or the B requirement; keep the better |
| Two-sided cluster (LB/RB/LT/RT) whose corner is held by a corner-coded block OUTSIDE the cluster | 21 of 114 two-sided clusters, in 18 cases (4 of the top-24); + 2 cases where two clusters need the same corner | the island must wrap around the corner block or give up one side. **Decided: accept the violation for now** = the members needing the given-up side (give up the side with fewer: 1 member in 20 of 21 clusters, 2 in one; ≈ ×1.03 each on large cases). Later: put the outside corner block in the island's sub-tree as a pseudo-member root (DSU-guard that island, since real members must connect without it) |
Common case: in the other 92 two-sided clusters (81%) the corner block is IN the cluster
→ it is the island root, and the island is corner-anchored. None of these special cases
require move rejection for grouping.

### Safety
- Track the best FEASIBLE solution throughout the run.
- Fallback: the LB tree alone with free height (plus preplaced obstacles) is always
  overlap-free; `stack_fallback` in `src/shelf_packer.cpp` is the last resort.
- Never return an infeasible case (cost 10); a soft violation costs at most exp(2*V_rel).

## Validation-set facts (from `analysis/`, see `analysis/FINDINGS.md`)
Reproduce with `.venv/bin/python analysis/validation_stats.py`. GT = ground-truth placement.
- **Whitespace target ~3%.** GT bbox ≈ Σa / 0.97 (range 1–5%). +15% whitespace ≈ 14%
  area gap ≈ ×1.07 cost. Start loose for feasibility, but shrink toward 3–5%.
- **GT violates soft constraints; V_rel is NOT clamped.** GT has soft violations in 90/100
  cases (mean GT cost 1.11). Matching GT area/HPWL with zero violations scores ~1.00,
  i.e. better than GT. GT misses only R/T boundary codes (L/B/BL: 0%, R/T/TL: 14%,
  BR: 32%, TR: 52%), by small gaps (median 0.8% of the bbox side).
- **One soft violation ≈ 7% area gap** on large cases (N_soft ≈ 59 → ×1.034 each).
  This is why the design enforces soft constraints hard rather than trading them for area.
- **Anchor packing at (0,0).** GT bbox origin is (0,0) in 100/100 cases; preplaced
  coordinates are in that frame and reach ~82% of W/H (median). Pins do NOT reveal W/H
  (they extend up to 20% beyond the bbox).
- **Large cases are tall:** GT W/H mean 0.62 on the top-24 (0.49–1.66 overall). Do not
  fix a near-square outline; try several aspect ratios or let the outer loop adjust it.
- **Soft blocks:** GT aspect ratio ≤ 3 always → reshape range [1/3, 3]. Size soft blocks
  at ~0.991 × target area (1% tolerance minus float margin): ~0.9% free area.
- **MIB:** exactly 1 group per case (3–7 members). In 56% of cases it has a fixed/
  preplaced member, which dictates the shape (never conflicting). Members are spread
  across 0–2 clusters plus free blocks → an MIB-shape move repacks every affected island.
- **Clusters:** 3–4 per case, sizes 2–10. 73% have ≥1 boundary member; 32% need TWO
  sides (RT/RB/LT/LB) → effectively a corner island. 54% contain a fixed/preplaced
  block (cannot rotate); ~0.7 clusters/case contain a preplaced block (anchored island);
  56 clusters combine preplaced + boundary members. Conflicts: none need L+R, one needs T+B.
- **Per-block overlap:** ~13 blocks/case carry ≥2 constraint types. Most common:
  cluster+boundary (~5/case), fixed+boundary, fixed+cluster, MIB+boundary.
- **Boundary codes:** 11–37 blocks/case; each corner code (TL/TR/BL/BR) ~once per case;
  codes with a top bit 3–9 per case.
- **Tooling:** root `FloorSet/requirements.txt` pins Shapely 2.0.5, which crashes with
  NumPy 2.x; use `FloorSet/iccad2026contest/requirements.txt` (venv has Shapely 2.1.2).

### Implications for the design
- **Islands must be boundary-aware, not packed in isolation.** Place L-coded members
  on the island's left profile (leftmost branch), B-coded on its bottom chain, etc.
  Track each island's required outward sides; only place it where those sides can be
  reached (reject otherwise). Mirroring swaps L/R requirements and is the main fix move.
  Corner islands compete with the ~4 corner-coded single blocks for the 4 corners.
- **Anchored islands are a core path, not an edge case:** the preplaced member fixes
  the island's position, other members pack around it, no whole-island moves.
- **Island moves:** mirror is legal for movable islands; rotation is blocked for the
  ~54% containing a non-square fixed block.

## Known problems (priority order, as of M4)
Current standing (all 100 cases @1600 moves/block): score ~1.40, quality ~1.25, V_rel ~0.03.
1. **Anchored islands (M5).** ~56 grouping violations, all in clusters with a preplaced
   member (~0.7 clusters/case). Make the preplaced member the island root and pack the
   island around obstacles (DSU-guarded).
2. **Rigid islands vs preplaced blocks.** ~33 boundary violations: a root / corner island
   colliding with a preplaced block in its footprint shifts as a whole and its edge members
   lose contact. Same fix as 1 (obstacle-aware packing for islands with known positions).
3. **HPWL gap (~0.42 top-24).** Largest remaining quality term. Next levers: net-aware moves
   (insert next to a strongly connected neighbor), incremental HPWL (more moves per second;
   quality still improves with budget), connectivity-driven initial trees.
4. **Area gap (~0.22 top-24 vs ~0.03 GT whitespace).** Sources: LB/RT seam (~+0.02–0.03),
   island pockets (~+0.03 quality incl. HPWL), corner obstacles, fully pinned outlines
   (9 cases, 1–4% slack).
5. **Structural boundary conflicts (~26 + 22 decided side drops).** Fully pinned outlines
   (brute-force pinned vs expanded not implemented yet), BL root vs left-edge preplaced,
   corner blocks sliding around preplaced blocks, corner-conflict clusters.
6. **Runtime.** ~12 s for k = 120 at 1600 moves/block (RF counts in the real contest).
   Official winners: 0.7495 on the hidden set in 28 s total → quality × violation ≤ 1.071
   (RF floor 0.7). Ours at ~30 s (400 moves/block): 1.575 at RF = 1. 1600 moves/block is
   likely worse officially than 400 (runtime penalty). Always report total runtime with
   scores. See "Contest comparison" in [After the archive](#after-the-archive-2026-12-05--12-22).
(Conflicting constraints are nearly absent; the few that exist are in "Special cases".)

## Implementation notes
- Code layout: C++17 core in `src/` (namespace `fp`, no Python dependency), pybind11
  module `fpcore` in `bindings/`, evaluator entry `my_optimizer.py` (class `MyOptimizer`;
  the name matters because the evaluator's `issubclass` check can fail when it runs as
  `__main__`). Build + evaluate with `scripts/evaluate.sh`; tests in `tests/`.
- `fp::solve` must always return a placement that passes `check_feasibility`
  (falls back to `stack_fallback`). Keep that invariant as the solver grows.
- Child-role convention: the MP-tree patent swaps roles vs. the original B*-tree
  (right child = adjacent block to the right; left child = above at same x). Pick ONE
  convention and use it consistently for islands and sub-trees.
- Use an epsilon for overlap and boundary-contact comparisons (evaluator: 1e-6), BUT
  grouping connectivity is EXACT in the evaluator (shapely union): a 1e-12 gap
  disconnects. Packers must produce bit-identical abutment coordinates
  (e.g. child.x = parent.x + parent.w, computed once); `edge_connected` uses no epsilon.
- **All coordinates and dimensions on a dyadic grid (multiples of 2^-10).** Translating a
  packed island by dx breaks bit-exact abutment in 12.5% of cases with arbitrary floats
  ((A.x + dx) + A.w != (A.x + A.w) + dx), and in 0% on a 2^-10 grid, where additions,
  translations and mirroring (X - x - w) are exact. All inputs are integers (areas,
  fixed/preplaced dims, preplaced x/y, pins: 0 non-integers in 100 cases), so only soft
  blocks need care: pick w on the grid, round h = area/w to the grid (~1e-5 relative
  error, far below the 1% tolerance; combine with the 0.991 x target sizing).
  Never build with `-ffast-math`.

## Immediate next steps
1. ~~Validation-set statistics~~ — done (`analysis/`, summarized above).
2. ~~Python ↔ C++ (pybind11) pipeline with a trivial always-feasible packer~~ — done.
   Shelf packer: 100/100 feasible, score 9.63 (V_rel 0.80, area gap 0.22, HPWL gap 1.34).
3. ~~C++ metrics and costs~~ — done (`src/metrics.*`, `src/sa_cost.hpp`, `src/dsu.hpp`).
   `count_violations` (debug assertion), `SACost` (HPWL/H_ref + area/A_ref), and
   `score` (official formula; exact with the real baseline, else `estimate_baseline`,
   area = Σa/0.97, within ±2% of the real one). `tests/test_metrics.py`: 700 placements
   match the evaluator exactly (HPWL, area, each violation type, V_rel, cost); grouping
   rule fuzzed against shapely (20k layouts). Timing on k = 120: HPWL ~50 µs (b2b nets
   ~ complete graph: 7056 of 7140 pairs), violations ~5 µs, feasibility ~20 µs.
   → Plan incremental HPWL for SA runtime.
4. Prototype, in measurable milestones (decided defaults: original B*-tree child roles,
   left = right-adjacent / right = above; RT tree = LB packing in a frame mirrored in both
   axes; boundary members on root chains: right-chain = x = 0 column, left-chain = y = 0
   row, which preorder packing preserves):
   M1. ~~LB tree only, single blocks, hard constraints (preplaced as obstacles, fixed
       shapes), shared MIB shape, free height, SA on area + HPWL~~ — done (`src/bstar.*`,
       `src/sa.*`, `src/shape_model.*`, `src/grid.hpp`). 100/100 feasible, all output on
       the 2^-10 grid. Top-24 means (quality = 1 + 0.5(HPWL gap + area gap)):
       | moves/block | quality | HPWL gap | area gap | s/case |
       |---|---|---|---|---|
       | 400 (default) | 1.70 | 1.17 | 0.23 | 2.2 |
       | 1600 | 1.52 | 0.90 | 0.14 | 8 |
       | 6400 | 1.40 | 0.69 | 0.10 | 32 |
       Not converged: quality keeps improving with budget (~45 µs/move) → move speed
       (incremental HPWL / packing) pays off directly. HPWL gap is mostly b2b (p2b is
       only ~5% of baseline HPWL). Main defect: with free height the SA drifts into strip
       layouts (our W/H 0.04–7.9 vs GT 0.49–0.80; soft blocks tile a column at low area
       but HPWL explodes): extreme-aspect cases have HPWL gap 0.9–1.9 vs 0.3–0.6 for
       near-GT aspect. The M2 outline loop is the fix.
   M2. RT tree + outline loop (pinned dimensions) — implemented (`src/sa.*` `Annealer`,
       B*-tree forest in `src/bstar.*`, `PackMode` LB_ONLY / OVERLAP / SEQUENTIAL,
       `scripts/viz.py` viewer, `fpcore.solve_detailed` for diagnostics). Outline loop:
       14 SA phases at fixed W x H; area bisected between smallest feasible / largest
       infeasible (x0.96 / x1.05 until bracketed). Phase cost = HPWL/H_ref + area/A_ref +
       mu * (overflow + LB/RT overlap)/A_ref, with mu ramping x8 within a phase and doubling
       after a failed phase (HPWL rewards LB/RT overlap, so a fixed mu=10 got stuck infeasible).
       Obstacles: right children (vertical stacks) are raised; root / left children
       (horizontal chains) shift right OR raise, whichever displaces less (raise-only cannot
       get a row past a tall obstacle; shift-only pushes tall bottom-row blocks past every
       overhead obstacle). Outline clamping: when one side hits its lower bound the other
       gets A / bound (clamping one side alone inflated the area and stalled the loop).
       **Seam experiment** (top-24; LB_ONLY = control with the same loop):
       | mode | area gap @1600, 3 seeds (mean) | area gap @6400 (median) | HPWL gap @6400 |
       |---|---|---|---|
       | LB only | 0.122 / 0.134 / 0.126 (0.127) | 0.066 (0.051) | 0.90 |
       | LB + RT, overlap | 0.141 / 0.166 / 0.157 (0.155) | 0.082 (0.079) | 0.94 |
       | LB + RT, sequential | – | 0.111 (0.108) | 0.96 |
       **The seam costs ~+2.8 area-gap points at 1600 moves/block and ~+1.6 at 6400**
       (≈ ×1.01 on cost, less than one soft violation ≈ ×1.034); it shrinks with budget.
       OVERLAP is the mode to keep; SEQUENTIAL is worse. LB_ONLY occasionally finds no
       feasible outline (single tree has nothing forcing it to use the width; falls back).
       Bigger lever now: HPWL gap ~0.9 (≈ 0.45 of quality) — worse than M1 free height
       (0.69 @6400), so the outline loop / penalty schedule costs HPWL. Investigate before
       or alongside M3 (phase budget split, reheat, penalty schedule, move speed).
   **HPWL tuning (after M2).** Cause of the ~0.9–1.1 HPWL gap: the per-phase reheat to
       0.05·t0 scrambled the layout every outline step. Fix: reheat 0.003·t0 after a
       feasible phase, 0.05·t0 after an infeasible one (adaptive, so a failed phase can
       still rearrange), t_final 1e-4·t0. Top-24 @1600 moves/block, 3 seeds:
       | schedule | HPWL gap | area gap | quality |
       |---|---|---|---|
       | old (reheat 0.05, t_final 1e-3) | 1.16 / 1.10 / 1.06 | 0.141 / 0.166 / 0.157 | 1.630 |
       | adaptive reheat (new default) | 0.58 / 0.64 / 0.61 | 0.137 / 0.140 / 0.152 | 1.376 |
       Other knobs are within seed noise (±0.03 quality): phases 4–20, penalty 3–30, ramp 2–8,
       init whitespace 0.08, aspect 0.6. Continuous cooling across phases hurts area (early
       hot phases rarely feasible → outline grows). Removing the outline makes HPWL WORSE
       (0.62 @6400: layouts sprawl), so the outline helps wirelength. The default budget
       (400 moves/block) is too small for this schedule (top-24 quality 1.59); use ≥1600.
       Nets: dense (7056 for k = 120), weight vs GT distance r ≈ −0.55, top 10% of nets give
       only 19% of baseline HPWL → HPWL is a global neighborhood objective. Remaining gap
       (~0.6 @1600, ~0.5 @6400) is not a hyperparameter problem: next levers are net-aware
       moves (insert a block next to a strongly connected neighbor), move speed
       (incremental HPWL), and a connectivity-driven initial tree.
   M3. ~~Boundary chains for single blocks; TL/BR corner obstacles~~ — done
       (`Annealer` requirements in `src/sa.cpp`; `detach` / `attach` / `slot_info` in
       `src/bstar.*`). L → LB root's right-chain (x = 0 column), B → LB left-chain (y = 0
       row), R / T → the same chains of the RT tree (mirrored), BL / TR → the roots (locked),
       TL / BR → pinned to the outline corners as obstacles for both trees. Moves keep every
       requirement by construction: a constrained block is only reinserted under a node of
       its chain (row: as left child, column: as right child); swaps only pair slots both
       blocks accept; push-down (`detach`) never takes another block off a chain. A
       post-move check undoes any violation (counted as `req_rejects`, always 0 so far).
       Packing fixes found on the way:
       - Column nodes (root's right-chain) get x = 0, not parent.x, so a root shifted
         right past an obstacle no longer drags the whole L column off the edge.
       - The root raises over obstacles (keeps the column) unless it must keep the floor;
         B / T / BL / TR blocks never get raised, only shifted (`keep_floor`).
       - A pinned TL / BR block that collides with a preplaced block slides along one edge
         (TL down along x = 0, BR up along x = W) instead of overlapping it (case 12: a
         preplaced block near the BR corner made every outline infeasible).
       - Residual boundary violations (structural conflicts) are priced in the SA cost and
         in the final outline choice at the official rate, ~4/N_soft each, measured against
         the outline (measuring against the bbox made the term noisy and hurt badly).
       Results, all 100 cases @1600 moves/block (seeds 0 / 1): total score 2.19 / 2.20
       (6.81 before M3), quality 1.22, V_rel 0.25 (now almost all grouping: ~1100 grouping vs
       ~26 boundary violations). Remaining boundary violations are conflicts with preplaced
       blocks: 13 preplaced (pins released when a fully pinned outline does not fit,
       conflicting R/T edges) + 13 movable corner blocks (TL/BR slid, BL root shifted past a
       preplaced block on the left edge).
   M4. ~~Islands (clamp, corner anchoring)~~ — done. Forest contents are items (a block
       or an island); `src/tree_moves.*` (Req {tree,row,col}, requirement-preserving
       build / swap / move, shared by forest and island trees); `src/packing.*` (items placed
       by their member rects, not the bbox, so pockets are usable; frames LB/RT/TL/BR as
       involutions; `pack_island` with the clamp). Island placement by required sides
       (table above); inside an island the frame's column side -> island column, row side ->
       island row; the corner member is the locked island root. Moves: 15% island-internal
       (swap / move), rest as M3 (30% forest swap, 40% forest move, 30% reshape).
       Results, all 100 cases @1600 (seeds 0 / 1):
       | | score | quality | top-24 area / HPWL gap | boundary viol | grouping viol |
       |---|---|---|---|---|---|
       | M3 (no islands) | 2.23 / 2.23 | 1.23 | 0.19 / 0.39 | 26 / 24 | 1126 / 1139 |
       | M4 islands | **1.40 / 1.41** | 1.25 | 0.22 / 0.42 | 73 / 82 | **57 / 55** |
       Clamp + exact grid verified: clusters WITHOUT a preplaced member are never split
       (asserted in tests/test_pipeline.py); all remaining grouping violations are clusters
       with a preplaced member (M5). Island overhead ≈ +0.03 quality.
       Boundary: 22 island-member violations are the decided side drops; ~33 more come from
       rigid islands colliding with preplaced blocks inside their footprint (e.g. case 25: a
       preplaced R block on the right edge forces the RT-root island to shift, so all its R
       members lose contact). Fix belongs with M5: obstacle-aware island packing for islands
       whose position is known (root / corner islands; anchored islands), DSU-guarded since
       obstacles void the clamp proof.
   M5. Special cases, one at a time:
       a. ~~Anchored islands~~ — done. A cluster with a preplaced member becomes an anchored
          island (preplaced member = locked root at its fixed position, `PackOptions::
          root_fixed`; members packed with the clamp around obstacles; an obstacle for the
          trees; orientation = one of LB/RT/TL/BR frames, an SA move) ONLY if every coded
          movable member needs edges the anchor touches in OUR outline (L: x = 0, B: y = 0,
          R/T: the anchor pins W/H). Then the allowed frames put the island's column/row on
          those edges and members get the matching requirement. Otherwise (35 of 70 clusters)
          M4 behavior: separate island, ~1 grouping violation. Splits are DSU-counted and
          priced (obstacles void the clamp proof). Anchoring all 70 halved grouping
          violations but doubled boundary ones (members lost their edges) — worse.
          4 seeds @1600: mean score 1.455 -> 1.440, V_rel 0.031 -> 0.027, grouping
          violations ~56 -> ~31, boundary unchanged. Seed spread is large (1.39–1.58).
       b. ~~Obstacle-aware root / corner islands~~ — done. An island that is a tree root or
          pinned to a corner has a known position, so its members are packed in place in
          that frame around the obstacles (`pack_island_in_frame`, `PackOptions::
          root_prepacked`): column members raise, row members shift, instead of the whole
          rigid island moving. Splits DSU-counted and priced. 4 seeds @1600: mean score
          1.440 -> 1.396 (spread 1.36–1.41), V_rel 0.027 -> 0.020, boundary violations
          ~78 -> ~53, grouping ~31 -> ~34. Alternatives tried: falling back to the rigid
          island whenever in-place splits (1.420: most of the gain is from trading one split
          for several edge contacts), choosing per evaluation by violation count (1.418).
          Since splits are now allowed by design, the "plain islands never split" invariant
          is tested with in_place_islands=False (`test_islands_connected`).
       c. ~~Fully pinned outlines~~ — investigated, no change (option `pin_patience`, default
          1). The pinned outline gets one phase, fails, then the H pin is released and the
          outline ends 13–26% taller (e.g. case 99: 306.8 vs pinned 265). Giving the pinned
          outline more phases does not help: with patience 14 the SA NEVER packs any of the
          9 cases into the pinned outline (1–4% slack) and everything falls back; patience
          4–7 wastes budget (seed-dependent blow-ups, scores 2.6 / 5.7 on these 9 cases).
          Root cause is the general area gap (we need ~15–20% whitespace on large cases),
          not the pin logic; revisit only once packing is much tighter.
       d. ~~Corner blocks squeezed by preplaced blocks~~ — done. The BL root violations were
          mostly a BL block that fits in the corner only in a narrow window (e.g. case 43:
          preplaced on the bottom edge at x = 17 and on the left edge at y = 27 → needs
          w <= 17, h <= 27) which random reshapes rarely hit. Corner-fit move (5%): for a
          soft block that must sit in a frame corner (BL / TR root, pinned TL / BR), set the
          widest width that fits next to the obstacles of that corner (h from the area).
          4 seeds @1600: mean score 1.396 -> 1.389, V_rel 0.020 -> 0.018, boundary
          violations ~53 -> ~44. Some remain unavoidable (e.g. case 80: the corner is held
          by an anchored island).
       Remaining boundary violations (~44/run): ~13 preplaced (released pins, conflicting
       edges), ~22 decided cluster side drops, the rest corner / island conflicts.
   M6. **Global placement seed** (branch `gp-init`; `gp_init`, default on there, `--no-gp`
       = M5d exactly). Why: `analysis/quality_gap.py` showed the largest single loss is
       arrangement: on the top-24 the heaviest 10% of nets are 2.6x their GT length (at
       equal bbox area), the rest only 1.18x. After the SA temperature random walk:
       soft blocks near-square, then `src/global_place.*` places the forest items (blocks /
       island bboxes) at the current outline: WA wirelength (2-pin nets: WA(d) = d·tanh(d/2γ)),
       pairwise overlap (items + fixed obstacles), outline and boundary-pull penalties,
       Adam, 400 iterations (~ms). Then `build_by_insertion` (sa.cpp) rebuilds the forest:
       roots = locked / closest to the frame origin, items inserted in frame x + y order,
       each trying the 8 nearest requirement-allowed child links, packing the tree for
       each, keeping the least (own + others' displacement + overflow). SA then starts at
       `gp_t_start` = 0.003·t0 (the feasible-phase reheat).
       - Converter matters most (top-24, seed 0): GP positions HPWL gap 0.31 (≈1.5%
         overlap); anchor-only insertion → packed seed 0.98 / area gap 2.07; row-based
         (every row head lands in the x = 0 column, so columns overflow) 1.33 / 2.97;
         packing-evaluated insertion 0.61 / 1.25 (still ~17% overflow, LB/RT collide at the
         BR / TL corners).
       - Start temperature (top-24 @400, 4 seeds, mean): no GP 1.543; t_start 1.0 1.565,
         0.2 1.503, 0.05 1.499, 0.02 1.467, 0.003 **1.452**, 0.001 1.454, 0.0003 1.491. A
         normal start scrambles the seed. gp_iters 1000 and reheat_on_fail 0.01: no gain.
       - All 100 cases (seeds 0 / 1): @400 1.620 / 1.531 → **1.461 / 1.469**
         (runtime 30.1 → 36.5 s total, +20% from the converter's trial packings);
         @1600 1.418 / 1.383 → **1.334 / 1.353**. GP @400 ≈ no-GP @800 (1.467, 62 s).
         Top-24 @400: HPWL gap 0.578 → 0.530, area gap 0.341 → 0.320, heaviest-net
         ratio 2.59 → 2.35, whitespace 38.8% → 36.7%.
       The converter loses half of GP's HPWL advantage (0.31 → 0.61) and leaves overflow.
       **Converter experiments (all off by default, defaults reproduce the run above
       exactly).** Options: `gp_convert` 0 = displacement-scored insertion (default),
       1 = HPWL-scored insertion (placed items packed, the rest at GP positions, +
       `gp_ov_weight` · relative overflow), 2 = legalize + compact each tree toward its corner
       (`constraint_compact`: every pair separated along one axis, longest paths, obstacle
       lower bounds) + exact B*-tree extraction (lowest item of each x = left child of an item
       ending there, the rest right children of the next lower item; ~95% of links exact,
       illegal ones fall back to insertion), 3 = 2 with HPWL scoring, 4 = compact + insertion
       without extraction; `gp_corner_pull` = tree-aware GP (after half the iterations assign
       trees, then linear gravity toward the tree's corner); `gp_whitespace` = run GP and the
       first phase at a tighter outline. Top-24 @400, mean of 4 seeds (0–3) / 8 seeds:
       | variant | seed HPWL gap | seeds 0–3 | seeds 0–7 | final HPWL gap (0–3) |
       |---|---|---|---|---|
       | no GP | – | 1.543 | – | 0.566 |
       | 0 displacement insertion (default) | 0.64 | 1.452 | 1.474 | 0.513 |
       | 1 HPWL insertion, ov 0.5 / 2 / 8 | 0.58–0.60 | 1.503 / 1.499 / 1.494 | 1.484 (ov 8) | 0.53–0.55 |
       | 2 compact + exact extraction | 0.91 | 1.488 | – | 0.541 |
       | 3 = 2 + HPWL scoring | 0.89 | 1.528 | – | 0.565 |
       | 4 compact + insertion | 0.78 | 1.464 | 1.460 | 0.531 |
       | corner pull 3 / 30 | 0.64 / 0.81 | 1.445 / 1.463 | 1.456 (3) | 0.511 / 0.543 |
       | GP whitespace 0.06 / 0.10 | 0.65 | 1.526 / 1.478 | – | 0.571 / 0.543 |
       Seed-to-seed spread is ±0.04 per run, so ±0.015 on an 8-seed mean: **none of the three
       ideas beats the default**; the final HPWL gap stays 0.51–0.57 whatever the seed's gap.
       Why: the converted seed overflows badly (bbox ≈ 2.2–2.7x baseline; each tree reaches
       110% / 130% of the outline in x / y from its corner, while the GP positions of the same
       items reach only 89%), and the near-frozen first SA phase spends itself removing that
       overflow, which washes out the converter's HPWL differences (best seed HPWL, option 1,
       ends worst-but-one). The inflation is B*-tree packing itself, not GP's shape (corner
       pull leaves it unchanged): preorder packing puts a right child (above) after its
       parent's whole left subtree, so a block overhanging to the right lands on top of
       everything packed there; column / row chains stack items that GP put side by side;
       obstacles (3–25 per case: preplaced, corner items, anchored islands) shift whole
       chains. A converter can only help if the packed seed fits the outline.
       **Overflow diagnosis** (`gp_diag` switches, `diag_ext` in `solve_detailed`): packing
       order costs little (both causes removed: 0.92 / 0.95 ≈ GP compacted without a tree);
       the overflow is boundary chains x obstacles. Edge capacity: squared soft blocks that
       must touch the left edge sum to 0.99 H on average (> 1 in 11/24 cases; B 0.77 W,
       R 0.76 H, T 0.67 W). `gp_edge_fill` (default 0 = off) flattens edge-coded soft blocks
       in the seed to fill at most that fraction of their edge: 0.7 → LB y 1.32 → 1.12, seed
       area gap 1.28 → 0.98, top-24 8 seeds 1.474 → 1.451 (area gap 0.288 → 0.265; final HPWL
       gap unchanged 0.518 → 0.527). The rest is obstacles at the chain ends (TL / BR corner
       items, edge preplaced): flattened + no obstacles gives LB y 1.00, RT x 0.80.
       **Where GP's advantage is lost** (per-phase trace, top-24, 4 seeds): phase 0 is
       feasible in only 1% of runs (with or without GP: the 15% outline is too tight); each
       failed phase grows the outline x1.05 and reheats to 0.05·t0, and the first feasible
       layouts (phases 1–3) have HPWL gap 0.71–0.81, worse than the start seed (0.64). The
       outline settles near area gap 0.30 by phase 6; final HPWL gap 0.50 (GP) vs 0.57.
       `gp_fit_outline` (grow the outline until the start seed fits, then only shrink;
       `outline_shrink` sets the step) fails: the seed only fits at ~11x the baseline area
       (median area gap 10.7; 2.2 with gp_edge_fill 0.7) because the LB and RT trees each
       overrun the far side and overlap; 14 phases then shrink only to area gap 4–7.
       The start seed itself must become compact.
       **Failed-phase handling + obstacle-aware edge budget (new defaults).** Three changes:
       (a) `reheat_on_fail` 0.05 → **0.003**: a failed phase no longer reheats, so the GP
       arrangement survives the early failed phases; (c) `grow_mode` **2**: a failed phase still
       grows the area x1.05, but only on the side(s) that overflow (split by the log of each
       side's needed factor, measured from the phase's least-violating state; overlap spread over
       both), so the aspect ratio follows the layout (`aspect_` member); (1) `gp_edge_fill`
       **0.8** + `gp_edge_obs` **true**: the edge budget is 0.8 · edge minus fixed-shape /
       corner-coded edge blocks minus the union span of obstacles (preplaced, corner items,
       anchored islands) within ~one block size of the edge. Top-24 @400, 8 seeds:
       | variant | score | HPWL gap | area gap | seed area gap |
       |---|---|---|---|---|
       | old default | 1.474 | 0.518 | 0.288 | 1.28 |
       | a | 1.446 | 0.460 | 0.303 | 1.30 |
       | c | 1.465 | 0.522 | 0.264 | 1.28 |
       | edge 0.8 + obstacles | 1.456 | 0.525 | 0.243 | 0.94 |
       | a + c | 1.425 | 0.454 | 0.278 | 1.30 |
       | a + edge 0.8 + obstacles | 1.433 | 0.459 | 0.259 | 0.94 |
       | **a + c + edge 0.8 + obstacles (default)** | **1.415** | 0.457 | 0.254 | 0.94 |
       | a + c + edge 0.75 / 0.9 + obstacles | 1.418 / 1.426 | 0.457 / 0.455 | 0.258 / 0.256 | 0.91 / 1.05 |
       All 100 cases (seeds 0 / 1): 1.461 / 1.469 → **1.393 / 1.411** (HPWL gap 0.390 → 0.351,
       area gap 0.230 → 0.218), same runtime. The HPWL gain is almost all from (a); (c) and the
       edge budget mostly cut area. Rejected: (b) `grow_mode` 1 / 3 = grow the area to the
       measured need (1.662 / 1.635): the least-violating state of a failed phase is the one the
       penalty squeezed hardest, so the need is underestimated (~x1.01 per phase) and the
       outline never catches up (case 99, fully pinned, never feasible → 9.79); with a x1.05
       floor (`grow_min`) it only ties the old default (1.465). `reheat_on_fail` 0.01: 1.478.
       M6 design history + step-by-step flow after GP (Chinese): `analysis/M6_GP.md`; M5d vs M6
       averages: top-24 8 seeds 1.575 -> 1.415, all 100 (2 seeds) 1.575 -> 1.402.
       Full flow review and open problems: `analysis/FLOW_REVIEW.md`.
   M7. **Area phase.** a. ~~Post-process compaction~~ — done (`src/compaction.*`, option `compact`,
       default on; details in Chinese: `analysis/COMPACTION.md`). After SA, 1D constraint-graph
       compaction toward the lower-left, x then y, up to 4 rounds: pairs overlapping in the other
       axis keep their order, preplaced blocks are fixed (blocks behind them stop), each cluster
       keeps a spanning tree of its edge contacts (along-axis pairs stay abutting, stacked pairs
       keep >= half their shared length), R / T blocks that touched the high edge are pulled back
       to the new edge (all at once, else one at a time). Kept only if feasible and the estimated
       official cost does not get worse. Top-24 @400, 8 seeds: 1.415 -> **1.387** (HPWL gap
       0.457 -> 0.433, area gap 0.254 -> 0.229); all 100 (seeds 0 / 1): 1.393 / 1.411 ->
       **1.368 / 1.374**; every seed improves; ms per case; violations not increased.
       It saves only 1.7% bbox area (scanline upper bound 5.8%; 3.0% if preplaced could move;
       3.2% with no cluster / preplaced / boundary constraints): order-preserving compaction
       cannot break long chains. Its main effect is moving whitespace to a corner and the RT
       blocks toward the LB tree (shorter nets). Next: compaction inside the SA evaluation, so
       the SA sees compacted area and avoids long chains.
       **Standing (2026-12-05, all 100, RF = 1, 2 seeds, serial runtime):** M5 1.575 (27.3 s),
       M6 1.402 (29.1 s), M7a 1.371 (29.1 s); top-3 contestants <= 1.071 / 1.076 / 1.082 (official
       score / 0.7) at 25–31 s. Table + caveats: `analysis/CONTEST_COMPARISON.md` (top section);
       rerun with `analysis/method_comparison.py`.
   Measure the area gap vs. baseline on the largest validation cases before adding
   more machinery.

## References
- Chang et al., "B*-trees: A New Representation for Non-Slicing Floorplans," DAC 2000.
- Lin, Chang, Lin, "Analog Placement Based on Symmetry-Island Formulation" (HB*-tree),
  IEEE TCAD 28(6), 2009. Patent US 7,877,718.
- Lin & Lin, "Analog Placement Based on Hierarchical Module Clustering," DAC 2008.
  Patent application US 2009/0235219.
- Chen et al., "MP-trees: A Packing-Based Macro Placement Algorithm for Mixed-Size
  Designs," DAC 2007. Patent US 8,661,388.
- Chen & Chang, "Modern Floorplanning Based on B*-Tree and Fast Simulated Annealing,"
  IEEE TCAD 25(4), 2006.
- Adya & Markov, "Fixed-Outline Floorplanning: Enabling Hierarchical Design,"
  IEEE TVLSI 11(6), 2003.
- PARSAC (Intel), arXiv:2405.05495 — boundary-fixing moves, anchored preplaced blocks.

---

## After the archive (2026-12-05 → 12-22)

**Contest comparison (M5d, from the removed `analysis/CONTEST_COMPARISON.md`).** Budget sweep at
RF = 1, seeds 0 / 1: 100 / 200 / 400 / 800 / 1600 / 3200 moves/block gave 2.198 / 1.682 /
1.575 / 1.467 / 1.400 / 1.334 at 9.6 / 17 / 30 / 62 / 122 / 235 s. Each doubling buys only
~0.07 while doubling the runtime, so more moves alone cannot reach the winners (≤ ~1.07), and
under the official runtime factor the best budget is ~200–400 moves/block. 101–120-block
cases carry 81% of the weight and 84% of the excess cost.

**T2 — net-aware moves** (`net_aware_moves`, default off). On delete-and-reinsert, with
probability 0.35 attach the item next to a strongly connected neighbor (by net weight and GP
proximity) instead of a random legal spot. 24 largest cases, 8 seeds: 1.3952 vs M7a 1.3978
(−0.003, no clear difference); on top of the coordinate-descent LP compaction 1.3814 vs
1.3857 (−0.004, also within noise). **Not adopted.**

**T4 — LP compaction** (`lp_compact`, `lp_exact`, default on since 2026-12-22). Full design:
`docs/LP_COMPACTION.md`. A Python prototype gave −0.016 on the 24 largest cases. The C++
coordinate-descent solver (LP) gave 1.3857 vs M7a 1.3978; the exact HiGHS version (LPX),
warm-started from the coordinate-descent point, gave 1.3805 (−0.017, WIN; −0.0052 ± 0.0007 vs
LP, better on all 8 seeds). Wirelength only; area unchanged.

**Not done** (out of time): T1 faster evaluation (incremental repacking), T3 priced boundary
codes, T5 compaction inside SA, T6 best-of-K runs and runtime calibration.

**Final evaluation** (`scripts/final_eval.py` → `analysis/FINAL_EVAL.md`; eda38, 8 seeds,
all 100 cases, 400 moves/block, RF = 1, serial runtime of 100 cases):

| config | score | runtime |
|---|---|---|
| M5 | 1.5965 ± 0.0518 | 40.1 s |
| M6 | 1.4186 ± 0.0149 | 43.4 s |
| M7a | 1.3952 ± 0.0141 | 43.4 s |
| LP | 1.3829 ± 0.0141 | 44.3 s |
| NET | 1.3935 ± 0.0108 | 43.1 s |
| BOTH (LP + NET, coordinate descent) | 1.3797 ± 0.0104 | 43.4 s |
| **LPX (final default)** | **1.3776 ± 0.0139** | 44.9 s |

All runs feasible; one fallback (M5, seed 1, case 91). Final: HPWL gap 0.406, area gap 0.220,
violation factor ×1.048.

**Ablation of the representation (2026-12-22, `scripts/ablation.py` → `analysis/ABLATION.md`;
laptop, 8 seeds, all 100 cases, commit 7f7bd67).** Parts removed from the final solver:
final 1.370, no islands (`use_islands=0`, grouping ignored) 1.756, no boundary chains
(`enforce_boundary=0`, boundary only priced) 2.086, one tree (`mode=0`) 2.626, plain B\*-tree
(`mode=0, use_islands=0`) 3.469. Violation factor ×1.04 → ×1.47 / ×1.48 / ×1.95 / ×2.80; every
ablated configuration is worse on all 100 cases. Price: area gap 0.226 vs 0.106 without islands.

**Cleanup (2026-12-22).** Unused experiment options, scripts, data and figures were removed
(list at the top of this file). Checked on M5 / M7a / LPX / NET × seeds 0–1 × 100 cases:
every per-case cost, HPWL, area and violation value is identical before and after, and both
test suites pass.
