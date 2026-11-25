# ICCAD 2026 CAD Contest — Problem C (FloorSet Challenge): Final Project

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
- **Grouping is HARD via DSU rejection.** After each move, check connectivity with a
  disjoint-set (union-find): union two members whenever they share an edge of nonzero
  length (epsilon for floats; corner-only contact does NOT connect, matching the
  evaluator). Reject any move that leaves a group with > 1 component. The initial
  solution must be connected. (Plain B*-tree packing does not guarantee connectivity:
  e.g. a left child landing on the floor next to a raised parent, so the check is needed.)
- **Boundary is HARD by construction.** L/B-coded blocks go on LB-tree boundary
  branches, R/T-coded on RT-tree boundary branches. Boundary members inside islands
  must sit on the island's outer profile, with the island on the matching branch.
- **TL / BR corner blocks are corner-anchored obstacles.** Neither tree reaches both
  sides of a TL (left + top) or BR (right + bottom) corner, so these blocks are pinned
  to the outline corners, TL at (0, H - h) and BR at (W - w, 0), move with the outline,
  and both trees pack around them like preplaced blocks. A cluster containing one
  becomes a corner-anchored island (~20% of TL / ~24% of BR blocks are in a cluster).
  BL / TR corner blocks are simply the LB / RT tree roots (≤ 1 per corner code per case).
- **Preplaced blocks:** fixed blockages that packing routes around (MP-tree style:
  shift a colliding block until clear; shift along the boundary so contact is kept).
  An island containing one is anchored (PARSAC-style anchored nodes).
- **Soft blocks:** aspect-ratio variable per block within the 1% area tolerance.
- **MIB is HARD by construction:** one shared shape variable per MIB group.
- **Islands:** mirroring moves always allowed; 90-degree rotation only if the island
  contains no non-square fixed-shape block.

### Search
- SA moves: move/swap nodes (within and across sub-trees), reshape soft blocks,
  mirror islands, intra-island moves. Reject moves that break grouping (DSU) or
  boundary placement rules.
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

### Special cases (all involve preplaced blocks WITH boundary codes, except the last)
| issue | validation cases | handling |
|---|---|---|
| R-coded preplaced block pins W / T-coded pins H | 29 W, 28 H | adjust only the free dimension |
| Both W and H pinned | 9 (4 of the top-24: k = 90, 109, 110, 120) | brute force: run (a) pinned outline and (b) expanded outline accepting 1 violation; keep the better. Whitespace inside the pinned W×H is 1–4%; case 31 is −0.6% (cannot fit even with 1% soft shrink) |
| Two preplaced R (or T) blocks with different edges | 4 (3 R, 1 T) | pin to the outer edge (max); the other is 1 unavoidable, constant violation |
| Cluster needing both T and B (not preplaced) | 1 (case 0, k = 21, codes TR + B) | brute force: drop the T or the B requirement; keep the better |
None of these require changing the DSU rejection.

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

## Known problems (priority order)
1. **Boundary-aware island packing** (new; affects 73% of clusters, 32% need a corner).
2. **Preplaced blocks / anchored islands.** Common (~0.7 clusters/case contain one);
   shifting a block around a blockage must keep its boundary contact.
3. **Structural area overhead.** Island side-pockets, the LB/RT seam, corner-anchored
   obstacles, and islands that cannot wrap around other blocks all add dead space,
   measured against a ~3% GT whitespace target. Worst on the heavily weighted large
   cases; cannot be tuned away. Fully pinned outlines (9 cases) leave only 1–4% slack.
4. **Search-space connectivity under hard rejection.** Rejecting grouping/boundary-
   breaking moves may trap SA; watch acceptance rates and add compound moves if needed.
5. Move-set balance across island / sub-tree / shape / mirror moves.
6. Contour bookkeeping for islands (bottom profile needed in RT-packed sub-trees).
7. Runtime (counts via RF), especially on large cases.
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
4. Minimal prototype (LB + RT trees, islands, DSU rejection, corner anchors, no tuning).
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
