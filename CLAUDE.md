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

### Representation
- **Groups -> islands (HB*-tree idea).** Each group (cluster_id) is packed by its own
  sub-B*-tree in isolation, then treated as one rigid node in the higher-level tree.
  Contour nodes expose the island's irregular profile to neighbors.
- **Grouping is NOT assumed to be guaranteed by the hierarchy.** After every packing,
  verify connectivity with a disjoint-set (union-find): union two members whenever
  they share an edge of nonzero length (use a small epsilon for float comparisons).
  The number of DSU components per group gives V_grouping exactly as the evaluator
  defines it. Use it both as a correctness check and as the penalty term.
- **Boundary constraints -> MP-tree style corner sub-trees.** Primary configuration:
  BL + BR sub-trees sharing one bottom contour. Same-contour sub-trees are overlap-free
  by construction, giving guaranteed left / right / bottom contact via branch placement.
  Top constraints (code 4 and corners with 4) are soft: penalty + repair moves.
  (TL/TR sub-trees use a separate top contour and CAN overlap the bottom group; if
  added later, treat any top/bottom contour overlap as "outline too short".)
- **Preplaced blocks:** fixed blockages that packing routes around (MP-tree style:
  shift a colliding block until clear). Alternative: PARSAC-style anchored nodes.
- **Soft blocks:** aspect-ratio variable per block within the 1% area tolerance.
- **MIB:** one shared shape variable per MIB group, so members always match.
- **Islands:** mirroring moves always allowed; 90-degree rotation only if the island
  contains no non-square fixed-shape block.

### Search
- SA moves: move/swap nodes (within and across sub-trees), reshape soft blocks,
  mirror islands, intra-island moves. Always evaluate with the GLOBAL cost.
- Cost: HPWL + bbox area + boundary/grouping/MIB penalties (+ overflow if outlined).

### Outline control (outer loop, NOT an SA move)
1. Start loose: total block area + ~15% whitespace, near-square.
2. Run SA at a fixed outline.
3. On failure (overflow/overlap stalls N iterations): expand a small step, brief reheat.
4. On success with slack: shrink a step. Converges toward the tightest feasible outline.
Rationale: an "expand" SA move is uphill immediately and only pays off later, so at
low temperature it is never accepted; shrink/expand would also be asymmetric.

### Safety
- Track the best FEASIBLE solution throughout the run.
- Fallback: BL + BR packing with fixed width and free height is always overlap-free.
- Never return an infeasible case (cost 10); a soft violation costs at most exp(2*V_rel).

## Known problems (priority order)
1. **Structural area overhead (most critical).** Island side-pockets, the sub-tree seam,
   and islands that cannot wrap around other blocks all add dead space. It affects every
   case, is worst on the heavily weighted large cases, and cannot be tuned away.
2. **Preplaced blocks.** Anchor any island containing them; shifting a block around a
   blockage can break its boundary contact.
3. Conflicting constraints (e.g. a group needing members on opposite edges).
4. Move-set balance across island / sub-tree / shape / mirror moves.
5. Contour bookkeeping for islands (bottom profile needed in top-packed sub-trees).
6. Runtime (counts via RF), especially on large cases.

## Implementation notes
- Child-role convention: the MP-tree patent swaps roles vs. the original B*-tree
  (right child = adjacent block to the right; left child = above at same x). Pick ONE
  convention and use it consistently for islands and sub-trees.
- Use an epsilon for all geometric comparisons (abutment, overlap, boundary contact).

## Immediate next steps
1. Validation-set statistics: group sizes, # groups/case, boundary-code frequencies
   (especially top), preplaced-in-group and preplaced-on-boundary counts, blocks with
   multiple constraints.
2. Minimal prototype (islands + BL/BR, DSU check, no tuning). Measure the area gap vs.
   baseline on the largest validation cases before adding more machinery.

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
