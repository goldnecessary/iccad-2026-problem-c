# Ablation: is the representation worth it?

Every configuration in [`FINAL_EVAL.md`](FINAL_EVAL.md) already uses the full representation:
two corner trees with boundary chains, cluster islands and shared MIB shapes. It measures what was
added on top of it (GP seed, compaction, LP), never the representation itself. This ablation
removes its parts from the **final solver**, one at a time; everything else (GP seed, outline
loop, compaction, exact LP) stays on.

Run: `scripts/ablation.py` (2026-12-22, commit `7f7bd67`, unchanged code; only `SolveOptions`
differ). All 100 cases, 8 seeds, 400 moves/block, RF = 1, official `evaluate_solution`. Raw rows,
provenance and the generated tables: [`data/ablation/`](data/ablation/)
([`REPORT.md`](data/ablation/REPORT.md)).

**Machine: a 16-thread laptop, not eda38.** The final solver scores 1.370 here vs 1.378 on eda38
(runs differ across machines, see `CLAUDE.md`), and the serial runtime is about 1.9× longer.
Compare the rows below with each other, not with `FINAL_EVAL.md`.

## What each configuration removes

| config | `SolveOptions` | what changes |
|---|---|---|
| final | defaults | two corner trees, boundary chains + corner pinning, islands, shared MIB shapes |
| no islands | `use_islands=0` | cluster members are ordinary items: **grouping is ignored by the SA** (not priced) |
| no boundary chains | `enforce_boundary=0` | edge rows / columns and TL / BR pinning off: **boundary codes only priced** |
| one tree | `mode=0` (LB only) | no right-top tree, hence no chains: boundary codes only priced, R / T edges reached by chance |
| plain B\*-tree | `mode=0, use_islands=0` | one tree, no islands: boundary priced, grouping ignored |

"Priced" is the SA's own violation cost, 4 / N_soft per block off its edge
(`viol_weight_` in `src/sa.cpp`), the same price the final solver pays for unavoidable conflicts.
MIB groups share one shape in every configuration.

## Results

![Ablation: score, quality and violation factor](figures/ablation.png)

All 100 cases (mean ± s.e. over 8 seeds):

| config | score | quality | violation factor | HPWL gap | area gap | serial runtime |
|---|---|---|---|---|---|---|
| **final** | **1.370 ± 0.011** | 1.316 | **×1.040** | 0.405 | 0.226 | 85.5 s |
| no islands | 1.756 ± 0.014 | 1.191 | ×1.469 | 0.275 | 0.106 | 81.3 s |
| no boundary chains | 2.086 ± 0.056 | 1.380 | ×1.485 | 0.527 | 0.233 | 89.3 s |
| one tree | 2.626 ± 0.072 | 1.328 | ×1.953 | 0.526 | 0.131 | 83.9 s |
| plain B\*-tree | 3.469 ± 0.049 | 1.234 | ×2.799 | 0.387 | 0.081 | 75.8 s |

24 largest cases: 1.371 / 1.757 / 2.118 / 2.666 / 3.531 (same order).

- **Every removal loses, everywhere.** Each ablated configuration is worse than the final solver
  on all 100 cases (per-case mean over 8 seeds), and its best seed is worse than the final
  solver's worst seed (1.702 vs 1.411).
- **The representation is the largest effect in the project:** plain B\*-tree → final is −2.10,
  against −0.22 for everything measured in `FINAL_EVAL.md` (M5 → final).
- **Each part removes its own violations.** Islands take the violation factor from ×1.47 to
  ×1.04 (grouping); the chains from ×1.48 to ×1.04 (boundary); the second tree is what makes
  right and top edges reachable at all (×1.95 with one tree).
- **The price is packing quality.** Without islands the area gap halves (0.106 vs 0.226) and
  quality improves (1.19 vs 1.32): rigid islands and fixed edge positions make the packing
  harder. The exponential violation factor outweighs this many times over, but it is part of the
  gap to the contest's top teams, who meet the constraints *and* pack tightly.
- **Pricing alone does not replace the chains.** Without them the HPWL gap also rises (0.53 vs
  0.41): the SA trades wirelength against edge penalties instead of having the edges for free.
- Fallbacks (always feasible, but a worse layout; counted in the scores): no boundary chains
  4 of 800 runs (case 90), one tree 8 of 800; none for the other three.

## Caveats

- The penalty variants are not tuned. Grouping is not priced at all without islands, and the
  boundary price (4 / N_soft) was set for the final solver's rare conflicts, not for a solver
  that relies on it. A penalty-based floorplanner built and tuned for this would do better, so
  read the gaps as upper bounds on what the representation is worth, not as exact values.
- One machine, one budget (400 moves/block). The ranking is far outside seed noise (s.e. ≤ 0.07
  vs gaps ≥ 0.38).

Figure: `.venv/bin/python analysis/plot_final_eval.py` (`fig_ablation`, reads
`analysis/data/ablation/`).
