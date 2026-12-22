# ICCAD 2026 Problem C (FloorSet Challenge) — course final project

**Start here:** `docs/HOW_IT_WORKS.md` explains the current solver in plain terms.
Full history (every milestone, experiment and number): `docs/DEVELOPMENT_LOG.md`.

## Ground rules
- Classical (non-ML) approach: B\*-tree family (HB\*-tree islands + MP-tree corner trees) + SA.
  We are not abandoning this hybrid (decided 2026-12-04, ~2 weeks left).
- Do NOT look at, search for, or reuse other contestants' solutions or code. Official organizer
  materials (spec PDF, README, evaluator, published scores) and academic papers are fine.
- Official repo: https://github.com/IntelLabs/FloorSet (`iccad2026contest/`); the spec PDF is
  the source of truth. The contest is over: this is a course project, nothing is submitted.

## Problem in brief
- Per case: 21–120 blocks (soft: any shape within 1% of the target area; fixed shape;
  preplaced = fixed position and shape), weighted block-block and block-pin nets, constraints
  `[fixed, preplaced, mib_id, cluster_id, boundary_code]`. Output `(x, y, w, h)` per block.
- Hard (else cost 10): no overlap, soft area ±1%, fixed / preplaced exact.
- Soft: grouping (one connected piece, shared edges of nonzero length, checked EXACTLY),
  MIB (identical shapes), boundary bitmask vs the solution's own bbox (1 L, 2 R, 4 T, 8 B).
- Cost = min((1 + 0.5·(HPWL gap + area gap)) · e^(2·V_rel) · max(0.7, RF^0.3), 10 − 1e-6);
  gaps vs the reference, clamped at 0; RF = runtime factor (1 locally). Weight ~ e^(n/12):
  the 24 largest cases carry 86% of the score.

## Design in one screen (details: `docs/HOW_IT_WORKS.md`)
- Soft constraints are built in, not penalized: MIB = one shared shape; grouping = islands
  packed with the clamp rule (connected by construction); boundary = position in the LB / RT
  trees (row / column / root) or pinned TL / BR corners. Unavoidable conflicts are allowed and
  priced at ~4/N_soft each in the SA cost.
- Flow: shapes + items + requirements → start outline (1.15 × block area) → GP seed (WA
  wirelength) → insertion into the two trees → SA with a 14-phase outline loop → compaction
  → exact LP compaction (HiGHS) → fallbacks (always feasible).
- SA cost = HPWL / H_ref + area / (Σa / 0.97) + overflow penalty + priced violations.

## Conventions and gotchas (read before changing code)
- Child roles: **left child = placed to the right of the parent, right child = on top**
  (original B\*-tree), everywhere. Column nodes (root's right-chain) sit at x = 0.
- All dimensions and all SA / compaction coordinates are multiples of **2^-10** so abutment
  stays bit-exact (the evaluator's grouping check has no tolerance). The final LP compaction
  (default on) moves positions to the half grid **2^-11** (still dyadic; snapping it to 2^-10
  breaks abutments, see `docs/LPCOMP.md`). Never build with `-ffast-math`.
- Overlap / boundary comparisons use eps 1e-6; grouping connectivity uses NO eps.
- `fp::solve` must always return a placement that passes `check_feasibility`.
- Evaluator entry class must be named `MyOptimizer` (`issubclass` fails under `__main__`).
- `fpdev.load_cases()` chdirs into `FloorSet/iccad2026contest/`: resolve paths first.
- Shapely 2.0.5 (root `requirements.txt`) crashes with NumPy 2.x; use the contest folder's.
- Don't chain `git commit` after a filtered test command: check the test's exit code.

## How to build, run, measure
```bash
.venv/bin/cmake --build build
.venv/bin/python scripts/run_parallel.py --label X [--cases 76-99] [--seed N] [--moves-per-block 400]
.venv/bin/python scripts/viz.py 93 --gt          # viewer (also: --nets 30, contact sheet 76-99)
.venv/bin/python tests/test_pipeline.py          # + tests/test_metrics.py (parity with evaluator)
.venv/bin/python analysis/method_comparison.py   # M5 / M6 / M7a vs contest top-3 table
```
- Measure on **8 seeds** of the 24 largest cases (one run varies ±0.04); report total runtime
  with every score (the official score charges runtime). Default budget: 400 moves/block.
- Every new behavior gets an option in `SolveOptions` (`src/sa.hpp`) so old results reproduce.
- Runs are deterministic per seed on ONE machine, but not across machines / compilers: tiny
  floating-point differences send SA down a different path (merge check: ~half the cases
  differ from the teammate's saved M7a results, e.g. case 69 2.60 vs 1.62; means 1.363 / 1.408
  vs 1.368 / 1.374). Compare configurations only on the same machine.

## Current standing (2026-12-05, `main` after merging `gp-init`)
All 100 cases, 400 moves/block, RF = 1, mean of 2 seeds: **1.371** in 29 s total
(M5 on `main`: 1.575; contest top-3 equivalent ≤ 1.07–1.08 at 25–31 s). Top-24 over 8 seeds:
1.387, HPWL gap ~0.43, area gap ~0.23. Violations cost only ~×1.03: the gap is wirelength
and area.

## Remaining tasks (~1.5 weeks left as of 2026-12-08)
Rules for every task: put the new behavior behind a `SolveOptions` field (default off until
it wins); judge it on **8 seeds of the 24 largest cases on one machine**; report total
runtime; merge to `main` only when `tests/test_pipeline.py` and `tests/test_metrics.py`
pass (check the exit code). Mark a task done here with its measured result.

Done: merge `gp-init` into `main` (2026-12-05: tests pass, 100/100 feasible, no fallbacks).

Done: **T4** (2026-12-22, on `freeze`; options `lp_compact=1, lp_exact=1`, **default on** since 2026-12-22): exact
LP with HiGHS (warm-started from the coordinate-descent solver; see `src/lp_compact.cpp`).
8 seeds, eda38: top-24 1.3805 vs M7a 1.3978 (−0.017, WIN), vs coordinate-descent LP −0.0052 ± 0.0007
(better on all 8 seeds); all 100 cases 1.3776; LP step median 31 ms per large case, total
runtime 45.4 s vs 42.9 s (+5.8%). Tables: `analysis/FINAL_EVAL.md` (`scripts/final_eval.py`).

| # | task | what | why | done when | est. |
|---|---|---|---|---|---|
| T1 | **Faster evaluation** | cache island geometry while its tree and shapes are unchanged; repack only the tree a move changed | quality still improves with more moves; runtime is scored | same results per seed, more moves/s (target 1.5–3x) | 2–3 d |
| T2 | **Net-aware moves** | sometimes reinsert a block / item as a child of a strongly connected neighbor (GP / net weights) instead of a random spot | heaviest 10% of nets are ~2.6x their reference length | lower top-24 score than default over 8 seeds | 1–2 d |
| T3 | **Priced boundary codes (experiment)** | let SA move a boundary block off its edge chain and pay ~4/N_soft per violation | strict edge chains cause much of the overflow (edges too short, obstacles at chain ends) | team agrees on the test first; keep only if it wins | 1–2 d |
| T4 | ~~**LP compaction after SA**~~ **done** (see above) | wirelength-minimizing LP with the block order fixed (x-LP + y-LP); full spec in `docs/LPCOMP.md`, prototype `analysis/lp_compaction_prototype.py` | prototype: −0.016 on the top-24 (both seeds, 24/24 accepted); area unchanged | C++ version < 50 ms per large case and wins over 8 seeds | 2–3 d |
| T5 | **Compaction inside SA** | let the SA evaluation see compacted area (cheap compaction, every few moves or on candidates) | area is the second-largest loss; post-SA compaction saves only ~1.7% | wins over 8 seeds at acceptable runtime; needs T1 first | 2–3 d |
| T6 | **Best of K + runtime calibration** | 2–3 shorter runs per case, keep the best; choose moves/block (maybe by case size) under the official runtime factor | single cases swing a lot (case 69: 1.62 vs 2.60) | better score at the same total runtime | 1–2 d |
| T7 | **Freeze + report** | stop features; final 8-seed run of all 100 cases on one machine; ablation table M1 → final (history in `docs/DEVELOPMENT_LOG.md`) | deliverable | report numbers reproducible from `main` | last 2–3 d |

Order: T1 and T2 in parallel → T3, T4 (and T5 after T1) → T6 → T7. Not planned: Track B
(legalization-based flow), QP warm start for GP, islands wrapping around corners, more
special-case work (violations total only ~x1.03).

## Where things are written up
- `analysis/FINDINGS.md` — validation-set statistics and what they imply.
- `analysis/M6_GP.md`, `analysis/COMPACTION.md`, `analysis/FLOW_REVIEW.md` — GP seed,
  compaction, flow review and open problems (Chinese).
- `analysis/CONTEST_COMPARISON.md` — our results vs the official top-3 scores.

## References
- Chang et al., "B\*-trees," DAC 2000. Chen & Chang, "Modern Floorplanning Based on B\*-Tree
  and Fast SA," TCAD 2006. Adya & Markov, "Fixed-Outline Floorplanning," TVLSI 2003.
- Lin, Chang, Lin, HB\*-tree / symmetry islands, TCAD 2009. Lin & Lin, hierarchical module
  clustering, DAC 2008. Chen et al., "MP-trees," DAC 2007. PARSAC, arXiv:2405.05495.
