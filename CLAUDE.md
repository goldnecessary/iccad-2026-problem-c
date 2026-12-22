# ICCAD 2026 Problem C (FloorSet Challenge) — course final project

**Start here:** `docs/HOW_IT_WORKS.md` explains the current solver in plain terms.
Full history (every milestone, experiment and number): `docs/DEVELOPMENT_LOG.md`.
**Status (2026-12-22): frozen.** Final numbers in `analysis/FINAL_EVAL.md`; the code was
cleaned up afterwards (unused experiment options removed, results verified identical).

## Ground rules
- Classical (non-ML) approach: B\*-tree family (HB\*-tree islands + MP-tree corner trees) + SA.
  We kept this hybrid to the end (decided 2026-12-04).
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
  breaks abutments, see `docs/LP_COMPACTION.md`). Never build with `-ffast-math`.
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
.venv/bin/python scripts/final_eval.py --report  # rebuild analysis/FINAL_EVAL.md (no flag: rerun all)
```
- Measure on **8 seeds** of the 24 largest cases (one run varies ±0.04); report total runtime
  with every score (the official score charges runtime). Default budget: 400 moves/block.
- Every new behavior gets an option in `SolveOptions` (`src/sa.hpp`) so old results reproduce.
- Runs are deterministic per seed on ONE machine, but not across machines / compilers: tiny
  floating-point differences send SA down a different path (merge check: ~half the cases
  differ from the teammate's saved M7a results, e.g. case 69 2.60 vs 1.62; means 1.363 / 1.408
  vs 1.368 / 1.374). Compare configurations only on the same machine.

## Final standing (2026-12-22, `scripts/final_eval.py` on eda38)
All 100 cases, 400 moves/block, RF = 1, 8 seeds, serial runtime of 100 cases:

| config | score | runtime |
|---|---|---|
| M5 (trees + constraints) | 1.5965 | 40.1 s |
| M6 (+ GP seed, gentler outline loop) | 1.4186 | 43.4 s |
| M7a (+ compaction) | 1.3952 | 43.4 s |
| **final = M7a + exact LP compaction (default)** | **1.3776** | 44.9 s |

Top-24: final 1.3805 vs M7a 1.3978. HPWL gap 0.41, area gap 0.22, violations ×1.05. Contest
top-3 equivalent ≤ 1.07–1.08 at 25–31 s. 100/100 feasible on every seed.

Ablation of the representation (`scripts/ablation.py`, `analysis/ABLATION.md`; laptop, 8 seeds,
100 cases): final 1.370, no islands 1.756, no boundary chains 2.086, one tree 2.626, plain
B\*-tree 3.469 (violations ×1.04 → ×2.80). Without islands grouping is ignored, not priced.

## Tasks (all closed)
- **T4 LP compaction: done, default on** (`lp_compact=1, lp_exact=1`; `docs/LP_COMPACTION.md`).
- **T2 net-aware moves: not adopted** (`net_aware_moves`, default off): −0.003 vs M7a over 8
  seeds, within noise.
- **T7 freeze + report: done** (`analysis/FINAL_EVAL.md`, presentation 2026-12-23).
- Not done (out of time): T1 faster evaluation (incremental repacking), T3 priced boundary
  codes, T5 compaction inside SA, T6 best-of-K + runtime calibration. These are the natural
  next steps; area (whitespace ~20% vs ~3% in the reference) needs the SA to change the block
  order, which post-processing cannot do.

If work resumes: put each new behavior behind a `SolveOptions` field (default off until it
wins), judge it on 8 seeds of the 24 largest cases on one machine with total runtime, and
merge only when both test files pass (check the exit code).

## Where things are written up
- `README.md` — overview, results, setup, layout, docs map.
- `docs/HOW_IT_WORKS.md` — the solver step by step; `docs/GP_SEED.md`, `docs/COMPACTION.md`
  (Chinese), `docs/LP_COMPACTION.md` — per-stage design notes.
- `docs/DEVELOPMENT_LOG.md` — milestones M1–M7a, then T2 / T4 / final evaluation / cleanup.
- `analysis/FINDINGS.md` — validation-set statistics and what they imply.
- `analysis/FINAL_EVAL.md` — final tables (raw rows + provenance in `analysis/data/final_eval/`).
- `analysis/ABLATION.md` — representation ablation (raw rows in `analysis/data/ablation/`).

## References
- Chang et al., "B\*-trees," DAC 2000. Chen & Chang, "Modern Floorplanning Based on B\*-Tree
  and Fast SA," TCAD 2006. Adya & Markov, "Fixed-Outline Floorplanning," TVLSI 2003.
- Lin, Chang, Lin, HB\*-tree / symmetry islands, TCAD 2009. Lin & Lin, hierarchical module
  clustering, DAC 2008. Chen et al., "MP-trees," DAC 2007. PARSAC, arXiv:2405.05495.
