# ICCAD 2026 Problem C — FloorSet Challenge (course final project)

A classical floorplanner for the [FloorSet](https://github.com/IntelLabs/FloorSet) ICCAD 2026
contest problem: B\*-tree packing (two corner trees + cluster islands) optimized by simulated
annealing, seeded by an analytical global placement and finished by an exact LP compaction.
No machine learning. The contest is over; nothing was submitted.

**Start here:** [`docs/HOW_IT_WORKS.md`](docs/HOW_IT_WORKS.md) explains the whole solver in
plain terms.

## Results

All 100 validation cases, 400 moves/block, runtime factor 1, mean of 8 seeds on one machine.
Runtime = cases solved one at a time, summed. Full tables:
[`analysis/FINAL_EVAL.md`](analysis/FINAL_EVAL.md).

| version | adds | score (lower is better) | runtime |
|---|---|---|---|
| M5 | B\*-trees, all soft constraints built into the representation | 1.597 | 40.1 s |
| M6 | global placement seed, gentler outline loop | 1.419 | 43.4 s |
| M7a | constraint-graph compaction | 1.395 | 43.4 s |
| **final** | **exact LP compaction (HiGHS)** | **1.378** | **44.9 s** |

![Score and runtime per configuration](analysis/figures/final_scores.png)

100 / 100 cases feasible on every seed. The remaining cost is wirelength (HPWL gap 0.41) and
area (gap 0.22); soft-constraint violations cost only ×1.05. For scale: the contest's top 3
correspond to ≤ 1.07–1.08 at 25–31 s (from the organizers' published scores; see
`docs/HOW_IT_WORKS.md` section 5).

**Ablation of the representation** ([`analysis/ABLATION.md`](analysis/ABLATION.md); another
machine, so compare rows only with each other). Removing parts of the representation from the
final solver, 8 seeds, all 100 cases:

| configuration | score | violation factor |
|---|---|---|
| **final solver** | **1.370** | **×1.04** |
| no islands (grouping ignored) | 1.756 | ×1.47 |
| no boundary chains (boundary only priced) | 2.086 | ×1.48 |
| one tree (no right-top tree) | 2.626 | ×1.95 |
| plain B\*-tree (all of the above) | 3.469 | ×2.80 |

Every ablated configuration is worse on every case; the price of the representation is a
harder packing (area gap 0.23 vs 0.08–0.11 without islands).

## How it works (one screen)

```
constraints → structure   clusters become rigid islands (connected by construction), MIB groups
                          share one shape, boundary codes choose a position in a corner tree
start outline             1.15 × total block area
GP seed                   weighted-average wirelength + overlap penalty, Adam, 400 steps
trees                     GP positions converted into a left-bottom and a right-top B*-tree
SA + outline loop         14 phases; shrink the outline after a feasible phase, grow it after a
                          failed one; cost = HPWL + area + overflow + priced violations
compaction                constraint-graph compaction toward the lower-left (order kept)
LP compaction             x-LP + y-LP minimizing wirelength exactly, order kept (HiGHS)
fallbacks                 single tree → shelf packer → stack: always a legal answer
```

## Repository layout

| Path | Contents |
|---|---|
| `src/` | C++17 core: problem model, shapes, B\*-trees and moves, packing, GP, SA, compaction, LP, metrics, feasibility |
| `bindings/` | pybind11 module `fpcore` (`Problem`, `SolveOptions`, `solve`, `check_feasibility`) |
| `my_optimizer.py` | Evaluator entry point (`MyOptimizer`): tensors → `fpcore.solve` → positions |
| `fpdev.py` | Shared helpers: load cases like the evaluator, official scoring |
| `scripts/` | `run_parallel.py` (multithreaded runner, official scoring), `final_eval.py` (the final 8-seed evaluation), `viz.py` (floorplan viewer), `evaluate.sh`, `summarize_results.py` |
| `tests/` | Pipeline tests; metric parity with the official evaluator |
| `docs/` | How it works, per-stage design notes, development log (below) |
| `analysis/` | Validation-set statistics, the clamp-rule experiment, final evaluation and ablation results and figures (`plot_final_eval.py` → `analysis/figures/`) |
| `FloorSet/` | Official repo (git submodule, unmodified): evaluator, data loaders, spec PDF |
| `baselines.json` | Per-case reference HPWL / bbox area (from the evaluator's `--baseline`) |

### Documentation

| File | What |
|---|---|
| [`docs/HOW_IT_WORKS.md`](docs/HOW_IT_WORKS.md) | The solver step by step, the numbers, a code map |
| [`docs/GP_SEED.md`](docs/GP_SEED.md) | Global placement seed: design, experiments (Chinese) |
| [`docs/COMPACTION.md`](docs/COMPACTION.md) | Constraint-graph compaction: design, limits (Chinese) |
| [`docs/LP_COMPACTION.md`](docs/LP_COMPACTION.md) | LP compaction: formulation, exactness on the grid, HiGHS solver |
| [`docs/DEVELOPMENT_LOG.md`](docs/DEVELOPMENT_LOG.md) | Every milestone and experiment, in order |
| [`analysis/FINDINGS.md`](analysis/FINDINGS.md) | Validation-set statistics and what they imply for the design |
| [`analysis/FINAL_EVAL.md`](analysis/FINAL_EVAL.md) | Final evaluation: all configurations × 8 seeds × 100 cases |
| [`analysis/ABLATION.md`](analysis/ABLATION.md) | Ablation of the representation (islands, boundary chains, second tree) |
| [`CLAUDE.md`](CLAUDE.md) | Project rules, conventions and gotchas for contributors |

## Setup

```bash
git clone --recurse-submodules git@github.com:goldnecessary/iccad-2026-problem-c.git
cd iccad-2026-problem-c

# uv is used because the system python3 lacks ensurepip (pip3 install --user uv)
uv venv .venv --python 3.10
uv pip install --python .venv/bin/python torch --index-url https://download.pytorch.org/whl/cpu
uv pip install --python .venv/bin/python -r FloorSet/iccad2026contest/requirements.txt \
    pybind11 cmake ninja
```

Use the contest folder's `requirements.txt`, not the root one: the root file pins
`Shapely==2.0.5`, which is incompatible with NumPy 2.x and crashes the evaluator's
grouping check (`TypeError: ufunc 'create_collection' not supported`).

The validation set (100 cases, 21–120 blocks, ~256 MB) is downloaded to
`FloorSet/LiteTensorDataTest/` on first use.

## Build, run, test

```bash
# Build the C++ core (needs g++ >= 9 and the python3.10 dev headers). The first configure
# downloads HiGHS (LP solver) with CMake FetchContent, so it needs internet access.
# (~2.5 min from scratch, most of it HiGHS.) ninja lives in .venv/bin, so put it on PATH.
export PATH=$PWD/.venv/bin:$PATH
.venv/bin/cmake -S . -B build -G Ninja -DPython_EXECUTABLE=$PWD/.venv/bin/python
.venv/bin/cmake --build build

# All 100 cases in parallel (all CPU threads), scored with the official evaluate_solution;
# results go to results/ (git-ignored)
.venv/bin/python scripts/run_parallel.py --label myrun [--cases 76-99] [--seed 3]

# Or the official evaluator end to end (build + evaluate + summarize)
scripts/evaluate.sh                    # extra args are passed on, e.g. --test-id 99

# Tests (check the exit codes)
.venv/bin/python tests/test_pipeline.py
.venv/bin/python tests/test_metrics.py     # ~1 min: parity with the official evaluator

# Final evaluation: 7 configurations × 8 seeds × 100 cases + serial runtime passes (long);
# --report only rebuilds analysis/FINAL_EVAL.md from the saved runs
.venv/bin/python scripts/final_eval.py --report
.venv/bin/python scripts/ablation.py           # representation ablation -> analysis/data/ablation/ (long)
.venv/bin/python analysis/plot_final_eval.py   # figures of the saved runs -> analysis/figures/
```

Every solver behavior is a `SolveOptions` field (`src/sa.hpp`; the same names in
`fpcore.SolveOptions` and `MyOptimizer(**kwargs)`), so the earlier milestones can be
reproduced: see the configurations at the top of `scripts/final_eval.py`. Runs are
deterministic per seed on one machine, but not across machines or compilers.

## Visualizing floorplans

`scripts/viz.py` draws results with constraint problems marked. Images go to `plots/`
(git-ignored).

```bash
.venv/bin/python scripts/viz.py 93                 # one case from results/latest_results.json
.venv/bin/python scripts/viz.py 93 --gt            # + ground truth side by side
.venv/bin/python scripts/viz.py 93 --nets 30       # + the 30 heaviest block-to-block nets
.venv/bin/python scripts/viz.py 76-99              # contact sheet, worst cost first
.venv/bin/python scripts/viz.py 93 --results results/<file>.json
.venv/bin/python scripts/viz.py 93 --run --moves-per-block 1600   # solve now
```

Legend: fill = LB tree (blue) / RT tree (orange) / preplaced (gray); hatching = fixed
shape; edge color = cluster id; side bars = required boundary side (green = touching
the bbox edge, red = violated); label = block index, `M` = MIB member, red `*` = member
of a cluster that is split into several components.

## Evaluator (manual use)

Run from inside `FloorSet/iccad2026contest/` (it resolves data paths relative to that folder):

```bash
cd FloorSet/iccad2026contest
../../.venv/bin/python iccad2026_evaluate.py --evaluate ../../my_optimizer.py            # all 100 cases
../../.venv/bin/python iccad2026_evaluate.py --evaluate ../../my_optimizer.py --test-id 0
../../.venv/bin/python iccad2026_evaluate.py --visualize --test-id 99
../../.venv/bin/python iccad2026_evaluate.py --baseline --output ../../baselines.json
```

## Dataset statistics

```bash
.venv/bin/python analysis/validation_stats.py
```

Writes `analysis/validation_stats.csv` (one row per case) and `analysis/validation_stats.md`
(summary); the conclusions are in `analysis/FINDINGS.md`.

## References

- Chang et al., "B\*-trees: A New Representation for Non-Slicing Floorplans," DAC 2000.
- Chen & Chang, "Modern Floorplanning Based on B\*-Tree and Fast Simulated Annealing," TCAD 2006.
- Adya & Markov, "Fixed-Outline Floorplanning: Enabling Hierarchical Design," TVLSI 2003.
- Lin, Chang, Lin, "Analog Placement Based on Symmetry-Island Formulation" (HB\*-tree), TCAD 2009.
- Lin & Lin, "Analog Placement Based on Hierarchical Module Clustering," DAC 2008.
- Chen et al., "MP-trees: A Packing-Based Macro Placement Algorithm for Mixed-Size Designs," DAC 2007.
- PARSAC (Intel), arXiv:2405.05495.
