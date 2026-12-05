# ICCAD 2026 Problem C — FloorSet Challenge (course final project)

Classical floorplanner (B*-tree family + simulated annealing) for the
[FloorSet](https://github.com/IntelLabs/FloorSet) ICCAD 2026 contest problem.
How the solver works, in plain terms: [`docs/HOW_IT_WORKS.md`](docs/HOW_IT_WORKS.md).
Project rules and conventions: [`CLAUDE.md`](CLAUDE.md); full history: [`docs/DEVELOPMENT_LOG.md`](docs/DEVELOPMENT_LOG.md).

## Layout

| Path | Contents |
|---|---|
| `FloorSet/` | Official repo (git submodule, kept unmodified): evaluator, loaders, spec PDF |
| `src/` | C++17 core (no Python dependency): problem model, feasibility check, packers, solver |
| `bindings/` | pybind11 module `fpcore` (`Problem`, `solve`, `check_feasibility`) |
| `my_optimizer.py` | Evaluator entry point (`MyOptimizer`): tensors → `fpcore.solve` → positions |
| `scripts/` | `evaluate.sh` (build + evaluate + summarize), `run_parallel.py` (multithreaded runner, official scoring), `summarize_results.py`, `viz.py` (floorplan viewer) |
| `fpdev.py` | Shared dev helpers: load cases like the evaluator, official scoring |
| `tests/` | Pipeline sanity tests; metric parity with the official evaluator |
| `docs/` | `HOW_IT_WORKS.md` (current solver explained), `DEVELOPMENT_LOG.md` (milestone history) |
| `analysis/` | Dataset statistics scripts and their outputs |
| `results/` | Evaluation results (git-ignored) |
| `baselines.json` | Per-case baseline HPWL / bbox area (from `--baseline`) |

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

## Build, evaluate, test

```bash
# Build the C++ core (needs g++ >= 9 and the python3.10 dev headers)
.venv/bin/cmake -S . -B build -G Ninja -DPython_EXECUTABLE=$PWD/.venv/bin/python
.venv/bin/cmake --build build

# Build + evaluate all 100 cases + summarize; results go to results/
scripts/evaluate.sh                    # extra args are passed on, e.g. --test-id 99

# Faster: all cases on 16 threads, scored with the official evaluate_solution
.venv/bin/python scripts/run_parallel.py --label myrun [--cases 76-99] [--moves-per-block 1600]

.venv/bin/python tests/test_pipeline.py
.venv/bin/python tests/test_metrics.py     # ~1 min: parity with the official evaluator
```

## Visualizing floorplans

`scripts/viz.py` draws results with constraint problems marked. Images go to
`analysis/figures/`.

```bash
.venv/bin/python scripts/viz.py 93                 # one case from results/latest_results.json
.venv/bin/python scripts/viz.py 93 --gt            # + ground truth side by side
.venv/bin/python scripts/viz.py 93 --nets 30       # + the 30 heaviest block-to-block nets
.venv/bin/python scripts/viz.py 76-99              # contact sheet, worst cost first
.venv/bin/python scripts/viz.py 93 --results results/<file>.json
.venv/bin/python scripts/viz.py 93 --run --mode overlap --moves-per-block 1600   # solve now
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

Writes `analysis/validation_stats.csv` (one row per case) and
`analysis/validation_stats.md` (summary).
