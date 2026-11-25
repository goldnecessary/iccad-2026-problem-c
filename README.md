# ICCAD 2026 Problem C — FloorSet Challenge (course final project)

Classical floorplanner (B*-tree family + simulated annealing) for the
[FloorSet](https://github.com/IntelLabs/FloorSet) ICCAD 2026 contest problem.
Design notes and constraints are in [`CLAUDE.md`](CLAUDE.md).

## Layout

| Path | Contents |
|---|---|
| `FloorSet/` | Official repo (git submodule, kept unmodified): evaluator, loaders, spec PDF |
| `analysis/` | Dataset statistics scripts and their outputs |
| `baselines.json` | Per-case baseline HPWL / bbox area (from `--baseline`) |

## Setup

```bash
git clone --recurse-submodules git@github.com:goldnecessary/iccad-2026-problem-c.git
cd iccad-2026-problem-c

# uv is used because the system python3 lacks ensurepip (pip3 install --user uv)
uv venv .venv --python 3.10
uv pip install --python .venv/bin/python torch --index-url https://download.pytorch.org/whl/cpu
uv pip install --python .venv/bin/python -r FloorSet/iccad2026contest/requirements.txt pybind11
```

Use the contest folder's `requirements.txt`, not the root one: the root file pins
`Shapely==2.0.5`, which is incompatible with NumPy 2.x and crashes the evaluator's
grouping check (`TypeError: ufunc 'create_collection' not supported`).

The validation set (100 cases, 21–120 blocks, ~256 MB) is downloaded to
`FloorSet/LiteTensorDataTest/` on first use.

## Evaluator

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
