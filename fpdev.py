"""Development helpers shared by tests/ and scripts/: load validation cases exactly as the
official evaluator does and score placements with the official `evaluate_solution`."""
import contextlib
import io
import os
import sys
import threading
from functools import lru_cache
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
with contextlib.redirect_stdout(io.StringIO()):
    import my_optimizer as mo  # noqa: E402  (also puts the evaluator on sys.path)
    import iccad2026_evaluate as ev  # noqa: E402
    from litetestLoader import FloorplanDatasetLiteTest  # noqa: E402
fpcore = mo.fpcore


@lru_cache(maxsize=1)
def load_cases():
    """List of dicts with the evaluator's inputs, baseline, GT positions and target_positions."""
    os.chdir(ROOT / "FloorSet" / "iccad2026contest")
    with contextlib.redirect_stdout(io.StringIO()):
        ds = FloorplanDatasetLiteTest(str(ROOT / "FloorSet"))
    E = ev.ContestEvaluator(str(ROOT / "FloorSet"), verbose=False)
    cases = []
    for i in range(len(ds)):
        s = ds[i]
        area, b2b, p2b, pins, cons = s["input"]
        k = int((area != -1).sum().item())
        baseline, gt = E._extract_baseline(i, s["label"], b2b, p2b, pins, k)
        target = np.full((k, 4), -1.0)
        for j in range(k):
            if cons[j, 1]:
                target[j] = gt[j]
            elif cons[j, 0]:
                target[j, 2:] = gt[j][2:]
        cases.append(dict(id=i, k=k, area=area, b2b=b2b, p2b=p2b, pins=pins, cons=cons,
                          baseline=baseline, gt=[tuple(map(float, g)) for g in gt],
                          target=target))
    return cases


def problem_of(c):
    return mo.make_problem(c["k"], c["area"], c["b2b"], c["p2b"], c["pins"], c["cons"], c["target"])


_STDOUT_LOCK = threading.Lock()


def official(c, positions):
    """Official SolutionMetrics for `positions` (runtime factor 1). Thread-safe:
    redirect_stdout swaps the process-wide sys.stdout, so it must not run concurrently."""
    with _STDOUT_LOCK, contextlib.redirect_stdout(io.StringIO()):
        return ev.evaluate_solution({"positions": [tuple(map(float, p)) for p in positions],
                                     "runtime": 1.0}, c["baseline"], c["cons"], c["b2b"],
                                    c["p2b"], c["pins"], c["area"], c["gt"])
