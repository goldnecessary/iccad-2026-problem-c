#!/usr/bin/env python3
"""Sanity tests for the Python <-> C++ pipeline. Run from the repo root:
    .venv/bin/python tests/test_pipeline.py
"""
import contextlib
import io
import os
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
with contextlib.redirect_stdout(io.StringIO()):
    import my_optimizer as mo
    import iccad2026_evaluate as ev
    from litetestLoader import FloorplanDatasetLiteTest
fpcore = mo.fpcore


def tiny_problem():
    # Block 0 soft (area 4), block 1 fixed 2x1, block 2 preplaced 1x1 at (5, 5).
    area = np.array([4.0, 2.0, 1.0])
    cons = np.array([[0, 0, 0, 0, 0], [1, 0, 0, 0, 0], [0, 1, 0, 0, 0]], np.int32)
    target = np.array([[-1, -1, -1, -1], [-1, -1, 2, 1], [5, 5, 1, 1]], float)
    b2b = np.array([[0, 1, 1.0]])
    p2b = np.array([[0, 2, 1.0]])
    pins = np.array([[0.0, 0.0]])
    return fpcore.Problem(area, cons, target, b2b, p2b, pins)


def test_feasibility_checker():
    p = tiny_problem()
    good = np.array([[0, 0, 2, 2], [2, 0, 2, 1], [5, 5, 1, 1]], float)
    assert fpcore.check_feasibility(p, good)["ok"]
    overlap = good.copy(); overlap[1, 0] = 1.5
    assert fpcore.check_feasibility(p, overlap)["overlaps"] == 1
    rotated = good.copy(); rotated[1, 2:] = [1, 2]          # fixed block rotated
    assert fpcore.check_feasibility(p, rotated)["dim_violations"] == 1
    moved = good.copy(); moved[2, 0] = 6                     # preplaced block moved
    assert fpcore.check_feasibility(p, moved)["dim_violations"] == 1
    bad_area = good.copy(); bad_area[0, 2:] = [2, 2.03]      # 1.5% area error
    assert fpcore.check_feasibility(p, bad_area)["area_violations"] == 1
    ok_area = good.copy(); ok_area[0, 2:] = [2, 1.99]        # 0.5% area error
    assert fpcore.check_feasibility(p, ok_area)["ok"]


def test_input_validation():
    area = np.array([1.0, 1.0])
    cons = np.zeros((2, 5), np.int32)
    target = -np.ones((2, 4))
    pins = np.zeros((1, 2))
    for b2b, p2b in ((np.array([[0, 5, 1.0]]), np.zeros((0, 3))),
                     (np.zeros((0, 3)), np.array([[3, 0, 1.0]]))):
        try:
            fpcore.Problem(area, cons, target, b2b, p2b, pins)
        except ValueError:
            continue
        raise AssertionError("out-of-range index accepted")
    cons_fixed = cons.copy(); cons_fixed[0, 0] = 1           # fixed but no target shape
    try:
        fpcore.Problem(area, cons_fixed, target, np.zeros((0, 3)), np.zeros((0, 3)), pins)
    except ValueError:
        pass
    else:
        raise AssertionError("fixed block without target accepted")


def test_validation_set_agrees_with_evaluator():
    """On all 100 cases: GT and our solution pass the C++ checker, our solution is
    feasible per the official evaluator, and the C++ problem sizes match the tensors."""
    os.chdir(ROOT / "FloorSet" / "iccad2026contest")
    with contextlib.redirect_stdout(io.StringIO()):
        ds = FloorplanDatasetLiteTest(str(ROOT / "FloorSet"))
    E = ev.ContestEvaluator(str(ROOT / "FloorSet"), verbose=False)
    opt = mo.MyOptimizer()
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
        prob = mo.make_problem(k, area, b2b, p2b, pins, cons, target)
        assert prob.n == k
        assert prob.num_b2b == int((b2b[:, 0] != -1).sum())
        assert prob.num_p2b == int((p2b[:, 0] != -1).sum())
        assert fpcore.check_feasibility(prob, np.array(gt))["ok"], f"case {i}: GT flagged"
        pos = opt.solve(k, area, b2b, p2b, pins, cons, target)
        assert fpcore.check_feasibility(prob, np.array(pos))["ok"], f"case {i}"
        with contextlib.redirect_stdout(io.StringIO()):
            m = ev.evaluate_solution({"positions": pos, "runtime": 1.0}, baseline, cons,
                                     b2b, p2b, pins, area, gt)
        assert m.is_feasible, f"case {i}: evaluator says infeasible"


if __name__ == "__main__":
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    for t in tests:
        t()
        print(f"PASS {t.__name__}")
