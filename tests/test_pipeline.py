#!/usr/bin/env python3
"""Sanity tests for the Python <-> C++ pipeline. Run from the repo root:
    .venv/bin/python tests/test_pipeline.py
"""
import numpy as np

from _common import fpcore, load_cases, mo, official, problem_of, run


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
    opt = mo.MyOptimizer()
    for c in load_cases():
        prob = problem_of(c)
        assert prob.n == c["k"]
        assert prob.num_b2b == int((c["b2b"][:, 0] != -1).sum())
        assert prob.num_p2b == int((c["p2b"][:, 0] != -1).sum())
        assert fpcore.check_feasibility(prob, np.array(c["gt"]))["ok"], f"case {c['id']}: GT flagged"
        pos = opt.solve(c["k"], c["area"], c["b2b"], c["p2b"], c["pins"], c["cons"], c["target"])
        assert fpcore.check_feasibility(prob, np.array(pos))["ok"], f"case {c['id']}"
        assert official(c, pos).is_feasible, f"case {c['id']}: evaluator says infeasible"
        # Sizes on the 2^-10 grid; positions on 2^-11 (the default LP compaction's half grid,
        # docs/LP_COMPACTION.md 2.4). Both dyadic, so abutment stays bit-exact.
        sizes = np.array(pos)[:, 2:] * 1024
        assert np.array_equal(sizes, np.round(sizes)), f"case {c['id']}: off-grid size"
        xy = np.array(pos)[:, :2] * 2048
        assert np.array_equal(xy, np.round(xy)), f"case {c['id']}: off-grid position"
        # (connectivity of plain islands is checked in test_islands_connected)


def test_islands_connected():
    """Clamp + exact grid: with in-place packing off (it may trade a split for edge contact),
    a cluster without preplaced members is always one component. Every 3rd case."""
    opt = mo.MyOptimizer(in_place_islands=False)
    for c in load_cases()[::3]:
        pos = np.array(opt.solve(c["k"], c["area"], c["b2b"], c["p2b"], c["pins"], c["cons"], c["target"]))
        k = c["k"]
        cons = c["cons"][:k].numpy().astype(int)
        for g in set(cons[:, 3][cons[:, 3] > 0]):
            mem = np.where(cons[:, 3] == g)[0]
            if len(mem) > 1 and not cons[mem, 1].any():
                comps = fpcore.group_components(np.ascontiguousarray(pos[mem]))
                assert comps == 1, f"case {c['id']}: cluster {g} split into {comps}"


def test_lp_compact():
    """T4 (coordinate descent): stays feasible, snaps to 2^-11, keeps non-preplaced clusters connected."""
    opt = mo.MyOptimizer(lp_compact=True, lp_exact=False, moves_per_block=200)  # 50 can hit the fallback (case 70)
    for c in load_cases()[::7]:
        pos = np.array(opt.solve(c["k"], c["area"], c["b2b"], c["p2b"], c["pins"], c["cons"], c["target"]))
        prob = problem_of(c)
        assert fpcore.check_feasibility(prob, pos)["ok"], f"case {c['id']}: infeasible after LP"
        scaled = pos * 2048  # 2^-11 grid
        assert np.allclose(scaled, np.round(scaled), atol=1e-6), f"case {c['id']}: off 2^-11"
        k = c["k"]
        cons = c["cons"][:k].numpy().astype(int)
        for g in set(cons[:, 3][cons[:, 3] > 0]):
            mem = np.where(cons[:, 3] == g)[0]
            if len(mem) > 1 and not cons[mem, 1].any():
                comps = fpcore.group_components(np.ascontiguousarray(pos[mem]))
                assert comps == 1, f"case {c['id']}: cluster {g} split into {comps}"



def test_lp_exact():
    """T4 exact (HiGHS): stays feasible, snaps to 2^-11, keeps non-preplaced clusters connected."""
    for c in load_cases()[::7]:
        k = c["k"]
        args = (c["k"], c["area"], c["b2b"], c["p2b"], c["pins"], c["cons"], c["target"])
        pos = np.array(mo.MyOptimizer(lp_compact=True, lp_exact=True, moves_per_block=200).solve(*args))
        prob = problem_of(c)
        assert fpcore.check_feasibility(prob, pos)["ok"], f"case {c['id']}: infeasible after exact LP"
        scaled = pos * 2048
        assert np.allclose(scaled, np.round(scaled), atol=1e-6), f"case {c['id']}: off 2^-11"
        cons = c["cons"][:k].numpy().astype(int)
        for g in set(cons[:, 3][cons[:, 3] > 0]):
            mem = np.where(cons[:, 3] == g)[0]
            if len(mem) > 1 and not cons[mem, 1].any():
                comps = fpcore.group_components(np.ascontiguousarray(pos[mem]))
                assert comps == 1, f"case {c['id']}: cluster {g} split into {comps}"


if __name__ == "__main__":
    run([v for k, v in sorted(globals().items()) if k.startswith("test_")])
