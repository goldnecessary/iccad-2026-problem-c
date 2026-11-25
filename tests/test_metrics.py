#!/usr/bin/env python3
"""Parity of the C++ metrics (fpcore.hpwl / count_violations / score) with the official
evaluator. Run from the repo root:  .venv/bin/python tests/test_metrics.py
"""
import math
import random

import numpy as np
from shapely.geometry import box
from shapely.ops import unary_union

from _common import fpcore, load_cases, mo, official, problem_of, run


def variants(c, rng):
    """Placements exercising every metric: GT (has boundary/grouping violations), our
    solver output, mirrored / transposed-ish GT, MIB shape perturbation, overlap."""
    gt = np.array(c["gt"])
    W = (gt[:, 0] + gt[:, 2]).max()
    H = (gt[:, 1] + gt[:, 3]).max()
    out = {"gt": gt}
    out["solver"] = np.array(mo.MyOptimizer().solve(c["k"], c["area"], c["b2b"], c["p2b"],
                                                    c["pins"], c["cons"], c["target"]))
    mx = gt.copy(); mx[:, 0] = W - gt[:, 0] - gt[:, 2]          # mirror in x (L <-> R)
    out["mirror_x"] = mx
    my = gt.copy(); my[:, 1] = H - gt[:, 1] - gt[:, 3]          # mirror in y (T <-> B)
    out["mirror_y"] = my
    sh = gt + np.array([3.5, -2.25, 0, 0])                      # translated
    out["shifted"] = sh
    mib = gt.copy()                                             # break MIB shapes (area kept)
    members = [j for j in range(c["k"]) if c["cons"][j, 2] > 0]
    for j in members[::2]:
        mib[j, 2] *= 1.002
        mib[j, 3] /= 1.002
    out["mib_perturbed"] = mib
    jit = gt.copy()                                             # random overlaps / gaps
    jit[:, :2] += rng.uniform(-0.5, 0.5, size=(c["k"], 2))
    out["jitter"] = jit
    return out


def test_parity_with_evaluator():
    rng = np.random.default_rng(0)
    n_checked = 0
    seen = dict(boundary=0, grouping=0, mib=0, infeasible=0)
    for c in load_cases():
        prob = problem_of(c)
        hb, ab = c["baseline"]["hpwl_baseline"], c["baseline"]["area_baseline"]
        for name, pos in variants(c, rng).items():
            m = official(c, pos)
            s = fpcore.score(prob, pos, hb, ab)
            v = s["violations"]
            tag = f"case {c['id']} {name}"
            assert math.isclose(s["hpwl"], m.hpwl_total, rel_tol=1e-9, abs_tol=1e-9), tag
            assert math.isclose(s["area"], m.bbox_area, rel_tol=1e-12), tag
            assert s["feasible"] == m.is_feasible, tag
            assert v["boundary"] == m.boundary_violations, (tag, v, m.boundary_violations)
            assert v["grouping"] == m.grouping_violations, (tag, v, m.grouping_violations)
            assert v["mib"] == m.mib_violations, (tag, v, m.mib_violations)
            assert v["n_soft"] == m.max_possible_violations, tag
            assert math.isclose(v["relative"], m.violations_relative, abs_tol=1e-12), tag
            assert math.isclose(s["cost"], m.cost, rel_tol=1e-9), (tag, s["cost"], m.cost)
            n_checked += 1
            for kk in ("boundary", "grouping", "mib"):
                seen[kk] += v[kk] > 0
            seen["infeasible"] += not m.is_feasible
    print(f"  {n_checked} placements match the evaluator; placements with nonzero: {seen}")
    assert all(n > 20 for n in seen.values()), f"weak coverage: {seen}"


def shapely_components(rects):
    u = unary_union([box(x, y, x + w, y + h) for x, y, w, h in rects])
    return 1 if u.geom_type == "Polygon" else len(u.geoms)


def test_group_components_fuzz():
    """Random small-integer layouts (lots of edge / corner contact), with and without
    1e-12-scale perturbations, against shapely's union."""
    rnd = random.Random(1)
    for trial in range(20000):
        m = rnd.randint(2, 7)
        rects = []
        for _ in range(m):
            x, y = rnd.randint(0, 6), rnd.randint(0, 6)
            rects.append([x, y, rnd.randint(1, 3), rnd.randint(1, 3)])
        if trial % 2:
            eps = rnd.choice([1e-12, 1e-9, 1e-15])
            for r in rects:
                r[0] += rnd.choice([-eps, 0.0, eps])
                r[1] += rnd.choice([-eps, 0.0, eps])
        ours = fpcore.group_components(np.array(rects, float))
        assert ours == shapely_components(rects), (rects, ours, shapely_components(rects))


def test_estimate_area_baseline():
    """sum(a)/0.97 should be within a few % of the real area baseline (GT whitespace 1-5%)."""
    ratios = []
    for c in load_cases():
        ratios.append(fpcore.estimate_area_baseline(problem_of(c)) / c["baseline"]["area_baseline"])
    ratios = np.array(ratios)
    print(f"  estimate / real area baseline: min {ratios.min():.3f} "
          f"median {np.median(ratios):.3f} max {ratios.max():.3f}")
    assert 0.95 < ratios.min() and ratios.max() < 1.05


if __name__ == "__main__":
    run([test_group_components_fuzz, test_parity_with_evaluator, test_estimate_area_baseline])
