#!/usr/bin/env python3
"""Prototype: wirelength-driven LP compaction after SA (see docs/LPCOMP.md).

Takes final placements from a run_parallel results file (which already include the
post-SA constraint-graph compaction), re-optimizes the block coordinates with the relative
order fixed, and scores before / after with the official evaluator.

With one separation axis per block pair, the problem splits into an x-LP and a y-LP:
    min  sum_nets w * |c_i - c_j|  +  lambda * W          (c = block center coordinate)
    s.t. x_j >= x_i + w_i                  for pairs separated along this axis (kept order)
         x_i = x0_i                        preplaced blocks
         x_i = 0 / x_i + w_i = W           blocks that currently touch the left / right edge
                                           and need it (boundary code)
         cluster contacts (spanning tree): along-axis abutment kept exactly, across-axis
                                           shared length >= max(1 grid, half the current one)
         0 <= x_i, x_i + w_i <= W <= W0
Shapes are unchanged (MIB, areas, fixed shapes stay valid). Solved with HiGHS (scipy).

Usage (repo root):
    .venv/bin/python analysis/lp_compaction_prototype.py results/<file>.json [--cases 76-99]
"""
import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
GRID = 1.0 / 1024
# Net terms use block centers (x + w/2), so LP vertices sit on the HALF grid 2^-11; all
# constants are multiples of 2^-11 (difference-constraint LP => vertices are sums of them).
SNAP = GRID / 2
L, R, T, B = 1, 2, 4, 8


def parse_ids(spec, n):
    if not spec:
        return list(range(n))
    out = []
    for part in spec.split(","):
        a, _, b = part.partition("-")
        out.extend(range(int(a), int(b) + 1) if b else [int(a)])
    return out


def overlap(a0, a1, b0, b1):
    return min(a1, b1) - max(a0, b0)


def pair_axes(P):
    """One separation axis per pair: 'x' if the projections overlap in y, 'y' if they overlap
    in x, else (diagonal / corner contact) the axis with the larger relative gap."""
    k = len(P)
    ax = {}
    W = (P[:, 0] + P[:, 2]).max()
    H = (P[:, 1] + P[:, 3]).max()
    for i in range(k):
        for j in range(i + 1, k):
            xi, yi, wi, hi = P[i]
            xj, yj, wj, hj = P[j]
            oy = overlap(yi, yi + hi, yj, yj + hj)
            ox = overlap(xi, xi + wi, xj, xj + wj)
            if oy > 0:
                ax[(i, j)] = "x"
            elif ox > 0:
                ax[(i, j)] = "y"
            else:
                ax[(i, j)] = "x" if -ox / W >= -oy / H else "y"
    return ax


def cluster_tree(P, cons):
    """Spanning tree of exact edge contacts per cluster: list of (i, j, axis, shared)."""
    k = len(P)
    parent = list(range(k))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    edges = []
    for g in set(cons[:, 3][cons[:, 3] > 0]):
        mem = [int(m) for m in np.where(cons[:, 3] == g)[0]]
        for a in range(len(mem)):
            for b in range(a + 1, len(mem)):
                i, j = mem[a], mem[b]
                xi, yi, wi, hi = P[i]
                xj, yj, wj, hj = P[j]
                oy = overlap(yi, yi + hi, yj, yj + hj)
                ox = overlap(xi, xi + wi, xj, xj + wj)
                if oy > 0 and (xi + wi == xj or xj + wj == xi):
                    axis, shared = "x", oy
                elif ox > 0 and (yi + hi == yj or yj + hj == yi):
                    axis, shared = "y", ox
                else:
                    continue
                if find(i) != find(j):
                    parent[find(i)] = find(j)
                    edges.append((i, j, axis, shared))
    return edges


def solve_axis(P, cons, nets_bb, nets_pb, pins, axes, tree, axis, lam):
    """One 1D LP. Returns the new low coordinates (or None if infeasible)."""
    k = len(P)
    a, s = (0, 2) if axis == "x" else (1, 3)    # this axis: coordinate, size
    o, t = (1, 3) if axis == "x" else (0, 2)    # other axis
    lo_bit, hi_bit = (L, R) if axis == "x" else (B, T)
    E0 = (P[:, a] + P[:, s]).max()               # current far edge (W0 or H0)
    nb, npb = len(nets_bb), len(nets_pb)
    nv = k + nb + npb + 1                        # coords, |.| aux per net, far edge E
    iE = nv - 1
    c = np.zeros(nv)
    c[k:k + nb] = nets_bb[:, 2]
    c[k + nb:k + nb + npb] = nets_pb[:, 2]
    c[iE] = lam
    rows, cols, vals, rhs = [], [], [], []
    eq_rows, eq_cols, eq_vals, eq_rhs = [], [], [], []

    def ub(entries, b):                      # sum(coef * var) <= b
        r = len(rhs)
        for v, cf in entries:
            rows.append(r); cols.append(v); vals.append(cf)
        rhs.append(b)

    def eq(entries, b):
        r = len(eq_rhs)
        for v, cf in entries:
            eq_rows.append(r); eq_cols.append(v); eq_vals.append(cf)
        eq_rhs.append(b)

    # |center_i - center_j| <= aux
    for e, (i, j, _) in enumerate(nets_bb):
        i, j = int(i), int(j)
        d = (P[i, s] - P[j, s]) / 2          # center diff = x_i - x_j + d
        ub([(i, 1), (j, -1), (k + e, -1)], -d)
        ub([(i, -1), (j, 1), (k + e, -1)], d)
    for e, (pin, j, _) in enumerate(nets_pb):
        pin, j = int(pin), int(j)
        pc = pins[pin, 0 if axis == "x" else 1]
        ub([(j, 1), (k + nb + e, -1)], pc - P[j, s] / 2)
        ub([(j, -1), (k + nb + e, -1)], -(pc - P[j, s] / 2))
    # kept order along this axis
    for (i, j), ax in axes.items():
        if ax != axis:
            continue
        if P[i, a] + P[i, s] <= P[j, a] + 1e-9:
            ub([(i, 1), (j, -1)], -P[i, s])      # x_i + w_i <= x_j
        else:
            ub([(j, 1), (i, -1)], -P[j, s])
    # cluster contacts
    for i, j, ax, shared in tree:
        if ax == axis:                           # abutting along this axis: keep exactly
            if P[i, a] + P[i, s] == P[j, a]:
                eq([(j, 1), (i, -1)], P[i, s])
            else:
                eq([(i, 1), (j, -1)], P[j, s])
        else:                                    # stacked across: keep shared length >= delta
            dlt = max(GRID, 0.5 * shared)
            ub([(j, 1), (i, -1)], P[i, s] - dlt)     # x_j <= x_i + w_i - delta
            ub([(i, 1), (j, -1)], P[j, s] - dlt)
    # bounding box, preplaced, edge contacts that hold now and are required
    bounds = [(0, None)] * k + [(0, None)] * (nb + npb) + [(0, E0)]
    for i in range(k):
        ub([(i, 1), (iE, -1)], -P[i, s])         # x_i + w_i <= E
        code = cons[i, 4]
        if cons[i, 1]:
            bounds[i] = (P[i, a], P[i, a])
            if code & hi_bit and P[i, a] + P[i, s] == E0:
                eq([(i, 1), (iE, -1)], -P[i, s])
            continue
        if code & lo_bit and P[i, a] == 0:
            bounds[i] = (0, 0)
        if code & hi_bit and P[i, a] + P[i, s] == E0:
            eq([(i, 1), (iE, -1)], -P[i, s])
    A_ub = sp.csr_matrix((vals, (rows, cols)), shape=(len(rhs), nv))
    A_eq = sp.csr_matrix((eq_vals, (eq_rows, eq_cols)), shape=(len(eq_rhs), nv)) if eq_rhs else None
    res = linprog(c, A_ub=A_ub, b_ub=np.array(rhs), A_eq=A_eq,
                  b_eq=np.array(eq_rhs) if eq_rhs else None, bounds=bounds, method="highs")
    if res.status != 0:
        return None
    return np.round(res.x[:k] / SNAP) * SNAP   # recover the exact (dyadic) vertex


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("results")
    ap.add_argument("--cases", default="76-99")
    ap.add_argument("--area-weight", type=float, default=1.0, help="x the official trade-off")
    args = ap.parse_args()
    results = {t["test_id"]: t for t in json.loads(Path(args.results).resolve().read_text())["test_results"]}

    from fpdev import fpcore, load_cases, official, problem_of  # chdirs: paths resolved above
    cases = load_cases()
    rows = []
    for cid in parse_ids(args.cases, len(cases)):
        c = cases[cid]
        k = c["k"]
        cons = c["cons"][:k].numpy().astype(int)
        P = np.array(results[cid]["positions"], float)
        bb = c["b2b"].numpy(); bb = bb[(bb[:, 0] >= 0) & (bb[:, 1] >= 0)]
        pb = c["p2b"].numpy(); pb = pb[(pb[:, 0] >= 0) & (pb[:, 1] >= 0)]
        pins = c["pins"].numpy()
        before = official(c, [tuple(p) for p in P])
        t0 = time.perf_counter()
        axes = pair_axes(P)
        tree = cluster_tree(P, cons)
        # Official trade-off: d(cost) ~ dHPWL / Hb + dA / Ab; dA = H0 dW (x) or W0 dH (y).
        # Hb is unknown to a solver: estimate it by the current HPWL (as the SA does).
        W0 = (P[:, 0] + P[:, 2]).max(); H0 = (P[:, 1] + P[:, 3]).max()
        Hb = before.hpwl_total
        Ab = float(c["area"][:k].sum()) / 0.97
        lam_x = args.area_weight * Hb * H0 / Ab
        lam_y = args.area_weight * Hb * W0 / Ab
        nx = solve_axis(P, cons, bb, pb, pins, axes, tree, "x", lam_x)
        ny = solve_axis(P, cons, bb, pb, pins, axes, tree, "y", lam_y)
        dt = time.perf_counter() - t0
        if nx is None or ny is None:
            rows.append((cid, k, before.cost, before.cost, "LP infeasible", dt, 0, 0))
            continue
        Q = P.copy(); Q[:, 0] = nx; Q[:, 1] = ny
        prob = problem_of(c)
        feas = fpcore.check_feasibility(prob, Q)["ok"]
        after = official(c, [tuple(q) for q in Q])
        ok = feas and after.cost <= before.cost
        rows.append((cid, k, before.cost, after.cost if ok else before.cost,
                     "ok" if ok else ("infeasible" if not feas else "worse"), dt,
                     after.hpwl_gap - before.hpwl_gap, after.area_gap - before.area_gap))
    w = np.array([np.exp(r[1] / 12) for r in rows])
    b = np.array([r[2] for r in rows]); a = np.array([r[3] for r in rows])
    print(f"{'case':>5}{'k':>5}{'before':>9}{'after':>9}  status      {'dHPWLgap':>9}{'dAreaGap':>9}{'s':>6}")
    for r in rows:
        print(f"{r[0]:5d}{r[1]:5d}{r[2]:9.4f}{r[3]:9.4f}  {r[4]:<11}{r[6]:9.4f}{r[7]:9.4f}{r[5]:6.2f}")
    print(f"weighted score: before {(w * b).sum() / w.sum():.4f}  after {(w * a).sum() / w.sum():.4f} "
          f"| accepted {sum(r[4] == 'ok' for r in rows)}/{len(rows)} | LP time total {sum(r[5] for r in rows):.1f} s")


if __name__ == "__main__":
    main()
