#!/usr/bin/env python3
"""Validation-set statistics for the FloorSet ICCAD 2026 contest (Problem C).

Uses the official loader, baseline extraction and `evaluate_solution`, so the
ground-truth (GT) checks match official scoring exactly.

Outputs (next to this script):
  validation_stats.csv  one row per case
  validation_stats.md   human-readable summary (incl. constraint combinations)

Run from the repo root:  .venv/bin/python analysis/validation_stats.py
"""
from __future__ import annotations

import contextlib
import csv
import io
import math
import os
import sys
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
FLOORSET = ROOT / "FloorSet"
CONTEST = FLOORSET / "iccad2026contest"
OUT_DIR = Path(__file__).resolve().parent
sys.path[:0] = [str(CONTEST), str(FLOORSET)]

with contextlib.redirect_stdout(io.StringIO()):
    import iccad2026_evaluate as ev  # noqa: E402
    from litetestLoader import FloorplanDatasetLiteTest  # noqa: E402

EPS = 1e-6
L, R, T, B = 1, 2, 4, 8
CODE_NAMES = {1: "L", 2: "R", 4: "T", 8: "B", 5: "TL", 6: "TR", 9: "BL", 10: "BR"}


def touches(pos, bbox, code):
    """True if block `pos` touches every bbox side required by bitmask `code`."""
    x, y, w, h = pos
    x0, y0, x1, y1 = bbox
    ok = {L: abs(x - x0) < EPS, R: abs(x + w - x1) < EPS,
          T: abs(y + h - y1) < EPS, B: abs(y - y0) < EPS}
    return all(ok[b] for b in (L, R, T, B) if code & b)


def on_any_edge(pos, bbox):
    return any(touches(pos, bbox, b) for b in (L, R, T, B))


def group_members(col, k):
    groups = {}
    for i in range(k):
        g = int(col[i])
        if g > 0:
            groups.setdefault(g, []).append(i)
    return groups


def analyze_case(idx, sample, evaluator):
    inputs, labels = sample["input"], sample["label"]
    area_t, b2b, p2b, pins, cons = inputs
    k = int((area_t != -1).sum().item())
    area = area_t[:k].numpy().astype(float)
    c = cons[:k].numpy().astype(int)
    fixed, prep, mib, clus, bnd = (c[:, j] for j in range(5))

    b2b_np = b2b.numpy()
    p2b_np = p2b.numpy()
    pins_np = pins.numpy()
    b2b_valid = b2b_np[(b2b_np[:, 0] >= 0) & (b2b_np[:, 1] >= 0)]
    p2b_valid = p2b_np[(p2b_np[:, 0] >= 0) & (p2b_np[:, 1] >= 0)]
    pins_valid = pins_np[(pins_np[:, 0] >= 0) & (pins_np[:, 1] >= 0)]

    baseline, gt = evaluator._extract_baseline(idx, labels, b2b, p2b, pins, k)
    gt = [tuple(map(float, p)) for p in gt]
    xs0 = min(p[0] for p in gt); ys0 = min(p[1] for p in gt)
    xs1 = max(p[0] + p[2] for p in gt); ys1 = max(p[1] + p[3] for p in gt)
    bbox = (xs0, ys0, xs1, ys1)
    W, H = xs1 - xs0, ys1 - ys0

    # Official evaluation of the GT placement itself.
    with contextlib.redirect_stdout(io.StringIO()):
        m = ev.evaluate_solution({"positions": gt, "runtime": 1.0}, baseline,
                                 cons, b2b, p2b, pins, area_t, gt)

    mib_g = group_members(mib, k)
    clu_g = group_members(clus, k)
    shaped = (fixed != 0) | (prep != 0)
    soft = ~shaped

    # Cluster-level cross statistics.
    clu_with_bnd = clu_with_prep = clu_conflict_lr = clu_conflict_tb = 0
    clu_bnd_members = []
    for mem in clu_g.values():
        codes = [bnd[i] for i in mem if bnd[i]]
        if codes:
            clu_with_bnd += 1
            clu_bnd_members.append(len(codes))
        sides = 0
        for cd in codes:
            sides |= cd
        clu_conflict_lr += bool(sides & L and sides & R)
        clu_conflict_tb += bool(sides & T and sides & B)
        clu_with_prep += any(prep[i] for i in mem)

    # MIB groups containing fixed/preplaced members: are the given shapes consistent?
    mib_with_shaped = mib_shape_conflict = 0
    for mem in mib_g.values():
        fixed_shapes = {(round(gt[i][2], 4), round(gt[i][3], 4)) for i in mem if shaped[i]}
        if fixed_shapes:
            mib_with_shaped += 1
            mib_shape_conflict += len(fixed_shapes) > 1
    mib_in_clu_groups = sum(1 for mem in mib_g.values() if any(clus[i] for i in mem))

    # Number of constraint "types" per block.
    types = (shaped.astype(int) + (mib > 0) + (clus > 0) + (bnd > 0))

    soft_idx = np.where(soft)[0]
    ar = [max(gt[i][2] / gt[i][3], gt[i][3] / gt[i][2]) for i in soft_idx] or [1.0]
    area_dev = [abs(gt[i][2] * gt[i][3] - area[i]) / area[i] for i in soft_idx] or [0.0]

    prep_idx = np.where(prep != 0)[0]
    pins_on_edge = sum(
        1 for px, py in pins_valid
        if abs(px - xs0) < EPS or abs(px - xs1) < EPS or abs(py - ys0) < EPS or abs(py - ys1) < EPS
    )

    codes = Counter(int(b) for b in bnd if b)
    gt_miss = Counter(int(bnd[i]) for i in range(k) if bnd[i] and not touches(gt[i], bbox, bnd[i]))
    row = {
        "test_id": idx,
        "k": k,
        "weight": math.exp(k / 12),
        "n_b2b": len(b2b_valid),
        "n_p2b": len(p2b_valid),
        "n_pins": len(pins_valid),
        "pins_on_gt_edge": pins_on_edge,
        "sum_area": area.sum(),
        "baseline_area": baseline["area_baseline"],
        "gt_bbox_area": W * H,
        "whitespace": 1 - area.sum() / baseline["area_baseline"],
        "gt_W": W, "gt_H": H, "gt_aspect": W / H, "gt_x0": xs0, "gt_y0": ys0,
        "baseline_hpwl": baseline["hpwl_baseline"],
        "n_fixed": int((fixed != 0).sum()),
        "n_preplaced": int((prep != 0).sum()),
        "n_fixed_and_prep": int(((fixed != 0) & (prep != 0)).sum()),
        "shaped_area_frac": area[shaped].sum() / area.sum(),
        "n_soft": int(soft.sum()),
        "n_mib_groups": len(mib_g),
        "mib_sizes": " ".join(str(len(v)) for v in mib_g.values()),
        "n_mib_blocks": int((mib > 0).sum()),
        "mib_with_shaped": mib_with_shaped,
        "mib_shape_conflict": mib_shape_conflict,
        "mib_groups_in_cluster": mib_in_clu_groups,
        "n_clusters": len(clu_g),
        "cluster_sizes": " ".join(str(len(v)) for v in clu_g.values()),
        "max_cluster": max((len(v) for v in clu_g.values()), default=0),
        "n_cluster_blocks": int((clus > 0).sum()),
        "n_boundary": int((bnd > 0).sum()),
        **{f"bnd_{CODE_NAMES.get(cd, cd)}": codes.get(cd, 0) for cd in (1, 2, 4, 8, 5, 6, 9, 10)},
        **{f"gtviol_{CODE_NAMES.get(cd, cd)}": gt_miss.get(cd, 0) for cd in (1, 2, 4, 8, 5, 6, 9, 10)},
        "bnd_other_codes": " ".join(f"{cd}:{n}" for cd, n in codes.items() if cd not in CODE_NAMES),
        "n_top_any": int(sum(1 for b in bnd if b & T)),
        "prep_in_cluster": int(((prep != 0) & (clus > 0)).sum()),
        "prep_with_boundary": int(((prep != 0) & (bnd > 0)).sum()),
        "prep_bnd_satisfied_gt": int(sum(1 for i in prep_idx if bnd[i] and touches(gt[i], bbox, bnd[i]))),
        "prep_on_gt_edge": int(sum(1 for i in prep_idx if on_any_edge(gt[i], bbox))),
        "prep_in_mib": int(((prep != 0) & (mib > 0)).sum()),
        "fixed_in_cluster": int(((fixed != 0) & (clus > 0)).sum()),
        "fixed_with_boundary": int(((fixed != 0) & (bnd > 0)).sum()),
        "mib_with_boundary": int(((mib > 0) & (bnd > 0)).sum()),
        "boundary_in_cluster": int(((bnd > 0) & (clus > 0)).sum()),
        "clusters_with_boundary": clu_with_bnd,
        "clusters_with_prep": clu_with_prep,
        "clusters_conflict_LR": clu_conflict_lr,
        "clusters_conflict_TB": clu_conflict_tb,
        "blocks_2plus_types": int((types >= 2).sum()),
        "blocks_3plus_types": int((types >= 3).sum()),
        "gt_soft_ar_median": float(np.median(ar)),
        "gt_soft_ar_max": float(np.max(ar)),
        "gt_soft_area_dev_max": float(np.max(area_dev)),
        "gt_feasible": bool(m.is_feasible),
        "gt_cost": m.cost,
        "gt_V_rel": m.violations_relative,
        "gt_viol_boundary": m.boundary_violations,
        "gt_viol_grouping": m.grouping_violations,
        "gt_viol_mib": m.mib_violations,
        "gt_hpwl_gap": m.hpwl_gap,
        "gt_area_gap": m.area_gap,
    }
    return row


def fmt(x, nd=2):
    if isinstance(x, float):
        return f"{x:.{nd}f}"
    return str(x)


def summarize(rows):
    def col(name, sub=None):
        rs = rows if sub is None else sub
        return np.array([r[name] for r in rs], dtype=float)

    wsum = col("weight").sum()
    top24 = sorted(rows, key=lambda r: -r["k"])[:24]
    top12 = top24[:12]
    out = []
    p = out.append
    p("# Validation-set statistics\n")
    p(f"100 cases, k = {int(col('k').min())}..{int(col('k').max())}. "
      f"Weight share: top-12 = {col('weight', top12).sum() / wsum:.1%}, "
      f"top-24 = {col('weight', top24).sum() / wsum:.1%}.\n")
    p("Columns: mean over all cases / mean over the 24 largest cases / min / max. "
      "Per-case values are in `validation_stats.csv`.\n")

    def table(names):
        p("| quantity | mean (all) | mean (top-24) | min | max |")
        p("|---|---|---|---|---|")
        for n, label in names:
            a, t = col(n), col(n, top24)
            p(f"| {label} | {a.mean():.2f} | {t.mean():.2f} | {a.min():.2f} | {a.max():.2f} |")
        p("")

    p("## Size, nets, whitespace\n")
    table([("k", "blocks"), ("n_b2b", "b2b nets"), ("n_p2b", "p2b nets"), ("n_pins", "pins"),
           ("whitespace", "GT whitespace (1 - Σa / baseline area)"),
           ("gt_aspect", "GT bbox aspect W/H"),
           ("gt_soft_ar_median", "GT soft-block aspect (median, ≥1)"),
           ("gt_soft_ar_max", "GT soft-block aspect (max, ≥1)")])
    frac_edge = col("pins_on_gt_edge").sum() / col("n_pins").sum()
    p(f"Pins on the GT bbox edge: {frac_edge:.1%} of all pins. "
      f"GT bbox origin at (0,0) in {sum(1 for r in rows if r['gt_x0'] == 0 and r['gt_y0'] == 0)}/100 cases.\n")

    p("## Constraint counts per case\n")
    table([("n_fixed", "fixed-shape blocks"), ("n_preplaced", "preplaced blocks"),
           ("n_fixed_and_prep", "fixed AND preplaced"),
           ("shaped_area_frac", "area fraction fixed/preplaced"),
           ("n_mib_groups", "MIB groups"), ("n_mib_blocks", "MIB blocks"),
           ("n_clusters", "clusters (groups)"), ("n_cluster_blocks", "blocks in clusters"),
           ("max_cluster", "largest cluster"),
           ("n_boundary", "boundary-constrained blocks"), ("n_top_any", "boundary codes with TOP bit")])

    sizes = Counter(int(s) for r in rows for s in r["cluster_sizes"].split())
    p("Cluster size histogram (all cases): " +
      ", ".join(f"{s}: {n}" for s, n in sorted(sizes.items())) + "\n")
    msizes = Counter(int(s) for r in rows for s in r["mib_sizes"].split())
    p("MIB group size histogram (all cases): " +
      ", ".join(f"{s}: {n}" for s, n in sorted(msizes.items())) + "\n")

    p("## Boundary codes (total over all cases)\n")
    p("| code | count | share | violated in GT |")
    p("|---|---|---|---|")
    tot = col("n_boundary").sum()
    for cd in (1, 2, 4, 8, 5, 6, 9, 10):
        n = col(f"bnd_{CODE_NAMES[cd]}").sum()
        v = col(f"gtviol_{CODE_NAMES[cd]}").sum()
        p(f"| {cd} ({CODE_NAMES[cd]}) | {int(n)} | {n / tot:.1%} | {int(v)} ({v / n:.0%}) |")
    others = [r["bnd_other_codes"] for r in rows if r["bnd_other_codes"]]
    p(f"\nOther codes: {'; '.join(others) if others else 'none'}\n")

    p("## Constraint interactions\n")
    table([("prep_in_cluster", "preplaced blocks in a cluster"),
           ("clusters_with_prep", "clusters containing a preplaced block"),
           ("prep_with_boundary", "preplaced blocks with boundary code"),
           ("prep_bnd_satisfied_gt", "  ...of which satisfied in GT"),
           ("prep_on_gt_edge", "preplaced blocks touching GT bbox edge"),
           ("prep_in_mib", "preplaced blocks in MIB"),
           ("fixed_in_cluster", "fixed blocks in a cluster"),
           ("fixed_with_boundary", "fixed blocks with boundary code"),
           ("mib_with_boundary", "MIB blocks with boundary code"),
           ("mib_groups_in_cluster", "MIB groups overlapping a cluster"),
           ("mib_with_shaped", "MIB groups with fixed/preplaced member"),
           ("mib_shape_conflict", "  ...with conflicting given shapes"),
           ("boundary_in_cluster", "boundary blocks in a cluster"),
           ("clusters_with_boundary", "clusters with ≥1 boundary member"),
           ("clusters_conflict_LR", "clusters needing both L and R"),
           ("clusters_conflict_TB", "clusters needing both T and B"),
           ("blocks_2plus_types", "blocks with ≥2 constraint types"),
           ("blocks_3plus_types", "blocks with ≥3 constraint types")])

    p("## Ground truth scored by the official evaluator\n")
    nf = sum(r["gt_feasible"] for r in rows)
    p(f"GT feasible: {nf}/100. Cases where GT has soft violations: "
      f"{sum(1 for r in rows if r['gt_V_rel'] > 0)}/100.\n")
    table([("gt_cost", "GT cost"), ("gt_V_rel", "GT V_rel"),
           ("gt_viol_boundary", "GT boundary violations"),
           ("gt_viol_grouping", "GT grouping violations"),
           ("gt_viol_mib", "GT MIB violations"),
           ("gt_hpwl_gap", "GT HPWL gap"), ("gt_area_gap", "GT area gap"),
           ("gt_soft_area_dev_max", "GT soft-block max area deviation")])
    return "\n".join(out)


def combination_section(ds):
    """Exact per-block constraint combinations and per-cluster composition."""
    combo, sides_needed = Counter(), Counter()
    n_bnd_members, n_shaped_members = Counter(), Counter()
    n_clusters = corner = shaped_with_bnd = prep_and_bnd = 0
    for i in range(len(ds)):
        area_t, _, _, _, cons = ds[i]["input"]
        k = int((area_t != -1).sum().item())
        c = cons[:k].int().tolist()
        for f, pp, m, cl, bd in c:
            tags = [t for t, v in (("fixed", f and not pp), ("preplaced", pp), ("mib", m),
                                   ("cluster", cl), ("boundary", bd)) if v]
            combo[" + ".join(tags) or "(none)"] += 1
        for g in sorted({r[3] for r in c if r[3]}):
            mem = [r for r in c if r[3] == g]
            n_clusters += 1
            sides = 0
            for r in mem:
                sides |= r[4]
            sides_needed["".join(n for b, n in ((L, "L"), (R, "R"), (T, "T"), (B, "B"))
                                 if sides & b) or "(none)"] += 1
            n_bnd_members[sum(1 for r in mem if r[4])] += 1
            n_shaped_members[sum(1 for r in mem if r[0] or r[1])] += 1
            corner += any(r[4] in (5, 6, 9, 10) for r in mem)
            shaped_with_bnd += any((r[0] or r[1]) and r[4] for r in mem)
            prep_and_bnd += any(r[1] for r in mem) and sides > 0

    out = ["## Constraint combinations\n",
           f"Per block ({sum(combo.values())} blocks; fixed = fixed-shape but not preplaced):\n",
           "| combination | blocks | per case |", "|---|---|---|"]
    out += [f"| {kk} | {v} | {v / len(ds):.2f} |" for kk, v in combo.most_common()]
    hist = lambda cnt: ", ".join(f"{a}: {b}" for a, b in sorted(cnt.items()))
    out += ["", f"Per cluster ({n_clusters} clusters):\n",
            "- union of boundary sides needed: " +
            ", ".join(f"{kk}: {v}" for kk, v in sides_needed.most_common()),
            f"- # boundary members per cluster: {hist(n_bnd_members)}",
            f"- # fixed/preplaced members per cluster: {hist(n_shaped_members)}",
            f"- clusters with a corner-coded member: {corner}",
            f"- clusters with a fixed/preplaced member that has a boundary code: {shaped_with_bnd}",
            f"- clusters with a preplaced member and any boundary member: {prep_and_bnd}", ""]
    return "\n".join(out)


def main():
    os.chdir(CONTEST)  # evaluator expects to run from here
    with contextlib.redirect_stdout(io.StringIO()):
        ds = FloorplanDatasetLiteTest(str(FLOORSET))
    evaluator = ev.ContestEvaluator(str(FLOORSET), verbose=False)
    rows = [analyze_case(i, ds[i], evaluator) for i in range(len(ds))]

    with open(OUT_DIR / "validation_stats.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        for r in rows:
            w.writerow({k: fmt(v, 6) for k, v in r.items()})
    md = summarize(rows) + "\n" + combination_section(ds)
    (OUT_DIR / "validation_stats.md").write_text(md + "\n")
    print(md)


if __name__ == "__main__":
    main()
