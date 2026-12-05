#!/usr/bin/env python3
"""Where does our quality gap come from? Top-24 (largest) validation cases.

Reads results/*_sweep_m<moves>_s*.json (see analysis/contest_comparison.py) and compares
each placement with the ground truth (GT):
  - quality split into the HPWL and area terms;
  - area: whitespace (bbox / block area), aspect ratio, and where the whitespace sits
    (inside the LB packing, inside the RT packing, or in the seam between them);
  - HPWL: b2b vs p2b, and the part explained by the layout simply being larger
    (b2b HPWL scales with the linear size: sqrt(area ratio)) vs the arrangement itself;
    plus how well the heaviest nets are kept short.

    .venv/bin/python analysis/quality_gap.py [--moves 400]
"""
import argparse
import glob
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from fpdev import load_cases  # noqa: E402


def nets(c):
    b2b = np.asarray(c["b2b"], float).reshape(-1, 3)
    b2b = b2b[(b2b[:, 0] >= 0) & (b2b[:, 1] >= 0)]
    p2b = np.asarray(c["p2b"], float).reshape(-1, 3)
    p2b = p2b[(p2b[:, 0] >= 0) & (p2b[:, 1] >= 0)]
    pins = np.asarray(c["pins"], float).reshape(-1, 2)
    return b2b, p2b, pins


def hpwl_parts(pos, b2b, p2b, pins):
    P = np.asarray(pos, float)
    cx, cy = P[:, 0] + P[:, 2] / 2, P[:, 1] + P[:, 3] / 2
    a, b, w = b2b[:, 0].astype(int), b2b[:, 1].astype(int), b2b[:, 2]
    d_b2b = np.abs(cx[a] - cx[b]) + np.abs(cy[a] - cy[b])
    pi, bi, pw = p2b[:, 0].astype(int), p2b[:, 1].astype(int), p2b[:, 2]
    d_p2b = np.abs(cx[bi] - pins[pi, 0]) + np.abs(cy[bi] - pins[pi, 1])
    return (w * d_b2b).sum(), (pw * d_p2b).sum(), d_b2b, w


def bbox(pos):
    P = np.asarray(pos, float)
    x0, y0 = P[:, 0].min(), P[:, 1].min()
    return x0, y0, P[:, 0].max() + 0, (P[:, 0] + P[:, 2]).max(), (P[:, 1] + P[:, 3]).max()


def whitespace_split(pos, tree_of, n=600):
    """Rasterize the bbox; classify empty cells per column as below the LB skyline,
    above the RT 'floor' (lowest RT bottom), or in the seam between them."""
    P = np.asarray(pos, float)
    X0, Y0 = P[:, 0].min(), P[:, 1].min()
    W, H = (P[:, 0] + P[:, 2]).max() - X0, (P[:, 1] + P[:, 3]).max() - Y0
    xs = X0 + (np.arange(n) + 0.5) * W / n
    ys = Y0 + (np.arange(n) + 0.5) * H / n
    filled = np.zeros((n, n), bool)  # [x, y]
    lb_top = np.full(n, Y0)
    rt_bot = np.full(n, Y0 + H)
    for (x, y, w, h), t in zip(P, tree_of):
        ix = (xs >= x) & (xs < x + w)
        iy = (ys >= y) & (ys < y + h)
        filled[np.ix_(ix, iy)] = True
        lb_side = t == 0 or (t != 1 and y + h / 2 < Y0 + H / 2)
        if lb_side:
            lb_top[ix] = np.maximum(lb_top[ix], y + h)
        else:
            rt_bot[ix] = np.minimum(rt_bot[ix], y)
    empty = ~filled
    Y = ys[None, :]
    below = Y < lb_top[:, None]
    above = Y >= rt_bot[:, None]
    tot = n * n
    lb_in = (empty & below & ~above).sum() / tot
    rt_in = (empty & above & ~below).sum() / tot
    seam = (empty & ~below & ~above).sum() / tot
    return lb_in, rt_in, seam


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--moves", type=int, default=400)
    args = ap.parse_args()
    files = sorted(glob.glob(str(ROOT / "results" / f"*_sweep_m{args.moves}_s*.json")))
    if not files:
        sys.exit("no sweep results; see analysis/contest_comparison.py")
    cases = load_cases()
    top = sorted(range(len(cases)), key=lambda i: -cases[i]["k"])[:24]
    rows = []
    for f in files:
        res = {r["test_id"]: r for r in json.load(open(f))["test_results"]}
        for i in top:
            c, r = cases[i], res[i]
            b2b, p2b, pins = nets(c)
            area_blocks = float(np.sum(np.asarray(c["area"], float)[: c["k"]]))
            ours, gt = r["positions"], c["gt"]
            hb_o, hp_o, d_o, w = hpwl_parts(ours, b2b, p2b, pins)
            hb_g, hp_g, d_g, _ = hpwl_parts(gt, b2b, p2b, pins)
            _, _, _, xo1, yo1 = bbox(ours)
            xo0, yo0 = np.min(np.asarray(ours)[:, :2], axis=0)
            gx0, gy0 = np.min(np.asarray(gt)[:, :2], axis=0)
            _, _, _, xg1, yg1 = bbox(gt)
            Ao, Ag = (xo1 - xo0) * (yo1 - yo0), (xg1 - gx0) * (yg1 - gy0)
            scale = math.sqrt(Ao / Ag)
            # heaviest 10% of b2b nets: length relative to sqrt(bbox area)
            heavy = w >= np.quantile(w, 0.9)
            lb_in, rt_in, seam = whitespace_split(ours, r["tree_of"])
            rows.append(dict(
                id=i, k=c["k"], hpwl_gap=r["hpwl_gap"], area_gap=r["area_gap"],
                ws_ours=Ao / area_blocks - 1, ws_gt=Ag / area_blocks - 1,
                ar_ours=(xo1 - xo0) / (yo1 - yo0), ar_gt=(xg1 - gx0) / (yg1 - gy0),
                b2b_share=hb_g / (hb_g + hp_g),
                b2b_gap=hb_o / hb_g - 1, p2b_gap=hp_o / hp_g - 1,
                size_part=scale - 1,  # b2b gap explained by uniform scaling of GT
                arrange_gap=hb_o / (hb_g * scale) - 1,  # b2b gap at equal bbox area
                heavy_o=(w[heavy] * d_o[heavy]).sum() / math.sqrt(Ao),
                heavy_g=(w[heavy] * d_g[heavy]).sum() / math.sqrt(Ag),
                light_o=(w[~heavy] * d_o[~heavy]).sum() / math.sqrt(Ao),
                light_g=(w[~heavy] * d_g[~heavy]).sum() / math.sqrt(Ag),
                lb_in=lb_in, rt_in=rt_in, seam=seam,
            ))
    m = lambda k: float(np.mean([x[k] for x in rows]))  # noqa: E731
    print(f"top-24, {args.moves} moves/block, {len(files)} seed(s), {len(rows)} case-runs\n")
    print("## Quality split")
    print(f"quality - 1 = 0.5*HPWL gap + 0.5*area gap = {0.5 * m('hpwl_gap'):.3f} + {0.5 * m('area_gap'):.3f}")
    print("\n## Area")
    print(f"whitespace (bbox / block area - 1): ours {m('ws_ours'):.3f}  GT {m('ws_gt'):.3f}")
    print(f"aspect W/H: ours {m('ar_ours'):.2f}  GT {m('ar_gt'):.2f}  (mean |log ratio| {np.mean([abs(math.log(x['ar_ours'] / x['ar_gt'])) for x in rows]):.2f})")
    print(f"whitespace by location (fraction of our bbox): inside LB {m('lb_in'):.3f}, inside RT {m('rt_in'):.3f}, seam {m('seam'):.3f}")
    print("\n## HPWL")
    print(f"b2b share of GT HPWL: {m('b2b_share'):.3f}")
    print(f"b2b gap {m('b2b_gap'):.3f}  p2b gap {m('p2b_gap'):.3f}")
    print(f"b2b gap from size alone (sqrt area ratio - 1): {m('size_part'):.3f}")
    print(f"b2b gap at equal bbox area (arrangement): {m('arrange_gap'):.3f}")
    print(f"heaviest 10% nets, weighted length / sqrt(bbox area): ours {m('heavy_o'):.1f}  GT {m('heavy_g'):.1f}  (x{m('heavy_o') / m('heavy_g'):.2f})")
    print(f"other 90% nets,    weighted length / sqrt(bbox area): ours {m('light_o'):.1f}  GT {m('light_g'):.1f}  (x{m('light_o') / m('light_g'):.2f})")
    print("\n## Per case (seed mean)")
    print("| case | k | HPWL gap | area gap | ws ours | ws GT | W/H ours | W/H GT | arrange gap | seam |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    for i in top:
        xs = [x for x in rows if x["id"] == i]
        g = lambda k: float(np.mean([x[k] for x in xs]))  # noqa: E731
        print(f"| {i} | {xs[0]['k']} | {g('hpwl_gap'):.2f} | {g('area_gap'):.2f} | {g('ws_ours'):.2f} | {g('ws_gt'):.2f} | "
              f"{g('ar_ours'):.2f} | {g('ar_gt'):.2f} | {g('arrange_gap'):.2f} | {g('seam'):.2f} |")


if __name__ == "__main__":
    main()
