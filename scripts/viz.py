#!/usr/bin/env python3
"""Visualize floorplans with their constraint problems marked.

One case (large, labeled):
    .venv/bin/python scripts/viz.py 93                       # from results/latest_results.json
    .venv/bin/python scripts/viz.py 93 --gt                  # + ground truth side by side
    .venv/bin/python scripts/viz.py 93 --nets 40             # + the 40 heaviest b2b nets
    .venv/bin/python scripts/viz.py 93 --results results/<file>.json
    .venv/bin/python scripts/viz.py 93 --run --mode overlap --moves-per-block 1600

Many cases (contact sheet, sorted by cost, worst first):
    .venv/bin/python scripts/viz.py 76-99
    .venv/bin/python scripts/viz.py 0-99 --cols 10

Legend
  fill        LB tree (blue) / RT tree (orange) / corner-pinned TL/BR (lilac) / anchored
              island member (green) /
              preplaced (gray) / unknown (light blue)
  hatching    fixed-shape block
  edge color  cluster (one color per cluster id); thin black = no cluster
  side bars   required boundary side: green = touches the bbox edge, RED = violated
  label       block index; "M" = MIB member, "*" = member of a disconnected cluster
Images go to analysis/figures/ unless --out is given.
"""
import argparse
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from fpdev import fpcore, load_cases, official, problem_of  # noqa: E402

FILL = {0: "#8fb3de", 1: "#f2b48a", 2: "#c9a7e0", 3: "#a8d5a2", -1: "#9a9a9a", None: "#c9dcef"}
# No reds / greens here: those are reserved for the boundary bars.
CLUSTER_COLORS = ["#7b3294", "#8c510a", "#2166ac", "#c51b7d", "#01665e", "#b8860b",
                  "#542788", "#4d4d4d"]
EPS = 1e-6


def parse_ids(spec):
    ids = []
    for part in spec.split(","):
        a, _, b = part.partition("-")
        ids.extend(range(int(a), int(b) + 1) if b else [int(a)])
    return ids


def load_results(path):
    data = json.loads(Path(path).read_text())
    return {t["test_id"]: t for t in data["test_results"]}, data.get("submission_name", path)


def solve_now(c, args):
    opt = fpcore.SolveOptions()
    opt.seed, opt.moves_per_block = args.seed, args.moves_per_block
    opt.mode = getattr(fpcore.PackMode, args.mode.upper())
    r = fpcore.solve_detailed(problem_of(c), opt)
    return np.array(r["positions"]), list(r["tree_of"])


def cluster_components(c, pos):
    """Cluster ids whose members are not one connected component (official rule)."""
    k = c["k"]
    cl = c["cons"][:k, 3].numpy().astype(int)
    bad = set()
    for g in set(cl[cl > 0]):
        mem = np.where(cl == g)[0]
        if fpcore.group_components(np.ascontiguousarray(pos[mem], float)) > 1:
            bad.add(g)
    return bad


def draw(ax, c, pos, tree_of, title, labels=True, nets=0, side_bars=True, cluster_lw=2.0):
    k = c["k"]
    cons = c["cons"][:k].numpy().astype(int)
    pos = np.asarray(pos, float)
    x0, y0 = pos[:, 0].min(), pos[:, 1].min()
    x1, y1 = (pos[:, 0] + pos[:, 2]).max(), (pos[:, 1] + pos[:, 3]).max()
    W, H = x1 - x0, y1 - y0
    bar = 0.012 * max(W, H)
    broken = cluster_components(c, pos)

    for j, (x, y, w, h) in enumerate(pos):
        fixed, prep, mib, cl, code = cons[j]
        t = -1 if prep else (tree_of[j] if tree_of is not None and j < len(tree_of) else None)
        edge = CLUSTER_COLORS[(cl - 1) % len(CLUSTER_COLORS)] if cl else "black"
        ax.add_patch(Rectangle((x, y), w, h, facecolor=FILL.get(t, FILL[None]),
                               edgecolor=edge, lw=cluster_lw if cl else 0.4,
                               hatch="///" if fixed and not prep else None, zorder=1))
        if side_bars and code:
            ok_side = {1: abs(x - x0) < EPS, 2: abs(x + w - x1) < EPS,
                       4: abs(y + h - y1) < EPS, 8: abs(y - y0) < EPS}
            for bit, (rx, ry, rw, rh) in {1: (x, y, bar, h), 2: (x + w - bar, y, bar, h),
                                          4: (x, y + h - bar, w, bar), 8: (x, y, w, bar)}.items():
                if code & bit:
                    ax.add_patch(Rectangle((rx, ry), rw, rh, lw=0, zorder=3,
                                           facecolor="#1a9850" if ok_side[bit] else "#e31a1c"))
        if labels:
            tag = str(j) + ("M" if mib else "") + ("*" if cl in broken else "")
            fs = max(4.0, min(8.0, 0.35 * min(w, h) / max(W, H) * 100))
            ax.text(x + w / 2, y + h / 2, tag, ha="center", va="center", fontsize=fs, zorder=4,
                    color="#b00000" if cl in broken else "black")

    if nets:
        b2b = c["b2b"].numpy()
        b2b = b2b[(b2b[:, 0] >= 0) & (b2b[:, 1] >= 0)]
        top = b2b[np.argsort(-b2b[:, 2])[:nets]]
        wmax = top[:, 2].max() if len(top) else 1
        cx, cy = pos[:, 0] + pos[:, 2] / 2, pos[:, 1] + pos[:, 3] / 2
        for i, j, wt in top:
            i, j = int(i), int(j)
            ax.plot([cx[i], cx[j]], [cy[i], cy[j]], color="#6a3d9a", alpha=0.25 + 0.6 * wt / wmax,
                    lw=0.5 + 2 * wt / wmax, zorder=2)

    ax.set_xlim(x0 - 0.02 * W, x1 + 0.02 * W)
    ax.set_ylim(y0 - 0.02 * H, y1 + 0.02 * H)
    ax.set_aspect("equal")
    ax.set_title(title, fontsize=8)
    ax.tick_params(labelsize=6)


def metrics_title(c, pos, label, short=False):
    m = official(c, pos)
    ws = 1 - sum(p[2] * p[3] for p in pos) / m.bbox_area
    if short:
        return (f"{label}  cost {m.cost:.2f}{'' if m.is_feasible else ' INFEASIBLE'}\n"
                f"area {m.area_gap:+.3f}  HPWL {m.hpwl_gap:+.2f}  ws {ws:.0%}\n"
                f"viol B{m.boundary_violations} G{m.grouping_violations} M{m.mib_violations}"), m.cost
    return (f"{label}\ncost {m.cost:.3f} | area gap {m.area_gap:+.3f} | HPWL gap {m.hpwl_gap:+.3f} | "
            f"whitespace {ws:.1%}\nV_rel {m.violations_relative:.3f}: boundary {m.boundary_violations}, "
            f"grouping {m.grouping_violations}, MIB {m.mib_violations}"
            + ("" if m.is_feasible else "  ** INFEASIBLE **")), m.cost


def legend(fig):
    handles = [Patch(facecolor=FILL[0], label="LB tree"), Patch(facecolor=FILL[1], label="RT tree"),
               Patch(facecolor=FILL[2], label="corner-pinned"),
               Patch(facecolor=FILL[3], label="anchored island"),
               Patch(facecolor=FILL[-1], label="preplaced"),
               Patch(facecolor="white", edgecolor="black", hatch="///", label="fixed shape"),
               Patch(facecolor="#1a9850", label="boundary OK"),
               Patch(facecolor="#e31a1c", label="boundary violated"),
               Line2D([], [], color=CLUSTER_COLORS[0], lw=2, label="cluster edge (color = id)"),
               Line2D([], [], color="#b00000", marker="$*$", lw=0, label="* = cluster split")]
    fig.legend(handles=handles, loc="lower center", ncol=8, fontsize=7, frameon=False)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("cases", help="case id, or a list/range for a contact sheet (e.g. 93, 76-99)")
    ap.add_argument("--results", default=str(ROOT / "results" / "latest_results.json"))
    ap.add_argument("--run", action="store_true", help="solve now instead of reading --results")
    ap.add_argument("--mode", default="overlap", choices=["lb_only", "overlap", "sequential"])
    ap.add_argument("--moves-per-block", type=float, default=1600)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--gt", action="store_true", help="also show the ground truth")
    ap.add_argument("--nets", type=int, default=0, help="draw the N heaviest b2b nets")
    ap.add_argument("--no-labels", action="store_true")
    ap.add_argument("--cols", type=int, default=6, help="contact-sheet columns")
    ap.add_argument("--out", default="")
    args = ap.parse_args()
    # load_cases() chdirs into the evaluator folder, so resolve user paths first.
    args.out = str(Path(args.out).resolve()) if args.out else ""
    args.results = str(Path(args.results).resolve())

    cases = load_cases()
    ids = parse_ids(args.cases)
    results, source = ({}, "solved now") if args.run else load_results(args.results)

    def get(i):
        if args.run:
            return solve_now(cases[i], args)
        if i not in results:
            sys.exit(f"case {i} not in {args.results}; use --run or another --results file")
        r = results[i]
        return np.array(r["positions"]), r.get("tree_of")

    out_dir = ROOT / "analysis" / "figures"
    out_dir.mkdir(parents=True, exist_ok=True)

    if len(ids) == 1:
        i = ids[0]
        c = cases[i]
        pos, tree_of = get(i)
        panels = []
        if args.gt:
            panels.append((np.array(c["gt"]), None, metrics_title(c, c["gt"], "ground truth")[0]))
        panels.append((pos, tree_of, metrics_title(c, pos, f"ours ({source})")[0]))
        fig, axes = plt.subplots(1, len(panels), figsize=(8 * len(panels), 9), squeeze=False)
        for ax, (p, t, title) in zip(axes[0], panels):
            draw(ax, c, p, t, title, labels=not args.no_labels, nets=args.nets)
        fig.suptitle(f"case {i} (k = {c['k']})", fontsize=11)
        legend(fig)
        out = args.out or out_dir / f"case{i}{'_gt' if args.gt else ''}.png"
        fig.savefig(out, dpi=130, bbox_inches="tight")
    else:
        items = []
        for i in ids:
            pos, tree_of = get(i)
            title, cost = metrics_title(cases[i], pos, f"#{i} k={cases[i]['k']}", short=True)
            items.append((cost, i, pos, tree_of, title))
        items.sort(key=lambda t: -t[0])  # worst first
        cols = min(args.cols, len(items))
        rows = (len(items) + cols - 1) // cols
        fig, axes = plt.subplots(rows, cols, figsize=(4.2 * cols, 5 * rows), squeeze=False)
        for ax in axes.flat:
            ax.axis("off")
        for ax, (_, i, pos, tree_of, title) in zip(axes.flat, items):
            ax.axis("on")
            draw(ax, cases[i], pos, tree_of, title, labels=False, nets=args.nets, cluster_lw=1.2)
        fig.suptitle(f"{source}: cases {args.cases}, sorted by cost (worst first)", fontsize=12)
        legend(fig)
        out = args.out or out_dir / f"sheet_{args.cases.replace(',', '_')}.png"
        fig.savefig(out, dpi=90, bbox_inches="tight")
    print(out)


if __name__ == "__main__":
    main()
