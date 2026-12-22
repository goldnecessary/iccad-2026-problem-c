#!/usr/bin/env python3
"""Plot T2/T4 flag effectiveness vs the FloorSet reference layout.

For each case, runs three configs with the same seed / moves_per_block:
  base          — lp_compact / net_aware OFF
  lp            — coordinate-descent LP compaction only
  both          — coordinate-descent LP compaction + net-aware moves

Writes one multi-panel PNG per case under plots/:
  plots/case{N}_compare.png   panels [reference | base | lp | both]

Also writes pairwise PNGs (same shared scale) if --pairwise is set:
  plots/case{N}_base_vs_ref.png, case{N}_lp_vs_ref.png, case{N}_both_vs_ref.png

Examples:
    python scripts/plot_compare_flags.py --cases 0,90,99 --moves-per-block 200
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import matplotlib

matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from fpdev import load_cases, mo, official, problem_of  # noqa: E402

Rect = Tuple[float, float, float, float]

CONFIGS = (
    ("base", dict(lp_compact=False, lp_exact=False)),
    ("lp", dict(lp_compact=True, lp_exact=False)),
    ("both", dict(lp_compact=True, lp_exact=False, net_aware_moves=True)),
)


def parse_cases(spec: str) -> List[int]:
    ids: List[int] = []
    for part in spec.split(","):
        a, _, b = part.partition("-")
        ids.extend(range(int(a), int(b) + 1) if b else [int(a)])
    return ids


def as_rects(raw) -> List[Rect]:
    return [tuple(float(v) for v in row[:4]) for row in raw]


def constraint_row(cons, index: int) -> Tuple[bool, int]:
    if cons is None or index >= len(cons):
        return False, 0
    row = cons[index]
    preplaced = bool(len(row) > 1 and float(row[1]) != 0.0)
    boundary = int(row[4]) if len(row) > 4 else 0
    return preplaced, boundary


def boundary_tag(code: int) -> str:
    letters = []
    if code & 4:
        letters.append("T")
    if code & 8:
        letters.append("B")
    if code & 1:
        letters.append("L")
    if code & 2:
        letters.append("R")
    return "".join(letters)


def extents(groups: Sequence[Sequence[Rect]]) -> Tuple[float, float, float, float]:
    xs, ys = [], []
    for positions in groups:
        for x, y, w, h in positions:
            xs.extend((x, x + w))
            ys.extend((y, y + h))
    if not xs:
        return 0.0, 0.0, 1.0, 1.0
    x0, x1 = min(xs), max(xs)
    y0, y1 = min(ys), max(ys)
    pad = 0.04 * max(x1 - x0, y1 - y0, 1.0)
    return x0 - pad, y0 - pad, x1 + pad, y1 + pad


def metrics_dict(m) -> dict:
    return dict(
        cost=float(m.cost),
        hpwl_gap=float(m.hpwl_gap),
        area_gap=float(m.area_gap),
        violations_relative=float(m.violations_relative),
        is_feasible=bool(m.is_feasible),
        bbox_area=float(m.bbox_area),
    )


def panel_title(name: str, test_id: int, n: int, metrics: Optional[dict]) -> str:
    head = f"{name}   case {test_id}   ({n} blocks)"
    if not metrics:
        return head
    parts = []
    if metrics.get("cost") is not None:
        parts.append(f"cost={float(metrics['cost']):.3f}")
    if metrics.get("hpwl_gap") is not None:
        parts.append(f"hpwl_gap={float(metrics['hpwl_gap']):.3f}")
    if metrics.get("area_gap") is not None:
        parts.append(f"area_gap={float(metrics['area_gap']):.3f}")
    if metrics.get("violations_relative") is not None:
        parts.append(f"V_rel={float(metrics['violations_relative']):.3f}")
    if metrics.get("is_feasible") is False:
        parts.append("infeasible")
    return head + ("\n" + "   ".join(parts) if parts else "")


def draw_layout(
    ax,
    positions: Sequence[Rect],
    colors,
    cons,
    title: str,
    limits: Tuple[float, float, float, float],
    detail: bool,
) -> None:
    n = len(positions)
    fontsize = 8 if n <= 30 else 6.5 if n <= 60 else 5.0
    for i, (x, y, w, h) in enumerate(positions):
        preplaced, code = constraint_row(cons, i)
        edge, lw, hatch = "black", 0.6, None
        if code:
            edge, lw = "#9b1d3a", 1.5
        if preplaced:
            hatch = "////"
            lw = max(lw, 1.3)
            if not code:
                edge = "#1a1a1a"
        ax.add_patch(
            mpatches.Rectangle(
                (x, y), w, h,
                facecolor=colors[i % len(colors)],
                edgecolor=edge, linewidth=lw, hatch=hatch,
                alpha=0.88, joinstyle="miter",
            )
        )
        label = str(i)
        if detail and code:
            label = f"{i}\n{boundary_tag(code)}"
        elif detail and preplaced:
            label = f"{i}\nP"
        ax.text(
            x + w / 2, y + h / 2, label,
            ha="center", va="center", fontsize=fontsize, color="black",
            clip_on=True,
            path_effects=[pe.withStroke(linewidth=1.6, foreground="white")],
            zorder=3,
        )

    if positions:
        x0 = min(p[0] for p in positions)
        y0 = min(p[1] for p in positions)
        x1 = max(p[0] + p[2] for p in positions)
        y1 = max(p[1] + p[3] for p in positions)
        ax.add_patch(
            mpatches.Rectangle(
                (x0, y0), x1 - x0, y1 - y0, fill=False,
                edgecolor="#333333", linestyle=(0, (4, 2)), linewidth=0.9, zorder=2,
            )
        )

    ax.set_xlim(limits[0], limits[2])
    ax.set_ylim(limits[1], limits[3])
    ax.set_aspect("equal", adjustable="box")
    ax.set_title(title, fontsize=10)
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.tick_params(labelsize=7)


def figure_legend(fig) -> None:
    handles = [
        mpatches.Patch(facecolor="0.75", edgecolor="black", label="color = block index"),
        mpatches.Patch(facecolor="0.75", edgecolor="#1a1a1a", hatch="////", label="preplaced"),
        mpatches.Patch(facecolor="0.75", edgecolor="#9b1d3a", linewidth=1.5, label="boundary"),
        mpatches.Patch(
            facecolor="none", edgecolor="#333333", linestyle=(0, (4, 2)), label="placement bbox"
        ),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=9)


def save_panels(
    out_path: Path,
    test_id: int,
    panels: Sequence[Tuple[str, Sequence[Rect], Optional[dict]]],
    cons,
    dpi: int,
) -> None:
    n = max(len(p) for _, p, _ in panels)
    colors = plt.cm.hsv(np.linspace(0, 1, max(n, 1), endpoint=False))
    limits = extents([p for _, p, _ in panels])
    detail = n <= 40
    ncols = len(panels)
    fig_w = 6.2 * ncols if n <= 40 else (5.5 if n <= 80 else 5.0) * ncols
    fig_h = 7.2 if n <= 40 else (8.5 if n <= 80 else 10.0)
    fig, axes = plt.subplots(1, ncols, figsize=(fig_w, fig_h), squeeze=False)
    for ax, (name, pos, metrics) in zip(axes[0], panels):
        draw_layout(
            ax, pos, colors, cons,
            panel_title(name, test_id, len(pos), metrics),
            limits, detail,
        )
    figure_legend(fig)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=dpi)
    plt.close(fig)


def solve_config(c, shared: dict, extra: dict) -> Tuple[List[Rect], dict, float]:
    opts = {**shared, **extra}
    opt = mo.MyOptimizer(**opts)
    t0 = time.perf_counter()
    det = mo.fpcore.solve_detailed(problem_of(c), opt.options)
    rt = time.perf_counter() - t0
    pos = as_rects(det["positions"])
    m = official(c, pos)
    return pos, metrics_dict(m), rt


def takeaway(tag: str, base: dict, other: dict) -> str:
    da = float(other["area_gap"]) - float(base["area_gap"])
    dh = float(other["hpwl_gap"]) - float(base["hpwl_gap"])
    dc = float(other["cost"]) - float(base["cost"])
    bits = []
    if abs(da) < 1e-4:
        bits.append("area unchanged")
    elif da < 0:
        bits.append(f"area_gap {da:+.3f} (tighter bbox)")
    else:
        bits.append(f"area_gap {da:+.3f} (looser)")
    if abs(dh) < 1e-4:
        bits.append("hpwl unchanged")
    elif dh < 0:
        bits.append(f"hpwl_gap {dh:+.3f} (nets pulled)")
    else:
        bits.append(f"hpwl_gap {dh:+.3f} (worse wires)")
    bits.append(f"cost {dc:+.3f}")
    return f"{tag} vs base: " + "; ".join(bits)


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cases", default="0,90,99", help="comma / ranges, e.g. 0,90,99")
    ap.add_argument("--moves-per-block", type=float, default=200.0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--net-aware-prob", type=float, default=0.35)
    ap.add_argument("--output-dir", default=str(ROOT / "plots"))
    ap.add_argument("--dpi", type=int, default=140)
    ap.add_argument(
        "--pairwise",
        action="store_true",
        help="also write base_vs_ref / lp_vs_ref / both_vs_ref PNGs",
    )
    args = ap.parse_args(argv)

    out_dir = Path(args.output_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    print("Loading validation cases…")
    cases = load_cases()
    ids = parse_cases(args.cases)
    shared = dict(
        verbose=False,
        seed=args.seed,
        moves_per_block=args.moves_per_block,
        net_aware_prob=args.net_aware_prob,
    )

    for test_id in ids:
        if test_id < 0 or test_id >= len(cases):
            raise SystemExit(f"test-id {test_id} outside 0..{len(cases) - 1}")
        c = cases[test_id]
        cons = c["cons"][: c["k"]].numpy() if hasattr(c["cons"], "numpy") else np.asarray(c["cons"])[: c["k"]]
        ref = as_rects(c["gt"])
        ref_m = metrics_dict(official(c, ref))

        print(f"\n=== case {test_id} (k={c['k']}) @ {args.moves_per_block:g} moves/block, seed={args.seed} ===")
        solved: Dict[str, Tuple[List[Rect], dict]] = {}
        for name, extra in CONFIGS:
            pos, metrics, rt = solve_config(c, shared, extra)
            solved[name] = (pos, metrics)
            print(
                f"  {name:4s}  cost={metrics['cost']:.3f}  hpwl_gap={metrics['hpwl_gap']:.3f}  "
                f"area_gap={metrics['area_gap']:.3f}  V_rel={metrics['violations_relative']:.3f}  "
                f"({rt:.2f}s)"
            )

        panels = [
            ("reference", ref, ref_m),
            ("base", *solved["base"]),
            ("lp (--lp-compact)", *solved["lp"]),
            ("both (--lp-compact --net-aware)", *solved["both"]),
        ]
        compare_path = out_dir / f"case{test_id}_compare.png"
        save_panels(compare_path, test_id, panels, cons, args.dpi)
        print(f"  wrote {compare_path}")

        if args.pairwise:
            for name, _extra in CONFIGS:
                pair_path = out_dir / f"case{test_id}_{name}_vs_ref.png"
                save_panels(
                    pair_path, test_id,
                    [("reference", ref, ref_m), (name, *solved[name])],
                    cons, args.dpi,
                )
                print(f"  wrote {pair_path}")

        print("  " + takeaway("lp", solved["base"][1], solved["lp"][1]))
        print("  " + takeaway("both", solved["base"][1], solved["both"][1]))


if __name__ == "__main__":
    main()
