#!/usr/bin/env python3
"""Figures of the final evaluation (analysis/data/final_eval, see analysis/FINAL_EVAL.md)
and of the representation ablation (analysis/data/ablation, see analysis/ABLATION.md).

    .venv/bin/python analysis/plot_final_eval.py      # -> analysis/figures/final_*.png, ablation.png

Scores use the same aggregation as scripts/final_eval.py (official per-case cost, contest
weights exp(n/12)), so every number here matches the report.
"""
import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from final_eval import OUT as DATA, mean_se, summarize  # noqa: E402

FIG = ROOT / "analysis" / "figures"
SCALE = 1.0  # figure size multiplier (fonts unchanged); the slides use smaller, denser copies
SEEDS = range(8)
# Adopted chain (top to bottom), then the variants that were evaluated but not adopted.
MAIN = [("M5", "M5: trees + constraints"), ("M6", "M6: + GP seed"), ("M7a", "M7a: + compaction"),
        ("LP", "+ LP (coordinate descent)"), ("LPX", "Final: + exact LP (HiGHS)")]
OTHER = [("NET", "M7a + net-aware moves"), ("BOTH", "LP + net-aware moves")]
ABL_DATA = ROOT / "analysis" / "data" / "ablation"  # scripts/ablation.py (another machine)
ABLATION = [("FINAL", "Final solver"), ("NO_ISL", "No islands"), ("NO_BND", "No boundary chains"),
            ("ONE_TREE", "One tree (no RT tree)"), ("PLAIN", "Plain B*-tree")]

BLUE, ORANGE, GRAY = "#257de0", "#f47230", "#9a9a9a"
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.size": 11, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK, "axes.titleweight": "bold",
                     "axes.titlesize": 12, "axes.titlelocation": "left"})


def load(name, data=DATA):
    return {s: json.loads((data / f"{name}_s{s}.json").read_text()) for s in SEEDS}


def style(ax, grid_axis="x"):
    ax.grid(axis=grid_axis, color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def save(fig, name, out=None):
    path = (out or FIG) / name
    fig.savefig(path, dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("wrote", path)


def fig_scores(runs):
    """Score (8 seeds + mean ± s.e.) and serial runtime per configuration, all 100 cases."""
    rows = MAIN + OTHER
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.6), sharey=True,
                                 gridspec_kw=dict(width_ratios=[2.2, 1], wspace=0.08))
    for y, (name, label) in enumerate(rows):
        adopted = name in dict(MAIN)
        color = ORANGE if name == "LPX" else BLUE if adopted else GRAY
        scores = [summarize(r)["score"] for r in runs[name].values()]
        m, se = mean_se(scores)
        a1.scatter(scores, [y] * len(scores), s=18, color=color, alpha=0.35, lw=0, zorder=1)
        a1.plot([m - se, m + se], [y, y], color=color, lw=2.5, solid_capstyle="round", zorder=5)
        a1.plot(m, y, "o", ms=9, color=color, mec="white", mew=1.5, zorder=6)
        a1.text(m, y - 0.32, f"{m:.3f}", ha="center", va="center", fontsize=10, color=INK)
        t = sum(r["t"] for r in json.loads((DATA / f"{name}_serial.json").read_text()))
        a2.barh(y, t, height=0.55, color=color, alpha=0.9 if adopted else 0.7)
        a2.text(t + 0.6, y, f"{t:.1f} s", va="center", fontsize=10, color=INK)
    a1.set_yticks(range(len(rows)), [lbl for _, lbl in rows])
    a1.invert_yaxis()
    a1.axhline(len(MAIN) - 0.5, color=GRID, lw=1.2)
    a1.text(1.0, len(MAIN) - 0.42, "evaluated, not adopted", transform=a1.get_yaxis_transform(),
            ha="right", va="top", fontsize=9, color=INK2)
    a1.set_xlabel("score, all 100 cases (lower is better)")
    a1.set_title("Score: dots = 8 seeds, marker = mean ± s.e.")
    a2.set_xlabel("serial runtime, 100 cases (s)")
    a2.set_title("Runtime (seed 0)")
    a2.set_xlim(0, 56)
    style(a1), style(a2)
    a2.axhline(len(MAIN) - 0.5, color=GRID, lw=1.2)
    save(fig, "final_scores.png")


def fig_breakdown(runs):
    """Where the remaining cost comes from, per adopted configuration (seed means)."""
    names = [n for n, _ in MAIN]
    labels = [lbl for _, lbl in MAIN]
    parts = [("HPWL gap", lambda s: s["h"]), ("area gap", lambda s: s["a"]),
             ("violations (factor − 1)", lambda s: s["viol"] - 1)]
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.4), sharey=True, gridspec_kw=dict(wspace=0.12))
    for ax, (title, f) in zip(axes, parts):
        vals = []
        for n in names:
            sums = [summarize(r) for r in runs[n].values()]
            vals.append(sum(f(s) for s in sums) / len(sums))
        colors = [ORANGE if n == "LPX" else BLUE for n in names]
        ax.barh(range(len(names)), vals, height=0.55, color=colors)
        for y, v in enumerate(vals):
            ax.text(v + 0.012, y, f"{v:.3f}", va="center", fontsize=10, color=INK)
        ax.set_title(title)
        ax.set_xlim(0, 0.7)
        style(ax)
    axes[0].set_yticks(range(len(names)), labels)
    axes[0].invert_yaxis()
    fig.suptitle("All 100 cases, weighted like the score, mean of 8 seeds. "
                 "Quality = 1 + ½ (HPWL gap + area gap)", x=0.01, ha="left", fontsize=10, color=INK2, y=1.02)
    save(fig, "final_breakdown.png")


def fig_by_size(runs, out=None):
    """Per-case cost (mean over seeds) vs number of blocks: M5 and the final solver."""
    fig, ax = plt.subplots(figsize=(9 * SCALE, 4.4 * SCALE))
    ax.axvspan(96.5, 121, color="#f2f2f2", zorder=0)
    ax.text(108.75, 2.95, "24 largest cases\n86% of the score", ha="center", va="top", fontsize=10, color=INK2)
    for name, label, color, marker in (("M5", "M5 (random start, no compaction)", BLUE, "o"),
                                       ("LPX", "Final", ORANGE, "o")):
        per = runs[name]
        n_cases = len(per[0])
        k = [per[0][i]["n"] for i in range(n_cases)]
        c = [sum(per[s][i]["cost"] for s in per) / len(per) for i in range(n_cases)]
        ax.scatter(k, c, s=36, color=color, edgecolor="white", lw=1.2, label=label, zorder=3)
    ax.axhline(1.0, color=INK2, lw=1, ls="--")
    ax.text(95, 1.01, "reference layout = 1.0", ha="right", va="bottom", fontsize=9, color=INK2)
    ax.set_xlim(19, 121)
    ax.set_ylim(0.9, 3.0)
    ax.set_xlabel("blocks in the case")
    ax.set_ylabel("cost (mean of 8 seeds)")
    ax.set_title("Per-case cost by case size")
    ax.legend(frameon=False, loc="upper left")
    style(ax, "y")
    save(fig, "final_by_size.png", out)


def fig_lp_paired(runs, out=None):
    """24 largest cases, per seed: M7a -> LP (coordinate descent) -> LPX (exact)."""
    steps = [("M7a", "M7a"), ("LP", "+ LP\n(coord. descent)"), ("LPX", "+ exact LP\n(final)")]
    big = lambda rows: [r for r in rows if r["n"] >= 97]  # noqa: E731
    fig, ax = plt.subplots(figsize=(6.2 * SCALE, 4.4 * SCALE))
    means = []
    for x, (n, _) in enumerate(steps):
        means.append(sum(summarize(big(runs[n][s]))["score"] for s in SEEDS) / len(SEEDS))
    for s in SEEDS:
        ys = [summarize(big(runs[n][s]))["score"] for n, _ in steps]
        ax.plot(range(3), ys, color=GRAY, lw=1, alpha=0.7, marker="o", ms=4, zorder=2)
    ax.plot(range(3), means, color=ORANGE, lw=2.5, marker="o", ms=9, mec="white", mew=1.5, zorder=3)
    for x, m in enumerate(means):
        ax.text(x, m + 0.004, f"{m:.4f}", ha="center", va="bottom", fontsize=10, color=INK, weight="bold")
    ax.set_xticks(range(3), [lbl for _, lbl in steps])
    ax.set_xlim(-0.3, 2.3)
    ax.set_ylabel("score, 24 largest cases")
    ax.set_title("LP compaction, paired by seed (gray = one seed)")
    style(ax, "y")
    save(fig, "final_lp_paired.png", out)


def fig_ablation(out=None):
    """Representation ablation: score, quality and violation factor per configuration, 100 cases."""
    fig, axes = plt.subplots(1, 3, figsize=(11 * SCALE, 3.6 * SCALE), sharey=True,
                             gridspec_kw=dict(width_ratios=[2, 1, 1], wspace=0.1))
    panels = [("score", "Score (lower is better)", "{:.2f}"),
              ("quality", "Quality (HPWL + area)", "{:.2f}"),
              ("viol", "Violation factor", "×{:.2f}")]
    for y, (name, label) in enumerate(ABLATION):
        sums = [summarize(r) for r in load(name, ABL_DATA).values()]
        color = ORANGE if name == "FINAL" else BLUE
        for ax, (key, _, fmt) in zip(axes, panels):
            vals = [x[key] for x in sums]
            m, se = mean_se(vals)
            ax.scatter(vals, [y] * len(vals), s=16, color=color, alpha=0.35, lw=0, zorder=1)
            ax.plot(m, y, "o", ms=8, color=color, mec="white", mew=1.5, zorder=6)
            ax.text(m, y - 0.34, fmt.format(m), ha="center", va="center", fontsize=9.5, color=INK)
    for ax, (_, title, _) in zip(axes, panels):
        style(ax)
        ax.set_title(title, fontsize=11)
        ax.set_ylim(len(ABLATION) - 0.5, -0.8)
    axes[0].set_yticks(range(len(ABLATION)), [lbl for _, lbl in ABLATION])
    axes[0].set_xlim(1.0, 3.9)
    axes[1].set_xlim(1.1, 1.45)
    axes[2].set_xlim(0.85, 3.1)
    fig.text(0.5, -0.04, "All 100 cases; dots = 8 seeds, marker = mean. Each row removes parts of "
             "the representation from the final solver; removed parts become penalties.",
             ha="center", fontsize=9, color=INK2)
    save(fig, "ablation.png", out)


def main():
    FIG.mkdir(exist_ok=True)
    runs = {n: load(n) for n, _ in MAIN + OTHER}
    fig_scores(runs)
    fig_breakdown(runs)
    fig_by_size(runs)
    fig_lp_paired(runs)
    fig_ablation()


if __name__ == "__main__":
    main()
