#!/usr/bin/env python3
"""Compare our validation results with the official ICCAD 2026 Problem C final results.

Inputs: results/*_sweep_m<moves>_s<seed>.json, produced by
    for m in 100 200 400 800 1600 3200; do for s in 0 1; do
      .venv/bin/python scripts/run_parallel.py --label sweep_m${m}_s${s} --moves-per-block $m --seed $s --threads 100
    done; done
Outputs: printed tables (copied into analysis/CONTEST_COMPARISON.md) and
analysis/figures/contest_budget_sweep.png.

Official numbers (organizers' award slides, hidden 100-case test set; scores only):
1st 0.7495 (28.20 s total runtime), 2nd 0.7530 (25.17 s), 3rd 0.7573 (31.07 s).
"""
import glob
import json
import math
import re
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
WINNERS = [("1st", 0.7495, 28.20), ("2nd", 0.7530, 25.17), ("3rd", 0.7573, 31.07)]
RF_FLOOR = 0.7  # max(0.7, RF^0.3)


def weight(k):
    return math.exp(k / 12)


def load():
    runs = defaultdict(list)  # moves -> list of result dicts (one per seed)
    for f in glob.glob(str(ROOT / "results" / "*_sweep_m*_s*.json")):
        m = int(re.search(r"_sweep_m(\d+)_s\d+\.json$", f).group(1))
        runs[m].append(json.load(open(f)))
    return dict(sorted(runs.items()))


def summarize(d):
    R = d["test_results"]
    w = [weight(r["block_count"]) for r in R]
    W = sum(w)
    top = sorted(R, key=lambda r: -r["block_count"])[:24]
    wq = sum(wi * (1 + 0.5 * (r["hpwl_gap"] + r["area_gap"])) for wi, r in zip(w, R)) / W
    wv = sum(wi * math.exp(2 * r["violations_relative"]) for wi, r in zip(w, R)) / W
    return dict(
        score=d["total_score"],
        runtime=sum(r["runtime_seconds"] for r in R),
        k120=max(R, key=lambda r: r["block_count"])["runtime_seconds"],
        wq=wq, wv=wv,
        top_hpwl=sum(r["hpwl_gap"] for r in top) / 24,
        top_area=sum(r["area_gap"] for r in top) / 24,
        feasible=sum(r["is_feasible"] for r in R),
    )


def mean(xs):
    return sum(xs) / len(xs)


def main():
    runs = load()
    rows = {m: {k: mean([summarize(d)[k] for d in ds]) for k in summarize(ds[0])} for m, ds in runs.items()}

    print("## Budget sweep (mean of seeds, RF = 1)")
    print("| moves/block | seeds | score (RF=1) | total runtime (s) | k=120 (s) | weighted quality | violation factor | top-24 HPWL gap | top-24 area gap |")
    print("|---|---|---|---|---|---|---|---|---|")
    for m, r in rows.items():
        print(f"| {m} | {len(runs[m])} | {r['score']:.3f} | {r['runtime']:.1f} | {r['k120']:.2f} | {r['wq']:.3f} | {r['wv']:.3f} | {r['top_hpwl']:.3f} | {r['top_area']:.3f} |")

    # Winners: score >= 0.7 * Q (RF factor floor), so their quality x violation <= score / 0.7.
    print("\n## Winners: upper bound on quality x violation (score / 0.7)")
    for name, s, t in WINNERS:
        print(f"| {name} | {s:.4f} | {t:.2f} s | <= {s / RF_FLOOR:.3f} |")

    # Estimated official score for assumed median TOTAL runtimes (RF uniform across cases).
    medians = [60, 90, 150]
    print("\n## Estimated official score vs assumed median total runtime (uniform RF)")
    print("| moves/block | " + " | ".join(f"median {M} s" for M in medians) + " |")
    print("|---|" + "---|" * len(medians))
    for m, r in rows.items():
        cells = []
        for M in medians:
            rf = r["runtime"] / M
            cells.append(f"{r['score'] * max(RF_FLOOR, rf ** 0.3):.3f} (RF {rf:.2f})")
        print(f"| {m} | " + " | ".join(cells) + " |")

    # Where the score is lost, by size bucket (1600 moves, seed-mean per case).
    for m in (400, 1600):
        if m not in runs:
            continue
        per = defaultdict(list)
        for d in runs[m]:
            for r in d["test_results"]:
                per[r["test_id"]].append(r)
        cases = [{k: (mean([x[k] for x in rs]) if isinstance(rs[0][k], (int, float)) else rs[0][k])
                  for k in ("block_count", "cost", "hpwl_gap", "area_gap", "violations_relative", "runtime_seconds")}
                 for rs in per.values()]
        W = sum(weight(c["block_count"]) for c in cases)
        print(f"\n## By size bucket, {m} moves/block (seed mean; excess = weighted share of (cost - 1))")
        print("| blocks | cases | weight share | mean cost | HPWL gap | area gap | V_rel | runtime/case (s) | share of total excess |")
        print("|---|---|---|---|---|---|---|---|---|")
        total_excess = sum(weight(c["block_count"]) * (c["cost"] - 1) for c in cases) / W
        for lo in (21, 41, 61, 81, 101):
            b = [c for c in cases if lo <= c["block_count"] < lo + 20]
            if not b:
                continue
            ws = sum(weight(c["block_count"]) for c in b) / W
            ex = sum(weight(c["block_count"]) * (c["cost"] - 1) for c in b) / W
            print(f"| {lo}-{lo + 19} | {len(b)} | {ws:.3f} | {mean([c['cost'] for c in b]):.3f} | "
                  f"{mean([c['hpwl_gap'] for c in b]):.3f} | {mean([c['area_gap'] for c in b]):.3f} | "
                  f"{mean([c['violations_relative'] for c in b]):.3f} | {mean([c['runtime_seconds'] for c in b]):.2f} | "
                  f"{ex / total_excess:.2f} |")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return
    fig, ax = plt.subplots(figsize=(7, 4.2))
    xs = [rows[m]["runtime"] for m in rows]
    ax.plot(xs, [rows[m]["score"] for m in rows], "o-", color="#3b6ea8", label="ours, RF = 1 (local)")
    ax.plot(xs, [rows[m]["score"] * max(RF_FLOOR, (rows[m]["runtime"] / 90) ** 0.3) for m in rows], "s--",
            color="#c9762c", label="ours, est. official (median 90 s)")
    for m in rows:
        ax.annotate(str(m), (rows[m]["runtime"], rows[m]["score"]), textcoords="offset points", xytext=(4, 4), fontsize=8)
    ax.scatter([t for _, _, t in WINNERS], [s for _, s, _ in WINNERS], marker="*", s=120, color="#2e8b57",
               label="winners (official, hidden set)", zorder=3)
    ax.axhline(1.0, color="gray", lw=0.8, ls=":")
    ax.set_xscale("log")
    ax.set_xlabel("total runtime over 100 cases (s, log scale; labels = moves/block)")
    ax.set_ylabel("total score (lower is better)")
    ax.set_title("Budget sweep vs ICCAD 2026 Problem C winners")
    ax.legend(fontsize=8, frameon=False)
    fig.tight_layout()
    out = ROOT / "analysis" / "figures" / "contest_budget_sweep.png"
    fig.savefig(out, dpi=130)
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
