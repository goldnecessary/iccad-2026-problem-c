#!/usr/bin/env python3
"""Summarize an evaluator results JSON: gaps, V_rel, cost (all cases and the 24 largest)."""
import json
import sys

import numpy as np


def main(path):
    r = json.load(open(path))
    t = sorted(r["test_results"], key=lambda x: x["block_count"])
    print(f"\n{path}\nTotal score {r['total_score']:.4f} | feasible "
          f"{sum(x['is_feasible'] for x in t)}/{len(t)}")
    print(f"{'':22s}{'mean':>8s}{'median':>8s}{'top-24':>8s}")
    for k in ("hpwl_gap", "area_gap", "violations_relative", "cost", "runtime_seconds"):
        a = np.array([x[k] for x in t], float)
        print(f"{k:22s}{a.mean():8.3f}{np.median(a):8.3f}{a[-24:].mean():8.3f}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "results/latest_results.json")
