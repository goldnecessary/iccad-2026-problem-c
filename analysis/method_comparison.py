#!/usr/bin/env python3
"""M5 / M6 / M7a comparison on all 100 validation cases (RF = 1), with serial runtimes.

Each (config, seed) runs in its own process and solves the cases one after another, so the
per-case times are serial wall times. Run from the repo root:
    .venv/bin/python analysis/method_comparison.py            # runs 6 processes, then prints
    .venv/bin/python analysis/method_comparison.py --report   # print from saved results
Results: analysis/data/method_comparison/<config>_<seed>.json
"""
import json
import math
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "analysis" / "data" / "method_comparison"
CONFIGS = {
    # LP options explicit: LPX (exact LP compaction) became the default on 2026-12-22.
    "M5": dict(gp_init=0, reheat_on_fail=0.05, grow_mode=0, gp_edge_fill=0, gp_edge_obs=0, compact=0,
               lp_compact=0, lp_exact=0),
    "M6": dict(compact=0, lp_compact=0, lp_exact=0),
    "M7a": dict(lp_compact=0, lp_exact=0),
    "LPX": dict(lp_compact=1, lp_exact=1),
}
SEEDS = (0, 1)


def run_one(name, seed):
    sys.path.insert(0, str(ROOT))
    from fpdev import fpcore, load_cases, official, problem_of
    rows = []
    for c in load_cases():
        o = fpcore.SolveOptions()
        o.seed = seed
        for k, v in CONFIGS[name].items():
            cur = getattr(o, k)
            setattr(o, k, bool(v) if isinstance(cur, bool) else type(cur)(v))
        p = problem_of(c)
        t = time.perf_counter()
        pos = fpcore.solve(p, o)
        dt = time.perf_counter() - t
        r = official(c, [tuple(x) for x in pos])
        rows.append(dict(i=c["id"], n=c["k"], cost=r.cost, h=r.hpwl_gap, a=r.area_gap,
                         v=r.violations_relative, t=dt))
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / f"{name}_{seed}.json").write_text(json.dumps(rows))


def report():
    print("| config | score (seeds) | mean | quality | violation factor | w. HPWL gap | w. area gap "
          "| total runtime | mean k>=101 |")
    print("|---|---|---|---|---|---|---|---|---|")
    for name in CONFIGS:
        per = []
        for s in SEEDS:
            R = json.loads((OUT / f"{name}_{s}.json").read_text())
            w = [math.exp(r["n"] / 12) for r in R]
            W = sum(w)
            avg = lambda f: sum(wi * f(r) for wi, r in zip(w, R)) / W  # noqa: E731
            big = [r["t"] for r in R if r["n"] >= 101]
            per.append([avg(lambda r: r["cost"]),
                        avg(lambda r: 1 + 0.5 * (max(r["h"], 0) + max(r["a"], 0))),
                        avg(lambda r: math.exp(2 * r["v"])), avg(lambda r: r["h"]),
                        avg(lambda r: r["a"]), sum(r["t"] for r in R), sum(big) / len(big)])
        m = [sum(col) / len(col) for col in zip(*per)]
        print(f"| {name} | {' / '.join('%.3f' % p[0] for p in per)} | {m[0]:.3f} | {m[1]:.3f} | "
              f"x{m[2]:.3f} | {m[3]:.3f} | {m[4]:.3f} | {m[5]:.1f} s | {m[6]:.2f} s |")


if __name__ == "__main__":
    if len(sys.argv) == 3:
        run_one(sys.argv[1], int(sys.argv[2]))
    else:
        if "--report" not in sys.argv:
            procs = [subprocess.Popen([sys.executable, __file__, n, str(s)])
                     for n in CONFIGS for s in SEEDS]
            for pr in procs:
                pr.wait()
        report()
