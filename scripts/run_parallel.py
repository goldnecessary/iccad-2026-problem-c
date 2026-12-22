#!/usr/bin/env python3
"""Run MyOptimizer on validation cases in parallel and score each with the official
`evaluate_solution` (runtime factor 1, like the local evaluator). Much faster than the
serial `iccad2026_evaluate.py --evaluate` once SA takes seconds per case.

    .venv/bin/python scripts/run_parallel.py                     # all 100 cases
    .venv/bin/python scripts/run_parallel.py --cases 76-99 --moves-per-block 800
    .venv/bin/python scripts/run_parallel.py --label m1 --seed 3

Writes results/<timestamp>_<label>.json in the evaluator's results format, so
scripts/summarize_results.py works on it, and updates results/latest_results.json.
"""
import argparse
import json
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))
from fpdev import ev, load_cases, mo, official  # noqa: E402
import summarize_results  # noqa: E402


def parse_cases(spec, n):
    if not spec:
        return list(range(n))
    ids = []
    for part in spec.split(","):
        a, _, b = part.partition("-")
        ids.extend(range(int(a), int(b) + 1) if b else [int(a)])
    return ids


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("--cases", default="", help="e.g. '0-99' or '76-99,12'")
    ap.add_argument("--moves-per-block", type=float, default=400.0)
    ap.add_argument("--time-limit", type=float, default=0.0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--mode", default="overlap", choices=["lb_only", "overlap", "sequential"])
    ap.add_argument("--aspect", type=float, default=1.0)
    ap.add_argument("--phases", type=int, default=14)
    ap.add_argument("--penalty", type=float, default=10.0)
    ap.add_argument("--init-whitespace", type=float, default=0.15)
    ap.add_argument("--penalty-ramp", type=float, default=8.0)
    ap.add_argument("--reheat", type=float, default=0.003)
    ap.add_argument("--reheat-on-fail", type=float, default=0.003)
    ap.add_argument("--area-weight", type=float, default=1.0)
    ap.add_argument("--continuous", action="store_true", help="one cooling schedule across phases")
    ap.add_argument("--t-final", type=float, default=1e-4)
    ap.add_argument("--no-boundary", action="store_true", help="M2 behavior: ignore boundary codes")
    ap.add_argument("--no-islands", action="store_true", help="M3 behavior: clusters as single blocks")
    ap.add_argument("--no-anchored", action="store_true", help="M4 behavior: no anchored islands")
    ap.add_argument("--no-in-place", action="store_true", help="M5a behavior: rigid root/corner islands")
    ap.add_argument("--pin-patience", type=int, default=1)
    ap.add_argument("--no-gp", action="store_true", help="M5 behavior: random initial forest, no GP seed")
    ap.add_argument("--gp-iters", type=int, default=400)
    ap.add_argument("--gp-lambda-max", type=float, default=200.0)
    ap.add_argument("--gp-t-start", type=float, default=0.003)
    ap.add_argument("--net-aware", action="store_true", help="T2: bias reinsert toward net/GP neighbors")
    ap.add_argument("--net-aware-prob", type=float, default=0.35)
    ap.add_argument("--lp-compact", action=argparse.BooleanOptionalAction, default=True,
                    help="T4: wirelength LP after SA compaction (default on)")
    ap.add_argument("--lp-exact", action=argparse.BooleanOptionalAction, default=True,
                    help="T4: solve the LP exactly with HiGHS (default on)")
    ap.add_argument("--no-compact", action="store_true", help="disable constraint-graph compaction")
    ap.add_argument("--threads", type=int, default=os.cpu_count())
    ap.add_argument("--label", default="run")
    ap.add_argument("--verbose", action="store_true")
    args = ap.parse_args()

    cases = load_cases()
    ids = parse_cases(args.cases, len(cases))
    opt = mo.MyOptimizer(verbose=args.verbose, seed=args.seed, moves_per_block=args.moves_per_block,
                         time_limit=args.time_limit, mode=args.mode, aspect=args.aspect,
                         phases=args.phases, penalty=args.penalty,
                         init_whitespace=args.init_whitespace, penalty_ramp=args.penalty_ramp,
                         reheat=args.reheat, reheat_on_fail=args.reheat_on_fail,
                         area_weight=args.area_weight,
                         continuous_schedule=args.continuous, t_final=args.t_final,
                         enforce_boundary=not args.no_boundary, use_islands=not args.no_islands,
                         anchored_islands=not args.no_anchored,
                         in_place_islands=not args.no_in_place, pin_patience=args.pin_patience,
                         gp_init=not args.no_gp, gp_iters=args.gp_iters,
                         gp_lambda_max=args.gp_lambda_max, gp_t_start=args.gp_t_start,
                         net_aware_moves=args.net_aware, net_aware_prob=args.net_aware_prob,
                         lp_compact=args.lp_compact, lp_exact=args.lp_exact,
                         compact=not args.no_compact)

    def work(i):
        c = cases[i]
        t = time.perf_counter()
        prob = mo.make_problem(c["k"], c["area"], c["b2b"], c["p2b"], c["pins"], c["cons"], c["target"])
        det = mo.fpcore.solve_detailed(prob, opt.options)
        pos = [tuple(map(float, row)) for row in det["positions"]]
        rt = time.perf_counter() - t
        m = official(c, pos)
        return dict(test_id=i, block_count=c["k"], is_feasible=m.is_feasible,
                    hpwl_gap=m.hpwl_gap, area_gap=m.area_gap,
                    violations_relative=m.violations_relative, runtime_seconds=rt,
                    cost=m.cost, found_feasible=det["found_feasible"], req_rejects=det["req_rejects"],
                    phases=det["phases"], tree_of=list(det["tree_of"]),
                    boundary_violations=m.boundary_violations,
                    grouping_violations=m.grouping_violations, mib_violations=m.mib_violations,
                    positions=[list(p) for p in pos])

    t0 = time.perf_counter()
    with ThreadPoolExecutor(max_workers=args.threads) as pool:
        # largest cases first so the slowest jobs start early
        results = list(pool.map(work, sorted(ids, key=lambda i: -cases[i]["k"])))
    wall = time.perf_counter() - t0
    results.sort(key=lambda r: r["test_id"])

    total = ev.compute_total_score([r["cost"] for r in results], [r["block_count"] for r in results])
    out = dict(submission_name=f"my_optimizer:{args.label}", timestamp=datetime.now().isoformat(),
               total_score=total, settings=vars(args), wall_seconds=wall, test_results=results)
    (ROOT / "results").mkdir(exist_ok=True)
    path = ROOT / "results" / f"{datetime.now():%Y%m%d-%H%M%S}_{args.label}.json"
    path.write_text(json.dumps(out, indent=1))
    (ROOT / "results" / "latest_results.json").write_text(json.dumps(out, indent=1))
    summarize_results.main(str(path))
    bad = [r["test_id"] for r in results if r["req_rejects"]]
    if bad:
        print(f"BUG: boundary-requirement rejections in cases {bad}")
    fb = [r["test_id"] for r in results if not r["found_feasible"]]
    if fb:
        print(f"WARNING: no feasible outline in the main search (fallback used): cases {fb}")
    print(f"wall time {wall:.1f}s on {args.threads} threads")


if __name__ == "__main__":
    main()
