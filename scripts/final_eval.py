#!/usr/bin/env python3
"""Final evaluation: every configuration x 8 seeds x all 100 validation cases, on ONE machine.

Produces both
  - the decision for the T2 / T4 options (8-seed means on the 24 largest cases), and
  - the final numbers + ablation table for the report (all 100 cases),
plus a serial pass (one case at a time, seed 0) per configuration for honest runtimes.

    .venv/bin/python scripts/final_eval.py              # run everything (resumes if interrupted)
    .venv/bin/python scripts/final_eval.py --report     # tables -> stdout + analysis/FINAL_EVAL.md
    .venv/bin/python scripts/final_eval.py --configs M7a,LP --seeds 0-3 --threads 16

Raw per-case rows: analysis/data/final_eval/<config>_s<seed>.json and <config>_serial.json.
Scores use the official evaluate_solution (RF = 1); weights exp(n/12) as in the contest.
"""
import argparse
import json
import math
import os
import platform
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "analysis" / "data" / "final_eval"
REPORT = ROOT / "analysis" / "FINAL_EVAL.md"

# Option sets (fpcore.SolveOptions fields): the milestones of docs/DEVELOPMENT_LOG.md.
CONFIGS = {
# Every config sets the LP options explicitly: LPX became the default on 2026-12-22.
    "M5": dict(gp_init=0, reheat_on_fail=0.05, grow_mode=0, gp_edge_fill=0, gp_edge_obs=0, compact=0,
               lp_compact=0, lp_exact=0),
    "M6": dict(compact=0, lp_compact=0, lp_exact=0),
    "M7a": dict(lp_compact=0, lp_exact=0),
    "LP": dict(lp_compact=1, lp_exact=0),
    "NET": dict(net_aware_moves=1, lp_compact=0, lp_exact=0),
    "BOTH": dict(lp_compact=1, lp_exact=0, net_aware_moves=1),
    "LPX": dict(lp_compact=1, lp_exact=1),
}
DESCRIPTION = {
    "M5": "trees + constraints (random start)",
    "M6": "+ GP seed, gentler outline loop",
    "M7a": "+ compaction",
    "LP": "M7a + LP compaction (T4)",
    "NET": "M7a + net-aware moves (T2)",
    "BOTH": "M7a + LP compaction + net-aware moves",
    "LPX": "M7a + exact LP compaction (T4, HiGHS; default)",
}


def parse_ids(spec):
    out = []
    for part in spec.split(","):
        a, _, b = part.partition("-")
        out.extend(range(int(a), int(b) + 1) if b else [int(a)])
    return out


def make_options(fpcore, name, seed):
    o = fpcore.SolveOptions()
    o.seed = seed
    for k, v in CONFIGS[name].items():
        cur = getattr(o, k)
        setattr(o, k, bool(v) if isinstance(cur, bool) else type(cur)(v))
    return o


def run(name, seed, threads, serial=False):
    from fpdev import fpcore, load_cases, official, problem_of
    cases = load_cases()

    def one(c):
        p = problem_of(c)
        o = make_options(fpcore, name, seed)
        t = time.perf_counter()
        det = fpcore.solve_detailed(p, o)
        dt = time.perf_counter() - t
        r = official(c, [tuple(x) for x in det["positions"]])
        return dict(i=c["id"], n=c["k"], cost=r.cost, h=r.hpwl_gap, a=r.area_gap,
                    v=r.violations_relative, t=dt, feasible=bool(r.is_feasible),
                    fallback=not det["found_feasible"])

    if serial:
        rows = [one(c) for c in cases]
    else:
        with ThreadPoolExecutor(max_workers=threads) as ex:  # largest first: long jobs start early
            rows = list(ex.map(one, sorted(cases, key=lambda c: -c["k"])))
    return sorted(rows, key=lambda r: r["i"])


def wmean(rows, f):
    w = [math.exp(r["n"] / 12) for r in rows]
    return sum(wi * f(r) for wi, r in zip(w, rows)) / sum(w)


def summarize(rows):
    q = lambda r: 1 + 0.5 * (max(0.0, r["h"]) + max(0.0, r["a"]))  # noqa: E731
    return dict(score=wmean(rows, lambda r: r["cost"]), quality=wmean(rows, q),
                viol=wmean(rows, lambda r: math.exp(2 * r["v"])),
                h=wmean(rows, lambda r: r["h"]), a=wmean(rows, lambda r: r["a"]),
                fallback=[r["i"] for r in rows if r["fallback"]],
                infeasible=[r["i"] for r in rows if not r["feasible"]])


def mean_se(xs):
    m = sum(xs) / len(xs)
    if len(xs) < 2:
        return m, float("nan")
    sd = math.sqrt(sum((x - m) ** 2 for x in xs) / (len(xs) - 1))
    return m, sd / math.sqrt(len(xs))


def git_state():
    """Commit and cleanliness of the tracked tree (untracked files ignored)."""
    try:
        rev = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, capture_output=True,
                             text=True, check=True).stdout.strip()
        # Ignore this script's own outputs (deleting old results must not mark the code dirty);
        # with --out outside the repo there is nothing to exclude.
        excl = [f":(exclude){p.relative_to(ROOT)}" for p in (OUT, REPORT) if p.is_relative_to(ROOT)]
        dirty = subprocess.run(["git", "status", "--porcelain", "--untracked-files=no", "--", ".", *excl],
                               cwd=ROOT, capture_output=True, text=True, check=True).stdout.strip() != ""
        return rev + ("-dirty" if dirty else "")
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def record(fname):
    """Note which commit / machine produced a raw result file (OUT/provenance.json)."""
    f = OUT / "provenance.json"
    prov = json.loads(f.read_text()) if f.exists() else {}
    prov[fname] = dict(commit=git_state(), machine=platform.node(), time=time.strftime("%Y-%m-%d %H:%M"))
    f.write_text(json.dumps(prov, indent=1, sort_keys=True))


def report(configs, seeds):
    lines = []
    p = lines.append
    p("# Final evaluation\n")
    p(f"Machine: `{platform.node()}`, {platform.processor() or platform.machine()}, "
      f"{os.cpu_count()} logical CPUs. Generated {time.strftime('%Y-%m-%d %H:%M')} by "
      "`scripts/final_eval.py`. RF = 1, 400 moves/block, official `evaluate_solution`.\n")
    prov_f = OUT / "provenance.json"
    prov = json.loads(prov_f.read_text()) if prov_f.exists() else {}
    used = [f"{n}_s{s}.json" for n in configs for s in seeds] + [f"{n}_serial.json" for n in configs]
    commits = sorted({prov[u]["commit"] for u in used if u in prov})
    missing = [u for u in used if (OUT / u).exists() and u not in prov]
    p(f"Code: commit {', '.join(f'`{c}`' for c in commits) or 'unknown'}"
      + (f" (no provenance for {len(missing)} files)" if missing else "") + ".\n")
    loaded = {}
    for name in configs:
        per = {}
        for s in seeds:
            f = OUT / f"{name}_s{s}.json"
            if f.exists():
                per[s] = json.loads(f.read_text())
        if per:
            loaded[name] = per
    have = [n for n in configs if n in loaded]

    def table(title, subset, cols_extra):
        p(f"## {title}\n")
        p("| config | what | seeds | score mean ± s.e. | quality | violation factor | "
          "HPWL gap | area gap | per-seed scores |")
        p("|---|---|---|---|---|---|---|---|---|")
        for name in have:
            sums = [summarize([r for r in rows if subset(r)]) for rows in loaded[name].values()]
            m, se = mean_se([x["score"] for x in sums])
            avg = lambda k: sum(x[k] for x in sums) / len(sums)  # noqa: E731
            p(f"| {name} | {DESCRIPTION[name]} | {len(sums)} | **{m:.4f}** ± {se:.4f} | "
              f"{avg('quality'):.4f} | ×{avg('viol'):.4f} | {avg('h'):.3f} | {avg('a'):.3f} | "
              + " ".join(f"{x['score']:.3f}" for x in sums) + " |")
        p("")
        cols_extra()

    def decision_note():
        if "M7a" not in loaded:
            return
        base = mean_se([summarize([r for r in rows if r["n"] >= 97])["score"]
                        for rows in loaded["M7a"].values()])[0]
        for name in ("LP", "NET", "BOTH", "LPX"):
            if name in loaded:
                m = mean_se([summarize([r for r in rows if r["n"] >= 97])["score"]
                             for rows in loaded[name].values()])[0]
                verdict = "WIN" if m < base - 0.015 else ("no clear difference" if abs(m - base) <= 0.015 else "LOSS")
                p(f"- {name} vs M7a (24 largest): {m - base:+.4f} → **{verdict}** (threshold ±0.015)")
        if "LP" in loaded and "LPX" in loaded:  # same SA path per seed: paired difference
            common = sorted(set(loaded["LP"]) & set(loaded["LPX"]))
            d = [summarize([r for r in loaded["LPX"][s] if r["n"] >= 97])["score"]
                 - summarize([r for r in loaded["LP"][s] if r["n"] >= 97])["score"] for s in common]
            dm, dse = mean_se(d)
            p(f"- LPX vs LP (24 largest, paired over {len(d)} seeds): {dm:+.4f} ± {dse:.4f}")
        p("")

    table("Decision: 24 largest cases (k ≥ 97)", lambda r: r["n"] >= 97, decision_note)
    table("All 100 cases", lambda r: True, lambda: None)

    p("## Serial runtime (seed 0, one case at a time)\n")
    p("| config | total runtime, 100 cases | mean per case, k ≥ 101 | score (seed 0, serial) |")
    p("|---|---|---|---|")
    for name in configs:
        f = OUT / f"{name}_serial.json"
        if f.exists():
            rows = json.loads(f.read_text())
            big = [r["t"] for r in rows if r["n"] >= 101]
            p(f"| {name} | {sum(r['t'] for r in rows):.1f} s | {sum(big) / len(big):.2f} s | "
              f"{summarize(rows)['score']:.4f} |")
    p("")

    issues = []
    for name in have:
        for s, rows in loaded[name].items():
            sm = summarize(rows)
            if sm["infeasible"]:
                issues.append(f"- **INFEASIBLE** {name} seed {s}: cases {sm['infeasible']}")
            if sm["fallback"]:
                issues.append(f"- fallback used: {name} seed {s}: cases {sm['fallback']}")
    p("## Checks\n")
    lines.extend(issues or ["- every run feasible on all 100 cases, no fallbacks"])
    text = "\n".join(lines) + "\n"
    REPORT.write_text(text)
    print(text)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("--configs", default=",".join(CONFIGS))
    ap.add_argument("--seeds", default="0-7")
    ap.add_argument("--threads", type=int, default=os.cpu_count())
    ap.add_argument("--skip-serial", action="store_true")
    ap.add_argument("--report", action="store_true", help="only build the tables from saved runs")
    ap.add_argument("--out", default="", help="folder for raw data + report (default analysis/...)")
    args = ap.parse_args()
    global OUT, REPORT
    if args.out:
        OUT = Path(args.out).resolve()
        REPORT = OUT / "FINAL_EVAL.md"
    configs = [c for c in args.configs.split(",") if c]
    unknown = [c for c in configs if c not in CONFIGS]
    if unknown:
        sys.exit(f"unknown configs {unknown}; choose from {list(CONFIGS)}")
    seeds = parse_ids(args.seeds)
    sys.path.insert(0, str(ROOT))
    OUT.mkdir(parents=True, exist_ok=True)
    if args.report:
        report(configs, seeds)
        return

    jobs = [(n, s) for s in seeds for n in configs]  # seed-major: early seeds of all configs first
    for k, (name, s) in enumerate(jobs, 1):
        f = OUT / f"{name}_s{s}.json"
        if f.exists():
            continue
        t = time.perf_counter()
        rows = run(name, s, args.threads)
        f.write_text(json.dumps(rows))
        record(f.name)
        sm = summarize(rows)
        print(f"[{k}/{len(jobs)}] {name} seed {s}: score {sm['score']:.4f} "
              f"({time.perf_counter() - t:.0f} s wall)"
              + (f"  FALLBACK {sm['fallback']}" if sm["fallback"] else "")
              + (f"  INFEASIBLE {sm['infeasible']}" if sm["infeasible"] else ""), flush=True)
    if not args.skip_serial:
        for name in configs:
            f = OUT / f"{name}_serial.json"
            if f.exists():
                continue
            t = time.perf_counter()
            rows = run(name, 0, 1, serial=True)
            f.write_text(json.dumps(rows))
            record(f.name)
            print(f"[serial] {name}: {sum(r['t'] for r in rows):.1f} s solver time "
                  f"({time.perf_counter() - t:.0f} s wall)", flush=True)
    report(configs, seeds)


if __name__ == "__main__":
    main()
