#!/usr/bin/env python3
"""Plot T2/T4 sweep placements from saved result JSONs (no re-solve).

Loads positions from four labeled runs (base / lp / net / both) and writes:
  plots/case{N}_compare.png     — 5 panels: reference | base | lp | net | both
  plots/case{N}_{cfg}_vs_ref.png — pairwise vs reference (if --pairwise)
  plots/all/case{N}_compare.png — copy/symlink-style mirror when --all-subdir

Example:
  .venv/Scripts/python scripts/plot_sweep_results.py \\
      --base results/20261217-173957_base100.json \\
      --lp   results/20261217-174035_lp100.json \\
      --net  results/20261217-174112_net100.json \\
      --both results/20261217-174150_both100.json \\
      --cases 0-99 --pairwise --all-subdir
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import matplotlib

matplotlib.use("Agg")
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

from fpdev import load_cases  # noqa: E402
from plot_compare_flags import (  # noqa: E402
    as_rects,
    parse_cases,
    save_panels,
)

Rect = Tuple[float, float, float, float]

CONFIG_KEYS = ("base", "lp", "net", "both")
PANEL_NAMES = {
    "base": "base (defaults)",
    "lp": "lp (--lp-compact)",
    "net": "net (--net-aware)",
    "both": "both (lp+net)",
}


def load_run(path: Path) -> Dict[int, dict]:
    data = json.loads(path.read_text(encoding="utf-8"))
    by_id = {}
    for row in data["test_results"]:
        by_id[int(row["test_id"])] = row
    return by_id


def row_metrics(row: dict) -> dict:
    return dict(
        cost=float(row["cost"]),
        hpwl_gap=float(row["hpwl_gap"]),
        area_gap=float(row["area_gap"]),
        violations_relative=float(row["violations_relative"]),
        is_feasible=bool(row["is_feasible"]),
    )


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--base", required=True, help="base100 results JSON")
    ap.add_argument("--lp", required=True, help="lp100 results JSON")
    ap.add_argument("--net", required=True, help="net100 results JSON")
    ap.add_argument("--both", required=True, help="both100 results JSON")
    ap.add_argument("--cases", default="0-99")
    ap.add_argument("--output-dir", default=str(ROOT / "plots"))
    ap.add_argument("--dpi", type=int, default=120)
    ap.add_argument("--pairwise", action="store_true")
    ap.add_argument(
        "--all-subdir",
        action="store_true",
        help="also write compare PNGs under plots/all/",
    )
    args = ap.parse_args(argv)

    out_dir = Path(args.output_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    all_dir = out_dir / "all"
    if args.all_subdir:
        all_dir.mkdir(parents=True, exist_ok=True)

    runs = {
        "base": load_run(Path(args.base)),
        "lp": load_run(Path(args.lp)),
        "net": load_run(Path(args.net)),
        "both": load_run(Path(args.both)),
    }

    print("Loading validation cases (for GT / constraints)…")
    cases = load_cases()
    ids = parse_cases(args.cases)

    wrote: List[str] = []
    for test_id in ids:
        if test_id < 0 or test_id >= len(cases):
            raise SystemExit(f"test-id {test_id} outside 0..{len(cases) - 1}")
        for key in CONFIG_KEYS:
            if test_id not in runs[key]:
                raise SystemExit(f"case {test_id} missing from {key} results")

        c = cases[test_id]
        cons = c["cons"][: c["k"]].numpy() if hasattr(c["cons"], "numpy") else np.asarray(c["cons"])[: c["k"]]
        ref = as_rects(c["gt"])
        from fpdev import official  # after load_cases() chdir

        gm = official(c, ref)
        ref_m = dict(
            cost=float(gm.cost),
            hpwl_gap=float(gm.hpwl_gap),
            area_gap=float(gm.area_gap),
            violations_relative=float(gm.violations_relative),
            is_feasible=bool(gm.is_feasible),
        )

        solved: Dict[str, Tuple[List[Rect], dict]] = {}
        for key in CONFIG_KEYS:
            row = runs[key][test_id]
            solved[key] = (as_rects(row["positions"]), row_metrics(row))

        panels = [
            ("reference", ref, ref_m),
            (PANEL_NAMES["base"], *solved["base"]),
            (PANEL_NAMES["lp"], *solved["lp"]),
            (PANEL_NAMES["net"], *solved["net"]),
            (PANEL_NAMES["both"], *solved["both"]),
        ]
        compare_path = out_dir / f"case{test_id}_compare.png"
        save_panels(compare_path, test_id, panels, cons, args.dpi)
        wrote.append(str(compare_path))
        if args.all_subdir:
            all_path = all_dir / f"case{test_id}_compare.png"
            save_panels(all_path, test_id, panels, cons, args.dpi)
            wrote.append(str(all_path))

        if args.pairwise:
            for key in CONFIG_KEYS:
                pair_path = out_dir / f"case{test_id}_{key}_vs_ref.png"
                save_panels(
                    pair_path,
                    test_id,
                    [("reference", ref, ref_m), (PANEL_NAMES[key], *solved[key])],
                    cons,
                    args.dpi,
                )
                wrote.append(str(pair_path))

        print(
            f"case {test_id:3d}: compare + "
            f"{'pairwise ' if args.pairwise else ''}"
            f"cost base={solved['base'][1]['cost']:.3f} "
            f"lp={solved['lp'][1]['cost']:.3f} "
            f"net={solved['net'][1]['cost']:.3f} "
            f"both={solved['both'][1]['cost']:.3f}"
        )

    manifest = out_dir / "sweep_plot_manifest.txt"
    manifest.write_text("\n".join(wrote) + "\n", encoding="utf-8")
    print(f"\nWrote {len(wrote)} PNGs; manifest {manifest}")


if __name__ == "__main__":
    main()
