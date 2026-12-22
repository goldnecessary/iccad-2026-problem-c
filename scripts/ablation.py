#!/usr/bin/env python3
"""Ablation of the representation: remove its parts from the final solver, one at a time.

Everything else (GP seed, outline loop, compaction, exact LP) stays on. What a removed part
leaves behind in the SA cost (src/sa.cpp, Annealer::evaluate): boundary codes are always priced
(viol_weight = 4 / N_soft per block off its edge), so without the chains they become a penalty;
grouping is only enforced by the islands, so without them it is ignored, not penalized.

    .venv/bin/python scripts/ablation.py              # run (resumes if interrupted), then report
    .venv/bin/python scripts/ablation.py --report     # tables only, from the saved runs

Uses scripts/final_eval.py unchanged (runner, official scoring, serial runtime pass, report);
only the configurations differ. Raw rows: analysis/data/ablation/; generated tables:
analysis/data/ablation/REPORT.md; write-up: analysis/ABLATION.md.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import final_eval as fe  # noqa: E402

ABLATION = {
    "FINAL": ({}, "final solver (all defaults)"),
    "NO_ISL": (dict(use_islands=0), "no islands: grouping ignored by the SA"),
    "NO_BND": (dict(enforce_boundary=0), "no boundary chains / corner pinning: boundary only priced"),
    "ONE_TREE": (dict(mode=0), "one LB tree (no RT tree, no chains): boundary only priced"),
    "PLAIN": (dict(mode=0, use_islands=0),
              "plain B*-tree: one tree, no islands; boundary priced, grouping ignored"),
}

if __name__ == "__main__":
    fe.CONFIGS.clear()
    fe.DESCRIPTION.clear()
    for name, (cfg, what) in ABLATION.items():
        fe.CONFIGS[name] = cfg
        fe.DESCRIPTION[name] = what
    fe.OUT = fe.ROOT / "analysis" / "data" / "ablation"
    fe.REPORT = fe.OUT / "REPORT.md"
    if "--out" in sys.argv:
        sys.exit("ablation.py writes to analysis/data/ablation/; --out is not supported")
    fe.main()
    text = fe.REPORT.read_text().replace("# Final evaluation", "# Ablation of the representation", 1)
    fe.REPORT.write_text(text.replace("`scripts/final_eval.py`", "`scripts/ablation.py`", 1))
