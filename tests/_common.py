"""Test helpers (thin re-export of fpdev)."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from fpdev import ROOT, ev, fpcore, load_cases, mo, official, problem_of  # noqa: E402,F401


def run(tests):
    for t in tests:
        t()
        print(f"PASS {t.__name__}")
