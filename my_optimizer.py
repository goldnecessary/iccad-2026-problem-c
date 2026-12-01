"""FloorSet optimizer: thin Python wrapper around the C++ core (`fpcore`).

Evaluate (from FloorSet/iccad2026contest/):
    ../../.venv/bin/python iccad2026_evaluate.py --evaluate ../../my_optimizer.py

Build the core first (from the repo root):
    .venv/bin/cmake -S . -B build -G Ninja -DPython_EXECUTABLE=.venv/bin/python
    .venv/bin/cmake --build build
"""
from __future__ import annotations

import sys
from pathlib import Path
from typing import List, Optional, Tuple

import numpy as np
import torch

ROOT = Path(__file__).resolve().parent
for _p in (ROOT / "build", ROOT / "FloorSet" / "iccad2026contest", ROOT / "FloorSet"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from iccad2026_evaluate import FloorplanOptimizer  # noqa: E402

try:
    import fpcore  # noqa: E402
except ImportError as exc:  # pragma: no cover
    raise ImportError(
        "fpcore extension not found; build it from the repo root with\n"
        "  .venv/bin/cmake -S . -B build -G Ninja -DPython_EXECUTABLE=.venv/bin/python\n"
        "  .venv/bin/cmake --build build"
    ) from exc


def _np(t, dtype) -> np.ndarray:
    if isinstance(t, torch.Tensor):
        t = t.detach().cpu().numpy()
    return np.ascontiguousarray(np.asarray(t), dtype=dtype)


def make_problem(block_count, area_targets, b2b_connectivity, p2b_connectivity, pins_pos,
                 constraints, target_positions=None) -> "fpcore.Problem":
    """Convert the evaluator's (padded) tensors into an `fpcore.Problem`."""
    n = int(block_count)
    area = _np(area_targets, np.float64)[:n]
    cons = _np(constraints, np.float64)[:n]
    cons = np.rint(cons).astype(np.int32) if cons.size else np.zeros((n, 5), np.int32)
    if cons.shape[1] < 5:  # tolerate missing trailing columns
        cons = np.pad(cons, ((0, 0), (0, 5 - cons.shape[1])))
    target = (np.full((n, 4), -1.0) if target_positions is None
              else _np(target_positions, np.float64)[:n])

    def edges(t):
        e = _np(t, np.float64).reshape(-1, 3) if t is not None else np.zeros((0, 3))
        # Same padding rule as the official HPWL code (rows with index -1 are skipped).
        return np.ascontiguousarray(e[(e[:, 0] >= 0) & (e[:, 1] >= 0)])

    pins = _np(pins_pos, np.float64).reshape(-1, 2) if pins_pos is not None else np.zeros((0, 2))
    return fpcore.Problem(area, cons, target, edges(b2b_connectivity), edges(p2b_connectivity), pins)


class MyOptimizer(FloorplanOptimizer):
    """Named `MyOptimizer` so the evaluator's name-based fallback finds it even when
    `issubclass` fails (the evaluator runs as __main__, a different class object)."""

    def __init__(self, verbose: bool = False, seed: int = 0, moves_per_block: float = 400.0,
                 time_limit: float = 0.0):
        super().__init__(verbose)
        self.seed = seed
        self.moves_per_block = moves_per_block
        self.time_limit = time_limit

    def solve(self, block_count: int, area_targets: torch.Tensor,
              b2b_connectivity: torch.Tensor, p2b_connectivity: torch.Tensor,
              pins_pos: torch.Tensor, constraints: torch.Tensor,
              target_positions: Optional[torch.Tensor] = None,
              ) -> List[Tuple[float, float, float, float]]:
        prob = make_problem(block_count, area_targets, b2b_connectivity, p2b_connectivity,
                            pins_pos, constraints, target_positions)
        out = fpcore.solve(prob, seed=self.seed, verbose=self.verbose,
                           moves_per_block=self.moves_per_block, time_limit=self.time_limit)
        return [tuple(map(float, row)) for row in out]
