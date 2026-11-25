#!/usr/bin/env bash
# Build fpcore, run the official evaluator on my_optimizer.py, store results in results/.
# Usage: scripts/evaluate.sh [extra evaluator args, e.g. --test-id 99 --verbose]
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PY="$ROOT/.venv/bin/python"
export PATH="$ROOT/.venv/bin:$PATH"

[[ -f "$ROOT/build/build.ninja" ]] || \
  cmake -S "$ROOT" -B "$ROOT/build" -G Ninja -DPython_EXECUTABLE="$PY" >/dev/null
cmake --build "$ROOT/build"

cd "$ROOT/FloorSet/iccad2026contest"   # the evaluator resolves data paths from here
"$PY" iccad2026_evaluate.py --evaluate "$ROOT/my_optimizer.py" "$@" \
  2> >(grep -v -E 'it/s\]|s/it\]' >&2)

mkdir -p "$ROOT/results"
out="$ROOT/results/$(date +%Y%m%d-%H%M%S)_results.json"
mv my_optimizer_results.json "$out"
cp "$out" "$ROOT/results/latest_results.json"
"$PY" "$ROOT/scripts/summarize_results.py" "$out"
