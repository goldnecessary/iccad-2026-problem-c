# Final evaluation

Machine: `eda38`, x86_64, 128 logical CPUs. Generated 2026-12-22 17:17 by `scripts/final_eval.py`. RF = 1, 400 moves/block, official `evaluate_solution`.

Code: commit `4147af8-dirty`.

## Decision: 24 largest cases (k ≥ 97)

| config | what | seeds | score mean ± s.e. | quality | violation factor | HPWL gap | area gap | per-seed scores |
|---|---|---|---|---|---|---|---|---|
| M5 | trees + constraints (random start) | 8 | **1.6066** ± 0.0612 | 1.4743 | ×1.0860 | 0.592 | 0.357 | 1.535 2.023 1.491 1.542 1.558 1.529 1.540 1.633 |
| M6 | + GP seed, gentler outline loop | 8 | **1.4213** ± 0.0181 | 1.3492 | ×1.0522 | 0.461 | 0.238 | 1.496 1.364 1.405 1.403 1.407 1.396 1.507 1.393 |
| M7a | + compaction | 8 | **1.3978** ± 0.0171 | 1.3304 | ×1.0493 | 0.441 | 0.220 | 1.467 1.344 1.374 1.383 1.387 1.378 1.479 1.370 |
| LP | M7a + LP compaction (T4) | 8 | **1.3857** ± 0.0170 | 1.3198 | ×1.0487 | 0.419 | 0.220 | 1.454 1.334 1.359 1.372 1.376 1.366 1.468 1.358 |
| NET | M7a + net-aware moves (T2) | 8 | **1.3952** ± 0.0126 | 1.3300 | ×1.0475 | 0.426 | 0.234 | 1.413 1.344 1.415 1.398 1.384 1.372 1.461 1.375 |
| BOTH | M7a + LP compaction + net-aware moves | 8 | **1.3814** ± 0.0120 | 1.3192 | ×1.0456 | 0.404 | 0.234 | 1.400 1.333 1.398 1.383 1.370 1.361 1.445 1.360 |
| LPX | M7a + exact LP compaction (T4, HiGHS; default) | 8 | **1.3805** ± 0.0169 | 1.3158 | ×1.0479 | 0.412 | 0.220 | 1.447 1.331 1.355 1.368 1.367 1.359 1.463 1.354 |

- LP vs M7a (24 largest): -0.0121 → **no clear difference** (threshold ±0.015)
- NET vs M7a (24 largest): -0.0026 → **no clear difference** (threshold ±0.015)
- BOTH vs M7a (24 largest): -0.0164 → **WIN** (threshold ±0.015)
- LPX vs M7a (24 largest): -0.0173 → **WIN** (threshold ±0.015)
- LPX vs LP (24 largest, paired over 8 seeds): -0.0052 ± 0.0007

## All 100 cases

| config | what | seeds | score mean ± s.e. | quality | violation factor | HPWL gap | area gap | per-seed scores |
|---|---|---|---|---|---|---|---|---|
| M5 | trees + constraints (random start) | 8 | **1.5965** ± 0.0518 | 1.4682 | ×1.0839 | 0.586 | 0.350 | 1.539 1.947 1.487 1.554 1.554 1.533 1.536 1.622 |
| M6 | + GP seed, gentler outline loop | 8 | **1.4186** ± 0.0149 | 1.3465 | ×1.0524 | 0.455 | 0.238 | 1.479 1.369 1.406 1.400 1.413 1.400 1.488 1.394 |
| M7a | + compaction | 8 | **1.3952** ± 0.0141 | 1.3280 | ×1.0493 | 0.436 | 0.220 | 1.451 1.349 1.374 1.380 1.392 1.381 1.462 1.372 |
| LP | M7a + LP compaction (T4) | 8 | **1.3829** ± 0.0141 | 1.3171 | ×1.0487 | 0.414 | 0.220 | 1.439 1.338 1.359 1.369 1.379 1.369 1.450 1.360 |
| NET | M7a + net-aware moves (T2) | 8 | **1.3935** ± 0.0108 | 1.3258 | ×1.0496 | 0.421 | 0.230 | 1.413 1.349 1.409 1.390 1.381 1.388 1.450 1.368 |
| BOTH | M7a + LP compaction + net-aware moves | 8 | **1.3797** ± 0.0104 | 1.3149 | ×1.0478 | 0.399 | 0.230 | 1.399 1.338 1.392 1.376 1.368 1.376 1.434 1.354 |
| LPX | M7a + exact LP compaction (T4, HiGHS; default) | 8 | **1.3776** ± 0.0139 | 1.3131 | ×1.0479 | 0.406 | 0.220 | 1.432 1.334 1.355 1.365 1.371 1.362 1.446 1.356 |

## Serial runtime (seed 0, one case at a time)

| config | total runtime, 100 cases | mean per case, k ≥ 101 | score (seed 0, serial) |
|---|---|---|---|
| M5 | 40.1 s | 0.95 s | 1.5389 |
| M6 | 43.4 s | 1.07 s | 1.4794 |
| M7a | 43.4 s | 1.07 s | 1.4515 |
| LP | 44.3 s | 1.09 s | 1.4386 |
| NET | 43.1 s | 1.02 s | 1.4127 |
| BOTH | 43.4 s | 1.03 s | 1.3989 |
| LPX | 44.9 s | 1.11 s | 1.4318 |

## Checks

- fallback used: M5 seed 1: cases [91]
