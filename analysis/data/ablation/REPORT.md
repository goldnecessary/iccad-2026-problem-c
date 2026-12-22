# Ablation of the representation

Machine: `LAPTOP-QA02674O`, x86_64, 16 logical CPUs. Generated 2026-12-22 22:48 by `scripts/ablation.py`. RF = 1, 400 moves/block, official `evaluate_solution`.

Code: commit `7f7bd67`.

## Decision: 24 largest cases (k ≥ 97)

| config | what | seeds | score mean ± s.e. | quality | violation factor | HPWL gap | area gap | per-seed scores |
|---|---|---|---|---|---|---|---|---|
| FINAL | final solver (all defaults) | 8 | **1.3706** ± 0.0128 | 1.3187 | ×1.0383 | 0.410 | 0.227 | 1.329 1.391 1.422 1.411 1.322 1.375 1.359 1.356 |
| NO_ISL | no islands: grouping ignored by the SA | 8 | **1.7568** ± 0.0156 | 1.1947 | ×1.4644 | 0.282 | 0.107 | 1.786 1.713 1.818 1.791 1.765 1.772 1.700 1.709 |
| NO_BND | no boundary chains / corner pinning: boundary only priced | 8 | **2.1183** ± 0.0648 | 1.3848 | ×1.4998 | 0.534 | 0.236 | 2.246 2.307 1.938 1.929 2.027 1.912 2.265 2.324 |
| ONE_TREE | one LB tree (no RT tree, no chains): boundary only priced | 8 | **2.6662** ± 0.0838 | 1.3307 | ×1.9755 | 0.529 | 0.132 | 2.932 3.043 2.487 2.634 2.448 2.427 2.824 2.535 |
| PLAIN | plain B*-tree: one tree, no islands; boundary priced, grouping ignored | 8 | **3.5309** ± 0.0584 | 1.2409 | ×2.8353 | 0.399 | 0.083 | 3.436 3.549 3.513 3.342 3.404 3.878 3.502 3.624 |

## All 100 cases

| config | what | seeds | score mean ± s.e. | quality | violation factor | HPWL gap | area gap | per-seed scores |
|---|---|---|---|---|---|---|---|---|
| FINAL | final solver (all defaults) | 8 | **1.3697** ± 0.0113 | 1.3156 | ×1.0402 | 0.405 | 0.226 | 1.331 1.389 1.410 1.411 1.331 1.375 1.356 1.355 |
| NO_ISL | no islands: grouping ignored by the SA | 8 | **1.7557** ± 0.0140 | 1.1906 | ×1.4688 | 0.275 | 0.106 | 1.776 1.718 1.810 1.790 1.769 1.768 1.702 1.712 |
| NO_BND | no boundary chains / corner pinning: boundary only priced | 8 | **2.0857** ± 0.0564 | 1.3800 | ×1.4849 | 0.527 | 0.233 | 2.200 2.245 1.930 1.920 2.004 1.906 2.213 2.268 |
| ONE_TREE | one LB tree (no RT tree, no chains): boundary only priced | 8 | **2.6264** ± 0.0720 | 1.3282 | ×1.9525 | 0.526 | 0.131 | 2.857 2.947 2.474 2.597 2.432 2.425 2.764 2.515 |
| PLAIN | plain B*-tree: one tree, no islands; boundary priced, grouping ignored | 8 | **3.4685** ± 0.0489 | 1.2343 | ×2.7987 | 0.387 | 0.081 | 3.385 3.485 3.447 3.318 3.358 3.759 3.447 3.550 |

## Serial runtime (seed 0, one case at a time)

| config | total runtime, 100 cases | mean per case, k ≥ 101 | score (seed 0, serial) |
|---|---|---|---|
| FINAL | 85.5 s | 2.09 s | 1.3310 |
| NO_ISL | 81.3 s | 2.03 s | 1.7758 |
| NO_BND | 89.3 s | 2.23 s | 2.2002 |
| ONE_TREE | 83.9 s | 2.08 s | 2.8570 |
| PLAIN | 75.8 s | 1.90 s | 3.3852 |

## Checks

- fallback used: NO_BND seed 0: cases [90]
- fallback used: NO_BND seed 1: cases [90]
- fallback used: NO_BND seed 6: cases [90]
- fallback used: NO_BND seed 7: cases [90]
- fallback used: ONE_TREE seed 0: cases [90]
- fallback used: ONE_TREE seed 1: cases [86, 90]
- fallback used: ONE_TREE seed 2: cases [43, 79]
- fallback used: ONE_TREE seed 3: cases [78]
- fallback used: ONE_TREE seed 6: cases [43, 90]
