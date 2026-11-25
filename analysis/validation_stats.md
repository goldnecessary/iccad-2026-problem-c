# Validation-set statistics

100 cases, k = 21..120. Weight share: top-12 = 63.2%, top-24 = 86.5%.

Columns: mean over all cases / mean over the 24 largest cases / min / max. Per-case values are in `validation_stats.csv`.

## Size, nets, whitespace

| quantity | mean (all) | mean (top-24) | min | max |
|---|---|---|---|---|
| blocks | 70.50 | 108.50 | 21.00 | 120.00 |
| b2b nets | 994.21 | 2591.33 | 29.00 | 7056.00 |
| p2b nets | 705.19 | 1423.38 | 3.00 | 4181.00 |
| pins | 207.12 | 336.58 | 50.00 | 466.00 |
| GT whitespace (1 - Σa / baseline area) | 0.03 | 0.03 | 0.01 | 0.05 |
| GT bbox aspect W/H | 0.89 | 0.62 | 0.49 | 1.66 |
| GT soft-block aspect (median, ≥1) | 1.47 | 1.47 | 1.12 | 1.72 |
| GT soft-block aspect (max, ≥1) | 2.88 | 2.98 | 2.33 | 3.00 |

Pins on the GT bbox edge: 51.3% of all pins. GT bbox origin at (0,0) in 100/100 cases.

## Constraint counts per case

| quantity | mean (all) | mean (top-24) | min | max |
|---|---|---|---|---|
| fixed-shape blocks | 7.12 | 11.29 | 1.00 | 17.00 |
| preplaced blocks | 2.59 | 3.71 | 1.00 | 9.00 |
| fixed AND preplaced | 0.31 | 0.42 | 0.00 | 3.00 |
| area fraction fixed/preplaced | 0.13 | 0.13 | 0.06 | 0.28 |
| MIB groups | 1.00 | 1.00 | 1.00 | 1.00 |
| MIB blocks | 5.04 | 4.83 | 3.00 | 7.00 |
| clusters (groups) | 3.60 | 3.50 | 3.00 | 4.00 |
| blocks in clusters | 20.31 | 27.38 | 9.00 | 35.00 |
| largest cluster | 6.41 | 8.79 | 3.00 | 10.00 |
| boundary-constrained blocks | 24.03 | 31.46 | 11.00 | 37.00 |
| boundary codes with TOP bit | 5.75 | 6.12 | 3.00 | 9.00 |

Cluster size histogram (all cases): 1: 1, 2: 5, 3: 55, 4: 59, 5: 64, 6: 42, 7: 58, 8: 45, 9: 29, 10: 2

MIB group size histogram (all cases): 3: 19, 4: 22, 5: 15, 6: 24, 7: 20

## Boundary codes (total over all cases)

| code | count | share | violated in GT |
|---|---|---|---|
| 1 (L) | 681 | 28.3% | 0 (0%) |
| 2 (R) | 496 | 20.6% | 70 (14%) |
| 4 (T) | 377 | 15.7% | 52 (14%) |
| 8 (B) | 451 | 18.8% | 0 (0%) |
| 5 (TL) | 99 | 4.1% | 14 (14%) |
| 6 (TR) | 99 | 4.1% | 51 (52%) |
| 9 (BL) | 100 | 4.2% | 0 (0%) |
| 10 (BR) | 100 | 4.2% | 32 (32%) |

Other codes: none

## Constraint interactions

| quantity | mean (all) | mean (top-24) | min | max |
|---|---|---|---|---|
| preplaced blocks in a cluster | 0.74 | 1.00 | 0.00 | 3.00 |
| clusters containing a preplaced block | 0.70 | 1.00 | 0.00 | 3.00 |
| preplaced blocks with boundary code | 1.22 | 1.33 | 0.00 | 5.00 |
|   ...of which satisfied in GT | 1.09 | 1.12 | 0.00 | 4.00 |
| preplaced blocks touching GT bbox edge | 1.19 | 1.29 | 0.00 | 4.00 |
| preplaced blocks in MIB | 0.23 | 0.12 | 0.00 | 2.00 |
| fixed blocks in a cluster | 2.08 | 3.00 | 0.00 | 7.00 |
| fixed blocks with boundary code | 2.47 | 2.96 | 0.00 | 7.00 |
| MIB blocks with boundary code | 2.05 | 1.38 | 0.00 | 6.00 |
| MIB groups overlapping a cluster | 0.76 | 0.62 | 0.00 | 1.00 |
| MIB groups with fixed/preplaced member | 0.56 | 0.58 | 0.00 | 1.00 |
|   ...with conflicting given shapes | 0.00 | 0.00 | 0.00 | 0.00 |
| boundary blocks in a cluster | 6.47 | 7.25 | 1.00 | 14.00 |
| clusters with ≥1 boundary member | 2.64 | 2.50 | 1.00 | 4.00 |
| clusters needing both L and R | 0.00 | 0.00 | 0.00 | 0.00 |
| clusters needing both T and B | 0.01 | 0.00 | 0.00 | 1.00 |
| blocks with ≥2 constraint types | 12.97 | 14.88 | 6.00 | 25.00 |
| blocks with ≥3 constraint types | 1.89 | 1.62 | 0.00 | 6.00 |

## Ground truth scored by the official evaluator

GT feasible: 100/100. Cases where GT has soft violations: 90/100.

| quantity | mean (all) | mean (top-24) | min | max |
|---|---|---|---|---|
| GT cost | 1.11 | 1.11 | 1.00 | 1.34 |
| GT V_rel | 0.05 | 0.05 | 0.00 | 0.15 |
| GT boundary violations | 2.19 | 2.88 | 0.00 | 7.00 |
| GT grouping violations | 0.10 | 0.17 | 0.00 | 1.00 |
| GT MIB violations | 0.00 | 0.00 | 0.00 | 0.00 |
| GT HPWL gap | -0.00 | 0.00 | -0.00 | 0.00 |
| GT area gap | 0.00 | 0.00 | 0.00 | 0.00 |
| GT soft-block max area deviation | 0.00 | 0.00 | 0.00 | 0.00 |

## Constraint combinations

Per block (7050 blocks; fixed = fixed-shape but not preplaced):

| combination | blocks | per case |
|---|---|---|
| (none) | 2670 | 26.70 |
| boundary | 1381 | 13.81 |
| cluster | 1135 | 11.35 |
| cluster + boundary | 495 | 4.95 |
| fixed | 289 | 2.89 |
| mib | 179 | 1.79 |
| fixed + boundary | 162 | 1.62 |
| mib + boundary | 123 | 1.23 |
| fixed + cluster | 123 | 1.23 |
| preplaced | 99 | 0.99 |
| mib + cluster | 76 | 0.76 |
| preplaced + boundary | 71 | 0.71 |
| fixed + cluster + boundary | 55 | 0.55 |
| mib + cluster + boundary | 51 | 0.51 |
| preplaced + cluster + boundary | 34 | 0.34 |
| preplaced + cluster | 32 | 0.32 |
| fixed + mib | 21 | 0.21 |
| fixed + mib + cluster | 17 | 0.17 |
| preplaced + mib + boundary | 10 | 0.10 |
| fixed + mib + boundary | 9 | 0.09 |
| preplaced + mib + cluster + boundary | 7 | 0.07 |
| fixed + mib + cluster + boundary | 5 | 0.05 |
| preplaced + mib | 5 | 0.05 |
| preplaced + mib + cluster | 1 | 0.01 |

Per cluster (360 clusters):

- union of boundary sides needed: (none): 96, L: 45, R: 40, RT: 36, B: 34, T: 30, RB: 29, LT: 28, LB: 21, RTB: 1
- # boundary members per cluster: 0: 96, 1: 71, 2: 74, 3: 66, 4: 37, 5: 14, 6: 2
- # fixed/preplaced members per cluster: 0: 167, 1: 131, 2: 46, 3: 13, 4: 3
- clusters with a corner-coded member: 93
- clusters with a fixed/preplaced member that has a boundary code: 82
- clusters with a preplaced member and any boundary member: 56

