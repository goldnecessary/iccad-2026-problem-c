# Validation-set findings and design implications

Source: `validation_stats.py` → `validation_stats.md` / `validation_stats.csv`
(100 validation cases, GT = ground-truth placement scored by the official evaluator).

## 1. Ground-truth whitespace is only ~3% (1–5%)

GT bbox area ≈ Σ block area / 0.97. With whitespace fraction w, area gap ≈ 0.97/(1−w) − 1,
and cost factor = 1 + 0.5 × (HPWL gap + area gap):

| our whitespace | area gap | cost factor (area only) |
|---|---|---|
| 5% | ~2% | 1.01 |
| 10% | ~8% | 1.04 |
| 15% | ~14% | 1.07 |
| 25% | ~29% | 1.15 |

→ The CLAUDE.md "start at +15% whitespace" outline is a fine *starting* point, but the
target is ~3–5%. Structural dead space (known problem #1) is measured against this.

## 2. GT violates soft constraints; V_rel is NOT clamped

GT is feasible in 100/100 cases, but has soft violations in 90/100 (mean V_rel 0.05,
mean GT cost 1.11, max 1.34). Only the HPWL/area gaps are clamped at 0; the
`exp(2·V_rel)` factor is not. **A solution that matches GT area/HPWL and satisfies all
soft constraints scores ~1.00, i.e. better than GT.**

The GT violations are almost all boundary codes, and only on the right/top sides:

| code | violated in GT |
|---|---|
| L, B, BL | 0% |
| R, T, TL | 14% |
| BR | 32% |
| TR | 52% |

Gaps are small (median 0.8% of the bbox side, max 6.7%). The generator evidently placed
blocks in an outline anchored at (0,0) (GT bbox origin is (0,0) in 100/100 cases), so
left/bottom contact is exact and right/top is approximate. GT grouping violations are
rare (0.10/case), MIB violations zero.

**Value of one soft violation.** N_soft ≈ #boundary + Σ(|cluster|−1) + (|MIB|−1)
≈ 45 on average, ≈ 59 on the 24 largest cases. One violation ≈ exp(2/59) ≈ ×1.034 on a
large case, about the same as a 7% area gap. Soft constraints matter as much as area.

## 3. Shapes

- GT soft-block aspect ratio is ≤ 3.00 in every case (median ~1.5). The generator
  evidently caps it at 3 → a natural reshape range is [1/3, 3] (any ratio is legal).
- GT bbox is **tall** on large cases: W/H mean 0.62 on the top-24 (0.49–1.66 overall).
  A near-square initial outline is not what GT looks like; the outline loop should be
  allowed to move the aspect ratio, or try a few.
- Fixed + preplaced blocks: 13% of area on average (6–28%).

## 4. Constraint structure (per case)

- **MIB: exactly 1 group per case**, 3–7 members. In ~56% of cases it contains a
  fixed/preplaced member, which then dictates the shared shape (no conflicting given
  shapes anywhere). MIB overlaps a cluster in ~76% of cases.
- **Clusters: 3–4 per case**, sizes 2–10 (mostly 3–9), largest ≈ 9 on big cases;
  ~27 of 108 blocks are clustered on the top-24.
- **Boundary: 11–37 blocks per case** (~29% of blocks). Each corner code (TL/TR/BL/BR)
  appears ~once per case. Codes with a top bit: 3–9 per case (TOP-only 16% of all codes).
- **Preplaced: 1–9 per case**; ~1 per case sits in a cluster; ~1.2 carry a boundary code
  and ~1.2 touch the GT bbox edge → preplaced blocks partly pin the bbox.
- **Conflicts are rare:** no cluster needs both L and R; one cluster in one case needs
  both T and B. ~13 blocks/case carry ≥2 constraint types, ~2 carry ≥3.

## 5. Tooling note

The root `FloorSet/requirements.txt` pins `Shapely==2.0.5`, which breaks with NumPy 2.x
and crashes the evaluator's grouping check. Use the contest folder's requirements
(the venv now has Shapely 2.1.2).
