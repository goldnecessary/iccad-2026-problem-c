// Dyadic coordinate grid. All coordinates and dimensions produced by the packer are
// multiples of kGrid, so sums, translations and mirroring are exact in double precision
// and abutting blocks stay bit-identical (the evaluator's grouping check is exact).
#pragma once

#include <cmath>

namespace fp {

inline constexpr double kGrid = 1.0 / 1024.0;

inline double snap(double v) { return std::round(v / kGrid) * kGrid; }
inline double snap_down(double v) { return std::floor(v / kGrid) * kGrid; }
inline double snap_up(double v) { return std::ceil(v / kGrid) * kGrid; }

}  // namespace fp
