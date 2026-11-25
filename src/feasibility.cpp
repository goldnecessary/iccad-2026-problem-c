#include <algorithm>
#include <cmath>

#include "feasibility.hpp"

namespace fp {

FeasibilityReport check_feasibility(const Problem& p, const Placement& pl) {
    FeasibilityReport r;
    const int n = p.n();
    if (static_cast<int>(pl.size()) != n) {
        r.size_mismatch = true;
        return r;
    }
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j)
            if (overlaps(pl[i], pl[j])) ++r.overlaps;

    for (int i = 0; i < n; ++i) {
        const Block& b = p.blocks[i];
        const Rect& q = pl[i];
        if (b.shaped()) {
            bool bad = std::abs(q.w - b.target.w) > kDimTolerance ||
                       std::abs(q.h - b.target.h) > kDimTolerance;
            if (b.preplaced)
                bad = bad || std::abs(q.x - b.target.x) > kDimTolerance ||
                      std::abs(q.y - b.target.y) > kDimTolerance;
            if (bad) ++r.dim_violations;
        } else if (b.area > 0) {
            if (std::abs(q.w * q.h - b.area) / b.area > kAreaTolerance) ++r.area_violations;
        }
    }
    return r;
}

}  // namespace fp
