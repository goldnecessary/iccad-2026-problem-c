// Hard-constraint checks, mirroring the official evaluator.
#pragma once

#include <algorithm>

#include "problem.hpp"

namespace fp {

inline bool overlaps(const Rect& a, const Rect& b) {
    // Positive-area intersection; touching edges are allowed.
    const double ox = std::min(a.x2(), b.x2()) - std::max(a.x, b.x);
    const double oy = std::min(a.y2(), b.y2()) - std::max(a.y, b.y);
    return ox > kEps && oy > kEps;
}

struct FeasibilityReport {
    int overlaps = 0;         // overlapping block pairs
    int area_violations = 0;  // soft blocks outside the 1% area tolerance
    int dim_violations = 0;   // fixed / preplaced blocks with wrong (x, y, w, h)
    bool size_mismatch = false;

    bool ok() const {
        return !size_mismatch && overlaps == 0 && area_violations == 0 && dim_violations == 0;
    }
};

FeasibilityReport check_feasibility(const Problem& p, const Placement& pl);

}  // namespace fp
