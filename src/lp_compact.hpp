// Wirelength-driven LP compaction with fixed relative order (docs/LP_COMPACTION.md).
// Two independent 1-D problems (x and y). On by default (SolveOptions::lp_compact).
#pragma once

#include "problem.hpp"

namespace fp {

struct LPCompactOptions {
    double area_weight = 1.0;  // scales λ vs the official HPWL/area trade-off
    bool exact = false;        // HiGHS (exact LP vertex) instead of coordinate descent
};

// Re-optimize coordinates; shapes unchanged. Returns the input placement if the LP is
// infeasible (caller still applies the post_compact-style acceptance check).
Placement lp_compact(const Problem& p, const Placement& pl, const LPCompactOptions& opt = {});

}  // namespace fp
