// Top-level solver entry point.
#pragma once

#include <cstdint>

#include "problem.hpp"

namespace fp {

struct SolveOptions {
    std::uint64_t seed = 0;
    bool verbose = false;
};

// Always returns a placement that passes check_feasibility (falls back to
// stack_fallback if the main method ever produces an infeasible result).
Placement solve(const Problem& p, const SolveOptions& opt = {});

}  // namespace fp
