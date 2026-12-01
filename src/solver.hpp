// Top-level solver entry point.
#pragma once

#include "problem.hpp"
#include "sa.hpp"

namespace fp {

using SolveOptions = SAOptions;

// Full result (placement, tree membership, outline log). The placement always passes
// check_feasibility: if annealing finds no feasible state (or produces an infeasible one,
// which would be a bug), it falls back to the shelf packer, then stack_fallback.
SAResult solve_detailed(const Problem& p, const SolveOptions& opt = {});

inline Placement solve(const Problem& p, const SolveOptions& opt = {}) {
    return solve_detailed(p, opt).placement;
}

}  // namespace fp
