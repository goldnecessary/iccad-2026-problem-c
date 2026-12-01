// Simulated annealing over a single LB B*-tree (milestone 1).
#pragma once

#include <cstdint>

#include "problem.hpp"

namespace fp {

struct SAOptions {
    std::uint64_t seed = 0;
    double moves_per_block = 400;  // total move budget = moves_per_block * #movable blocks
    double time_limit = 0;         // seconds; 0 = no limit
    bool verbose = false;
};

struct SAStats {
    long moves = 0, accepted = 0, stages = 0;
    double t0 = 0, seconds = 0;
    double init_hpwl = 0, init_area = 0, best_hpwl = 0, best_area = 0;
};

struct SAResult {
    Placement placement;
    SAStats stats;
};

SAResult anneal_lb(const Problem& p, const SAOptions& opt);

}  // namespace fp
