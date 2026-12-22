// Fixed-outline simulated annealing over a B*-tree forest (left-bottom + right-top corner
// trees), seeded by global placement and driven by an outer outline loop.
//
// Outline loop: SA runs in phases at a fixed outline W x H. A phase succeeds if it reaches
// a state with no overflow / overlap. The outline area is then bisected between the
// smallest feasible and the largest infeasible area seen (x0.96 / x1.05 until bracketed).
// Pinned dimensions (preplaced R/T-coded blocks) are kept; aspect applies to free ones.
// docs/HOW_IT_WORKS.md explains the whole flow.
#pragma once

#include <cstdint>
#include <vector>

#include "problem.hpp"

namespace fp {

enum class PackMode : int {
    kLBOnly = 0,   // one tree packed toward (0,0) (used by the fallback)
    kOverlap = 1,  // LB + RT trees packed independently; LB/RT overlap penalized (default)
};

// Every option defaults to the final configuration ("LPX" in analysis/FINAL_EVAL.md). The
// switches exist so scripts/final_eval.py can reproduce the earlier milestones (M5, M6, M7a).
struct SAOptions {
    // Run
    std::uint64_t seed = 0;
    double moves_per_block = 400;  // total budget = moves_per_block * #movable blocks
    double time_limit = 0;         // seconds; 0 = no limit
    bool verbose = false;
    PackMode mode = PackMode::kOverlap;

    // Outline loop and SA schedule
    double aspect = 1.0;           // initial target W/H for free dimensions
    double init_whitespace = 0.15; // initial outline area = (1 + ws) * sum of block areas
    int phases = 14;               // outline steps
    double outline_shrink = 0.96;  // outline area step after a feasible phase (until bracketed)
    int grow_mode = 2;             // after a failed phase: 0 = area x1.05 at fixed aspect (M5),
                                   // 2 = x1.05 split over the overflowing side(s)
    double penalty = 10.0;         // weight of (overflow + overlap area) / area_ref
    double penalty_ramp = 8.0;     // penalty multiplier over one phase
    double reheat = 0.003;         // start temperature of a phase after a feasible one, x t0
    double reheat_on_fail = 0.003; // ... after an infeasible one (0.05 scrambled the GP seed)
    double t_final = 1e-4;         // final temperature, x t0
    double area_weight = 1.0;      // weight of area / area_ref in the SA cost and the LP

    // Constraint handling
    bool enforce_boundary = true;  // boundary chains + corner pinning (two-tree mode)
    bool use_islands = true;       // pack each cluster as one rigid island
    bool anchored_islands = true;  // clusters with a preplaced member: anchored islands
    bool in_place_islands = true;  // root / corner islands packed around obstacles in place

    // Global placement seed
    bool gp_init = true;           // seed the forest by global placement (WA wirelength)
    int gp_iters = 400;            // global placement iterations
    double gp_lambda_max = 200;    // final overlap weight of global placement
    double gp_t_start = 0.003;     // first-phase start temperature after a GP seed, x t0
    int gp_cands = 8;              // child links tried per item when converting the seed to trees
    double gp_edge_fill = 0.8;     // flatten edge-coded soft blocks to fill <= this of their edge
                                   // (0 = off)
    bool gp_edge_obs = true;       // the edge budget also subtracts obstacles along the edge

    // Net-aware moves (evaluated, not adopted: no gain over 8 seeds)
    bool net_aware_moves = false;  // sometimes reinsert next to a strongly connected neighbor
    double net_aware_prob = 0.35;  // fraction of reinsertions that are biased

    // Post-processing (src/solver.cpp)
    bool compact = true;           // constraint-graph compaction (kept only if better)
    bool lp_compact = true;        // wirelength LP with the block order fixed (kept only if better)
    bool lp_exact = true;          // solve the LP exactly with HiGHS (else coordinate descent)
};

struct PhaseLog {
    double w = 0, h = 0;
    bool feasible = false;
    double best_hpwl = 0;      // best feasible HPWL in the phase (0 if none)
    double min_violation = 0;  // smallest (overflow + overlap) area reached in the phase
};

struct SAStats {
    long moves = 0, accepted = 0;
    double t0 = 0, seconds = 0;
    double best_hpwl = 0, best_area = 0;
    bool found_feasible = false;
    long req_rejects = 0;  // moves undone because a boundary requirement broke (bug if > 0)
    std::vector<PhaseLog> phases;
};

struct SAResult {
    Placement placement;          // best feasible placement (empty if none found)
    std::vector<int> tree_of;     // per block: 0 LB, 1 RT, 2 corner-pinned, 3 anchored island, -1 preplaced
    SAStats stats;
    Placement last_state;         // diagnostics: final SA state (may be infeasible)
    double last_w = 0, last_h = 0;
};

SAResult anneal(const Problem& p, const SAOptions& opt);

}  // namespace fp
