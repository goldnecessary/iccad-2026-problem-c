// Fixed-outline simulated annealing over an LB (+ optional RT) B*-tree forest, driven by
// an outer outline loop (milestone 2).
//
// Outline loop: SA runs in phases at a fixed outline W x H. A phase succeeds if it reaches
// a state with no overflow / overlap. The outline area is then bisected between the
// smallest feasible and the largest infeasible area seen (x0.96 / x1.05 until bracketed).
// Pinned dimensions (preplaced R/T-coded blocks) are kept; aspect applies to free ones.
#pragma once

#include <cstdint>
#include <vector>

#include "problem.hpp"

namespace fp {

enum class PackMode : int {
    kLBOnly = 0,      // one tree packed toward (0,0) (control)
    kOverlap = 1,     // LB + RT packed independently; LB/RT overlap penalized
    kSequential = 2,  // RT packed first; LB packs around RT blocks as obstacles
};

struct SAOptions {
    std::uint64_t seed = 0;
    double moves_per_block = 400;  // total budget = moves_per_block * #movable blocks
    double time_limit = 0;         // seconds; 0 = no limit
    bool verbose = false;
    PackMode mode = PackMode::kOverlap;
    double aspect = 1.0;           // target W/H for free dimensions
    double init_whitespace = 0.15; // initial outline area = (1 + ws) * sum of block areas
    int phases = 14;               // outline steps
    double penalty = 10.0;         // weight of (overflow + overlap area) / area_ref
    double penalty_ramp = 8.0;     // penalty multiplier over one phase
    double reheat = 0.003;         // start temperature of a phase after a feasible one, x t0
    double reheat_on_fail = 0.003; // start temperature of a phase after an infeasible one, x t0
                                   // (0.05 scrambled the GP seed in the early failed phases)
    bool continuous_schedule = false;  // one t0 -> t_final schedule across phases (no reheat)
    double t_final = 1e-4;         // final temperature, x t0
    double area_weight = 1.0;      // weight of area / area_ref in the SA cost (0 = ignore)
    bool enforce_boundary = true;  // boundary chains + corner pinning (two-tree modes only)
    bool use_islands = true;       // pack each cluster as one rigid island
    bool anchored_islands = true;  // clusters with a preplaced member: anchored islands
    bool in_place_islands = true;  // root / corner islands packed around obstacles in place
    int pin_patience = 1;          // failed phases at a fully pinned outline before growing
    bool gp_init = true;           // seed the forest by global placement (WA wirelength)
    int gp_iters = 400;            // global placement iterations
    double gp_lambda_max = 200;    // final overlap weight of global placement
    double gp_t_start = 0.003;     // first-phase start temperature after a GP seed, x t0
    int gp_convert = 0;            // GP -> forest: 0 displacement-scored insertion, 1 HPWL-scored
                                   // insertion, 2 legalize + compact + exact extraction
    int gp_cands = 8;              // child links tried per inserted item (gp_convert 0 / 1)
    double gp_ov_weight = 2;       // overflow weight of HPWL-scored insertion (x HPWL / outline side)
    double gp_corner_pull = 0;     // tree-aware GP: pull toward the tree's corner (2nd half)
    double gp_whitespace = -1;     // GP / converter outline whitespace (< 0: the current outline)
    double gp_edge_fill = 0.8;     // seed: flatten edge-coded soft blocks to fill <= this of their edge (0 = off)
    bool gp_fit_outline = false;   // after the GP seed, grow the outline until the seed fits
    double outline_shrink = 0.96;  // outline area step after a feasible phase (until bracketed)
    int gp_diag = 0;               // diagnostics: 1 = converter packs without obstacles, 2 = ignores requirements
    bool gp_edge_obs = true;       // edge fill budget also subtracts obstacles along the edge
    int grow_mode = 2;             // after a failed phase (unbracketed): 0 = area x1.05, 1 = area to the
                                   // measured need (fixed aspect), 2 = x1.05 on the overflowing side(s),
                                   // 3 = each side to its measured need
    double grow_cap = 1.3;         // max area factor per failed phase (grow_mode 1 / 3)
    double grow_min = 1.01;        // min area factor per failed phase (grow_mode 1 / 3)
    bool compact = true;           // post-process: constraint-graph compaction (kept if better)
    // T2: on delete-reinsert, sometimes attach next to a strongly connected neighbor (net
    // weight and/or GP proximity) instead of a uniform random legal host. Default off.
    bool net_aware_moves = false;
    double net_aware_prob = 0.35;  // fraction of move() attempts that bias the host
    // T4: after SA (+ existing compaction), wirelength LP with fixed relative order.
    bool lp_compact = true;        // default on since 2026-12-22 (with lp_exact: LPX)
    // T4b: solve lp_compact's two LPs exactly with HiGHS (dual simplex, vertex) instead of
    // coordinate descent. Only used when lp_compact is on. Default on since 2026-12-22.
    bool lp_exact = true;
};

struct PhaseLog {
    double w = 0, h = 0;
    bool feasible = false;
    double best_hpwl = 0;  // best feasible HPWL in the phase (0 if none)
    double min_violation = 0;  // smallest (overflow + overlap) area reached in the phase
};

struct SAStats {
    long moves = 0, accepted = 0;
    double t0 = 0, seconds = 0;
    double best_hpwl = 0, best_area = 0;
    bool found_feasible = false;
    long req_rejects = 0;  // moves undone because a boundary requirement broke (bug if > 0)
    // Global placement seed diagnostics: HPWL of the GP positions (overlapping), and HPWL /
    // bbox area / violation of the packed forest built from them (0 without a GP seed).
    double gp_hpwl = 0, seed_hpwl = 0, seed_area = 0, seed_violation = 0;
    Placement seed_placement, gp_placement;  // diagnostics: converted seed / raw GP positions
    std::vector<int> seed_tree_of;
    double seed_W = 0, seed_H = 0;
    long gp_exact_links = 0, gp_fallback_links = 0;
    std::vector<double> diag_ext;
    double fit_area = 0;  // outline area after gp_fit_outline  // per (LBx, LBy, RTx, RTy): GP, compacted, compacted+obstacles, converted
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
