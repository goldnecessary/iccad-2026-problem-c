// Placement metrics: wirelength, bounding box, soft-constraint violations, and the
// official cost formula. All functions mirror FloorSet/iccad2026contest/iccad2026_evaluate.py.
#pragma once

#include <vector>

#include "problem.hpp"

namespace fp {

// ---- Bounding box ---------------------------------------------------------------
struct BBox {
    double x0 = 0, y0 = 0, x1 = 0, y1 = 0;
    double w() const { return x1 - x0; }
    double h() const { return y1 - y0; }
    double area() const { return w() * h(); }
};
BBox bounding_box(const Placement& pl);

// ---- Wirelength (weighted Manhattan distance between block centroids / pins) ------
struct Wirelength {
    double b2b = 0, p2b = 0;
    double total() const { return b2b + p2b; }
};
Wirelength hpwl(const Problem& p, const Placement& pl);

// ---- Soft constraints ---------------------------------------------------------------
// Grouping connectivity uses EXACT geometry, like the evaluator's shapely union:
// two blocks are connected iff they overlap or share a boundary segment of positive
// length. A 1e-12 gap disconnects; corner-only contact disconnects. Packers must
// therefore produce bit-identical abutment coordinates.
bool edge_connected(const Rect& a, const Rect& b);

// Number of connected components formed by the blocks in `members`.
int group_components(const std::vector<int>& members, const Placement& pl);

struct Violations {
    int boundary = 0;  // blocks not touching every required bbox side (|d| < 1e-6)
    int grouping = 0;  // sum over groups of (components - 1)
    int mib = 0;       // sum over MIB groups of (distinct (w, h) rounded to 1e-4) - 1
    int n_soft = 0;    // normalizer: #boundary blocks + sum(|G| - 1) + sum(|M| - 1)

    int total() const { return boundary + grouping + mib; }
    double relative() const { return static_cast<double>(total()) / (n_soft > 0 ? n_soft : 1); }
};
Violations count_violations(const Problem& p, const Placement& pl);

// ---- Official cost ---------------------------------------------------------------------
inline constexpr double kAlpha = 0.5;      // quality weight
inline constexpr double kBeta = 2.0;       // violation exponent
inline constexpr double kPenaltyM = 10.0;  // infeasible cost

// (1 + a*(max(0,hpwl_gap) + max(0,area_gap))) * exp(b*v_rel), capped at M - 1e-6;
// M if infeasible. Runtime factor taken as 1 (as in the local evaluator).
double official_cost(double hpwl_gap, double area_gap, double v_rel, bool feasible);

struct Baseline {
    double hpwl = 0, area = 0;
};

// The solver never sees the real baseline. This estimate uses the validation-set
// observation that GT whitespace is ~3%: area ~= sum(a_i) / 0.97. HPWL has no good
// a-priori estimate, so the caller supplies one (e.g. the best HPWL found).
Baseline estimate_baseline(const Problem& p, double hpwl_estimate);

struct Score {
    bool feasible = false;
    double hpwl = 0, area = 0;
    double hpwl_gap = 0, area_gap = 0;  // unclamped, as reported by the evaluator
    Violations violations;
    double cost = 0;
};

// Exact official score when `baseline` is the real one; an estimate otherwise.
// Used to choose between candidate solutions whose violation counts differ
// (e.g. pinned vs. expanded outline), not inside the SA loop.
Score score(const Problem& p, const Placement& pl, const Baseline& baseline);

}  // namespace fp
