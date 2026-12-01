#include <cstdio>

#include "feasibility.hpp"
#include "sa.hpp"
#include "shapes.hpp"
#include "shelf_packer.hpp"
#include "solver.hpp"

namespace fp {

namespace {

void report(const char* what, const FeasibilityReport& r) {
    std::fprintf(stderr, "[fpcore] %s infeasible (overlaps=%d area=%d dim=%d)\n", what,
                 r.overlaps, r.area_violations, r.dim_violations);
}

}  // namespace

Placement solve(const Problem& p, const SolveOptions& opt) {
    SAOptions sa;
    sa.seed = opt.seed;
    sa.moves_per_block = opt.moves_per_block;
    sa.time_limit = opt.time_limit;
    sa.verbose = opt.verbose;
    Placement pl = anneal_lb(p, sa).placement;
    FeasibilityReport r = check_feasibility(p, pl);
    if (r.ok()) return pl;
    report("anneal_lb", r);  // always reported: this is a bug, not a normal outcome

    const auto shapes = initial_shapes(p);
    pl = shelf_pack(p, shapes);
    r = check_feasibility(p, pl);
    if (r.ok()) return pl;
    report("shelf_pack", r);
    return stack_fallback(p, shapes);
}

}  // namespace fp
