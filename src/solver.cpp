#include <cstdio>

#include "feasibility.hpp"
#include "shapes.hpp"
#include "shelf_packer.hpp"
#include "solver.hpp"

namespace fp {

SAResult solve_detailed(const Problem& p, const SolveOptions& opt) {
    SAResult res = anneal(p, opt);
    if (res.stats.found_feasible) {
        const FeasibilityReport r = check_feasibility(p, res.placement);
        if (r.ok()) return res;
        // A "feasible" SA state that fails the checker is a bug: always report it.
        std::fprintf(stderr, "[fpcore] anneal produced an infeasible placement (overlaps=%d area=%d dim=%d)\n",
                     r.overlaps, r.area_violations, r.dim_violations);
    } else {
        // No feasible outline found: a single LB tree is overlap-free by construction, so a
        // loose-outline LB-only run is feasible as soon as nothing overflows.
        if (opt.verbose) std::fprintf(stderr, "[fpcore] no feasible outline; retrying LB-only\n");
        SolveOptions retry = opt;
        retry.mode = PackMode::kLBOnly;
        retry.init_whitespace = std::max(0.5, opt.init_whitespace);
        SAResult r2 = anneal(p, retry);
        if (r2.stats.found_feasible && check_feasibility(p, r2.placement).ok()) return r2;
    }
    const auto shapes = initial_shapes(p);
    res.placement = shelf_pack(p, shapes);
    res.tree_of.assign(p.n(), -1);
    if (!check_feasibility(p, res.placement).ok()) res.placement = stack_fallback(p, shapes);
    return res;
}

}  // namespace fp
