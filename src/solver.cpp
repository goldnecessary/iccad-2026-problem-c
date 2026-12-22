#include <cstdio>

#include "compaction.hpp"
#include "feasibility.hpp"
#include "lp_compact.hpp"
#include "metrics.hpp"
#include "shape_model.hpp"
#include "shelf_packer.hpp"
#include "solver.hpp"

namespace fp {

namespace {

// Compact the final placement; keep it only if it stays feasible and the estimated official
// cost (same baseline estimate for both) does not get worse.
void post_compact(const Problem& p, const SolveOptions& opt, SAResult& res) {
    if (!opt.compact) return;
    const Placement c = compact(p, res.placement);
    if (!check_feasibility(p, c).ok()) return;
    const Baseline b = estimate_baseline(p, hpwl(p, res.placement).total());
    if (score(p, c, b).cost <= score(p, res.placement, b).cost) res.placement = c;
}

void post_lp_compact(const Problem& p, const SolveOptions& opt, SAResult& res) {
    if (!opt.lp_compact) return;
    LPCompactOptions lo;
    lo.area_weight = opt.area_weight;
    lo.exact = opt.lp_exact;
    const Placement c = lp_compact(p, res.placement, lo);
    if (!check_feasibility(p, c).ok()) return;
    const Baseline b = estimate_baseline(p, hpwl(p, res.placement).total());
    if (score(p, c, b).cost <= score(p, res.placement, b).cost) res.placement = c;
}

}  // namespace

SAResult solve_detailed(const Problem& p, const SolveOptions& opt) {
    SAResult res = anneal(p, opt);
    if (res.stats.found_feasible) {
        const FeasibilityReport r = check_feasibility(p, res.placement);
        if (r.ok()) {
            post_compact(p, opt, res);
            post_lp_compact(p, opt, res);
            return res;
        }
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
        if (r2.stats.found_feasible && check_feasibility(p, r2.placement).ok()) {
            post_compact(p, opt, r2);
            post_lp_compact(p, opt, r2);
            return r2;
        }
    }
    // Grid shapes (soft: square, snapped like SA's; MIB shared; fixed as given) keep the
    // fallback on the 2^-10 grid too.
    const ShapeModel sm(p);
    std::vector<Shape> shapes(p.n());
    for (int i = 0; i < p.n(); ++i) shapes[i] = sm.shape(i);
    res.placement = shelf_pack(p, shapes);
    res.tree_of.assign(p.n(), -1);
    if (!check_feasibility(p, res.placement).ok()) res.placement = stack_fallback(p, shapes);
    return res;
}

}  // namespace fp
