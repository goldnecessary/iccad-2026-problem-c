#include <cstdio>

#include "feasibility.hpp"
#include "shapes.hpp"
#include "shelf_packer.hpp"
#include "solver.hpp"

namespace fp {

Placement solve(const Problem& p, const SolveOptions& opt) {
    const auto shapes = initial_shapes(p);

    Placement pl = shelf_pack(p, shapes);
    const FeasibilityReport r = check_feasibility(p, pl);
    if (r.ok()) return pl;

    if (opt.verbose)
        std::fprintf(stderr,
                     "[fpcore] shelf_pack infeasible (overlaps=%d area=%d dim=%d); using fallback\n",
                     r.overlaps, r.area_violations, r.dim_violations);
    return stack_fallback(p, shapes);
}

}  // namespace fp
