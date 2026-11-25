// Cost function used inside simulated annealing.
//
// Soft constraints are enforced hard (DSU rejection, construction), so the SA cost is
// wirelength + area only. The official quality factor is 1 + 0.5*(HPWL/H_b - 1 + A/A_b - 1),
// i.e. equal weight on the RELATIVE change of HPWL and area. Normalizing each term by a
// reference reproduces that trade-off when the references approximate the (unknown)
// baselines; `area_weight` allows deviating from it deliberately.
#pragma once

#include "metrics.hpp"
#include "problem.hpp"

namespace fp {

struct SACost {
    double hpwl_ref = 1;     // e.g. best HPWL found so far (adaptive) or initial HPWL
    double area_ref = 1;     // e.g. estimate_baseline(p, ...).area = sum(a_i) / 0.97
    double area_weight = 1;  // 1 = official trade-off

    double operator()(double hpwl_total, double bbox_area) const {
        return hpwl_total / hpwl_ref + area_weight * bbox_area / area_ref;
    }
    double operator()(const Problem& p, const Placement& pl) const {
        return (*this)(hpwl(p, pl).total(), bounding_box(pl).area());
    }
};

}  // namespace fp
