// pybind11 bindings: `fpcore` Python module.
//
//   prob = fpcore.Problem(area, constraints, target, b2b, p2b, pins)
//   pos  = fpcore.solve(prob, seed=0, verbose=False)        # ndarray [n, 4] (x, y, w, h)
//   rep  = fpcore.check_feasibility(prob, pos)               # dict
//   fpcore.hpwl / bbox_area / count_violations / score / estimate_area_baseline
//   fpcore.group_components(rects)                           # rects [m, 4]
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <stdexcept>
#include <string>

#include "feasibility.hpp"
#include "lp_compact.hpp"
#include "metrics.hpp"
#include "problem.hpp"
#include "solver.hpp"

namespace py = pybind11;

namespace {

using DArr = py::array_t<double, py::array::c_style | py::array::forcecast>;
using IArr = py::array_t<int, py::array::c_style | py::array::forcecast>;

void require_shape(const py::buffer_info& b, py::ssize_t cols, const char* name) {
    if (b.ndim != 2 || b.shape[1] != cols)
        throw std::invalid_argument(std::string(name) + ": expected shape [m, " +
                                    std::to_string(cols) + "]");
}

fp::Problem make_problem(DArr area, IArr constraints, DArr target, DArr b2b, DArr p2b,
                         DArr pins) {
    const auto ab = area.request(), cb = constraints.request(), tb = target.request();
    if (ab.ndim != 1) throw std::invalid_argument("area: expected shape [n]");
    const py::ssize_t n = ab.shape[0];
    require_shape(cb, 5, "constraints");
    require_shape(tb, 4, "target");
    if (cb.shape[0] != n || tb.shape[0] != n)
        throw std::invalid_argument("area / constraints / target: row counts differ");

    const auto bb = b2b.request(), pb = p2b.request(), qb = pins.request();
    require_shape(bb, 3, "b2b");
    require_shape(pb, 3, "p2b");
    require_shape(qb, 2, "pins");

    auto a = area.unchecked<1>();
    auto c = constraints.unchecked<2>();
    auto t = target.unchecked<2>();
    auto e = b2b.unchecked<2>();
    auto f = p2b.unchecked<2>();
    auto q = pins.unchecked<2>();

    fp::Problem p;
    p.blocks.resize(n);
    for (py::ssize_t i = 0; i < n; ++i) {
        fp::Block& b = p.blocks[i];
        b.area = a(i);
        b.fixed = c(i, 0) != 0;
        b.preplaced = c(i, 1) != 0;
        b.mib = c(i, 2);
        b.cluster = c(i, 3);
        b.boundary = c(i, 4);
        b.target = {t(i, 0), t(i, 1), t(i, 2), t(i, 3)};
        if (b.shaped() && (b.target.w <= 0 || b.target.h <= 0))
            throw std::invalid_argument("block " + std::to_string(i) +
                                        " is fixed/preplaced but has no target (w, h)");
        if (b.preplaced && (b.target.x < 0 || b.target.y < 0))
            throw std::invalid_argument("block " + std::to_string(i) +
                                        " is preplaced but has no target (x, y)");
    }
    const auto in_range = [](double v, py::ssize_t hi) { return v >= 0 && v < hi; };
    for (py::ssize_t r = 0; r < bb.shape[0]; ++r) {
        if (!in_range(e(r, 0), n) || !in_range(e(r, 1), n))
            throw std::invalid_argument("b2b row " + std::to_string(r) + ": block index out of range");
        p.b2b.push_back({static_cast<int>(e(r, 0)), static_cast<int>(e(r, 1)), e(r, 2)});
    }
    for (py::ssize_t r = 0; r < pb.shape[0]; ++r) {
        if (!in_range(f(r, 0), qb.shape[0]) || !in_range(f(r, 1), n))
            throw std::invalid_argument("p2b row " + std::to_string(r) + ": index out of range");
        p.p2b.push_back({static_cast<int>(f(r, 0)), static_cast<int>(f(r, 1)), f(r, 2)});
    }
    for (py::ssize_t r = 0; r < qb.shape[0]; ++r) p.pins.push_back({q(r, 0), q(r, 1)});
    return p;
}

fp::Placement to_placement(DArr pos, int n) {
    const auto b = pos.request();
    require_shape(b, 4, "positions");
    if (b.shape[0] != n) throw std::invalid_argument("positions: expected one row per block");
    auto v = pos.unchecked<2>();
    fp::Placement pl(n);
    for (int i = 0; i < n; ++i) pl[i] = {v(i, 0), v(i, 1), v(i, 2), v(i, 3)};
    return pl;
}

py::array_t<double> to_array(const fp::Placement& pl) {
    py::array_t<double> out({static_cast<py::ssize_t>(pl.size()), py::ssize_t{4}});
    auto v = out.mutable_unchecked<2>();
    for (py::ssize_t i = 0; i < static_cast<py::ssize_t>(pl.size()); ++i) {
        v(i, 0) = pl[i].x;
        v(i, 1) = pl[i].y;
        v(i, 2) = pl[i].w;
        v(i, 3) = pl[i].h;
    }
    return out;
}

py::dict violations_dict(const fp::Violations& v) {
    py::dict d;
    d["boundary"] = v.boundary;
    d["grouping"] = v.grouping;
    d["mib"] = v.mib;
    d["total"] = v.total();
    d["n_soft"] = v.n_soft;
    d["relative"] = v.relative();
    return d;
}

}  // namespace

PYBIND11_MODULE(fpcore, m) {
    m.doc() = "FloorSet floorplanner core (C++)";

    py::class_<fp::Problem>(m, "Problem")
        .def(py::init(&make_problem), py::arg("area"), py::arg("constraints"), py::arg("target"),
             py::arg("b2b"), py::arg("p2b"), py::arg("pins"),
             "area [n]; constraints [n,5] (fixed, preplaced, mib, cluster, boundary); "
             "target [n,4] (x,y,w,h, -1 = free); b2b [m,3] (i, j, w); p2b [m,3] (pin, block, w); "
             "pins [p,2]. Padding rows must already be removed from b2b / p2b.")
        .def_property_readonly("n", &fp::Problem::n)
        .def_property_readonly("num_b2b", [](const fp::Problem& p) { return p.b2b.size(); })
        .def_property_readonly("num_p2b", [](const fp::Problem& p) { return p.p2b.size(); })
        .def_property_readonly("num_pins", [](const fp::Problem& p) { return p.pins.size(); });

    py::enum_<fp::PackMode>(m, "PackMode")
        .value("LB_ONLY", fp::PackMode::kLBOnly)
        .value("OVERLAP", fp::PackMode::kOverlap)
        .value("SEQUENTIAL", fp::PackMode::kSequential);

    py::class_<fp::SolveOptions>(m, "SolveOptions")
        .def(py::init<>())
        .def_readwrite("seed", &fp::SolveOptions::seed)
        .def_readwrite("moves_per_block", &fp::SolveOptions::moves_per_block)
        .def_readwrite("time_limit", &fp::SolveOptions::time_limit)
        .def_readwrite("verbose", &fp::SolveOptions::verbose)
        .def_readwrite("mode", &fp::SolveOptions::mode)
        .def_readwrite("aspect", &fp::SolveOptions::aspect)
        .def_readwrite("init_whitespace", &fp::SolveOptions::init_whitespace)
        .def_readwrite("phases", &fp::SolveOptions::phases)
        .def_readwrite("penalty", &fp::SolveOptions::penalty)
        .def_readwrite("penalty_ramp", &fp::SolveOptions::penalty_ramp)
        .def_readwrite("reheat", &fp::SolveOptions::reheat)
        .def_readwrite("reheat_on_fail", &fp::SolveOptions::reheat_on_fail)
        .def_readwrite("area_weight", &fp::SolveOptions::area_weight)
        .def_readwrite("continuous_schedule", &fp::SolveOptions::continuous_schedule)
        .def_readwrite("t_final", &fp::SolveOptions::t_final)
        .def_readwrite("enforce_boundary", &fp::SolveOptions::enforce_boundary)
        .def_readwrite("use_islands", &fp::SolveOptions::use_islands)
        .def_readwrite("anchored_islands", &fp::SolveOptions::anchored_islands)
        .def_readwrite("in_place_islands", &fp::SolveOptions::in_place_islands)
        .def_readwrite("pin_patience", &fp::SolveOptions::pin_patience)
        .def_readwrite("gp_init", &fp::SolveOptions::gp_init)
        .def_readwrite("gp_iters", &fp::SolveOptions::gp_iters)
        .def_readwrite("gp_lambda_max", &fp::SolveOptions::gp_lambda_max)
        .def_readwrite("gp_t_start", &fp::SolveOptions::gp_t_start)
        .def_readwrite("gp_convert", &fp::SolveOptions::gp_convert)
        .def_readwrite("gp_cands", &fp::SolveOptions::gp_cands)
        .def_readwrite("gp_ov_weight", &fp::SolveOptions::gp_ov_weight)
        .def_readwrite("gp_corner_pull", &fp::SolveOptions::gp_corner_pull)
        .def_readwrite("gp_whitespace", &fp::SolveOptions::gp_whitespace)
        .def_readwrite("gp_diag", &fp::SolveOptions::gp_diag)
        .def_readwrite("gp_edge_fill", &fp::SolveOptions::gp_edge_fill)
        .def_readwrite("gp_fit_outline", &fp::SolveOptions::gp_fit_outline)
        .def_readwrite("outline_shrink", &fp::SolveOptions::outline_shrink)
        .def_readwrite("gp_edge_obs", &fp::SolveOptions::gp_edge_obs)
        .def_readwrite("grow_mode", &fp::SolveOptions::grow_mode)
        .def_readwrite("grow_cap", &fp::SolveOptions::grow_cap)
        .def_readwrite("grow_min", &fp::SolveOptions::grow_min)
        .def_readwrite("compact", &fp::SolveOptions::compact)
        .def_readwrite("net_aware_moves", &fp::SolveOptions::net_aware_moves)
        .def_readwrite("net_aware_prob", &fp::SolveOptions::net_aware_prob)
        .def_readwrite("lp_compact", &fp::SolveOptions::lp_compact)
        .def_readwrite("lp_exact", &fp::SolveOptions::lp_exact);

    m.def(
        "lp_compact",
        [](const fp::Problem& p, DArr pos, double area_weight, bool exact) {
            fp::LPCompactOptions lo;
            lo.area_weight = area_weight;
            lo.exact = exact;
            const fp::Placement inn = to_placement(pos, p.n());  // numpy access needs the GIL
            fp::Placement pl;
            {
                py::gil_scoped_release release;
                pl = fp::lp_compact(p, inn, lo);
            }
            return to_array(pl);
        },
        py::arg("problem"), py::arg("positions"), py::arg("area_weight") = 1.0, py::arg("exact") = false,
        "Wirelength LP compaction with fixed relative order (2^-11 snap).");

    m.def(
        "solve",
        [](const fp::Problem& p, const fp::SolveOptions& opt) {
            fp::Placement pl;
            {
                py::gil_scoped_release release;
                pl = fp::solve(p, opt);
            }
            return to_array(pl);
        },
        py::arg("problem"), py::arg("options") = fp::SolveOptions{},
        "Return an [n, 4] array of (x, y, w, h).");

    m.def(
        "solve_detailed",
        [](const fp::Problem& p, const fp::SolveOptions& opt) {
            fp::SAResult r;
            {
                py::gil_scoped_release release;
                r = fp::solve_detailed(p, opt);
            }
            py::list phases;
            for (const auto& ph : r.stats.phases) {
                py::dict d;
                d["w"] = ph.w;
                d["h"] = ph.h;
                d["feasible"] = ph.feasible;
                d["best_hpwl"] = ph.best_hpwl;
                d["min_violation"] = ph.min_violation;
                phases.append(d);
            }
            py::dict d;
            d["positions"] = to_array(r.placement);
            d["tree_of"] = r.tree_of;
            d["phases"] = phases;
            d["found_feasible"] = r.stats.found_feasible;
            d["last_state"] = to_array(r.last_state);
            d["last_outline"] = py::make_tuple(r.last_w, r.last_h);
            d["moves"] = r.stats.moves;
            d["req_rejects"] = r.stats.req_rejects;
            d["gp_hpwl"] = r.stats.gp_hpwl;
            d["seed_hpwl"] = r.stats.seed_hpwl;
            d["seed_area"] = r.stats.seed_area;
            d["seed_violation"] = r.stats.seed_violation;
            {
                py::list sp, gpp;
                for (const auto& q : r.stats.seed_placement) sp.append(py::make_tuple(q.x, q.y, q.w, q.h));
                for (const auto& q : r.stats.gp_placement) gpp.append(py::make_tuple(q.x, q.y, q.w, q.h));
                d["seed_positions"] = sp;
                d["gp_positions"] = gpp;
                d["seed_tree_of"] = r.stats.seed_tree_of;
                d["seed_W"] = r.stats.seed_W;
                d["seed_H"] = r.stats.seed_H;
                d["gp_exact_links"] = r.stats.gp_exact_links;
                d["diag_ext"] = r.stats.diag_ext;
                d["fit_area"] = r.stats.fit_area;
                d["gp_fallback_links"] = r.stats.gp_fallback_links;
            }
            d["accepted"] = r.stats.accepted;
            d["seconds"] = r.stats.seconds;
            return d;
        },
        py::arg("problem"), py::arg("options") = fp::SolveOptions{},
        "Like solve, plus tree membership (0 LB, 1 RT, -1 preplaced) and the outline log.");

    m.def(
        "check_feasibility",
        [](const fp::Problem& p, DArr pos) {
            const auto r = fp::check_feasibility(p, to_placement(pos, p.n()));
            py::dict d;
            d["ok"] = r.ok();
            d["overlaps"] = r.overlaps;
            d["area_violations"] = r.area_violations;
            d["dim_violations"] = r.dim_violations;
            return d;
        },
        py::arg("problem"), py::arg("positions"));

    m.def(
        "hpwl",
        [](const fp::Problem& p, DArr pos) {
            const auto wl = fp::hpwl(p, to_placement(pos, p.n()));
            py::dict d;
            d["b2b"] = wl.b2b;
            d["p2b"] = wl.p2b;
            d["total"] = wl.total();
            return d;
        },
        py::arg("problem"), py::arg("positions"));

    m.def(
        "bbox_area",
        [](DArr pos) {
            const auto b = pos.request();
            require_shape(b, 4, "positions");
            return fp::bounding_box(to_placement(pos, static_cast<int>(b.shape[0]))).area();
        },
        py::arg("positions"));

    m.def(
        "count_violations",
        [](const fp::Problem& p, DArr pos) {
            return violations_dict(fp::count_violations(p, to_placement(pos, p.n())));
        },
        py::arg("problem"), py::arg("positions"));

    m.def(
        "score",
        [](const fp::Problem& p, DArr pos, double hpwl_baseline, double area_baseline) {
            const auto s = fp::score(p, to_placement(pos, p.n()), {hpwl_baseline, area_baseline});
            py::dict d;
            d["feasible"] = s.feasible;
            d["hpwl"] = s.hpwl;
            d["area"] = s.area;
            d["hpwl_gap"] = s.hpwl_gap;
            d["area_gap"] = s.area_gap;
            d["violations"] = violations_dict(s.violations);
            d["cost"] = s.cost;
            return d;
        },
        py::arg("problem"), py::arg("positions"), py::arg("hpwl_baseline"),
        py::arg("area_baseline"),
        "Official cost (runtime factor 1). Exact when given the real baseline.");

    m.def(
        "estimate_area_baseline",
        [](const fp::Problem& p) { return fp::estimate_baseline(p, 0).area; },
        py::arg("problem"), "sum(a_i) / 0.97 (GT whitespace is ~3% on the validation set).");

    m.def(
        "group_components",
        [](DArr rects) {
            const auto b = rects.request();
            require_shape(b, 4, "rects");
            const int m = static_cast<int>(b.shape[0]);
            std::vector<int> idx(m);
            for (int i = 0; i < m; ++i) idx[i] = i;
            return fp::group_components(idx, to_placement(rects, m));
        },
        py::arg("rects"), "Connected components under the evaluator's (exact) rule.");
}
