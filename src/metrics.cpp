#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <utility>

#include "dsu.hpp"
#include "feasibility.hpp"
#include "metrics.hpp"

namespace fp {

BBox bounding_box(const Placement& pl) {
    if (pl.empty()) return {};
    BBox b{pl[0].x, pl[0].y, pl[0].x2(), pl[0].y2()};
    for (const Rect& r : pl) {
        b.x0 = std::min(b.x0, r.x);
        b.y0 = std::min(b.y0, r.y);
        b.x1 = std::max(b.x1, r.x2());
        b.y1 = std::max(b.y1, r.y2());
    }
    return b;
}

Wirelength hpwl(const Problem& p, const Placement& pl) {
    Wirelength wl;
    for (const B2BNet& e : p.b2b) {
        const Rect& a = pl[e.a];
        const Rect& b = pl[e.b];
        const double dx = (b.x + b.w / 2) - (a.x + a.w / 2);
        const double dy = (b.y + b.h / 2) - (a.y + a.h / 2);
        wl.b2b += e.w * (std::abs(dx) + std::abs(dy));
    }
    for (const P2BNet& e : p.p2b) {
        const Point& q = p.pins[e.pin];
        const Rect& b = pl[e.block];
        wl.p2b += e.w * (std::abs(q.x - (b.x + b.w / 2)) + std::abs(q.y - (b.y + b.h / 2)));
    }
    return wl;
}

bool edge_connected(const Rect& a, const Rect& b) {
    const double ox = std::min(a.x2(), b.x2()) - std::max(a.x, b.x);
    const double oy = std::min(a.y2(), b.y2()) - std::max(a.y, b.y);
    return ox >= 0 && oy >= 0 && (ox > 0 || oy > 0);
}

int group_components(const std::vector<int>& members, const Placement& pl) {
    const int m = static_cast<int>(members.size());
    DSU dsu(m);
    for (int i = 0; i < m; ++i)
        for (int j = i + 1; j < m; ++j)
            if (edge_connected(pl[members[i]], pl[members[j]])) dsu.unite(i, j);
    return dsu.components();
}

namespace {

// Group ids 1..max, as the evaluator iterates them (absent ids contribute nothing).
std::map<int, std::vector<int>> groups_by(const Problem& p, int Block::*field) {
    std::map<int, std::vector<int>> g;
    for (int i = 0; i < p.n(); ++i)
        if (p.blocks[i].*field > 0) g[p.blocks[i].*field].push_back(i);
    return g;
}

// Python's round(x, 4), up to exact-tie handling (irrelevant for identical shapes).
long long round4(double x) { return std::llround(x * 1e4); }

}  // namespace

Violations count_violations(const Problem& p, const Placement& pl) {
    Violations v;
    const auto clusters = groups_by(p, &Block::cluster);
    const auto mibs = groups_by(p, &Block::mib);

    for (const auto& [id, mem] : clusters) {
        v.n_soft += static_cast<int>(mem.size()) - 1;
        v.grouping += group_components(mem, pl) - 1;
    }
    for (const auto& [id, mem] : mibs) {
        v.n_soft += static_cast<int>(mem.size()) - 1;
        std::set<std::pair<long long, long long>> shapes;
        for (int i : mem) shapes.insert({round4(pl[i].w), round4(pl[i].h)});
        v.mib += static_cast<int>(shapes.size()) - 1;
    }

    const BBox bb = bounding_box(pl);
    for (int i = 0; i < p.n(); ++i) {
        const int code = p.blocks[i].boundary;
        if (code == 0) continue;
        ++v.n_soft;
        const Rect& r = pl[i];
        const bool ok = (!(code & kLeft) || std::abs(r.x - bb.x0) < kEps) &&
                        (!(code & kRight) || std::abs(r.x2() - bb.x1) < kEps) &&
                        (!(code & kTop) || std::abs(r.y2() - bb.y1) < kEps) &&
                        (!(code & kBottom) || std::abs(r.y - bb.y0) < kEps);
        if (!ok) ++v.boundary;
    }
    return v;
}

double official_cost(double hpwl_gap, double area_gap, double v_rel, bool feasible) {
    if (!feasible) return kPenaltyM;
    const double quality = 1 + kAlpha * (std::max(0.0, hpwl_gap) + std::max(0.0, area_gap));
    return std::min(quality * std::exp(kBeta * v_rel), kPenaltyM - 1e-6);
}

Baseline estimate_baseline(const Problem& p, double hpwl_estimate) {
    double total = 0;
    for (const Block& b : p.blocks) total += b.area;
    return {hpwl_estimate, total / 0.97};
}

Score score(const Problem& p, const Placement& pl, const Baseline& baseline) {
    Score s;
    s.feasible = check_feasibility(p, pl).ok();
    s.hpwl = hpwl(p, pl).total();
    s.area = bounding_box(pl).area();
    s.hpwl_gap = (s.hpwl - baseline.hpwl) / std::max(baseline.hpwl, 1e-6);
    s.area_gap = (s.area - baseline.area) / std::max(baseline.area, 1e-6);
    s.violations = count_violations(p, pl);
    s.cost = official_cost(s.hpwl_gap, s.area_gap, s.violations.relative(), s.feasible);
    return s;
}

}  // namespace fp
