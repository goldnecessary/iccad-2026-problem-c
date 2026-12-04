#include "compaction.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

#include "grid.hpp"

namespace fp {

namespace {

struct Edge {
    int u, v;
    double w;  // z[v] >= z[u] + w
};

struct ClusterLink {
    int i, j;
    bool along_x;  // i left of j (side by side); else i below j (stacked)
};

double lo(const Rect& r, int axis) { return axis == 0 ? r.x : r.y; }
double len(const Rect& r, int axis) { return axis == 0 ? r.w : r.h; }
double hi(const Rect& r, int axis) { return lo(r, axis) + len(r, axis); }

// Spanning forest of each cluster's edge-contact graph (exact contact, as the evaluator).
std::vector<ClusterLink> cluster_links(const Problem& p, const Placement& pl) {
    const int n = p.n();
    std::vector<int> parent(n);
    std::iota(parent.begin(), parent.end(), 0);
    auto find = [&](int a) {
        while (parent[a] != a) a = parent[a] = parent[parent[a]];
        return a;
    };
    std::vector<ClusterLink> links;
    for (int a = 0; a < n; ++a) {
        if (!p.blocks[a].cluster) continue;
        for (int b = a + 1; b < n; ++b) {
            if (p.blocks[b].cluster != p.blocks[a].cluster) continue;
            for (int t = 0; t < 2; ++t) {
                const int i = t ? b : a, j = t ? a : b;
                const Rect &ri = pl[i], &rj = pl[j];
                int kind = -1;
                if (ri.x2() == rj.x && std::min(ri.y2(), rj.y2()) - std::max(ri.y, rj.y) > 0) kind = 0;
                else if (ri.y2() == rj.y && std::min(ri.x2(), rj.x2()) - std::max(ri.x, rj.x) > 0) kind = 1;
                if (kind >= 0 && find(i) != find(j)) {
                    parent[find(i)] = find(j);
                    links.push_back({i, j, kind == 0});
                }
            }
        }
    }
    return links;
}

// Least solution of z >= lb (preplaced: z = their position) under `edges` (sorted by the
// rank of v). False if a preplaced block would have to move or no fixpoint is reached.
bool solve(const std::vector<Edge>& edges, const std::vector<char>& fixed,
           const std::vector<double>& c, const std::vector<double>& lb, std::vector<double>& z) {
    const int n = static_cast<int>(c.size());
    z.resize(n);
    for (int i = 0; i < n; ++i) z[i] = fixed[i] ? c[i] : lb[i];
    for (int it = 0; it < 4 * n + 4; ++it) {
        bool changed = false;
        for (const Edge& e : edges)
            if (z[e.u] + e.w > z[e.v]) {
                if (fixed[e.v]) return false;
                z[e.v] = z[e.u] + e.w;
                changed = true;
            }
        if (!changed) return true;
    }
    return false;
}

void compact_axis(const Problem& p, Placement& pl, int axis) {
    const int n = p.n();
    const std::vector<ClusterLink> links = cluster_links(p, pl);
    std::vector<double> c(n), d(n);
    std::vector<char> fixed(n);
    for (int i = 0; i < n; ++i) {
        c[i] = lo(pl[i], axis);
        d[i] = len(pl[i], axis);
        fixed[i] = p.blocks[i].preplaced;
    }
    const int other = 1 - axis;
    std::vector<Edge> edges;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            if (i != j && hi(pl[i], axis) <= c[j] &&
                std::min(hi(pl[i], other), hi(pl[j], other)) - std::max(lo(pl[i], other), lo(pl[j], other)) > 0)
                edges.push_back({i, j, d[i]});
    for (const ClusterLink& l : links) {
        if (l.along_x == (axis == 0)) {  // contact along this axis: stay exactly abutting
            edges.push_back({l.j, l.i, -d[l.i]});
        } else {  // stacked across it: keep a positive shared length
            const double ov = std::min(c[l.i] + d[l.i], c[l.j] + d[l.j]) - std::max(c[l.i], c[l.j]);
            const double m = std::max(kGrid, std::floor(ov / 2 / kGrid) * kGrid);
            edges.push_back({l.j, l.i, -d[l.i] + m});
            edges.push_back({l.i, l.j, -d[l.j] + m});
        }
    }
    std::vector<int> order(n), rank(n);
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return c[a] < c[b]; });
    for (int r = 0; r < n; ++r) rank[order[r]] = r;
    std::stable_sort(edges.begin(), edges.end(), [&](const Edge& a, const Edge& b) { return rank[a.v] < rank[b.v]; });

    const double base = *std::min_element(c.begin(), c.end());
    std::vector<double> lb(n, base), z, z2;
    if (!solve(edges, fixed, c, lb, z)) return;

    // High-side boundary blocks (R for x, T for y) that touched the edge: back to the new edge.
    const int hi_bit = axis == 0 ? kRight : kTop;
    double old_edge = 0, new_edge = 0;
    for (int i = 0; i < n; ++i) {
        old_edge = std::max(old_edge, c[i] + d[i]);
        new_edge = std::max(new_edge, z[i] + d[i]);
    }
    std::vector<int> pulls;
    for (int i = 0; i < n; ++i)
        if ((p.blocks[i].boundary & hi_bit) && c[i] + d[i] == old_edge) pulls.push_back(i);
    auto fits = [&](const std::vector<double>& s) {
        for (int i = 0; i < n; ++i)
            if (s[i] + d[i] > new_edge) return false;
        return true;
    };
    for (int i : pulls) lb[i] = new_edge - d[i];
    if (!pulls.empty()) {
        if (solve(edges, fixed, c, lb, z2) && fits(z2)) {
            z = z2;
        } else {  // one at a time, keeping each pull that stays feasible
            std::fill(lb.begin(), lb.end(), base);
            for (int i : pulls) {
                lb[i] = new_edge - d[i];
                if (solve(edges, fixed, c, lb, z2) && fits(z2)) z = z2;
                else lb[i] = base;
            }
        }
    }
    for (int i = 0; i < n; ++i) (axis == 0 ? pl[i].x : pl[i].y) = z[i];
}

}  // namespace

Placement compact(const Problem& p, const Placement& pl, int rounds) {
    Placement cur = pl;
    for (int r = 0; r < rounds; ++r) {
        const Placement before = cur;
        compact_axis(p, cur, 0);
        compact_axis(p, cur, 1);
        bool same = true;
        for (int i = 0; i < p.n() && same; ++i)
            same = cur[i].x == before[i].x && cur[i].y == before[i].y;
        if (same) break;
    }
    return cur;
}

}  // namespace fp
