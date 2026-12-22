// LP compaction (docs/LP_COMPACTION.md): x-LP + y-LP with fixed relative order.
// Specialized solver: equality classes (cluster abutment / edge pins) + cyclic
// coordinate descent with exact 1-D weighted medians under difference-constraint
// windows. Snap free roots to 2^-11; propagate rigid offsets exactly.
// LPCompactOptions::exact: the same LP solved exactly by HiGHS (solve_axis_exact).
#include "lp_compact.hpp"

#include <algorithm>
#include <cstdint>
#include <map>
#include <cmath>
#include <numeric>
#include <vector>

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wunused-parameter"
#include "Highs.h"
#pragma GCC diagnostic pop
#include "grid.hpp"
#include "metrics.hpp"

namespace fp {

namespace {

constexpr double kSnap = kGrid / 2.0;
constexpr double kTouch = 1e-9;

double ov(double a0, double a1, double b0, double b1) {
    return std::min(a1, b1) - std::max(a0, b0);
}
double snap11(double v) { return std::round(v / kSnap) * kSnap; }

struct PairAxis {
    int i, j;
    char axis;
};
struct ClusterEdge {
    int i, j;
    char axis;
    double shared;
};
struct Diff {
    int u, v;
    double w;
};  // x[v] >= x[u] + w  (root indices)
struct Net1 {
    int a, b;
    double w, da, db, pin_c;
};

std::vector<PairAxis> pair_axes(const Placement& P) {
    const int k = static_cast<int>(P.size());
    double W = 0, H = 0;
    for (const Rect& r : P) {
        W = std::max(W, r.x2());
        H = std::max(H, r.y2());
    }
    std::vector<PairAxis> out;
    for (int i = 0; i < k; ++i)
        for (int j = i + 1; j < k; ++j) {
            const Rect &a = P[i], &b = P[j];
            const double oy = ov(a.y, a.y2(), b.y, b.y2());
            const double ox = ov(a.x, a.x2(), b.x, b.x2());
            char ax;
            if (oy > 0) ax = 'x';
            else if (ox > 0) ax = 'y';
            else ax = (-ox / std::max(W, 1e-12) >= -oy / std::max(H, 1e-12)) ? 'x' : 'y';
            out.push_back({i, j, ax});
        }
    return out;
}

std::vector<ClusterEdge> cluster_tree(const Problem& p, const Placement& P) {
    const int k = p.n();
    std::vector<int> parent(k);
    std::iota(parent.begin(), parent.end(), 0);
    auto find = [&](int a) {
        while (parent[a] != a) a = parent[a] = parent[parent[a]];
        return a;
    };
    std::vector<ClusterEdge> edges;
    for (int a = 0; a < k; ++a) {
        if (!p.blocks[a].cluster) continue;
        for (int b = a + 1; b < k; ++b) {
            if (p.blocks[b].cluster != p.blocks[a].cluster) continue;
            const Rect &ra = P[a], &rb = P[b];
            const double oy = ov(ra.y, ra.y2(), rb.y, rb.y2());
            const double ox = ov(ra.x, ra.x2(), rb.x, rb.x2());
            char axis = 0;
            double shared = 0;
            if (oy > 0 && (ra.x2() == rb.x || rb.x2() == ra.x)) {
                axis = 'x';
                shared = oy;
            } else if (ox > 0 && (ra.y2() == rb.y || rb.y2() == ra.y)) {
                axis = 'y';
                shared = ox;
            } else
                continue;
            if (find(a) != find(b)) {
                parent[find(a)] = find(b);
                edges.push_back({a, b, axis, shared});
            }
        }
    }
    return edges;
}

// Offset union-find: x[i] = x[root] + delta[i]
struct OUF {
    std::vector<int> p;
    std::vector<double> d;
    explicit OUF(int n) : p(n), d(n, 0) { std::iota(p.begin(), p.end(), 0); }
    int find(int a) {
        if (p[a] == a) return a;
        const int r = find(p[a]);
        d[a] += d[p[a]];
        return p[a] = r;
    }
    double delta(int a) {
        find(a);
        return d[a];
    }
    bool unite(int a, int b, double w) {  // x[b] = x[a] + w
        int ra = find(a), rb = find(b);
        const double need = d[a] + w - d[b];  // x[rb] = x[ra] + need
        if (ra == rb) return std::fabs(need) <= 1e-9;
        p[rb] = ra;
        d[rb] = need;
        return true;
    }
};

bool solve_axis(const Problem& p, Placement& P, char axis, double lam,
                const std::vector<PairAxis>& axes, const std::vector<ClusterEdge>& tree) {
    const int n = p.n();
    const int lo_bit = axis == 'x' ? kLeft : kBottom;
    const int hi_bit = axis == 'x' ? kRight : kTop;
    auto sz = [&](int i) { return axis == 'x' ? P[i].w : P[i].h; };
    auto get = [&](int i) { return axis == 'x' ? P[i].x : P[i].y; };

    std::vector<double> size(n), x0(n);
    for (int i = 0; i < n; ++i) {
        size[i] = sz(i);
        x0[i] = get(i);
    }
    double E0 = 0;
    for (int i = 0; i < n; ++i) E0 = std::max(E0, x0[i] + size[i]);
    const int iE = n;
    OUF uf(n + 1);

    // Equalities: cluster abutments along this axis; far-edge contacts that hold now.
    // unite(a,b,w) means x[b] = x[a] + w.
    for (const ClusterEdge& e : tree) {
        if (e.axis != axis) continue;
        if (x0[e.i] + size[e.i] == x0[e.j]) {
            if (!uf.unite(e.i, e.j, size[e.i])) return false;
        } else if (!uf.unite(e.j, e.i, size[e.j]))
            return false;
    }
    for (int i = 0; i < n; ++i)
        if ((p.blocks[i].boundary & hi_bit) && x0[i] + size[i] == E0)
            if (!uf.unite(i, iE, size[i])) return false;  // E = x_i + w_i

    std::vector<char> root_fixed(n + 1, 0);
    std::vector<double> root_val(n + 1, 0);
    auto fix_abs = [&](int i, double val) -> bool {
        const int r = uf.find(i);
        const double need = val - uf.delta(i);
        if (root_fixed[r] && std::fabs(root_val[r] - need) > 1e-9) return false;
        root_fixed[r] = 1;
        root_val[r] = need;
        return true;
    };
    for (int i = 0; i < n; ++i) {
        if (p.blocks[i].preplaced) {
            if (!fix_abs(i, x0[i])) return false;
        } else if ((p.blocks[i].boundary & lo_bit) && x0[i] == 0) {
            if (!fix_abs(i, 0)) return false;
        }
    }

    // Difference constraints on original block indices, then lift to roots.
    std::vector<Diff> raw;
    for (const PairAxis& pa : axes) {
        if (pa.axis != axis) continue;
        int i = pa.i, j = pa.j;
        if (x0[i] + size[i] <= x0[j] + kTouch) raw.push_back({i, j, size[i]});
        else if (x0[j] + size[j] <= x0[i] + kTouch) raw.push_back({j, i, size[j]});
    }
    for (const ClusterEdge& e : tree) {
        if (e.axis == axis) continue;
        const double dlt = std::max(kGrid, 0.5 * e.shared);
        raw.push_back({e.j, e.i, dlt - size[e.i]});
        raw.push_back({e.i, e.j, dlt - size[e.j]});
    }
    for (int i = 0; i < n; ++i) raw.push_back({i, iE, size[i]});  // E >= x_i + w_i

    std::vector<Diff> diffs;
    for (const Diff& e : raw) {
        const int ru = uf.find(e.u), rv = uf.find(e.v);
        if (ru == rv) {
            if (uf.delta(e.v) + 1e-9 < uf.delta(e.u) + e.w) return false;
            continue;
        }
        diffs.push_back({ru, rv, e.w + uf.delta(e.u) - uf.delta(e.v)});
    }

    std::vector<Net1> nets;
    for (const B2BNet& e : p.b2b)
        nets.push_back({e.a, e.b, e.w, size[e.a] / 2, size[e.b] / 2, 0});
    for (const P2BNet& e : p.p2b) {
        const double pc = axis == 'x' ? p.pins[e.pin].x : p.pins[e.pin].y;
        nets.push_back({e.block, -1, e.w, size[e.block] / 2, 0, pc});
    }

    std::vector<int> roots;
    for (int i = 0; i <= n; ++i)
        if (uf.find(i) == i) roots.push_back(i);
    const int R = static_cast<int>(roots.size());
    std::vector<int> ridx(n + 1, -1);
    for (int i = 0; i < R; ++i) ridx[roots[i]] = i;

    std::vector<double> z(R);
    for (int i = 0; i < R; ++i) {
        const int r = roots[i];
        if (root_fixed[r]) z[i] = root_val[r];
        else if (r == iE)
            z[i] = E0;
        else if (r < n)
            z[i] = x0[r] - uf.delta(r);
        else
            z[i] = E0;
    }

    auto val = [&](int node) { return z[ridx[uf.find(node)]] + uf.delta(node); };

    auto window = [&](int ri, double& lo, double& hi) {
        const int r = roots[ri];
        lo = (r == iE) ? 0.0 : -1e100;
        hi = (r == iE) ? E0 : 1e100;
        if (r != iE) {
            // x_i = z[r] + delta[i] >= 0 for each member
            for (int i = 0; i < n; ++i)
                if (uf.find(i) == r) lo = std::max(lo, -uf.delta(i));
            // x_i + w_i <= E
            if (ridx[iE] >= 0) {
                const double E = z[ridx[iE]];
                for (int i = 0; i < n; ++i)
                    if (uf.find(i) == r) hi = std::min(hi, E - size[i] - uf.delta(i));
            }
        } else {
            for (int i = 0; i < n; ++i) {
                const int rr = uf.find(i);
                if (rr == r) continue;
                lo = std::max(lo, z[ridx[rr]] + uf.delta(i) + size[i]);
            }
            hi = std::min(hi, E0);
        }
        for (const Diff& e : diffs) {
            if (e.v == r) lo = std::max(lo, z[ridx[e.u]] + e.w);
            if (e.u == r) hi = std::min(hi, z[ridx[e.v]] - e.w);
        }
    };

    auto place = [&](int ri) {
        if (root_fixed[roots[ri]]) return;
        double lo, hi;
        window(ri, lo, hi);
        if (!(lo <= hi + 1e-9)) return;
        lo = std::min(lo, hi);
        hi = std::max(lo, hi);

        std::vector<std::pair<double, double>> pulls;
        const int r = roots[ri];
        if (r == iE) {
            if (lam > 0) pulls.push_back({0.0, lam});
        } else {
            for (const Net1& t : nets) {
                auto add = [&](int blk, double d, double other_c, double w) {
                    if (uf.find(blk) != r) return;
                    pulls.push_back({other_c - uf.delta(blk) - d, w});
                };
                if (t.b < 0) add(t.a, t.da, t.pin_c, t.w);
                else {
                    add(t.a, t.da, val(t.b) + t.db, t.w);
                    add(t.b, t.db, val(t.a) + t.da, t.w);
                }
            }
        }
        double best = std::min(std::max(z[ri], lo), hi);
        if (!pulls.empty()) {
            std::sort(pulls.begin(), pulls.end());
            double tot = 0;
            for (auto& pr : pulls) tot += pr.second;
            double acc = 0, med = pulls.back().first;
            for (auto& pr : pulls) {
                acc += pr.second;
                if (acc >= 0.5 * tot) {
                    med = pr.first;
                    break;
                }
            }
            best = std::min(std::max(med, lo), hi);
        }
        z[ri] = best;
    };

    for (int it = 0; it < 64; ++it) {
        const std::vector<double> prev = z;
        for (int ri = 0; ri < R; ++ri) place(ri);
        // Feasibility repair: push along difference constraints (only free roots forward).
        for (int pass = 0; pass < 2 * R + 4; ++pass) {
            bool ch = false;
            for (const Diff& e : diffs) {
                const int ui = ridx[e.u], vi = ridx[e.v];
                if (z[vi] + 1e-12 >= z[ui] + e.w) continue;
                if (root_fixed[e.v]) {
                    if (root_fixed[e.u]) return false;
                    z[ui] = z[vi] - e.w;
                    ch = true;
                } else {
                    z[vi] = z[ui] + e.w;
                    ch = true;
                }
            }
            if (ridx[iE] >= 0 && !root_fixed[iE] && z[ridx[iE]] > E0) {
                z[ridx[iE]] = E0;
                ch = true;
            }
            if (!ch) break;
        }
        double diff = 0;
        for (int i = 0; i < R; ++i) diff = std::max(diff, std::fabs(z[i] - prev[i]));
        if (diff < kSnap * 0.25) break;
    }

    // Final constraint check.
    for (const Diff& e : diffs)
        if (z[ridx[e.v]] + 1e-7 < z[ridx[e.u]] + e.w) return false;

    // Snap free roots; keep fixed exact; propagate offsets (exact on 2^-11).
    for (int ri = 0; ri < R; ++ri) {
        if (root_fixed[roots[ri]]) continue;
        z[ri] = snap11(z[ri]);
    }
    // Re-enforce diffs after snap by pushing free vars only; if impossible, reject.
    for (int pass = 0; pass < 2 * R + 4; ++pass) {
        bool ch = false;
        for (const Diff& e : diffs) {
            const int ui = ridx[e.u], vi = ridx[e.v];
            if (z[vi] + 1e-12 >= z[ui] + e.w) continue;
            if (root_fixed[e.v]) {
                if (root_fixed[e.u]) return false;
                z[ui] = snap11(z[vi] - e.w);
                ch = true;
            } else {
                z[vi] = snap11(z[ui] + e.w);
                ch = true;
            }
        }
        if (!ch) break;
    }
    for (const Diff& e : diffs)
        if (z[ridx[e.v]] + 1e-7 < z[ridx[e.u]] + e.w) return false;

    for (int i = 0; i < n; ++i) {
        if (p.blocks[i].preplaced) continue;
        double v = val(i);
        if (v < 0) v = 0;
        if (axis == 'x') P[i].x = v;
        else P[i].y = v;
    }
    double E = 0;
    for (int i = 0; i < n; ++i) E = std::max(E, get(i) + size[i]);
    if (E > E0 + 2 * kSnap) return false;
    return true;
}


// Exact version of solve_axis: the LP of docs/LP_COMPACTION.md §2.2-2.3 (as in the
// removed Python prototype), solved by HiGHS simplex so the optimum is a
// vertex. Columns: x_i (n), |.| aux per b2b net, per p2b net, far edge E.
bool solve_axis_exact(const Problem& p, Placement& P, char axis, double lam,
                      const std::vector<PairAxis>& axes, const std::vector<ClusterEdge>& tree) {
    const int n = p.n();
    const int lo_bit = axis == 'x' ? kLeft : kBottom;
    const int hi_bit = axis == 'x' ? kRight : kTop;
    std::vector<double> size(n), x0(n);
    double E0 = 0;
    for (int i = 0; i < n; ++i) {
        size[i] = axis == 'x' ? P[i].w : P[i].h;
        x0[i] = axis == 'x' ? P[i].x : P[i].y;
        E0 = std::max(E0, x0[i] + size[i]);
    }
    // Merge parallel nets (same block pair; same block + same pin coordinate on this axis):
    // their |.| terms are identical, so one term with the summed weight is exact.
    struct BB { int i, j; double w; };
    struct PB { int j; double c, w; };
    std::vector<BB> bbs;
    std::vector<PB> pbs;
    {
        std::map<std::pair<int, int>, int> seen;
        for (const B2BNet& e : p.b2b) {
            if (e.a == e.b) continue;
            const auto key = std::minmax(e.a, e.b);
            auto [it, fresh] = seen.try_emplace({key.first, key.second}, static_cast<int>(bbs.size()));
            if (fresh) bbs.push_back({e.a, e.b, e.w});
            else bbs[it->second].w += e.w;
        }
        std::map<std::pair<int, double>, int> seen_p;
        for (const P2BNet& e : p.p2b) {
            const double pc = axis == 'x' ? p.pins[e.pin].x : p.pins[e.pin].y;
            auto [it, fresh] = seen_p.try_emplace({e.block, pc}, static_cast<int>(pbs.size()));
            if (fresh) pbs.push_back({e.block, pc, e.w});
            else pbs[it->second].w += e.w;
        }
    }
    const int nb = static_cast<int>(bbs.size()), np = static_cast<int>(pbs.size());
    const int nv = n + nb + np + 1, iE = nv - 1;
    const double inf = kHighsInf;

    HighsLp lp;
    lp.num_col_ = nv;
    lp.col_cost_.assign(nv, 0.0);
    lp.col_lower_.assign(nv, 0.0);
    lp.col_upper_.assign(nv, inf);
    for (int e = 0; e < nb; ++e) lp.col_cost_[n + e] = bbs[e].w;
    for (int e = 0; e < np; ++e) lp.col_cost_[n + nb + e] = pbs[e].w;
    lp.col_cost_[iE] = lam;
    lp.col_upper_[iE] = E0;

    HighsSparseMatrix& A = lp.a_matrix_;
    A.format_ = MatrixFormat::kRowwise;
    A.start_.assign(1, 0);
    auto row = [&](std::initializer_list<std::pair<int, double>> ent, double lo, double hi) {
        for (const auto& [v, cf] : ent) {
            A.index_.push_back(v);
            A.value_.push_back(cf);
        }
        A.start_.push_back(static_cast<HighsInt>(A.index_.size()));
        lp.row_lower_.push_back(lo);
        lp.row_upper_.push_back(hi);
    };
    auto le = [&](std::initializer_list<std::pair<int, double>> ent, double b) { row(ent, -inf, b); };
    auto eq = [&](std::initializer_list<std::pair<int, double>> ent, double b) { row(ent, b, b); };

    // |center_i - center_j| <= t_e ; |center_j - pin| <= t_e
    for (int e = 0; e < nb; ++e) {
        const int i = bbs[e].i, j = bbs[e].j, t = n + e;
        const double d = (size[i] - size[j]) / 2;
        le({{i, 1}, {j, -1}, {t, -1}}, -d);
        le({{i, -1}, {j, 1}, {t, -1}}, d);
    }
    for (int e = 0; e < np; ++e) {
        const int j = pbs[e].j, t = n + nb + e;
        const double c = pbs[e].c - size[j] / 2;
        le({{j, 1}, {t, -1}}, c);
        le({{j, -1}, {t, -1}}, -c);
    }
    // Kept order along this axis: u before v means x_v >= x_u + size_u. Sizes are positive, so
    // a path u -> k -> v implies u -> v: keep only the transitive reduction (same feasible set).
    // Edges go to strictly larger x0, so x0 order is a topological order.
    {
        std::vector<std::vector<int>> succ(n);
        for (const PairAxis& pa : axes) {
            if (pa.axis != axis) continue;
            const int i = pa.i, j = pa.j;
            if (x0[i] + size[i] <= x0[j] + kTouch) succ[i].push_back(j);
            else if (x0[j] + size[j] <= x0[i] + kTouch) succ[j].push_back(i);
        }
        std::vector<int> order(n);
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(),
                  [&](int a, int b) { return x0[a] != x0[b] ? x0[a] < x0[b] : a < b; });
        std::vector<int> rank(n);
        for (int r = 0; r < n; ++r) rank[order[r]] = r;
        const int words = (n + 63) / 64;
        std::vector<std::vector<uint64_t>> reach(n, std::vector<uint64_t>(words, 0));
        auto has = [&](const std::vector<uint64_t>& b, int v) { return (b[v >> 6] >> (v & 63)) & 1; };
        for (int r = n - 1; r >= 0; --r) {
            const int u = order[r];
            std::sort(succ[u].begin(), succ[u].end(), [&](int a, int b) { return rank[a] < rank[b]; });
            for (int v : succ[u]) {
                if (has(reach[u], v)) continue;  // implied through an earlier successor
                le({{u, 1}, {v, -1}}, -size[u]);
                reach[u][v >> 6] |= uint64_t{1} << (v & 63);
                for (int w = 0; w < words; ++w) reach[u][w] |= reach[v][w];
            }
        }
    }
    // Cluster spanning-tree contacts.
    for (const ClusterEdge& e : tree) {
        if (e.axis == axis) {
            if (x0[e.i] + size[e.i] == x0[e.j]) eq({{e.j, 1}, {e.i, -1}}, size[e.i]);
            else eq({{e.i, 1}, {e.j, -1}}, size[e.j]);
        } else {
            const double dlt = std::max(kGrid, 0.5 * e.shared);
            le({{e.j, 1}, {e.i, -1}}, size[e.i] - dlt);
            le({{e.i, 1}, {e.j, -1}}, size[e.j] - dlt);
        }
    }
    // Bounding box, preplaced, edge contacts that hold now.
    for (int i = 0; i < n; ++i) {
        le({{i, 1}, {iE, -1}}, -size[i]);
        const int code = p.blocks[i].boundary;
        if (p.blocks[i].preplaced) {
            lp.col_lower_[i] = lp.col_upper_[i] = x0[i];
        } else if ((code & lo_bit) && x0[i] == 0) {
            lp.col_upper_[i] = 0;
        }
        if ((code & hi_bit) && x0[i] + size[i] == E0) eq({{i, 1}, {iE, -1}}, -size[i]);
    }
    lp.num_row_ = static_cast<HighsInt>(lp.row_lower_.size());

    Highs h;
    h.setOptionValue("output_flag", false);
    h.setOptionValue("threads", 1);
    h.setOptionValue("solver", "simplex");
    h.setOptionValue("simplex_strategy", 4);  // primal: the warm-start basis is primal feasible
    if (h.passModel(std::move(lp)) != HighsStatus::kOk) return false;
    {  // Warm start: crossover from the coordinate-descent point (feasible, near optimal)
        // gives a starting basis; ~4x faster than a cold solve, same optimum.
        Placement Q = P;
        if (solve_axis(p, Q, axis, lam, axes, tree)) {
            HighsSolution ws;
            ws.col_value.assign(nv, 0.0);
            double E = 0;
            for (int i = 0; i < n; ++i) {
                ws.col_value[i] = axis == 'x' ? Q[i].x : Q[i].y;
                E = std::max(E, ws.col_value[i] + size[i]);
            }
            for (int e = 0; e < nb; ++e)
                ws.col_value[n + e] = std::fabs(ws.col_value[bbs[e].i] + size[bbs[e].i] / 2 -
                                                ws.col_value[bbs[e].j] - size[bbs[e].j] / 2);
            for (int e = 0; e < np; ++e)
                ws.col_value[n + nb + e] = std::fabs(ws.col_value[pbs[e].j] + size[pbs[e].j] / 2 - pbs[e].c);
            ws.col_value[iE] = E;
            ws.value_valid = true;
            h.crossover(ws);
        }
    }
    if (h.run() != HighsStatus::kOk || h.getModelStatus() != HighsModelStatus::kOptimal) return false;
    const std::vector<double>& xs = h.getSolution().col_value;

    // Vertex = sums of 2^-11 constants: snap free coordinates (rounding is monotone and
    // shift-invariant by grid multiples, so orders and abutments survive). Preplaced exact.
    for (int i = 0; i < n; ++i) {
        if (p.blocks[i].preplaced) continue;
        double v = snap11(xs[i]);
        if (v <= 0) v = 0;  // also turns -0.0 into 0
        if (axis == 'x') P[i].x = v;
        else P[i].y = v;
    }
    double E = 0;
    for (int i = 0; i < n; ++i) E = std::max(E, (axis == 'x' ? P[i].x : P[i].y) + size[i]);
    return E <= E0 + 2 * kSnap;
}

}  // namespace

Placement lp_compact(const Problem& p, const Placement& pl, const LPCompactOptions& opt) {
    if (p.n() == 0) return pl;
    Placement cur = pl;
    const auto axes = pair_axes(cur);
    const auto tree = cluster_tree(p, cur);
    const double Hb = std::max(hpwl(p, cur).total(), 1e-9);
    double sum_a = 0;
    for (const Block& b : p.blocks) sum_a += b.area;
    const double Ab = std::max(sum_a / 0.97, 1e-9);
    double W0 = 0, H0 = 0;
    for (const Rect& r : cur) {
        W0 = std::max(W0, r.x2());
        H0 = std::max(H0, r.y2());
    }
    Placement trial = cur;
    const auto solve = opt.exact ? solve_axis_exact : solve_axis;
    if (!solve(p, trial, 'x', opt.area_weight * Hb * H0 / Ab, axes, tree)) return pl;
    if (!solve(p, trial, 'y', opt.area_weight * Hb * W0 / Ab, axes, tree)) return pl;
    return trial;
}

}  // namespace fp
