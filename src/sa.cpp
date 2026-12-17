#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <map>
#include <vector>

#include "bstar.hpp"
#include "feasibility.hpp"
#include "global_place.hpp"
#include "grid.hpp"
#include "metrics.hpp"
#include "packing.hpp"
#include "rng.hpp"
#include "sa.hpp"
#include "shape_model.hpp"
#include "tree_moves.hpp"

namespace fp {

namespace {

using Clock = std::chrono::steady_clock;

double overlap_area(const Rect& a, const Rect& b) {
    const double ox = std::min(a.x2(), b.x2()) - std::max(a.x, b.x);
    const double oy = std::min(a.y2(), b.y2()) - std::max(a.y, b.y);
    return (ox > 0 && oy > 0) ? ox * oy : 0.0;
}

// Area of r outside [0, W] x [0, H].
double overflow_area(const Rect& r, double W, double H) {
    const double ix = std::max(0.0, std::min(r.x2(), W) - std::max(r.x, 0.0));
    const double iy = std::max(0.0, std::min(r.y2(), H) - std::max(r.y, 0.0));
    return r.w * r.h - ix * iy;
}

struct Eval {
    double hpwl = 0, area = 0, violation = 0;  // violation = overflow + overlap area
    double overlap = 0;                         // the overlap part of violation
    int bviol = 0;  // boundary-code violations left over (structural conflicts)
    bool feasible() const { return violation <= 0; }
};

struct Candidate {
    Placement pl;
    std::vector<int> tree_of;
    double hpwl = 0, area = 0;
    int bviol = 0;
};

// An island: the movable members of one cluster, packed by their own B*-tree.
// Anchored island: the cluster has a preplaced member, which is member 0 and the locked
// root, packed at its fixed position; the island grows in its frame's direction (the
// orientation is an SA move) and is an obstacle for the trees.
struct Island {
    std::vector<int> members;  // block ids
    BStarTree tree;            // contents: member indices
    std::vector<Req> req;      // per member index (inside the island's frame)
    bool anchored = false;
    Frame frame = Frame::kLB;  // anchored islands only
    std::vector<Frame> frames;  // orientations allowed for an anchored island
    std::vector<int> fixed_extra;  // other preplaced members of the cluster (obstacles)
    std::vector<char> keep_floor;  // per member: row members only shift past obstacles
};

// A unit placed by the forest or pinned to a corner: one block or one island.
struct Item {
    int block = -1;   // single block, or -1
    int island = -1;  // island index, or -1
    Req req;          // where it may sit in the forest
    int corner = -1;  // Frame::kTL / kBR if pinned to that corner (not in the forest)
    bool anchored = false;  // anchored island (not in the forest)
    bool in_forest() const { return corner < 0 && !anchored; }
};

// Side bits (L, R, T, B) of the frame's column (x = 0) and row (y = 0).
int column_side(Frame f) { return (f == Frame::kLB || f == Frame::kTL) ? kLeft : kRight; }
int row_side(Frame f) { return (f == Frame::kLB || f == Frame::kBR) ? kBottom : kTop; }

class Annealer {
public:
    Annealer(const Problem& p, const SAOptions& opt)
        : p_(p), opt_(opt), rng_(opt.seed), shapes_(p), placement_(p.n()) {
        std::vector<int> movable;
        double block_area = 0, w_min = 0, h_min = 0;
        for (int i = 0; i < p.n(); ++i) {
            const Block& b = p.blocks[i];
            if (b.preplaced) {
                obstacles_.push_back(i);
                w_min = std::max(w_min, b.target.x2());
                h_min = std::max(h_min, b.target.y2());
                // R / T-coded preplaced blocks pin the outline (outermost edge wins).
                if (b.boundary & kRight) w_pin_ = std::max(w_pin_, b.target.x2());
                if (b.boundary & kTop) h_pin_ = std::max(h_pin_, b.target.y2());
            } else {
                movable.push_back(i);
                const int v = shapes_.var_of(i);
                const auto& mv = shapes_.mutable_vars();
                const bool soft = std::find(mv.begin(), mv.end(), v) != mv.end();
                const Shape s = shapes_.shape(i);
                w_min = std::max(w_min, soft ? shapes_.min_width(v) : s.w);
                h_min = std::max(h_min, soft ? kSoftAreaFactor * b.area / shapes_.max_width(v) : s.h);
            }
            block_area += shapes_.shape(i).w * shapes_.shape(i).h;
        }
        w_min_ = w_min;
        h_min_ = h_min;
        if (w_pin_ < w_min_) w_pin_ = 0;  // inconsistent pin: ignore
        if (h_pin_ < h_min_) h_pin_ = 0;
        block_area_ = block_area;
        n_trees_ = (opt.mode == PackMode::kLBOnly || movable.size() < 2) ? 1 : 2;
        constrained_ = n_trees_ == 2 && opt.enforce_boundary;

        make_items(movable);
        std::vector<int> forest_items;
        for (int it = 0; it < static_cast<int>(items_.size()); ++it)
            if (items_[it].in_forest()) forest_items.push_back(it);
        if (static_cast<int>(forest_items.size()) < n_trees_) {
            n_trees_ = 1;
            for (auto& it : items_)
                if (it.req.tree == 1) it.req = Req{};
        }
        item_req_.resize(items_.size());
        for (size_t it = 0; it < items_.size(); ++it) item_req_[it] = items_[it].req;
        mover_.build(forest_, forest_items, n_trees_, item_req_, rng_);
        for (auto& isl : islands_) {
            std::vector<int> idx(isl.members.size());
            for (size_t k = 0; k < idx.size(); ++k) idx[k] = static_cast<int>(k);
            mover_.build(isl.tree, idx, 1, isl.req, rng_);
        }
        // Soft single blocks that must sit exactly in a frame corner: BL / TR roots and
        // pinned TL / BR blocks (targets of the corner-fit move).
        {
            const auto& mv = shapes_.mutable_vars();
            for (size_t it = 0; it < items_.size(); ++it) {
                const Item& x = items_[it];
                if (x.block < 0) continue;
                const int v = shapes_.var_of(x.block);
                if (std::find(mv.begin(), mv.end(), v) == mv.end()) continue;
                if (x.corner >= 0) corner_fit_.push_back({x.block, static_cast<Frame>(x.corner)});
                else if (x.req.locked()) corner_fit_.push_back({x.block, x.req.tree == 1 ? Frame::kRT : Frame::kLB});
            }
        }
        for (auto& isl : islands_)
            if (isl.keep_floor.empty())
                for (const Req& r : isl.req) isl.keep_floor.push_back(r.row);
        geoms_.resize(items_.size());
        keep_floor_.assign(items_.size(), 0);
        for (size_t it = 0; it < items_.size(); ++it) keep_floor_[it] = items_[it].req.row;

        area_ref_ = estimate_baseline(p, 0).area;
        // Price of one soft violation in SA-cost units: the official factor exp(2/N_soft)
        // ~ 1 + 2/N_soft on a quality ~1 + 0.5*(sum of relative terms), i.e. ~4/N_soft.
        const int n_soft = count_violations(p, Placement(p.n())).n_soft;
        viol_weight_ = n_soft > 0 ? 4.0 / n_soft : 0.0;
        for (int i = 0; i < p.n(); ++i)
            if (p.blocks[i].boundary) coded_.push_back(i);
        if (opt_.net_aware_moves) build_net_affinity();
    }

    // Block-block net weights, then item-item / per-island member affinities for T2 moves.
    void build_net_affinity() {
        const int n = p_.n();
        block_aff_.assign(static_cast<size_t>(n) * n, 0.0);
        for (const B2BNet& e : p_.b2b) {
            block_aff_[e.a * n + e.b] += e.w;
            block_aff_[e.b * n + e.a] += e.w;
        }
        const int m = static_cast<int>(items_.size());
        item_aff_.assign(static_cast<size_t>(m) * m, 0.0);
        item_gp_xy_.assign(static_cast<size_t>(m) * 2, 0.0);
        auto item_blocks = [&](int it, std::vector<int>& out) {
            out.clear();
            if (items_[it].block >= 0) out.push_back(items_[it].block);
            else if (items_[it].island >= 0) out = islands_[items_[it].island].members;
        };
        std::vector<int> ba, bb;
        for (int a = 0; a < m; ++a) {
            item_blocks(a, ba);
            for (int b = a + 1; b < m; ++b) {
                item_blocks(b, bb);
                double w = 0;
                for (int i : ba)
                    for (int j : bb) w += block_aff_[i * n + j];
                item_aff_[a * m + b] = item_aff_[b * m + a] = w;
            }
        }
        island_aff_.resize(islands_.size());
        island_gp_xy_.resize(islands_.size());
        for (size_t ii = 0; ii < islands_.size(); ++ii) {
            const Island& isl = islands_[ii];
            const int k = static_cast<int>(isl.members.size());
            island_aff_[ii].assign(static_cast<size_t>(k) * k, 0.0);
            island_gp_xy_[ii].assign(static_cast<size_t>(k) * 2, 0.0);
            for (int a = 0; a < k; ++a)
                for (int b = a + 1; b < k; ++b) {
                    const double w = block_aff_[isl.members[a] * n + isl.members[b]];
                    island_aff_[ii][a * k + b] = island_aff_[ii][b * k + a] = w;
                }
        }
    }

    TreeMover::MoveHint forest_hint() const {
        TreeMover::MoveHint h;
        if (!opt_.net_aware_moves || item_aff_.empty()) return h;
        h.affinity = item_aff_.data();
        h.n = static_cast<int>(items_.size());
        h.gp_xy = item_gp_xy_.empty() ? nullptr : item_gp_xy_.data();
        h.prob = opt_.net_aware_prob;
        return h;
    }
    TreeMover::MoveHint island_hint(int ii) const {
        TreeMover::MoveHint h;
        if (!opt_.net_aware_moves || ii < 0 || ii >= static_cast<int>(island_aff_.size())) return h;
        h.affinity = island_aff_[ii].data();
        h.n = static_cast<int>(islands_[ii].members.size());
        h.gp_xy = island_gp_xy_[ii].empty() ? nullptr : island_gp_xy_[ii].data();
        h.prob = opt_.net_aware_prob;
        return h;
    }

    SAResult run() {
        const auto start = Clock::now();
        SAResult res;
        aspect_ = opt_.aspect;
        double A = (1 + opt_.init_whitespace) * block_area_;
        set_outline(A);
        if (forest_.size() == 0) {  // everything preplaced (or corner-pinned)
            evaluate();
            res.placement = placement_;
            res.tree_of.assign(p_.n(), -1);
            res.stats.found_feasible = true;
            return res;
        }
        const int n = static_cast<int>(movable_count_);

        penalty_ = opt_.penalty;
        double penalty_base = opt_.penalty;
        Eval cur = evaluate();
        hpwl_ref_ = std::max(cur.hpwl, 1e-9);

        // Initial temperature from a random walk: accept the mean uphill move w.p. 0.8.
        double up_sum = 0;
        int up_cnt = 0;
        for (int i = 0; i < std::max(100, 4 * n); ++i) {
            const double before = cost(cur);
            save();
            if (!perturb()) continue;
            cur = evaluate();
            const double d = cost(cur) - before;
            if (d > 0) {
                up_sum += d;
                ++up_cnt;
            }
        }
        const double t0 = up_cnt ? -(up_sum / up_cnt) / std::log(0.8) : 1e-3;
        res.stats.t0 = t0;
        // Global placement seeds the forest; SA then starts cooler so it refines the seed
        // instead of scrambling it.
        if (opt_.gp_init && opt_.gp_whitespace >= 0) set_outline((1 + opt_.gp_whitespace) * block_area_);
        const bool gp = opt_.gp_init && gp_seed();

        const long budget = std::max<long>(1, static_cast<long>(opt_.moves_per_block * n));
        const int phases = std::max(1, opt_.phases);
        const long phase_moves = std::max<long>(1, budget / phases);
        const long stage_len = std::max<long>(20, std::min<long>(5L * n, phase_moves / 10));
        double lo = 0, hi = 0;  // largest infeasible / smallest feasible outline area
        bool last_failed = false;
        bool pins_broken = false;
        int pinned_failures = 0;
        if (gp && opt_.gp_fit_outline) {
            // Fit first: grow the outline (no SA) until the start seed packs without overflow
            // or LB/RT overlap, so the first phase is feasible and the loop only shrinks.
            for (int k = 0; k < 60 && !evaluate().feasible(); ++k) {
                if (w_pin_ > 0 && h_pin_ > 0) pins_broken = true;
                A = W_ * H_ * 1.05;
                set_outline(A, pins_broken);
            }
            res.stats.fit_area = W_ * H_;
        }

        for (int ph = 0; ph < phases; ++ph) {
            // Temperature: one continuous schedule, or per-phase t_hi -> t_final with a
            // near-frozen restart after a feasible phase and a real reheat after a failed one.
            double t_hi, t_lo;
            if (opt_.continuous_schedule) {
                t_hi = t0 * std::pow(opt_.t_final, double(ph) / phases);
                t_lo = t0 * std::pow(opt_.t_final, double(ph + 1) / phases);
            } else {
                t_hi = ph == 0 ? (gp ? opt_.gp_t_start : 1.0) * t0
                               : (last_failed ? opt_.reheat_on_fail : opt_.reheat) * t0;
                t_lo = opt_.t_final * t0;
            }
            const long stages = std::max<long>(1, phase_moves / stage_len);
            const double alpha = std::pow(t_lo / t_hi, 1.0 / stages);
            // The penalty ramps over the phase so each phase ends favoring feasibility
            // (HPWL rewards LB/RT overlap, so a fixed weight can settle at an infeasible state).
            const double ramp = std::pow(opt_.penalty_ramp, 1.0 / stages);
            penalty_ = penalty_base;
            double T = t_hi;
            cur = evaluate();
            double cur_cost = cost(cur);
            Candidate phase_best;
            bool phase_feasible = false;
            double min_violation = cur.violation;
            measure_need(cur);
            if (cur.feasible()) offer(cur, phase_best, phase_feasible);

            for (long st = 0; st < stages; ++st) {
                for (long k = 0; k < stage_len; ++k) {
                    save();
                    if (!perturb()) continue;
                    const Eval e = evaluate();
                    const double c = cost(e);
                    ++res.stats.moves;
                    if (c - cur_cost <= 0 || rng_.uniform() < std::exp(-(c - cur_cost) / T)) {
                        cur = e;
                        cur_cost = c;
                        ++res.stats.accepted;
                        if (e.violation < min_violation) {
                            min_violation = e.violation;
                            measure_need(e);
                        }
                        if (cur.feasible()) offer(cur, phase_best, phase_feasible);
                    } else {
                        restore();
                    }
                }
                T *= alpha;
                penalty_ *= ramp;
                cur_cost = cost(cur);
            }

            last_failed = !phase_feasible;
            res.stats.phases.push_back(
                {W_, H_, phase_feasible, phase_feasible ? phase_best.hpwl : 0, min_violation});
            const double A_now = W_ * H_;
            if (phase_feasible) {
                candidates_.push_back(std::move(phase_best));
                hpwl_ref_ = std::min(hpwl_ref_, candidates_.back().hpwl);
                hi = (hi == 0) ? A_now : std::min(hi, A_now);
                penalty_base = std::max(opt_.penalty, 0.7 * penalty_base);
            } else {
                penalty_base *= 2;  // failed phase: start the next one with a stronger penalty
                lo = std::max(lo, A_now);
                // Fully pinned outline: release a pin (allow growth) only after `pin_patience`
                // failed phases there; the pinned outline is usually the GT bbox itself.
                if (w_pin_ > 0 && h_pin_ > 0 && !pins_broken && ++pinned_failures >= opt_.pin_patience)
                    pins_broken = true;
            }
            if (!phase_feasible && opt_.grow_mode > 0) adapt_aspect(pins_broken);
            if (lo > 0 && hi > 0) A = std::sqrt(lo * hi);
            else if (hi > 0) A = hi * opt_.outline_shrink;
            else A = grow_area(A_now, pins_broken);
            set_outline(A, pins_broken);

            if (opt_.time_limit > 0 &&
                std::chrono::duration<double>(Clock::now() - start).count() > opt_.time_limit)
                break;
        }

        evaluate();
        res.last_state = placement_;
        res.last_w = W_;
        res.last_h = H_;

        // Choose among per-phase best feasible solutions with the official trade-off.
        if (!candidates_.empty()) {
            double h_best = candidates_[0].hpwl;
            for (const auto& c : candidates_) h_best = std::min(h_best, c.hpwl);
            auto score = [&](const Candidate& c) {
                return c.hpwl / h_best + c.area / area_ref_ + viol_weight_ * c.bviol;
            };
            const Candidate* best = &candidates_[0];
            for (const auto& c : candidates_)
                if (score(c) < score(*best)) best = &c;
            res.placement = best->pl;
            res.tree_of = best->tree_of;
            res.stats.best_hpwl = best->hpwl;
            res.stats.best_area = best->area;
            res.stats.found_feasible = true;
        }
        res.stats.seconds = std::chrono::duration<double>(Clock::now() - start).count();
        res.stats.req_rejects = req_rejects_;
        res.stats.gp_hpwl = gp_hpwl_;
        res.stats.seed_hpwl = seed_hpwl_;
        res.stats.seed_area = seed_area_;
        res.stats.seed_violation = seed_violation_;
        res.stats.seed_placement = seed_pl_;
        res.stats.gp_placement = gp_pl_;
        res.stats.seed_tree_of = seed_tree_;
        res.stats.seed_W = seed_W_;
        res.stats.gp_exact_links = gp_exact_links_;
        for (int q = 0; q < 4; ++q) {
            res.stats.diag_ext.push_back(gp_ext_[q]);
            res.stats.diag_ext.push_back(cmp_ext_[0][q]);
            res.stats.diag_ext.push_back(cmp_ext_[1][q]);
            res.stats.diag_ext.push_back(conv_ext_[q]);
        }
        res.stats.gp_fallback_links = gp_fallback_links_;
        res.stats.seed_H = seed_H_;
        if (opt_.verbose) log(res);
        return res;
    }

private:
    // ---- Items and requirements -------------------------------------------------------------
    // Forest frames: tree 0 = LB (column L, row B), tree 1 = RT (column R, row T).
    // Corners: TL frame (column L, row T), BR frame (column R, row B). Required sides map to
    // a placement: none -> any tree; L / B / L+B -> LB column / row / root; R / T / R+T ->
    // RT column / row / root; L+T -> TL corner; R+B -> BR corner. Conflicts (L+R, T+B, a
    // corner or root already taken) give up the side with fewer members needing it.
    void make_items(const std::vector<int>& movable) {
        movable_count_ = movable.size();
        std::map<int, std::vector<int>> clusters;
        std::vector<int> singles;
        for (int b : movable) {
            if (opt_.use_islands && p_.blocks[b].cluster > 0) clusters[p_.blocks[b].cluster].push_back(b);
            else singles.push_back(b);
        }
        // Clusters with a preplaced member become anchored islands when every coded movable
        // member needs only edges the anchor touches (then the island's column / row lie on
        // those edges); otherwise anchoring would cost one boundary violation per such
        // member, more than the one grouping violation of a separate island (M4 behavior).
        if (opt_.use_islands && opt_.anchored_islands) {
            std::map<int, std::vector<int>> prep;
            for (int b : obstacles_)
                if (p_.blocks[b].cluster > 0) prep[p_.blocks[b].cluster].push_back(b);
            for (auto& [id, pm] : prep) {
                auto itc = clusters.find(id);
                if (itc == clusters.end()) continue;
                const int anchor = pm[0];
                const Rect& t = p_.blocks[anchor].target;
                const int code = p_.blocks[anchor].boundary;
                int touch = (t.x == 0 ? kLeft : 0) | (t.y == 0 ? kBottom : 0);
                if ((code & kRight) && t.x2() == w_pin_) touch |= kRight;
                if ((code & kTop) && t.y2() == h_pin_) touch |= kTop;
                int need = 0;
                bool ok = true;
                for (int b : itc->second) {
                    const int c = constrained_ ? p_.blocks[b].boundary : 0;
                    if (c & ~touch) ok = false;                         // an edge the anchor misses
                    if ((c & (kLeft | kRight)) && (c & (kTop | kBottom))) ok = false;  // corner
                    need |= c;
                }
                if ((need & kLeft) && (need & kRight)) ok = false;
                if ((need & kTop) && (need & kBottom)) ok = false;
                if (!ok) continue;
                Island isl;
                isl.anchored = true;
                for (int f = 0; f < 4; ++f) {
                    const Frame fr = static_cast<Frame>(f);
                    const int hs = need & (kLeft | kRight), vs = need & (kTop | kBottom);
                    if ((hs && column_side(fr) != hs) || (vs && row_side(fr) != vs)) continue;
                    isl.frames.push_back(fr);
                }
                isl.members.push_back(anchor);
                isl.req.push_back(Req{0, true, true});  // the anchor: locked root
                isl.keep_floor.push_back(0);
                for (int b : itc->second) {
                    const int c = constrained_ ? p_.blocks[b].boundary : 0;
                    const bool col = (c & (kLeft | kRight)) != 0, row = (c & (kTop | kBottom)) != 0;
                    isl.members.push_back(b);
                    isl.req.push_back(Req{0, row, col});
                    isl.keep_floor.push_back(row);
                }
                isl.fixed_extra.assign(pm.begin() + 1, pm.end());
                isl.frame = isl.frames[0];
                const Frame pref = initial_frame(t);
                for (Frame fr : isl.frames)
                    if (fr == pref) isl.frame = fr;
                Item it;
                it.island = static_cast<int>(islands_.size());
                it.anchored = true;
                items_.push_back(it);
                islands_.push_back(std::move(isl));
                clusters.erase(itc);
            }
        }
        std::vector<std::vector<int>> groups;
        for (auto& [id, mem] : clusters) {
            if (mem.size() >= 2) groups.push_back(mem);
            else singles.push_back(mem[0]);
        }
        bool lb_root = false, rt_root = false, tl = false, br = false;
        auto side_count = [&](const std::vector<int>& mem, int bit) {
            int c = 0;
            for (int b : mem) c += (p_.blocks[b].boundary & bit) ? 1 : 0;
            return c;
        };

        // Single corner blocks first: they are unique per case and have nowhere else to go.
        std::vector<int> rest;
        for (int b : singles) {
            const int code = constrained_ ? p_.blocks[b].boundary : 0;
            Item it;
            it.block = b;
            if (code == (kTop | kLeft) && !tl) { tl = true; it.corner = int(Frame::kTL); }
            else if (code == (kBottom | kRight) && !br) { br = true; it.corner = int(Frame::kBR); }
            else if (code == (kBottom | kLeft) && !lb_root) { lb_root = true; it.req = {0, true, true}; }
            else if (code == (kTop | kRight) && !rt_root) { rt_root = true; it.req = {1, true, true}; }
            else { rest.push_back(b); continue; }
            items_.push_back(it);
        }

        // Islands, most boundary-constrained first.
        auto n_coded = [&](const std::vector<int>& g) {
            int c = 0;
            for (int x : g) c += p_.blocks[x].boundary != 0;
            return c;
        };
        std::stable_sort(groups.begin(), groups.end(),
                         [&](const auto& a, const auto& b) { return n_coded(a) > n_coded(b); });
        for (auto& mem : groups) {
            int sides = 0;
            if (constrained_)
                for (int b : mem) sides |= p_.blocks[b].boundary;
            auto drop_fewer = [&](int a, int b) {
                sides &= ~(side_count(mem, a) < side_count(mem, b) ? a : b);
            };
            if ((sides & kLeft) && (sides & kRight)) drop_fewer(kLeft, kRight);
            if ((sides & kTop) && (sides & kBottom)) drop_fewer(kTop, kBottom);
            const bool taken = (sides == (kLeft | kBottom) && lb_root) ||
                               (sides == (kRight | kTop) && rt_root) ||
                               (sides == (kLeft | kTop) && tl) || (sides == (kRight | kBottom) && br);
            if (taken) drop_fewer(sides & (kLeft | kRight), sides & (kTop | kBottom));

            Island isl;
            isl.members = mem;
            Item it;
            it.island = static_cast<int>(islands_.size());
            Frame f = Frame::kLB;
            if (sides == (kLeft | kTop)) { tl = true; it.corner = int(Frame::kTL); f = Frame::kTL; }
            else if (sides == (kRight | kBottom)) { br = true; it.corner = int(Frame::kBR); f = Frame::kBR; }
            else if (sides == (kLeft | kBottom)) { lb_root = true; it.req = {0, true, true}; }
            else if (sides == (kRight | kTop)) { rt_root = true; it.req = {1, true, true}; f = Frame::kRT; }
            else if (sides == kLeft) it.req = {0, false, true};
            else if (sides == kBottom) it.req = {0, true, false};
            else if (sides == kRight) { it.req = {1, false, true}; f = Frame::kRT; }
            else if (sides == kTop) { it.req = {1, true, false}; f = Frame::kRT; }
            // Members: column side -> island column, row side -> island row (if kept).
            const int cs = column_side(f) & sides, rs = row_side(f) & sides;
            bool root_used = false;
            for (int b : mem) {
                const int code = p_.blocks[b].boundary;
                Req r{0, (code & rs) != 0, (code & cs) != 0};
                if (r.locked()) {
                    if (root_used) r.row = false;  // only one member can be the island root
                    root_used = true;
                }
                isl.req.push_back(r);
            }
            items_.push_back(it);
            islands_.push_back(std::move(isl));
        }

        // Remaining single blocks.
        for (int b : rest) {
            const int code = constrained_ ? p_.blocks[b].boundary : 0;
            Item it;
            it.block = b;
            if (code & kLeft) it.req = {0, false, true};
            else if (code & kBottom) it.req = {0, true, false};
            else if (code & kRight) it.req = {1, false, true};
            else if (code & kTop) it.req = {1, true, false};
            items_.push_back(it);
        }
    }

    // ---- Global placement seed -----------------------------------------------------------------
    // Place the forest items analytically at the current outline (fixed: preplaced blocks,
    // corner items, anchored islands), then rebuild the forest so packing follows that
    // arrangement. Soft blocks start near-square. Returns false (forest unchanged) if the
    // positions cannot give every tree a root.
    bool gp_seed() {
        for (int v : shapes_.mutable_vars()) {
            const Shape d = shapes_.dims(v);
            shapes_.set_width(v, std::sqrt(d.w * d.h));
        }
        if (opt_.gp_edge_fill > 0) {
            if (opt_.gp_edge_obs) evaluate();  // obstacle positions for the edge budget
            fit_edges();
        }
        evaluate();      // positions of the fixed parts + last_obstacles_
        build_geoms();   // local island geometry (evaluate may have packed roots in place)

        std::vector<int> forest_items;
        for (int it = 0; it < static_cast<int>(items_.size()); ++it)
            if (items_[it].in_forest()) forest_items.push_back(it);
        const int m = static_cast<int>(forest_items.size());
        std::vector<int> owner(p_.n(), -1);
        std::vector<Point> off(p_.n(), Point{0, 0});
        std::vector<GPItem> gi(m);
        for (int k = 0; k < m; ++k) {
            const int it = forest_items[k];
            const ItemGeom& g = geoms_[it];
            gi[k].w = g.w;
            gi[k].h = g.h;
            const Req& r = items_[it].req;
            if (r.tree >= 0 && constrained_) {
                if (r.col) gi[k].pull |= r.tree == 0 ? kLeft : kRight;
                if (r.row) gi[k].pull |= r.tree == 0 ? kBottom : kTop;
            }
            for (size_t j = 0; j < g.rects.size(); ++j) {
                const int b = g.blocks[j];
                owner[b] = k;
                off[b] = {g.rects[j].x + g.rects[j].w / 2 - g.w / 2, g.rects[j].y + g.rects[j].h / 2 - g.h / 2};
            }
        }
        auto center = [&](int b) {
            const Rect& r = placement_[b];
            return Point{r.x + r.w / 2, r.y + r.h / 2};
        };
        std::vector<GPNet> nets;
        for (const B2BNet& e : p_.b2b) {
            int a = e.a, b = e.b;
            if (owner[a] < 0) std::swap(a, b);
            if (owner[a] < 0 || owner[a] == owner[b]) continue;  // both fixed / same item
            GPNet n;
            n.a = owner[a];
            n.ax = off[a].x;
            n.ay = off[a].y;
            n.w = e.w;
            if (owner[b] >= 0) {
                n.b = owner[b];
                n.bx = off[b].x;
                n.by = off[b].y;
            } else {
                const Point c = center(b);
                n.bx = c.x;
                n.by = c.y;
            }
            nets.push_back(n);
        }
        for (const P2BNet& e : p_.p2b) {
            if (owner[e.block] < 0) continue;
            GPNet n;
            n.a = owner[e.block];
            n.ax = off[e.block].x;
            n.ay = off[e.block].y;
            n.bx = p_.pins[e.pin].x;
            n.by = p_.pins[e.pin].y;
            n.w = e.w;
            nets.push_back(n);
        }
        GPOptions go;
        go.iters = opt_.gp_iters;
        go.lambda_max = opt_.gp_lambda_max;
        go.seed = opt_.seed;
        std::vector<int> corner_of(m, -1);
        GPResult g;
        if (opt_.gp_corner_pull > 0 && n_trees_ > 1) {
            // Tree-aware: spread first, assign each item a tree, then pull it to that corner.
            go.f_end = 0.5;
            g = global_place(gi, nets, last_obstacles_, W_, H_, go);
            for (int k = 0; k < m; ++k) {
                const int rt = items_[forest_items[k]].req.tree;
                corner_of[k] = gi[k].corner =
                    rt >= 0 ? rt : (g.center[k].x / W_ + g.center[k].y / H_ < 1 ? 0 : 1);
            }
            const std::vector<Point> c0 = g.center;
            go.f_begin = 0.5;
            go.f_end = 1;
            go.init = &c0;
            go.corner_pull = opt_.gp_corner_pull;
            g = global_place(gi, nets, last_obstacles_, W_, H_, go);
        } else {
            g = global_place(gi, nets, last_obstacles_, W_, H_, go);
        }
        gp_wl_ = g.wl;
        gp_overlap_ = g.overlap;
        {
            Placement tmp = placement_;
            for (int k = 0; k < m; ++k)
                for (int b : geoms_[forest_items[k]].blocks) {
                    const Shape sh = shapes_.shape(b);
                    tmp[b] = Rect{g.center[k].x + off[b].x - sh.w / 2, g.center[k].y + off[b].y - sh.h / 2, sh.w, sh.h};
                }
            gp_hpwl_ = hpwl(p_, tmp).total();
            gp_pl_ = std::move(tmp);
        }
        // T2: remember GP centers for net-aware reinsertion (forest items + island members).
        if (opt_.net_aware_moves && !item_gp_xy_.empty()) {
            for (int k = 0; k < m; ++k) {
                const int it = forest_items[k];
                item_gp_xy_[2 * it] = g.center[k].x;
                item_gp_xy_[2 * it + 1] = g.center[k].y;
            }
            for (size_t ii = 0; ii < islands_.size(); ++ii) {
                const Island& isl = islands_[ii];
                for (size_t a = 0; a < isl.members.size(); ++a) {
                    const int b = isl.members[a];
                    const int own = owner[b];
                    if (own >= 0) {
                        island_gp_xy_[ii][2 * a] = g.center[own].x + off[b].x;
                        island_gp_xy_[ii][2 * a + 1] = g.center[own].y + off[b].y;
                    } else {
                        const Point c = center(b);
                        island_gp_xy_[ii][2 * a] = c.x;
                        island_gp_xy_[ii][2 * a + 1] = c.y;
                    }
                }
            }
        }

        // Tree per item: required, else the corner it is closer to.
        std::vector<int> tree_of(items_.size(), 0);
        std::vector<std::vector<Rect>> frame_rect(n_trees_, std::vector<Rect>(items_.size()));
        std::vector<int> count(n_trees_, 0);
        for (int k = 0; k < m; ++k) {
            const int it = forest_items[k];
            const Rect wr{g.center[k].x - gi[k].w / 2, g.center[k].y - gi[k].h / 2, gi[k].w, gi[k].h};
            for (int t = 0; t < n_trees_; ++t) frame_rect[t][it] = to_frame(wr, t == 0 ? Frame::kLB : Frame::kRT, W_, H_);
            const int req_t = items_[it].req.tree;
            tree_of[it] = req_t >= 0 ? req_t : corner_of[k] >= 0 ? corner_of[k]
                        : (n_trees_ == 1 || g.center[k].x / W_ + g.center[k].y / H_ < 1) ? 0 : 1;
            ++count[tree_of[it]];
        }
        for (int t = 0; t < n_trees_; ++t) {
            if (count[t] > 0) continue;
            int pick = -1;  // the free item closest to tree t's corner
            for (int it : forest_items)
                if (items_[it].req.tree < 0 && count[tree_of[it]] > 1 &&
                    (pick < 0 || frame_rect[t][it].x + frame_rect[t][it].y <
                                     frame_rect[t][pick].x + frame_rect[t][pick].y))
                    pick = it;
            if (pick < 0) return false;
            --count[tree_of[pick]];
            tree_of[pick] = t;
            ++count[t];
        }
        for (int t = 0; t < n_trees_ && t < 2; ++t) {
            std::vector<Rect> rs, ob;
            for (int it : forest_items)
                if (tree_of[it] == t) rs.push_back(frame_rect[t][it]);
            double gx = 0, gy = 0;
            for (const Rect& q : rs) {
                gx = std::max(gx, q.x2());
                gy = std::max(gy, q.y2());
            }
            gp_ext_[2 * t] = gx / W_;
            gp_ext_[2 * t + 1] = gy / H_;
            for (const Rect& o : last_obstacles_) ob.push_back(to_frame(o, t == 0 ? Frame::kLB : Frame::kRT, W_, H_));
            for (int k = 0; k < 2; ++k) {
                std::vector<Rect> c = rs;
                constraint_compact(c, k ? ob : std::vector<Rect>{});
                double xm = 0, ym = 0;
                for (const Rect& q : c) {
                    xm = std::max(xm, q.x2());
                    ym = std::max(ym, q.y2());
                }
                cmp_ext_[k][2 * t] = xm / W_;
                cmp_ext_[k][2 * t + 1] = ym / H_;
            }
        }
        if (opt_.gp_convert >= 2) {  // legalize + compact each tree toward its corner
            for (int t = 0; t < n_trees_; ++t) {
                std::vector<int> its;
                std::vector<Rect> rs;
                for (int it : forest_items)
                    if (tree_of[it] == t) {
                        its.push_back(it);
                        rs.push_back(frame_rect[t][it]);
                    }
                std::vector<Rect> ob;
                for (const Rect& o : last_obstacles_) ob.push_back(to_frame(o, t == 0 ? Frame::kLB : Frame::kRT, W_, H_));
                constraint_compact(rs, ob);
                for (size_t q = 0; q < its.size(); ++q) frame_rect[t][its[q]] = rs[q];
            }
        }
        // Exact extraction (gp_convert 2 / 3): in a compacted layout every item's x is 0 or
        // the right edge of another item, so the lowest item of each x is a left child of an
        // item ending at that x, and the others are right children of the next lower item
        // with the same x. Items whose link breaks a requirement fall back to insertion.
        std::vector<std::pair<int, bool>> links;
        if (opt_.gp_convert == 2 || opt_.gp_convert == 3) {
            links.assign(items_.size(), {-1, false});
            for (int t = 0; t < n_trees_; ++t) {
                const auto& R = frame_rect[t];
                std::vector<int> its;
                for (int it : forest_items)
                    if (tree_of[it] == t) its.push_back(it);
                for (int j : its) {
                    int below = -1, host = -1;
                    for (int i : its) {
                        if (i == j) continue;
                        if (R[i].x == R[j].x && R[i].y < R[j].y && (below < 0 || R[i].y > R[below].y)) below = i;
                        if (R[i].x + R[i].w == R[j].x) {
                            const bool ok = R[i].y <= R[j].y;
                            const bool hok = host >= 0 && R[host].y <= R[j].y;
                            if (host < 0 || (ok && !hok) ||
                                (ok == hok && std::abs(R[i].y - R[j].y) < std::abs(R[host].y - R[j].y)))
                                host = i;
                        }
                    }
                    if (below >= 0) links[j] = {below, false};
                    else if (host >= 0) links[j] = {host, true};
                }
            }
        }
        const BStarTree backup = forest_;
        build_by_insertion(forest_items, tree_of, frame_rect, gp_pl_, links.empty() ? nullptr : &links);
        if (!mover_.all_fit(forest_, item_req_)) {
            forest_ = backup;
            return false;
        }
        const Eval e = evaluate();
        seed_hpwl_ = e.hpwl;
        seed_area_ = e.area;
        seed_violation_ = e.violation;
        seed_pl_ = placement_;
        seed_tree_.assign(p_.n(), -1);
        for (int b : lb_blocks_) seed_tree_[b] = 0;
        for (int b : rt_blocks_) seed_tree_[b] = 1;
        for (int b : corner_blocks_) seed_tree_[b] = 2;
        seed_W_ = W_;
        seed_H_ = H_;
        return true;
    }

    // Squared soft blocks that must touch one edge can be longer, summed along it, than the
    // edge itself (the left edge: 0.99x on average on the top-24). Flatten them (shorter
    // along the edge, within the aspect limit) until each edge's blocks fill at most
    // gp_edge_fill of it. Corner blocks (two sides) keep their shape.
    void fit_edges() {
        for (int bit : {kLeft, kRight, kBottom, kTop}) {
            const bool vertical = bit == kLeft || bit == kRight;  // length along the edge = h
            const double edge = vertical ? H_ : W_;
            double fixed_len = 0, soft_len = 0;
            std::vector<int> vars;
            std::vector<char> is_obs(p_.n(), 0);
            if (opt_.gp_edge_obs) {
                // Obstacles near this edge (preplaced, corner items, anchored islands) block
                // the boundary chain: subtract the union of their spans along the edge.
                for (const auto* v : {&obstacles_, &corner_blocks_, &anchored_blocks_})
                    for (int b : *v) is_obs[b] = 1;
                const double d = std::sqrt(block_area_ / std::max(1, p_.n()));
                std::vector<std::pair<double, double>> span;
                for (int b = 0; b < p_.n(); ++b) {
                    if (!is_obs[b]) continue;
                    const Rect& r = placement_[b];
                    const bool near = bit == kLeft ? r.x < d : bit == kRight ? r.x2() > W_ - d
                                    : bit == kBottom ? r.y < d : r.y2() > H_ - d;
                    if (!near) continue;
                    const double a0 = std::max(0.0, vertical ? r.y : r.x);
                    const double a1 = std::min(edge, vertical ? r.y2() : r.x2());
                    if (a1 > a0) span.push_back({a0, a1});
                }
                std::sort(span.begin(), span.end());
                double end = -1;
                for (const auto& [a0, a1] : span) {
                    if (a1 <= end) continue;
                    fixed_len += a1 - std::max(a0, end);
                    end = a1;
                }
            }
            for (int b = 0; b < p_.n(); ++b) {
                const Block& bl = p_.blocks[b];
                if (!(bl.boundary & bit) || bl.preplaced || is_obs[b]) continue;
                const Shape sh = shapes_.shape(b);
                const double len = vertical ? sh.h : sh.w;
                const int v = shapes_.var_of(b);
                const bool soft = std::find(shapes_.mutable_vars().begin(), shapes_.mutable_vars().end(), v) !=
                                  shapes_.mutable_vars().end();
                const bool corner = __builtin_popcount(unsigned(bl.boundary)) > 1;
                if (soft && !corner) {
                    soft_len += len;
                    vars.push_back(v);
                } else {
                    fixed_len += len;
                }
            }
            const double budget = opt_.gp_edge_fill * edge - fixed_len;
            if (soft_len <= 0 || soft_len <= budget) continue;
            const double f = std::max(budget, 0.0) / soft_len;
            std::sort(vars.begin(), vars.end());
            vars.erase(std::unique(vars.begin(), vars.end()), vars.end());
            for (int v : vars) {
                const Shape d = shapes_.dims(v);
                // vertical edge: h -> f*h, i.e. w -> w/f; horizontal edge: w -> f*w
                shapes_.set_width(v, vertical ? d.w / std::max(f, 1e-3) : d.w * f);
            }
        }
    }

    // Rebuild the forest so its packing follows target frame rects (from global placement).
    // Roots: the locked item of each tree, else the item closest to the frame origin. The
    // other items are inserted in order of x + y (frame); each tries the kGpCandidates
    // requirement-allowed child links whose anchor (left child: right of the host, right
    // child: above it) is closest to its target, packs the tree for each, and keeps the one
    // with the least: own displacement + displacement of the items already placed +
    // overflow beyond the outline.
    void build_by_insertion(const std::vector<int>& items, const std::vector<int>& tree_of,
                            const std::vector<std::vector<Rect>>& target, const Placement& gp_world,
                            const std::vector<std::pair<int, bool>>* links = nullptr) {
        const int kGpCandidates = std::max(1, opt_.gp_cands);
        const bool by_hpwl = opt_.gp_convert == 1 || opt_.gp_convert == 3;
        // HPWL scoring: placed items at their packed positions, the rest at their GP positions.
        Placement world = gp_world, trial_world;
        const double hpwl_scale = std::max(gp_hpwl_, 1e-9);
        std::vector<int> roots(n_trees_, -1);
        for (int t = 0; t < n_trees_; ++t) {
            for (int it : items)
                if (tree_of[it] == t && items_[it].req.locked()) roots[t] = it;
            if (roots[t] < 0)
                for (int it : items)
                    if (tree_of[it] == t &&
                        (roots[t] < 0 || target[t][it].x + target[t][it].y <
                                             target[t][roots[t]].x + target[t][roots[t]].y))
                        roots[t] = it;
        }
        std::vector<int> order(roots), rest;
        for (int it : items)
            if (std::find(roots.begin(), roots.end(), it) == roots.end()) rest.push_back(it);
        std::stable_sort(rest.begin(), rest.end(), [&](int a, int b) {
            const Rect &ra = target[tree_of[a]][a], &rb = target[tree_of[b]][b];
            if (links) return ra.x != rb.x ? ra.x < rb.x : ra.y < rb.y;  // hosts first
            return ra.x + ra.y < rb.x + rb.y;
        });
        order.insert(order.end(), rest.begin(), rest.end());
        forest_.init_roots(order, n_trees_);
        std::vector<int> slot_of(items_.size(), -1);
        for (size_t q = 0; q < order.size(); ++q) slot_of[order[q]] = static_cast<int>(q);

        std::vector<std::vector<Rect>> obs(n_trees_);
        for (const Rect& o : last_obstacles_)
            for (int t = 0; t < n_trees_; ++t) obs[t].push_back(to_frame(o, t == 0 ? Frame::kLB : Frame::kRT, W_, H_));
        Placement scratch(p_.n());
        std::vector<int> packed;
        std::vector<Rect> placed(items_.size());  // current packed frame rect per item
        std::vector<char> is_placed(items_.size(), 0);
        auto item_rect = [&](int it, const Placement& pl) {
            const ItemGeom& g = geoms_[it];
            const Rect& r0 = pl[g.blocks[0]];
            return Rect{r0.x - g.rects[0].x, r0.y - g.rects[0].y, g.w, g.h};
        };
        auto pack_tree = [&](const BStarTree& tr, int t) {
            PackOptions po;
            po.keep_floor = &keep_floor_;
            po.obstacles = (opt_.gp_diag & 1) ? nullptr : &obs[t];
            packed.clear();
            pack_items(tr, tr.root(t), geoms_, po, scratch, &packed);
        };
        for (int t = 0; t < n_trees_; ++t) {
            pack_tree(forest_, t);
            placed[roots[t]] = item_rect(roots[t], scratch);
            is_placed[roots[t]] = 1;
            for (int b : packed) world[b] = to_world(scratch[b], t == 0 ? Frame::kLB : Frame::kRT, W_, H_);
        }
        std::vector<BStarTree::SlotInfo> slots;
        struct Cand {
            double key;
            int host;
            bool left;
        };
        std::vector<Cand> cands;
        for (int s = n_trees_; s < static_cast<int>(order.size()); ++s) {
            const int it = order[s], t = tree_of[it];
            static const Req kFree{};
            const Req& r = (opt_.gp_diag & 2) ? kFree : item_req_[it];
            const Rect& me = target[t][it];
            forest_.slot_info(slots);
            bool linked = false;
            if (links && (*links)[it].first >= 0) {  // exact link, if it is legal
                const int host_it = (*links)[it].first;
                const bool as_left = (*links)[it].second;
                const int hs = slot_of[host_it];
                if (hs >= 0 && hs < s && slots[hs].tree == t && can_host(r, slots[hs]) &&
                    TreeMover::side_allowed(r, as_left)) {
                    forest_.attach(s, hs, as_left);
                    ++gp_exact_links_;
                    linked = true;
                }
            }
            if (!linked) {
            ++gp_fallback_links_;
            cands.clear();
            for (int h = 0; h < s; ++h) {
                if (slots[h].tree != t || !can_host(r, slots[h])) continue;
                const Rect& P = placed[forest_.block_at(h)];
                for (int side = 0; side < 2; ++side) {
                    const bool as_left = side == 0;
                    if (!TreeMover::side_allowed(r, as_left)) continue;
                    if ((opt_.gp_diag & 4) && ((!as_left && !r.col && slots[h].right_chain) ||
                                               (as_left && !r.row && slots[h].left_chain)))
                        continue;  // diagnostics: free items stay off the boundary chains
                    const double ax = as_left ? P.x2() : (slots[h].right_chain ? 0.0 : P.x);
                    const double ay = as_left ? P.y : P.y2();
                    cands.push_back({std::abs(me.x - ax) + std::abs(me.y - ay), h, as_left});
                }
            }
            if (cands.empty()) {  // unreachable requirement (should not happen)
                for (int h = 0; h < s; ++h)
                    if (slots[h].tree == t) cands.push_back({0, h, r.row || !r.col});
            }
            const int nc = std::min<int>(kGpCandidates, static_cast<int>(cands.size()));
            std::partial_sort(cands.begin(), cands.begin() + nc, cands.end(),
                              [](const Cand& a, const Cand& b) { return a.key < b.key; });
            double best_cost = 0;
            BStarTree best_tree;
            for (int c = 0; c < nc; ++c) {
                BStarTree trial = forest_;
                trial.attach(s, cands[c].host, cands[c].left);
                pack_tree(trial, t);
                double cost = 0, xmax = 0, ymax = 0;
                for (int b : packed) {
                    xmax = std::max(xmax, scratch[b].x2());
                    ymax = std::max(ymax, scratch[b].y2());
                }
                if (by_hpwl) {
                    trial_world = world;
                    for (int b : packed) trial_world[b] = to_world(scratch[b], t == 0 ? Frame::kLB : Frame::kRT, W_, H_);
                    cost = hpwl(p_, trial_world).total() / hpwl_scale +
                           opt_.gp_ov_weight * (std::max(0.0, xmax - W_) / W_ + std::max(0.0, ymax - H_) / H_);
                } else {
                    const Rect mine = item_rect(it, scratch);
                    cost += std::abs(mine.x - me.x) + std::abs(mine.y - me.y);
                    for (int h = 0; h < s; ++h) {
                        const int other = forest_.block_at(h);
                        if (slots[h].tree != t || !is_placed[other]) continue;
                        const Rect now = item_rect(other, scratch);
                        cost += 0.5 * (std::abs(now.x - placed[other].x) + std::abs(now.y - placed[other].y));
                    }
                    cost += 4 * (std::max(0.0, xmax - W_) + std::max(0.0, ymax - H_)) * std::sqrt(double(s));
                }
                if (c == 0 || cost < best_cost) {
                    best_cost = cost;
                    best_tree = std::move(trial);
                }
            }
            forest_ = std::move(best_tree);
            }
            pack_tree(forest_, t);
            for (int b : packed) world[b] = to_world(scratch[b], t == 0 ? Frame::kLB : Frame::kRT, W_, H_);
            for (int h = 0; h <= s; ++h)  // slots 0..s are attached; refresh tree t's rects
                if (h == s || slots[h].tree == t) placed[forest_.block_at(h)] = item_rect(forest_.block_at(h), scratch);
            is_placed[it] = 1;
        }
        for (int t = 0; t < n_trees_ && t < 2; ++t) {
            pack_tree(forest_, t);
            double xm = 0, ym = 0;
            for (int b : packed) {
                xm = std::max(xm, scratch[b].x2());
                ym = std::max(ym, scratch[b].y2());
            }
            conv_ext_[2 * t] = xm / W_;
            conv_ext_[2 * t + 1] = ym / H_;
        }
    }

    // Grow an anchored island away from the nearest edges of the (estimated) outline.
    Frame initial_frame(const Rect& anchor) const {
        const double side = std::sqrt((1 + opt_.init_whitespace) * block_area_);
        const bool left_free = anchor.x > side - anchor.x2();      // more room on the left
        const bool down_free = anchor.y > side - anchor.y2();      // more room below
        if (!left_free && !down_free) return Frame::kLB;  // grow right / up
        if (left_free && down_free) return Frame::kRT;
        return left_free ? Frame::kBR : Frame::kTL;
    }

    // ---- Outline ------------------------------------------------------------------------------
    // Outline the current (evaluated) state would need: each tree's extent from its corner,
    // plus the overlap area (LB/RT and corner items) that has no single direction.
    void measure_need(const Eval& e) {
        double nw = W_, nh = H_;
        for (int b : lb_blocks_) {
            nw = std::max(nw, placement_[b].x2());
            nh = std::max(nh, placement_[b].y2());
        }
        for (int b : anchored_blocks_) {
            nw = std::max(nw, placement_[b].x2());
            nh = std::max(nh, placement_[b].y2());
        }
        for (int b : rt_blocks_) {
            nw = std::max(nw, W_ - placement_[b].x);
            nh = std::max(nh, H_ - placement_[b].y);
        }
        need_w_ = nw;
        need_h_ = nh;
        need_ov_ = e.overlap;
    }
    bool w_pinned(bool pins_broken) const { (void)pins_broken; return w_pin_ > 0; }
    bool h_pinned(bool pins_broken) const { return h_pin_ > 0 && !(pins_broken && w_pin_ > 0); }
    // Needed growth factors per side (1 on a pinned side), the overlap spread over both.
    void need_factors(bool pins_broken, double& fx, double& fy) const {
        fx = w_pinned(pins_broken) ? 1.0 : std::max(1.0, need_w_ / W_);
        fy = h_pinned(pins_broken) ? 1.0 : std::max(1.0, need_h_ / H_);
        const double a = W_ * fx * H_ * fy;
        const double g = (a + need_ov_) / a;  // overlap: grow the free sides evenly
        const bool fw = !w_pinned(pins_broken), fh = !h_pinned(pins_broken);
        if (fw && fh) { fx *= std::sqrt(g); fy *= std::sqrt(g); }
        else if (fw) fx *= g;
        else if (fh) fy *= g;
    }
    void adapt_aspect(bool pins_broken) {
        if (opt_.grow_mode < 2) return;
        double fx, fy;
        need_factors(pins_broken, fx, fy);
        if (opt_.grow_mode == 2) {  // fixed x1.05 area, split by the log of the needed factors
            const double lx = std::log(fx), ly = std::log(fy);
            const double g = std::log(1.05);
            if (lx + ly > 1e-12) { fx = std::exp(g * lx / (lx + ly)); fy = std::exp(g * ly / (lx + ly)); }
            else fx = fy = std::sqrt(1.05);
        }
        aspect_ = (W_ * fx) / (H_ * fy);
    }
    double grow_area(double A_now, bool pins_broken) const {
        if (opt_.grow_mode == 0 || opt_.grow_mode == 2) return A_now * 1.05;
        double fx, fy;
        need_factors(pins_broken, fx, fy);
        return A_now * std::clamp(fx * fy, opt_.grow_min, std::max(opt_.grow_min, opt_.grow_cap));
    }

    void set_outline(double A, bool pins_broken = false) {
        const bool wp = w_pin_ > 0, hp = h_pin_ > 0 && !(pins_broken && wp);
        double W, H;
        if (wp && hp) {
            W = w_pin_;
            H = h_pin_;
        } else if (wp) {
            W = w_pin_;
            H = std::max(h_min_, A / W);
        } else if (hp) {
            H = h_pin_;
            W = std::max(w_min_, A / H);
        } else {
            // Target aspect first; if one side hits its lower bound, give the other side
            // A / bound so the outline area still follows A.
            W = std::sqrt(A * aspect_);
            H = A / W;
            if (H < h_min_) {
                H = h_min_;
                W = std::max(w_min_, A / H);
            } else if (W < w_min_) {
                W = w_min_;
                H = std::max(h_min_, A / W);
            }
        }
        W_ = snap_up(W);
        H_ = snap_up(H);
    }

    double cost(const Eval& e) const {
        return e.hpwl / hpwl_ref_ + opt_.area_weight * e.area / area_ref_ +
               penalty_ * e.violation / area_ref_ + viol_weight_ * e.bviol;
    }

    // ---- Evaluation ---------------------------------------------------------------------------
    void build_geoms() {
        for (size_t it = 0; it < items_.size(); ++it) {
            ItemGeom& g = geoms_[it];
            if (items_[it].block >= 0) {
                const Shape s = shapes_.shape(items_[it].block);
                g.rects.assign(1, Rect{0, 0, s.w, s.h});
                g.blocks.assign(1, items_[it].block);
                g.w = s.w;
                g.h = s.h;
            } else if (!items_[it].anchored) {
                Island& isl = islands_[items_[it].island];
                member_shapes_.resize(isl.members.size());
                for (size_t k = 0; k < isl.members.size(); ++k)
                    member_shapes_[k] = shapes_.shape(isl.members[k]);
                pack_island(isl.tree, isl.members, member_shapes_, g);
            }
        }
    }

    Eval evaluate() {
        build_geoms();
        in_place_split_ = 0;
        lb_blocks_.clear();
        rt_blocks_.clear();
        corner_blocks_.clear();
        obs_world_.clear();
        for (int b : obstacles_) {
            placement_[b] = p_.blocks[b].target;
            obs_world_.push_back(placement_[b]);
        }
        // Corner items sit at the corner of their frame; if a preplaced block is in the way,
        // they slide along the column edge (frame raise: TL down along x = 0, BR up along x = W).
        for (size_t it = 0; it < items_.size(); ++it) {
            if (items_[it].corner < 0) continue;
            const Frame f = static_cast<Frame>(items_[it].corner);
            obs_frame_.clear();
            for (int o : obstacles_) obs_frame_.push_back(to_frame(p_.blocks[o].target, f, W_, H_));
            if (opt_.in_place_islands && items_[it].island >= 0 &&
                in_place_geom(islands_[items_[it].island], obs_frame_, geoms_[it])) {
                // Corner island packed in place in the corner frame around the obstacles.
                for (size_t k = 0; k < geoms_[it].rects.size(); ++k) {
                    const int b = geoms_[it].blocks[k];
                    placement_[b] = to_world(geoms_[it].rects[k], f, W_, H_);
                    obs_world_.push_back(placement_[b]);
                    corner_blocks_.push_back(b);
                }
                continue;
            }
            // Single corner block (or rigid island): slide along the column edge if a
            // preplaced block is in the way (TL down along x = 0, BR up along x = W).
            const ItemGeom& g = geoms_[it];
            double y = 0;
            for (bool moved = true; moved;) {
                moved = false;
                for (const Rect& r : g.rects)
                    for (int o : obstacles_) {
                        const Rect of = to_frame(p_.blocks[o].target, f, W_, H_);
                        const Rect cand{r.x, y + r.y, r.w, r.h};
                        if (overlaps(cand, of)) {
                            y += of.y2() - cand.y;
                            moved = true;
                        }
                    }
            }
            for (size_t k = 0; k < g.rects.size(); ++k) {
                const Rect r{g.rects[k].x, y + g.rects[k].y, g.rects[k].w, g.rects[k].h};
                placement_[g.blocks[k]] = to_world(r, f, W_, H_);
                obs_world_.push_back(placement_[g.blocks[k]]);
                corner_blocks_.push_back(g.blocks[k]);
            }
        }

        pack_anchored();

        PackOptions po;
        po.keep_floor = &keep_floor_;
        if (n_trees_ == 2) {
            obs_frame_.clear();
            for (const Rect& o : obs_world_) obs_frame_.push_back(to_frame(o, Frame::kRT, W_, H_));
            po.obstacles = &obs_frame_;
            po.root_prepacked = prepack_root(1, obs_frame_);
            pack_items(forest_, forest_.root(1), geoms_, po, placement_, &rt_blocks_);
            for (int b : rt_blocks_) placement_[b] = to_world(placement_[b], Frame::kRT, W_, H_);
            if (opt_.mode == PackMode::kSequential)
                for (int b : rt_blocks_) obs_world_.push_back(placement_[b]);
        }
        po.obstacles = &obs_world_;
        last_obstacles_ = obs_world_;  // world obstacles of this evaluation (corner-fit move)
        po.root_prepacked = prepack_root(0, obs_world_);
        pack_items(forest_, forest_.root(0), geoms_, po, placement_, &lb_blocks_);

        Eval e;
        e.hpwl = hpwl(p_, placement_).total();
        e.area = bounding_box(placement_).area();
        // Measured against the outline, which equals the bbox in every feasible two-tree state
        // (the bbox of an overflowing state would make the term noisy).
        for (int i : coded_) {
            const int code = p_.blocks[i].boundary;
            const Rect& r = placement_[i];
            if (((code & kLeft) && std::abs(r.x) >= kEps) ||
                ((code & kRight) && std::abs(r.x2() - W_) >= kEps) ||
                ((code & kTop) && std::abs(r.y2() - H_) >= kEps) ||
                ((code & kBottom) && std::abs(r.y) >= kEps))
                ++e.bviol;
        }
        for (int b : lb_blocks_) e.violation += overflow_area(placement_[b], W_, H_);
        for (int b : rt_blocks_) e.violation += overflow_area(placement_[b], W_, H_);
        if (opt_.mode == PackMode::kOverlap)
            for (int a : lb_blocks_)
                for (int b : rt_blocks_) e.overlap += overlap_area(placement_[a], placement_[b]);
        for (int a : corner_blocks_) {  // pinned corners vs outline and preplaced blocks
            e.violation += overflow_area(placement_[a], W_, H_);
            for (int o : obstacles_) e.overlap += overlap_area(placement_[a], placement_[o]);
        }
        for (int a : anchored_blocks_) e.violation += overflow_area(placement_[a], W_, H_);
        // Anchored islands: members route around obstacles, which voids the clamp proof,
        // so count split clusters (exact rule) and price them like any soft violation.
        e.bviol += in_place_split_;  // priced like any soft violation
        for (const auto& isl : islands_) {
            if (!isl.anchored) continue;
            group_rects_.clear();
            for (int b : isl.members) group_rects_.push_back(b);
            for (int b : isl.fixed_extra) group_rects_.push_back(b);
            e.bviol += group_components(group_rects_, placement_) - 1;
        }
        for (size_t i = 0; i < corner_blocks_.size(); ++i)  // TL vs BR items
            for (size_t j = i + 1; j < corner_blocks_.size(); ++j)
                e.overlap += overlap_area(placement_[corner_blocks_[i]], placement_[corner_blocks_[j]]);
        e.violation += e.overlap;
        return e;
    }

    // Island with a known position (tree root / corner): its members are packed in place
    // around the obstacles individually instead of displacing the rigid island (whose
    // column / row members would all lose their edge). Obstacles void the clamp proof, so
    // splits are counted and priced like any soft violation. (Choosing per evaluation
    // between in-place and rigid by violation count was not better: 4-seed mean 1.418 vs 1.396.)
    bool in_place_geom(Island& isl, const std::vector<Rect>& obstacles, ItemGeom& g) {
        member_shapes_.resize(isl.members.size());
        for (size_t k = 0; k < isl.members.size(); ++k) member_shapes_[k] = shapes_.shape(isl.members[k]);
        pack_island_in_frame(isl.tree, isl.members, member_shapes_, obstacles, isl.keep_floor, g);
        idx_.resize(g.rects.size());
        for (size_t k = 0; k < idx_.size(); ++k) idx_[k] = static_cast<int>(k);
        in_place_split_ += group_components(idx_, g.rects) - 1;
        return true;
    }
    // If tree t's root item is an island, pack it in place (its position is known: the
    // frame origin) so a preplaced block in its footprint displaces single members, not the
    // whole island. Returns whether the root geometry is now in frame coordinates.
    bool prepack_root(int t, const std::vector<Rect>& obstacles) {
        if (!opt_.in_place_islands) return false;
        const int item = forest_.block_at(forest_.root(t));
        if (items_[item].island < 0) return false;
        return in_place_geom(islands_[items_[item].island], obstacles, geoms_[item]);
    }

    // Anchored islands: pack each in its frame with the anchor fixed, avoiding preplaced
    // blocks, corner items and earlier anchored islands; then they are obstacles too.
    void pack_anchored() {
        anchored_blocks_.clear();
        for (auto& isl : islands_) {
            if (!isl.anchored) continue;
            const int m = static_cast<int>(isl.members.size());
            anchored_items_.resize(m);
            for (int i = 0; i < m; ++i) {
                const Shape s = shapes_.shape(isl.members[i]);
                anchored_items_[i].rects.assign(1, Rect{0, 0, s.w, s.h});
                anchored_items_[i].blocks.assign(1, isl.members[i]);
                anchored_items_[i].w = s.w;
                anchored_items_[i].h = s.h;
            }
            obs_frame_.clear();
            for (const Rect& o : obs_world_)
                if (!(o.x == p_.blocks[isl.members[0]].target.x && o.y == p_.blocks[isl.members[0]].target.y &&
                      o.w == p_.blocks[isl.members[0]].target.w && o.h == p_.blocks[isl.members[0]].target.h))
                    obs_frame_.push_back(to_frame(o, isl.frame, W_, H_));
            const Rect root = to_frame(p_.blocks[isl.members[0]].target, isl.frame, W_, H_);
            PackOptions po;
            po.clamp = true;
            po.obstacles = &obs_frame_;
            po.keep_floor = &isl.keep_floor;
            po.root_fixed = true;
            po.root_x = root.x;
            po.root_y = root.y;
            anchored_packed_.clear();
            pack_items(isl.tree, isl.tree.root(0), anchored_items_, po, placement_, &anchored_packed_);
            for (int b : anchored_packed_) {
                if (b == isl.members[0]) {
                    placement_[b] = p_.blocks[b].target;  // exact
                    continue;
                }
                placement_[b] = to_world(placement_[b], isl.frame, W_, H_);
                obs_world_.push_back(placement_[b]);
                anchored_blocks_.push_back(b);
            }
        }
    }

    void offer(const Eval& e, Candidate& best, bool& any) {
        if (any && e.hpwl / hpwl_ref_ + e.area / area_ref_ + viol_weight_ * e.bviol >=
                       best.hpwl / hpwl_ref_ + best.area / area_ref_ + viol_weight_ * best.bviol)
            return;
        any = true;
        best.pl = placement_;
        best.hpwl = e.hpwl;
        best.area = e.area;
        best.bviol = e.bviol;
        best.tree_of.assign(p_.n(), -1);
        for (int b : lb_blocks_) best.tree_of[b] = 0;
        for (int b : rt_blocks_) best.tree_of[b] = 1;
        for (int b : corner_blocks_) best.tree_of[b] = 2;
        for (int b : anchored_blocks_) best.tree_of[b] = 3;
    }

    // ---- Moves --------------------------------------------------------------------------------
    enum class Move { kForest, kIsland, kReshape };
    bool perturb() {
        const bool can_reshape = !shapes_.mutable_vars().empty();
        // Island-internal moves take 15% when islands exist; the rest keeps the M3 mix:
        // 30% forest swap, 40% forest move, 30% reshape.
        if (!islands_.empty() && rng_.uniform() < 0.15) {
            last_ = Move::kIsland;
            touched_island_ = rng_.below(static_cast<int>(islands_.size()));
            Island& isl = islands_[touched_island_];
            island_backup_ = isl.tree;
            frame_backup_ = isl.frame;
            if (isl.anchored && isl.frames.size() > 1 && rng_.uniform() < 0.25) {  // re-orient
                Frame f;
                do {
                    f = isl.frames[rng_.below(static_cast<int>(isl.frames.size()))];
                } while (f == isl.frame);
                isl.frame = f;
                return true;
            }
            const bool ok = rng_.coin() ? mover_.swap(isl.tree, isl.req, rng_)
                                        : mover_.move(isl.tree, isl.req, rng_, island_hint(touched_island_));
            if (!ok) return false;
            if (!mover_.all_fit(isl.tree, isl.req)) return reject_bug();
            return true;
        }
        if (!corner_fit_.empty() && rng_.uniform() < 0.05 && corner_fit()) return true;
        double r = rng_.uniform();
        if (!can_reshape) r *= 0.7;
        if (r < 0.7) {
            last_ = Move::kForest;
            const bool ok = r < 0.3 ? mover_.swap(forest_, item_req_, rng_)
                                    : mover_.move(forest_, item_req_, rng_, forest_hint());
            if (!ok) return false;
            if (!mover_.all_fit(forest_, item_req_)) return reject_bug();
            return true;
        }
        if (!can_reshape) return false;
        last_ = Move::kReshape;
        const auto& mv = shapes_.mutable_vars();
        reshaped_var_ = mv[rng_.below(static_cast<int>(mv.size()))];
        reshaped_old_ = shapes_.dims(reshaped_var_);
        const double lo = shapes_.min_width(reshaped_var_), hi = shapes_.max_width(reshaped_var_);
        const double w = rng_.coin() ? lo * std::pow(hi / lo, rng_.uniform())
                                     : shapes_.width(reshaped_var_) * std::exp(rng_.uniform(-0.2, 0.2));
        shapes_.set_width(reshaped_var_, w);
        return true;
    }
    // Corner-fit move: give a soft corner block (BL / TR root, pinned TL / BR) the widest
    // shape that fits in its frame corner next to the obstacles there (h follows from the
    // area), e.g. a BL block squeezed between a preplaced block on the bottom edge and one
    // on the left edge. A reshape, so it is undone like one.
    bool corner_fit() {
        const auto& [blk, f] = corner_fit_[rng_.below(static_cast<int>(corner_fit_.size()))];
        const int var = shapes_.var_of(blk);
        const double lo = shapes_.min_width(var), hi = shapes_.max_width(var);
        fit_obs_.clear();
        for (const Rect& o : last_obstacles_) {
            const Rect of = to_frame(o, f, W_, H_);
            if (!(of.x == 0 && of.y == 0 && of.w == shapes_.shape(blk).w)) fit_obs_.push_back(of);
        }
        // Candidate widths: up to each obstacle's left edge, and the extremes.
        cand_w_.assign({hi, lo});
        for (const Rect& o : fit_obs_)
            if (o.x > 0) cand_w_.push_back(snap_down(o.x));
        std::sort(cand_w_.begin(), cand_w_.end(), std::greater<double>());
        reshaped_old_ = shapes_.dims(var);
        for (double w : cand_w_) {
            if (w < lo || w > hi) continue;
            shapes_.set_width(var, w);
            const Shape sh = shapes_.shape(blk);
            const Rect r{0, 0, sh.w, sh.h};
            bool clear = true;
            for (const Rect& o : fit_obs_)
                if (overlaps(r, o)) {
                    clear = false;
                    break;
                }
            if (clear) {
                if (sh.w == reshaped_old_.w) break;  // already this shape: no move
                last_ = Move::kReshape;
                reshaped_var_ = var;
                return true;
            }
        }
        shapes_.set_dims(var, reshaped_old_);
        return false;
    }

    // A requirement broke although the move generators guarantee it: count and undo.
    bool reject_bug() {
        ++req_rejects_;
        restore();
        return false;
    }

    void save() { forest_backup_ = forest_; }
    void restore() {
        switch (last_) {
            case Move::kReshape: shapes_.set_dims(reshaped_var_, reshaped_old_); break;
            case Move::kIsland:
                islands_[touched_island_].tree = island_backup_;
                islands_[touched_island_].frame = frame_backup_;
                break;
            case Move::kForest: forest_ = forest_backup_; break;
        }
    }

    void log(const SAResult& res) const {
        std::fprintf(stderr, "[sa] n=%d islands=%zu mode=%d moves=%ld acc=%.2f t0=%.3g feasible=%d area=%.4g hpwl=%.4g (%.2fs)\n",
                     p_.n(), islands_.size(), static_cast<int>(opt_.mode), res.stats.moves,
                     res.stats.moves ? double(res.stats.accepted) / res.stats.moves : 0.0,
                     res.stats.t0, res.stats.found_feasible, res.stats.best_area,
                     res.stats.best_hpwl, res.stats.seconds);
        if (opt_.gp_init)
            std::fprintf(stderr, "    gp seed: wl=%.4g overlap/area=%.3f\n", gp_wl_, gp_overlap_ / block_area_);
        for (const auto& ph : res.stats.phases)
            std::fprintf(stderr, "    W=%.1f H=%.1f ws=%.3f %s hpwl=%.4g min_violation=%.4g\n", ph.w, ph.h,
                         1 - block_area_ / (ph.w * ph.h), ph.feasible ? "ok  " : "FAIL", ph.best_hpwl,
                         ph.min_violation);
    }

    const Problem& p_;
    SAOptions opt_;
    Rng rng_;
    ShapeModel shapes_;
    TreeMover mover_;
    BStarTree forest_, forest_backup_, island_backup_;
    std::vector<Item> items_;
    std::vector<Req> item_req_;
    std::vector<Island> islands_;
    std::vector<ItemGeom> geoms_;
    std::vector<char> keep_floor_;  // per item
    std::vector<Shape> member_shapes_;
    size_t movable_count_ = 0;
    int n_trees_ = 1;
    bool constrained_ = false;
    double aspect_ = 1.0;  // current target W/H of free dimensions (grow_mode 2 / 3 adapt it)
    double need_w_ = 0, need_h_ = 0, need_ov_ = 0;  // outline the least-violating state needs
    std::vector<int> obstacles_, lb_blocks_, rt_blocks_, corner_blocks_, coded_;
    std::vector<int> anchored_blocks_, anchored_packed_, group_rects_, idx_;
    int in_place_split_ = 0;
    struct CornerFit {
        int block;
        Frame frame;
    };
    std::vector<CornerFit> corner_fit_;
    std::vector<Rect> last_obstacles_, fit_obs_;
    std::vector<double> cand_w_;
    std::vector<ItemGeom> anchored_items_;
    Frame frame_backup_ = Frame::kLB;
    std::vector<Rect> obs_world_, obs_frame_;
    Placement placement_;
    std::vector<Candidate> candidates_;
    double W_ = 0, H_ = 0, w_min_ = 0, h_min_ = 0, w_pin_ = 0, h_pin_ = 0;
    double block_area_ = 0, area_ref_ = 1, hpwl_ref_ = 1, penalty_ = 10, viol_weight_ = 0;
    Move last_ = Move::kForest;
    int touched_island_ = -1, reshaped_var_ = -1;
    Shape reshaped_old_;
    long req_rejects_ = 0;
    double gp_wl_ = 0, gp_overlap_ = 0;  // global placement seed diagnostics
    Placement gp_pl_, seed_pl_;
    long gp_exact_links_ = 0, gp_fallback_links_ = 0;
    double conv_ext_[4] = {0, 0, 0, 0}, gp_ext_[4] = {0, 0, 0, 0}, cmp_ext_[2][4] = {};
    std::vector<int> seed_tree_;
    double seed_W_ = 0, seed_H_ = 0;
    double gp_hpwl_ = 0, seed_hpwl_ = 0, seed_area_ = 0, seed_violation_ = 0;
    // T2 net-aware move tables (empty when net_aware_moves is off).
    std::vector<double> block_aff_, item_aff_, item_gp_xy_;
    std::vector<std::vector<double>> island_aff_, island_gp_xy_;
};

}  // namespace

SAResult anneal(const Problem& p, const SAOptions& opt) { return Annealer(p, opt).run(); }

}  // namespace fp
