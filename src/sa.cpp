#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <vector>

#include "bstar.hpp"
#include "feasibility.hpp"
#include "grid.hpp"
#include "metrics.hpp"
#include "rng.hpp"
#include "sa.hpp"
#include "shape_model.hpp"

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

// Mirror in both axes inside the W x H outline (an involution; exact on the grid).
Rect mirror(const Rect& r, double W, double H) { return {W - r.x - r.w, H - r.y - r.h, r.w, r.h}; }

struct Eval {
    double hpwl = 0, area = 0, violation = 0;  // violation = overflow + overlap area
    int bviol = 0;  // boundary-code violations left over (structural conflicts)
    bool feasible() const { return violation <= 0; }
};

struct Candidate {
    Placement pl;
    std::vector<int> tree_of;
    double hpwl = 0, area = 0;
    int bviol = 0;
};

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
                const bool soft = std::find(shapes_.mutable_vars().begin(),
                                            shapes_.mutable_vars().end(), v) !=
                                  shapes_.mutable_vars().end();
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
        for (int i = static_cast<int>(movable.size()) - 1; i > 0; --i)
            std::swap(movable[i], movable[rng_.below(i + 1)]);
        n_trees_ = (opt.mode == PackMode::kLBOnly || movable.size() < 2) ? 1 : 2;
        req_.assign(p.n(), kNone);
        keep_lb_.assign(p.n(), 0);
        keep_rt_.assign(p.n(), 0);
        if (n_trees_ == 2 && opt.enforce_boundary) assign_requirements(movable);
        if (n_trees_ == 2 && opt.enforce_boundary)
            build_constrained(movable);
        else
            tree_.build_random(movable, n_trees_, rng_);
        area_ref_ = estimate_baseline(p, 0).area;
        // Price of one soft violation in SA-cost units: the official factor exp(2/N_soft)
        // ~ 1 + 2/N_soft on a quality ~1 + 0.5*(sum of relative terms), i.e. ~4/N_soft.
        const int n_soft = count_violations(p, Placement(p.n())).n_soft;
        viol_weight_ = n_soft > 0 ? 4.0 / n_soft : 0.0;
        for (int i = 0; i < p.n(); ++i)
            if (p.blocks[i].boundary) coded_.push_back(i);
    }

    SAResult run() {
        const auto start = Clock::now();
        SAResult res;
        const int n = tree_.size();
        if (n == 0) {  // everything preplaced
            res.placement.resize(p_.n());
            for (int b : obstacles_) res.placement[b] = p_.blocks[b].target;
            res.tree_of.assign(p_.n(), -1);
            res.stats.found_feasible = true;
            return res;
        }

        double A = (1 + opt_.init_whitespace) * block_area_;
        set_outline(A);
        penalty_ = opt_.penalty;
        double penalty_base = opt_.penalty;
        Eval cur = evaluate();
        hpwl_ref_ = std::max(cur.hpwl, 1e-9);

        // Initial temperature from a random walk: accept the mean uphill move w.p. 0.8.
        double up_sum = 0;
        int up_cnt = 0;
        for (int i = 0; i < std::max(100, 4 * n); ++i) {
            const double before = cost(cur);
            save();  // perturb() may undo a move internally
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

        const long budget = std::max<long>(1, static_cast<long>(opt_.moves_per_block * n));
        const int phases = std::max(1, opt_.phases);
        const long phase_moves = std::max<long>(1, budget / phases);
        const long stage_len = std::max<long>(20, std::min<long>(5L * n, phase_moves / 10));
        double lo = 0, hi = 0;  // largest infeasible / smallest feasible outline area
        bool last_failed = false;
        bool pins_broken = false;

        for (int ph = 0; ph < phases; ++ph) {
            // Temperature: either one continuous geometric schedule t0 -> t_final over the
            // whole run (outline steps do not reset it), or per-phase t_hi -> t_final with a
            // reheat to reheat * t0 at each later phase.
            double t_hi, t_lo;
            if (opt_.continuous_schedule) {
                t_hi = t0 * std::pow(opt_.t_final, double(ph) / phases);
                t_lo = t0 * std::pow(opt_.t_final, double(ph + 1) / phases);
            } else {
                // Near-frozen refinement after a success; a real reheat after a failure,
                // so the layout can rearrange enough to become feasible again.
                t_hi = ph == 0 ? t0 : (last_failed ? opt_.reheat_on_fail : opt_.reheat) * t0;
                t_lo = opt_.t_final * t0;
            }
            const long stages = std::max<long>(1, phase_moves / stage_len);
            const double alpha = std::pow(t_lo / t_hi, 1.0 / stages);
            // Penalty ramps x8 over the phase, so each phase ends strongly favoring feasibility
            // (HPWL rewards LB/RT overlap, so a fixed weight can settle at an infeasible state).
            const double ramp = std::pow(opt_.penalty_ramp, 1.0 / stages);
            penalty_ = penalty_base;
            double T = t_hi;
            cur = evaluate();
            double cur_cost = cost(cur);
            Candidate phase_best;
            bool phase_feasible = false;
            double min_violation = cur.violation;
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
                        min_violation = std::min(min_violation, e.violation);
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
                if (w_pin_ > 0 && h_pin_ > 0 && !pins_broken) pins_broken = true;  // allow growth
            }
            if (lo > 0 && hi > 0) A = std::sqrt(lo * hi);
            else if (hi > 0) A = hi * 0.96;
            else A = A_now * 1.05;
            set_outline(A, pins_broken);

            if (opt_.time_limit > 0 &&
                std::chrono::duration<double>(Clock::now() - start).count() > opt_.time_limit)
                break;
        }

        evaluate();
        res.last_state = placement_;
        res.last_w = W_;
        res.last_h = H_;

        // Choose among per-phase best feasible solutions with the official trade-off:
        // relative HPWL (vs the best HPWL found) + relative area (vs the estimated baseline).
        if (!candidates_.empty()) {
            double h_best = candidates_[0].hpwl;
            for (const auto& c : candidates_) h_best = std::min(h_best, c.hpwl);
            const Candidate* best = &candidates_[0];
            auto score = [&](const Candidate& c) {
                return c.hpwl / h_best + c.area / area_ref_ + viol_weight_ * c.bviol;
            };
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
        if (opt_.verbose) log(res);
        return res;
    }

private:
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
            // A / bound so the outline area still follows A (clamping one side alone would
            // inflate the area and stall the shrink loop).
            W = std::sqrt(A * opt_.aspect);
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

    // Objective inside a phase. With two trees the bbox of a feasible state is exactly the
    // outline, so area only matters across phases; the term is kept for the LB-only control.
    double cost(const Eval& e) const {
        return e.hpwl / hpwl_ref_ + opt_.area_weight * e.area / area_ref_ +
               penalty_ * e.violation / area_ref_ + viol_weight_ * e.bviol;
    }

    Eval evaluate() {
        for (int b : obstacles_) placement_[b] = p_.blocks[b].target;
        lb_blocks_.clear();
        rt_blocks_.clear();
        obs_world_.clear();
        for (int b : obstacles_) obs_world_.push_back(p_.blocks[b].target);
        // TL / BR corner blocks: pinned to the outline corners, obstacles for both trees.
        // If a preplaced block occupies the corner spot, slide along one edge instead of
        // overlapping it: TL down along x = 0 (keeps L), BR up along x = W (keeps R). Costs one
        // boundary violation instead of an outline that can never become feasible.
        if (corner_tl_ >= 0) {
            const Shape s = shapes_.shape(corner_tl_);
            Rect r{0, H_ - s.h, s.w, s.h};
            for (bool moved = true; moved;) {
                moved = false;
                for (int o : obstacles_)
                    if (overlaps(r, p_.blocks[o].target)) {
                        r.y = p_.blocks[o].target.y - s.h;
                        moved = true;
                    }
            }
            placement_[corner_tl_] = r;
            obs_world_.push_back(r);
        }
        if (corner_br_ >= 0) {
            const Shape s = shapes_.shape(corner_br_);
            Rect r{W_ - s.w, 0, s.w, s.h};
            for (bool moved = true; moved;) {
                moved = false;
                for (int o : obstacles_)
                    if (overlaps(r, p_.blocks[o].target)) {
                        r.y = p_.blocks[o].target.y2();
                        moved = true;
                    }
            }
            placement_[corner_br_] = r;
            obs_world_.push_back(r);
        }

        if (n_trees_ == 2) {
            // RT tree in the mirrored frame, obstacles mirrored too.
            obs_frame_.clear();
            for (const Rect& o : obs_world_) obs_frame_.push_back(mirror(o, W_, H_));
            pack_tree(tree_, tree_.root(1), shapes_, obs_frame_, placement_, &rt_blocks_, keep_rt_);
            for (int b : rt_blocks_) placement_[b] = mirror(placement_[b], W_, H_);
            if (opt_.mode == PackMode::kSequential)
                for (int b : rt_blocks_) obs_world_.push_back(placement_[b]);
        }
        pack_tree(tree_, tree_.root(0), shapes_, obs_world_, placement_, &lb_blocks_, keep_lb_);

        Eval e;
        e.hpwl = hpwl(p_, placement_).total();
        const BBox bb = bounding_box(placement_);
        e.area = bb.area();
        // Measured against the outline, which equals the bbox in every feasible two-tree
        // state; using the bbox would let overflowing intermediate states flip every R/T
        // block to "violated" and make the term noisy.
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
                for (int b : rt_blocks_) e.violation += overlap_area(placement_[a], placement_[b]);
        for (int cb : {corner_tl_, corner_br_}) {  // pinned corners vs outline / preplaced
            if (cb < 0) continue;
            e.violation += overflow_area(placement_[cb], W_, H_);
            for (int o : obstacles_) e.violation += overlap_area(placement_[cb], placement_[o]);
        }
        if (corner_tl_ >= 0 && corner_br_ >= 0)
            e.violation += overlap_area(placement_[corner_tl_], placement_[corner_br_]);
        return e;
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
        for (int cb : {corner_tl_, corner_br_})
            if (cb >= 0) best.tree_of[cb] = 2;
    }

    enum class Move { kSwap, kMove, kReshape };
    bool perturb() {
        const int n = tree_.size();
        const bool can_reshape = !shapes_.mutable_vars().empty();
        double r = rng_.uniform();
        if (n < 2) r = 1;            // only reshape possible
        if (!can_reshape) r *= 0.7;  // only tree moves possible
        if (r < 0.3) {
            if (n < 2) return false;
            last_ = Move::kSwap;
            const int a = random_movable_slot();
            if (a < 0) return false;
            tree_.slot_info(slots_);
            cand_.clear();
            const int ba = tree_.block_at(a);
            for (int b = 0; b < n; ++b) {
                const int bb = tree_.block_at(b);
                if (b != a && !root_locked(bb) && fits(ba, slots_[b]) && fits(bb, slots_[a]))
                    cand_.push_back(b);
            }
            if (cand_.empty()) return false;
            tree_.swap_blocks(a, cand_[rng_.below(static_cast<int>(cand_.size()))]);
            return check_requirements();
        }
        if (r < 0.7) {
            last_ = Move::kMove;
            const int a = random_movable_slot();
            if (a < 0) return false;
            const int leaf = tree_.detach(a, rng_);
            if (leaf < 0) return false;
            tree_.slot_info(slots_);
            const int blk = tree_.block_at(leaf);
            cand_.clear();
            for (int t = 0; t < n; ++t)
                if (t != leaf && slots_[t].tree >= 0 && can_host(blk, slots_[t])) cand_.push_back(t);
            if (cand_.empty()) {
                tree_ = tree_backup_;
                return false;
            }
            const int target = cand_[rng_.below(static_cast<int>(cand_.size()))];
            tree_.attach(leaf, target, insert_as_left(blk));
            return check_requirements();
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

    // ---- Boundary requirements (milestone 3, single blocks) -------------------------------
    // LB tree packs toward (0,0): its root's right-chain is the x = 0 column (L), its
    // left-chain the y = 0 row (B). The RT tree is packed mirrored, so its right-chain is the
    // x = W column (R) and its left-chain the y = H row (T). BL / TR blocks are the roots;
    // TL / BR blocks are pinned to the outline corners (not in any tree).
    enum Req : int { kNone, kLBRoot, kRTRoot, kLBRow, kLBCol, kRTRow, kRTCol };

    void assign_requirements(std::vector<int>& movable) {
        std::vector<int> keep;
        for (int b : movable) {
            const int code = p_.blocks[b].boundary;
            if (code == (kTop | kLeft) && corner_tl_ < 0) { corner_tl_ = b; continue; }
            if (code == (kBottom | kRight) && corner_br_ < 0) { corner_br_ = b; continue; }
            keep.push_back(b);
            Req r = kNone;
            if (code == (kBottom | kLeft)) r = lb_root_ < 0 ? (lb_root_ = b, kLBRoot) : kLBRow;
            else if (code == (kTop | kRight)) r = rt_root_ < 0 ? (rt_root_ = b, kRTRoot) : kRTRow;
            else if (code & kLeft) r = kLBCol;
            else if (code & kBottom) r = kLBRow;
            else if (code & kRight) r = kRTCol;
            else if (code & kTop) r = kRTRow;
            req_[b] = r;
            if (r == kLBRoot || r == kLBRow) keep_lb_[b] = 1;  // never raised off y = 0
            if (r == kRTRoot || r == kRTRow) keep_rt_[b] = 1;  // never lowered off y = H
        }
        movable = keep;
    }

    bool fits(int blk, const BStarTree::SlotInfo& s) const {
        switch (req_[blk]) {
            case kNone: return s.tree >= 0;
            case kLBRoot: case kLBRow: return s.tree == 0 && s.left_chain;
            case kLBCol: return s.tree == 0 && s.right_chain;
            case kRTRoot: case kRTRow: return s.tree == 1 && s.left_chain;
            case kRTCol: return s.tree == 1 && s.right_chain;
        }
        return false;
    }
    // Inserting under `host` keeps blk on its chain: a row block is attached as a left child
    // of a row node, a column block as a right child of a column node.
    bool can_host(int blk, const BStarTree::SlotInfo& host) const {
        switch (req_[blk]) {
            case kNone: return true;
            case kLBRow: return host.tree == 0 && host.left_chain;
            case kLBCol: return host.tree == 0 && host.right_chain;
            case kRTRow: return host.tree == 1 && host.left_chain;
            case kRTCol: return host.tree == 1 && host.right_chain;
            default: return false;  // roots never move
        }
    }
    bool insert_as_left(int blk) {
        switch (req_[blk]) {
            case kLBRow: case kRTRow: return true;
            case kLBCol: case kRTCol: return false;
            default: return rng_.coin();
        }
    }
    bool root_locked(int blk) const { return req_[blk] == kLBRoot || req_[blk] == kRTRoot; }
    int random_movable_slot() {
        for (int tries = 0; tries < 32; ++tries) {
            const int s = rng_.below(tree_.size());
            if (!root_locked(tree_.block_at(s))) return s;
        }
        return -1;
    }
    // Safety net: every block satisfies its requirement (the move generators guarantee it;
    // a failure here would be a bug, counted and undone).
    bool check_requirements() {
        tree_.slot_info(slots_);
        for (int s = 0; s < tree_.size(); ++s)
            if (!fits(tree_.block_at(s), slots_[s])) {
                ++req_rejects_;
                tree_ = tree_backup_;
                return false;
            }
        return true;
    }

    void build_constrained(const std::vector<int>& movable) {
        // Roots: the BL / TR block if any, else a block allowed on both chains of that tree.
        auto pick_root = [&](int fixed, Req a, Req b) {
            if (fixed >= 0) return fixed;
            for (int x : movable)
                if (req_[x] == kNone || req_[x] == a || req_[x] == b) return x;
            return movable[0];
        };
        const int r0 = pick_root(lb_root_, kLBRow, kLBCol);
        int r1 = -1;
        for (int x : movable)  // RT root must differ from the LB root
            if (x != r0 && (x == rt_root_ || (rt_root_ < 0 && (req_[x] == kNone || req_[x] == kRTRow ||
                                                                req_[x] == kRTCol)))) {
                r1 = x;
                if (x == rt_root_) break;
            }
        if (r1 < 0) r1 = movable[movable[0] == r0 ? 1 : 0];
        std::vector<int> order{r0, r1};
        for (int x : movable)
            if (x != r0 && x != r1) order.push_back(x);
        tree_.init_roots(order, 2);
        for (int s = 2; s < static_cast<int>(order.size()); ++s) {
            tree_.slot_info(slots_);
            cand_.clear();
            for (int t = 0; t < s; ++t)
                if (slots_[t].tree >= 0 && can_host(order[s], slots_[t])) cand_.push_back(t);
            if (cand_.empty()) cand_.push_back(0);  // unreachable requirement: put it anywhere
            tree_.attach(s, cand_[rng_.below(static_cast<int>(cand_.size()))], insert_as_left(order[s]));
        }
    }

    void save() { tree_backup_ = tree_; }
    void restore() {
        if (last_ == Move::kReshape) shapes_.set_dims(reshaped_var_, reshaped_old_);
        else tree_ = tree_backup_;
    }

    void log(const SAResult& res) const {
        std::fprintf(stderr, "[sa] n=%d mode=%d moves=%ld acc=%.2f t0=%.3g feasible=%d area=%.4g hpwl=%.4g (%.2fs)\n",
                     p_.n(), static_cast<int>(opt_.mode), res.stats.moves,
                     res.stats.moves ? double(res.stats.accepted) / res.stats.moves : 0.0,
                     res.stats.t0, res.stats.found_feasible, res.stats.best_area,
                     res.stats.best_hpwl, res.stats.seconds);
        for (const auto& ph : res.stats.phases)
            std::fprintf(stderr, "    W=%.1f H=%.1f ws=%.3f %s hpwl=%.4g min_violation=%.4g\n", ph.w, ph.h,
                         1 - block_area_ / (ph.w * ph.h), ph.feasible ? "ok  " : "FAIL", ph.best_hpwl,
                         ph.min_violation);
    }

    const Problem& p_;
    SAOptions opt_;
    Rng rng_;
    ShapeModel shapes_;
    BStarTree tree_, tree_backup_;
    int n_trees_ = 1;
    std::vector<int> obstacles_, lb_blocks_, rt_blocks_;
    std::vector<Rect> obs_world_, obs_frame_;
    Placement placement_;
    std::vector<Candidate> candidates_;
    double W_ = 0, H_ = 0, w_min_ = 0, h_min_ = 0, w_pin_ = 0, h_pin_ = 0;
    double block_area_ = 0, area_ref_ = 1, hpwl_ref_ = 1, penalty_ = 10;
    Move last_ = Move::kSwap;
    int reshaped_var_ = -1;
    Shape reshaped_old_;
    std::vector<int> req_;                    // per block: Req
    std::vector<int> coded_;                  // blocks with a boundary code
    double viol_weight_ = 0;
    std::vector<char> keep_lb_, keep_rt_;     // per block: keep_floor flag in each tree's frame
    int corner_tl_ = -1, corner_br_ = -1, lb_root_ = -1, rt_root_ = -1;
    std::vector<BStarTree::SlotInfo> slots_;
    std::vector<int> cand_;
public:
    long req_rejects_ = 0;
};

}  // namespace

SAResult anneal(const Problem& p, const SAOptions& opt) { return Annealer(p, opt).run(); }

}  // namespace fp
