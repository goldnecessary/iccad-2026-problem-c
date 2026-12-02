#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <vector>

#include "bstar.hpp"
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
    bool feasible() const { return violation <= 0; }
};

struct Candidate {
    Placement pl;
    std::vector<int> tree_of;
    double hpwl = 0, area = 0;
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
        tree_.build_random(movable, n_trees_, rng_);
        area_ref_ = estimate_baseline(p, 0).area;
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
            perturb();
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
            for (const auto& c : candidates_)
                if (c.hpwl / h_best + c.area / area_ref_ < best->hpwl / h_best + best->area / area_ref_)
                    best = &c;
            res.placement = best->pl;
            res.tree_of = best->tree_of;
            res.stats.best_hpwl = best->hpwl;
            res.stats.best_area = best->area;
            res.stats.found_feasible = true;
        }
        res.stats.seconds = std::chrono::duration<double>(Clock::now() - start).count();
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
               penalty_ * e.violation / area_ref_;
    }

    Eval evaluate() {
        for (int b : obstacles_) placement_[b] = p_.blocks[b].target;
        lb_blocks_.clear();
        rt_blocks_.clear();
        obs_world_.clear();
        for (int b : obstacles_) obs_world_.push_back(p_.blocks[b].target);

        if (n_trees_ == 2) {
            // RT tree in the mirrored frame, obstacles mirrored too.
            obs_frame_.clear();
            for (const Rect& o : obs_world_) obs_frame_.push_back(mirror(o, W_, H_));
            pack_tree(tree_, tree_.root(1), shapes_, obs_frame_, placement_, &rt_blocks_);
            for (int b : rt_blocks_) placement_[b] = mirror(placement_[b], W_, H_);
            if (opt_.mode == PackMode::kSequential)
                for (int b : rt_blocks_) obs_world_.push_back(placement_[b]);
        }
        pack_tree(tree_, tree_.root(0), shapes_, obs_world_, placement_, &lb_blocks_);

        Eval e;
        e.hpwl = hpwl(p_, placement_).total();
        e.area = bounding_box(placement_).area();
        for (int b : lb_blocks_) e.violation += overflow_area(placement_[b], W_, H_);
        for (int b : rt_blocks_) e.violation += overflow_area(placement_[b], W_, H_);
        if (opt_.mode == PackMode::kOverlap)
            for (int a : lb_blocks_)
                for (int b : rt_blocks_) e.violation += overlap_area(placement_[a], placement_[b]);
        return e;
    }

    void offer(const Eval& e, Candidate& best, bool& any) {
        if (any && e.hpwl / hpwl_ref_ + e.area / area_ref_ >= best.hpwl / hpwl_ref_ + best.area / area_ref_)
            return;
        any = true;
        best.pl = placement_;
        best.hpwl = e.hpwl;
        best.area = e.area;
        best.tree_of.assign(p_.n(), -1);
        for (int b : lb_blocks_) best.tree_of[b] = 0;
        for (int b : rt_blocks_) best.tree_of[b] = 1;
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
            int a = rng_.below(n), b = rng_.below(n - 1);
            if (b >= a) ++b;
            tree_.swap_blocks(a, b);
            return true;
        }
        if (r < 0.7) {
            last_ = Move::kMove;
            return tree_.move(rng_.below(n), rng_);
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
};

}  // namespace

SAResult anneal(const Problem& p, const SAOptions& opt) { return Annealer(p, opt).run(); }

}  // namespace fp
