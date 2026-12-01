#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <vector>

#include "bstar.hpp"
#include "metrics.hpp"
#include "rng.hpp"
#include "sa.hpp"
#include "sa_cost.hpp"
#include "shape_model.hpp"

namespace fp {

namespace {

using Clock = std::chrono::steady_clock;

struct Eval {
    double hpwl = 0, area = 0;
};

class LBAnnealer {
public:
    LBAnnealer(const Problem& p, const SAOptions& opt)
        : p_(p), opt_(opt), rng_(opt.seed), shapes_(p) {
        std::vector<int> movable;
        for (int i = 0; i < p.n(); ++i)
            (p.blocks[i].preplaced ? obstacles_ : movable).push_back(i);
        // Shuffle so the initial random tree does not follow input order.
        for (int i = static_cast<int>(movable.size()) - 1; i > 0; --i)
            std::swap(movable[i], movable[rng_.below(i + 1)]);
        tree_.build_random(movable, rng_);
        cost_.area_ref = estimate_baseline(p, 0).area;
    }

    SAResult run() {
        const auto start = Clock::now();
        SAResult res;
        const int n = tree_.size();
        Eval cur = evaluate();
        cost_.hpwl_ref = std::max(cur.hpwl, 1e-9);
        res.stats.init_hpwl = cur.hpwl;
        res.stats.init_area = cur.area;

        best_ = cur;
        best_pl_ = placement_;
        if (n < 2 && shapes_.mutable_vars().empty()) return finish(res, start);

        // Initial temperature: accept an average uphill move with probability 0.8.
        double up_sum = 0;
        int up_cnt = 0;
        for (int i = 0; i < std::max(100, 4 * n); ++i) {
            const double before = cost_(cur.hpwl, cur.area);
            perturb();
            const Eval e = evaluate();
            const double d = cost_(e.hpwl, e.area) - before;
            if (d > 0) {
                up_sum += d;
                ++up_cnt;
            }
            cur = e;  // random walk
            track_best(cur);
        }
        const double t0 = up_cnt ? -(up_sum / up_cnt) / std::log(0.8) : 1e-3;
        res.stats.t0 = t0;

        const long budget = std::max<long>(1, static_cast<long>(opt_.moves_per_block * n));
        const long stage_len = std::max<long>(50, 10L * n);
        const long stages = std::max<long>(1, budget / stage_len);
        const double alpha = std::pow(1e-3, 1.0 / stages);  // T: t0 -> 1e-3 t0

        double T = t0;
        double cur_cost = cost_(cur.hpwl, cur.area);
        for (long st = 0; st < stages; ++st) {
            for (long k = 0; k < stage_len; ++k) {
                save();
                perturb();
                const Eval e = evaluate();
                const double c = cost_(e.hpwl, e.area);
                const double d = c - cur_cost;
                ++res.stats.moves;
                if (d <= 0 || rng_.uniform() < std::exp(-d / T)) {
                    cur = e;
                    cur_cost = c;
                    ++res.stats.accepted;
                    track_best(cur);
                } else {
                    restore();
                }
            }
            ++res.stats.stages;
            // Re-normalize HPWL by the best found so far (closer to the unknown baseline),
            // keeping the official equal weight on relative HPWL and area changes.
            cost_.hpwl_ref = std::max(best_.hpwl, 1e-9);
            cur_cost = cost_(cur.hpwl, cur.area);
            T *= alpha;
            if (opt_.time_limit > 0 &&
                std::chrono::duration<double>(Clock::now() - start).count() > opt_.time_limit)
                break;
        }
        return finish(res, start);
    }

private:
    Eval evaluate() {
        placement_ = pack_lb(p_, tree_, shapes_, obstacles_);
        return {hpwl(p_, placement_).total(), bounding_box(placement_).area()};
    }

    void track_best(const Eval& e) {
        // Compare with the current normalization; ties broken toward smaller area.
        if (cost_(e.hpwl, e.area) < cost_(best_.hpwl, best_.area)) {
            best_ = e;
            best_pl_ = placement_;
        }
    }

    enum class Move { kSwap, kMove, kReshape };
    void perturb() {
        const int n = tree_.size();
        const bool can_reshape = !shapes_.mutable_vars().empty();
        double r = rng_.uniform();
        if (n < 2) r = 1;              // only reshape possible
        if (!can_reshape) r *= 0.7;    // only tree moves possible
        if (r < 0.3) {
            last_ = Move::kSwap;
            int a = rng_.below(n), b = rng_.below(n - 1);
            if (b >= a) ++b;
            tree_.swap_blocks(a, b);
        } else if (r < 0.7) {
            last_ = Move::kMove;
            tree_.move(rng_.below(n), rng_);
        } else {
            last_ = Move::kReshape;
            const auto& mv = shapes_.mutable_vars();
            reshaped_var_ = mv[rng_.below(static_cast<int>(mv.size()))];
            reshaped_old_ = shapes_.dims(reshaped_var_);
            const double lo = shapes_.min_width(reshaped_var_);
            const double hi = shapes_.max_width(reshaped_var_);
            double w;
            if (rng_.coin())  // global: log-uniform over the allowed range
                w = lo * std::pow(hi / lo, rng_.uniform());
            else              // local: +-20%
                w = shapes_.width(reshaped_var_) * std::exp(rng_.uniform(-0.2, 0.2));
            shapes_.set_width(reshaped_var_, w);
        }
    }

    void save() { tree_backup_ = tree_; }
    void restore() {
        if (last_ == Move::kReshape)
            shapes_.set_dims(reshaped_var_, reshaped_old_);
        else
            tree_ = tree_backup_;
    }

    SAResult& finish(SAResult& res, Clock::time_point start) {
        res.placement = best_pl_;
        res.stats.best_hpwl = best_.hpwl;
        res.stats.best_area = best_.area;
        res.stats.seconds = std::chrono::duration<double>(Clock::now() - start).count();
        if (opt_.verbose)
            std::fprintf(stderr,
                         "[sa] n=%d moves=%ld acc=%.2f stages=%ld t0=%.3g  hpwl %.4g -> %.4g  "
                         "area %.4g -> %.4g  (%.2fs)\n",
                         p_.n(), res.stats.moves,
                         res.stats.moves ? double(res.stats.accepted) / res.stats.moves : 0.0,
                         res.stats.stages, res.stats.t0, res.stats.init_hpwl, best_.hpwl,
                         res.stats.init_area, best_.area, res.stats.seconds);
        return res;
    }

    const Problem& p_;
    SAOptions opt_;
    Rng rng_;
    ShapeModel shapes_;
    BStarTree tree_, tree_backup_;
    std::vector<int> obstacles_;
    SACost cost_;
    Placement placement_, best_pl_;
    Eval best_;
    Move last_ = Move::kSwap;
    int reshaped_var_ = -1;
    Shape reshaped_old_;
};

}  // namespace

SAResult anneal_lb(const Problem& p, const SAOptions& opt) { return LBAnnealer(p, opt).run(); }

}  // namespace fp
