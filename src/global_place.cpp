#include <algorithm>
#include <cmath>

#include "global_place.hpp"
#include "rng.hpp"

namespace fp {

namespace {

// WA wirelength of a 2-pin net along one axis, d = u - v: WA(d) = d * tanh(d / 2γ).
// Returns the value and writes dWA/dd.
inline double wa(double d, double gamma, double& grad) {
    const double z = d / (2 * gamma);
    const double t = std::tanh(z);
    grad = t + z * (1 - t * t);
    return d * t;
}

// Overlap of two centered rects along one axis: o = (wa + wb)/2 - |d|, d = ca - cb.
// Adds the gradient of ox*oy w.r.t. ca (for cb it is the negative).
struct Pair {
    double ox, oy, gx, gy;
};
inline bool overlap(double dx, double dy, double sw, double sh, Pair& p) {
    p.ox = sw - std::abs(dx);
    p.oy = sh - std::abs(dy);
    if (p.ox <= 0 || p.oy <= 0) return false;
    p.gx = -(dx > 0 ? 1.0 : dx < 0 ? -1.0 : 0.0) * p.oy;
    p.gy = -(dy > 0 ? 1.0 : dy < 0 ? -1.0 : 0.0) * p.ox;
    return true;
}

}  // namespace

void constraint_compact(std::vector<Rect>& rects, const std::vector<Rect>& obstacles) {
    const int n = static_cast<int>(rects.size());
    std::vector<double> cx(n), cy(n);
    for (int i = 0; i < n; ++i) {
        cx[i] = rects[i].x + rects[i].w / 2;
        cy[i] = rects[i].y + rects[i].h / 2;
    }
    // horiz[i*n+j]: the pair is separated in x (else in y).
    std::vector<char> horiz(size_t(n) * n, 0);
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j) {
            const double sw = rects[i].w + rects[j].w, sh = rects[i].h + rects[j].h;
            const double ox = (sw / 2 - std::abs(cx[i] - cx[j])) / sw;
            const double oy = (sh / 2 - std::abs(cy[i] - cy[j])) / sh;
            bool h;
            if (ox <= 0 && oy > 0) h = true;
            else if (oy <= 0 && ox > 0) h = false;
            else h = ox <= oy;  // both separated: larger gap; both overlapping: smaller overlap
            horiz[size_t(i) * n + j] = horiz[size_t(j) * n + i] = h;
        }
    std::vector<int> ord(n);
    std::vector<double> lb[2] = {std::vector<double>(n, 0), std::vector<double>(n, 0)};
    for (int round = 0; round < 16; ++round) {
    for (int axis = 0; axis < 2; ++axis) {
        const std::vector<double>& c = axis == 0 ? cx : cy;
        for (int i = 0; i < n; ++i) ord[i] = i;
        std::stable_sort(ord.begin(), ord.end(), [&](int a, int b) { return c[a] < c[b]; });
        std::vector<double> pos(n, 0);
        for (int a = 0; a < n; ++a) {
            const int j = ord[a];
            double v = lb[axis][j];
            for (int b = 0; b < a; ++b) {
                const int i = ord[b];
                if (bool(horiz[size_t(i) * n + j]) == (axis == 0))
                    v = std::max(v, pos[i] + (axis == 0 ? rects[i].w : rects[i].h));
            }
            pos[j] = v;
        }
        for (int i = 0; i < n; ++i) (axis == 0 ? rects[i].x : rects[i].y) = pos[i];
    }
    bool moved = false;
    for (int i = 0; i < n; ++i)
        for (const Rect& o : obstacles) {
            const Rect& r = rects[i];
            if (r.x >= o.x2() - 1e-9 || o.x >= r.x2() - 1e-9 || r.y >= o.y2() - 1e-9 || o.y >= r.y2() - 1e-9) continue;
            if (o.x2() - r.x <= o.y2() - r.y) lb[0][i] = std::max(lb[0][i], o.x2());
            else lb[1][i] = std::max(lb[1][i], o.y2());
            moved = true;
        }
    if (!moved) break;
    }
}

GPResult global_place(const std::vector<GPItem>& items, const std::vector<GPNet>& nets,
                      const std::vector<Rect>& obstacles, double W, double H,
                      const GPOptions& opt) {
    const int n = static_cast<int>(items.size());
    GPResult res;
    res.center.assign(n, Point{W / 2, H / 2});
    if (n == 0) return res;
    const double s = std::sqrt(W * H);
    double item_area = 0;
    for (const auto& it : items) item_area += it.w * it.h;
    item_area = std::max(item_area, 1e-9);

    // Start near the center (boundary items near their edges), with small noise.
    Rng rng(opt.seed * 0x9E3779B97F4A7C15ULL + 17);
    std::vector<double> x(n), y(n);
    for (int i = 0; i < n; ++i) {
        x[i] = W / 2 + rng.uniform(-0.15, 0.15) * W;
        y[i] = H / 2 + rng.uniform(-0.15, 0.15) * H;
        const GPItem& it = items[i];
        if (it.pull & kLeft) x[i] = it.w / 2;
        if (it.pull & kRight) x[i] = W - it.w / 2;
        if (it.pull & kBottom) y[i] = it.h / 2;
        if (it.pull & kTop) y[i] = H - it.h / 2;
        if (opt.init) {
            x[i] = (*opt.init)[i].x;
            y[i] = (*opt.init)[i].y;
        }
    }

    // Obstacles as centered rects.
    struct Obs {
        double cx, cy, w, h;
    };
    std::vector<Obs> obs;
    for (const Rect& o : obstacles) obs.push_back({o.x + o.w / 2, o.y + o.h / 2, o.w, o.h});

    auto wirelength = [&](double gamma, std::vector<double>* gx, std::vector<double>* gy) {
        double wl = 0, g;
        for (const GPNet& e : nets) {
            const double ua = x[e.a] + e.ax, va = y[e.a] + e.ay;
            const double ub = e.b >= 0 ? x[e.b] + e.bx : e.bx;
            const double vb = e.b >= 0 ? y[e.b] + e.by : e.by;
            if (gamma <= 0) {
                wl += e.w * (std::abs(ua - ub) + std::abs(va - vb));
                continue;
            }
            wl += e.w * wa(ua - ub, gamma, g);
            (*gx)[e.a] += e.w * g;
            if (e.b >= 0) (*gx)[e.b] -= e.w * g;
            wl += e.w * wa(va - vb, gamma, g);
            (*gy)[e.a] += e.w * g;
            if (e.b >= 0) (*gy)[e.b] -= e.w * g;
        }
        return wl;
    };

    std::vector<double> gx(n), gy(n), mx(n, 0), my(n, 0), vx(n, 0), vy(n, 0);
    const double wl0 = std::max(wirelength(0, nullptr, nullptr), 1e-9);
    const int iters = std::max(1, opt.iters);
    const double b1 = 0.9, b2 = 0.999;
    const double lambda_rate = std::pow(opt.lambda_max / opt.lambda0, 1.0 / iters);
    const int t_begin = static_cast<int>(opt.f_begin * iters), t_end = static_cast<int>(opt.f_end * iters);
    double lambda = opt.lambda0 * std::pow(lambda_rate, t_begin);
    Pair p;
    for (int t = t_begin; t < t_end; ++t) {
        const double f = double(t) / iters;
        const double gamma = s * opt.gamma0 * std::pow(opt.gamma1 / opt.gamma0, f);
        const double lr = s * opt.lr0 * std::pow(opt.lr1 / opt.lr0, f);
        std::fill(gx.begin(), gx.end(), 0.0);
        std::fill(gy.begin(), gy.end(), 0.0);
        wirelength(gamma, &gx, &gy);
        for (int i = 0; i < n; ++i) {  // gradients so far are of WL; normalize
            gx[i] /= wl0;
            gy[i] /= wl0;
        }
        const double ko = lambda / item_area;
        for (int i = 0; i < n; ++i) {
            const GPItem& a = items[i];
            for (int j = i + 1; j < n; ++j) {
                const GPItem& b = items[j];
                if (overlap(x[i] - x[j], y[i] - y[j], (a.w + b.w) / 2, (a.h + b.h) / 2, p)) {
                    gx[i] += ko * p.gx;
                    gy[i] += ko * p.gy;
                    gx[j] -= ko * p.gx;
                    gy[j] -= ko * p.gy;
                }
            }
            for (const Obs& o : obs)
                if (overlap(x[i] - o.cx, y[i] - o.cy, (a.w + o.w) / 2, (a.h + o.h) / 2, p)) {
                    gx[i] += 2 * ko * p.gx;  // obstacles cannot move: push twice as hard
                    gy[i] += 2 * ko * p.gy;
                }
            // Outline and boundary pull (squared distances).
            const double km = opt.mu / item_area, kb = opt.beta / (W * H);
            const double l = x[i] - a.w / 2, r = x[i] + a.w / 2, bt = y[i] - a.h / 2, tp = y[i] + a.h / 2;
            if (l < 0) gx[i] += km * 2 * l;
            if (r > W) gx[i] += km * 2 * (r - W);
            if (bt < 0) gy[i] += km * 2 * bt;
            if (tp > H) gy[i] += km * 2 * (tp - H);
            if (a.pull & kLeft) gx[i] += kb * 2 * l;
            if (a.pull & kRight) gx[i] += kb * 2 * (r - W);
            if (a.pull & kBottom) gy[i] += kb * 2 * bt;
            if (a.pull & kTop) gy[i] += kb * 2 * (tp - H);
            if (a.corner >= 0 && opt.corner_pull > 0) {  // linear gravity toward the corner
                const double kc = opt.corner_pull * a.w * a.h / (item_area * s);
                const double sg = a.corner == 0 ? 1.0 : -1.0;
                gx[i] += sg * kc;
                gy[i] += sg * kc;
            }
        }
        // Adam step.
        const double c1 = 1 - std::pow(b1, t - t_begin + 1), c2 = 1 - std::pow(b2, t - t_begin + 1);
        for (int i = 0; i < n; ++i) {
            mx[i] = b1 * mx[i] + (1 - b1) * gx[i];
            my[i] = b1 * my[i] + (1 - b1) * gy[i];
            vx[i] = b2 * vx[i] + (1 - b2) * gx[i] * gx[i];
            vy[i] = b2 * vy[i] + (1 - b2) * gy[i] * gy[i];
            x[i] -= lr * (mx[i] / c1) / (std::sqrt(vx[i] / c2) + 1e-12);
            y[i] -= lr * (my[i] / c1) / (std::sqrt(vy[i] / c2) + 1e-12);
            x[i] = std::clamp(x[i], 0.0, W);
            y[i] = std::clamp(y[i], 0.0, H);
        }
        lambda *= lambda_rate;
    }

    for (int i = 0; i < n; ++i) res.center[i] = {x[i], y[i]};
    res.wl = wirelength(0, nullptr, nullptr);
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j)
            if (overlap(x[i] - x[j], y[i] - y[j], (items[i].w + items[j].w) / 2,
                        (items[i].h + items[j].h) / 2, p))
                res.overlap += p.ox * p.oy;
        for (const Obs& o : obs)
            if (overlap(x[i] - o.cx, y[i] - o.cy, (items[i].w + o.w) / 2, (items[i].h + o.h) / 2, p))
                res.overlap += p.ox * p.oy;
    }
    return res;
}

}  // namespace fp
