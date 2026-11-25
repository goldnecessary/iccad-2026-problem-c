#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

#include "feasibility.hpp"
#include "shelf_packer.hpp"

namespace fp {

Placement shelf_pack(const Problem& p, const std::vector<Shape>& shapes) {
    const int n = p.n();
    Placement pl(n);
    std::vector<Rect> obstacles;
    std::vector<int> movable;
    double total_area = 0, max_w = 0;
    for (int i = 0; i < n; ++i) {
        total_area += shapes[i].w * shapes[i].h;
        if (p.blocks[i].preplaced) {
            pl[i] = p.blocks[i].target;
            obstacles.push_back(pl[i]);
        } else {
            movable.push_back(i);
            max_w = std::max(max_w, shapes[i].w);
        }
    }
    const double row_width = std::max(std::sqrt(1.15 * total_area), max_w);

    // Tallest first, so each row's height is set by its first block.
    std::stable_sort(movable.begin(), movable.end(),
                     [&](int a, int b) { return shapes[a].h > shapes[b].h; });

    double x = 0, row_y = 0, row_h = 0;
    for (int i : movable) {
        const double w = shapes[i].w, h = shapes[i].h;
        while (true) {
            if (x > 0 && x + w > row_width + kEps) {  // start a new row
                double step = row_h;
                if (step <= 0) {
                    // Row holds nothing but obstacles: jump to the lowest obstacle top above row_y.
                    step = std::numeric_limits<double>::infinity();
                    for (const Rect& o : obstacles)
                        if (o.y2() > row_y + kEps) step = std::min(step, o.y2() - row_y);
                }
                row_y += step;
                x = 0;
                row_h = 0;
            }
            const Rect cand{x, row_y, w, h};
            const Rect* hit = nullptr;
            for (const Rect& o : obstacles)
                if (overlaps(cand, o)) {
                    hit = &o;
                    break;
                }
            if (!hit) {
                pl[i] = cand;
                x += w;
                row_h = std::max(row_h, h);
                break;
            }
            x = hit->x2();  // skip past the blocking preplaced block
        }
    }
    return pl;
}

Placement stack_fallback(const Problem& p, const std::vector<Shape>& shapes) {
    const int n = p.n();
    Placement pl(n);
    double y = 0;
    for (int i = 0; i < n; ++i)
        if (p.blocks[i].preplaced) {
            pl[i] = p.blocks[i].target;
            y = std::max(y, pl[i].y2());
        }
    for (int i = 0; i < n; ++i)
        if (!p.blocks[i].preplaced) {
            pl[i] = {0, y, shapes[i].w, shapes[i].h};
            y += shapes[i].h;
        }
    return pl;
}

}  // namespace fp
