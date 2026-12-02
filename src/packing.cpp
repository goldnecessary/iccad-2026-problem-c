#include <algorithm>

#include "feasibility.hpp"
#include "packing.hpp"

namespace fp {

Rect to_world(const Rect& r, Frame f, double W, double H) {
    switch (f) {
        case Frame::kLB: return r;
        case Frame::kRT: return {W - r.x - r.w, H - r.y - r.h, r.w, r.h};
        case Frame::kTL: return {r.x, H - r.y - r.h, r.w, r.h};
        case Frame::kBR: return {W - r.x - r.w, r.y, r.w, r.h};
    }
    return r;
}

namespace {

struct Packer {
    const std::vector<ItemGeom>& items;
    const PackOptions& opt;
    std::vector<Rect> placed;  // frame rects placed so far (the contour)

    double contour(double x0, double x1) const {
        double y = 0;
        for (const Rect& r : placed)
            if (r.x < x1 && r.x2() > x0) y = std::max(y, r.y2());
        return y;
    }
    // Lowest y at which the item at x rests on the contour.
    double rest_y(const ItemGeom& g, double x) const {
        double y = 0;
        for (const Rect& r : g.rects) y = std::max(y, contour(x + r.x, x + r.x2()) - r.y);
        return y;
    }
};

}  // namespace

void pack_items(const BStarTree& tree, int root, const std::vector<ItemGeom>& items,
                const PackOptions& opt, Placement& out, std::vector<int>* packed) {
    if (root < 0) return;
    Packer pk{items, opt, {}};
    struct Origin {
        double x = 0, y = 0;
    };
    std::vector<Origin> origin(tree.size());
    struct Work {
        int slot, parent;
        bool is_left, column;
    };
    std::vector<Work> stack{{root, -1, false, true}};
    while (!stack.empty()) {
        const Work it = stack.back();
        stack.pop_back();
        const int item = tree.block_at(it.slot);
        const ItemGeom& g = items[item];

        const double column_x = opt.root_fixed ? opt.root_x : 0.0;
        double x = it.parent < 0 ? column_x : 0.0;
        if (it.parent >= 0) {
            const Origin& po = origin[it.parent];
            const ItemGeom& pg = items[tree.block_at(it.parent)];
            // Column nodes stay at the column even if the root was shifted past an obstacle.
            x = it.is_left ? po.x + pg.w : (it.column ? column_x : po.x);
        }
        const bool fixed_root = it.parent < 0 && (opt.root_fixed || opt.root_prepacked);
        if (it.parent < 0 && opt.root_prepacked) x = 0;
        double y = fixed_root ? (opt.root_prepacked ? 0.0 : opt.root_y) : pk.rest_y(g, x);
        // Lower-contour clamp (island-internal): a left child never floats free on the
        // floor below its parent, so every member touches an earlier one -> connected.
        if (opt.clamp && it.is_left && y == 0 && g.h <= origin[it.parent].y) y = origin[it.parent].y;

        // Obstacles: right children / the root raise (keeping x); left children shift right
        // or raise, whichever displaces less; keep_floor items always shift.
        const bool must_shift = opt.keep_floor && (*opt.keep_floor)[item];
        const bool horizontal = it.is_left || (it.parent < 0 && must_shift);
        if (opt.obstacles && !fixed_root) {
            for (bool moved = true; moved;) {
                moved = false;
                for (const Rect& r : g.rects) {
                    const Rect cand{x + r.x, y + r.y, r.w, r.h};
                    for (const Rect& o : *opt.obstacles)
                        if (overlaps(cand, o)) {
                            const double raise = o.y2() - cand.y;
                            const double shift = o.x2() - cand.x;
                            if (horizontal && (must_shift || shift < raise)) {
                                x += shift;
                                y = pk.rest_y(g, x);
                            } else {
                                y += raise;
                            }
                            moved = true;
                            break;
                        }
                    if (moved) break;
                }
            }
        }
        origin[it.slot] = {x, y};
        for (size_t k = 0; k < g.rects.size(); ++k) {
            const Rect& r = g.rects[k];
            const Rect placed{x + r.x, y + r.y, r.w, r.h};
            pk.placed.push_back(placed);
            out[g.blocks[k]] = placed;
            if (packed) packed->push_back(g.blocks[k]);
        }
        const auto& n = tree.node(it.slot);
        if (n.right >= 0) stack.push_back({n.right, it.slot, false, it.column});
        if (n.left >= 0) stack.push_back({n.left, it.slot, true, false});  // left subtree first
    }
}

void pack_island_in_frame(const BStarTree& tree, const std::vector<int>& member_blocks,
                          const std::vector<Shape>& member_shapes,
                          const std::vector<Rect>& obstacles, const std::vector<char>& keep_floor,
                          ItemGeom& geom) {
    static thread_local std::vector<ItemGeom> items;
    static thread_local Placement local;
    const int m = static_cast<int>(member_blocks.size());
    items.resize(m);
    for (int i = 0; i < m; ++i) {
        items[i].rects.assign(1, Rect{0, 0, member_shapes[i].w, member_shapes[i].h});
        items[i].blocks.assign(1, i);
        items[i].w = member_shapes[i].w;
        items[i].h = member_shapes[i].h;
    }
    local.assign(m, Rect{});
    PackOptions opt;
    opt.clamp = true;
    opt.obstacles = &obstacles;
    opt.keep_floor = &keep_floor;
    pack_items(tree, tree.root(0), items, opt, local, nullptr);
    geom.rects.assign(local.begin(), local.end());
    geom.blocks = member_blocks;
    geom.w = geom.h = 0;
    for (const Rect& r : geom.rects) {
        geom.w = std::max(geom.w, r.x2());
        geom.h = std::max(geom.h, r.y2());
    }
}

void pack_island(const BStarTree& tree, const std::vector<int>& member_blocks,
                 const std::vector<Shape>& member_shapes, ItemGeom& geom) {
    // Members as one-rect items (item id = member index), packed in isolation with clamp.
    static thread_local std::vector<ItemGeom> items;
    static thread_local Placement local;
    const int m = static_cast<int>(member_blocks.size());
    items.resize(m);
    for (int i = 0; i < m; ++i) {
        items[i].rects.assign(1, Rect{0, 0, member_shapes[i].w, member_shapes[i].h});
        items[i].blocks.assign(1, i);  // write into local[i]
        items[i].w = member_shapes[i].w;
        items[i].h = member_shapes[i].h;
    }
    local.assign(m, Rect{});
    PackOptions opt;
    opt.clamp = true;
    pack_items(tree, tree.root(0), items, opt, local, nullptr);
    geom.rects.assign(local.begin(), local.end());
    geom.blocks = member_blocks;
    geom.w = geom.h = 0;
    for (const Rect& r : geom.rects) {
        geom.w = std::max(geom.w, r.x2());
        geom.h = std::max(geom.h, r.y2());
    }
}

}  // namespace fp
