// Contour packing of "items": a single block or a rigid island (a set of member rects).
//
// Items are placed by their actual rects, not their bounding box (HB*-tree "contour
// nodes"): y = max over member rects of (contour under the rect - rect's local y), so
// other items can fill an island's pockets. Tree semantics as in bstar.hpp:
//   left child  x = parent.x + parent bbox width
//   right child x = parent.x, except on the root's right-chain (the column): x = 0
#pragma once

#include <vector>

#include "bstar.hpp"
#include "problem.hpp"

namespace fp {

struct ItemGeom {
    std::vector<Rect> rects;  // local rects; min x = min y = 0
    std::vector<int> blocks;  // block id per rect
    double w = 0, h = 0;      // local bounding box
};

// Frames: each tree / corner packs toward the origin of its own frame. The map frame <->
// world is an involution (mirror in x and/or y inside the W x H outline), exact on the grid.
enum class Frame : int { kLB = 0, kRT = 1, kTL = 2, kBR = 3 };
Rect to_world(const Rect& r, Frame f, double W, double H);
inline Rect to_frame(const Rect& r, Frame f, double W, double H) { return to_world(r, f, W, H); }

struct PackOptions {
    const std::vector<Rect>* obstacles = nullptr;  // frame coordinates
    const std::vector<char>* keep_floor = nullptr; // per item: never raised, only shifted
    bool clamp = false;  // lower-contour clamp for left children (island-internal packing)
    // Anchored islands: the root sits exactly at (root_x, root_y) (a preplaced member) and
    // the column is at x = root_x instead of 0.
    bool root_fixed = false;
    double root_x = 0, root_y = 0;
    // The root item's rects are already in frame coordinates (an island packed in place
    // around obstacles): place it at (0, 0) as is.
    bool root_prepacked = false;
};

// Pack the tree rooted at `root`; tree contents are item ids into `items`. Writes each
// member block's frame rect into out[block], appends packed block ids to `packed`.
void pack_items(const BStarTree& tree, int root, const std::vector<ItemGeom>& items,
                const PackOptions& opt, Placement& out, std::vector<int>* packed);

// Island packed in place, in a frame with obstacles (tree root / corner islands, whose
// position is known): members route around obstacles individually (column members raise,
// row members with keep_floor shift), clamp on. `geom` gets frame coordinates; the result
// may be disconnected (obstacles void the clamp proof), so the caller must check.
void pack_island_in_frame(const BStarTree& tree, const std::vector<int>& member_blocks,
                          const std::vector<Shape>& member_shapes,
                          const std::vector<Rect>& obstacles, const std::vector<char>& keep_floor,
                          ItemGeom& geom);

// Island-internal packing: tree contents are member indices into `member_rects` (local
// shapes at the origin); clamp on, no obstacles, so the result is connected. Fills `geom`.
void pack_island(const BStarTree& tree, const std::vector<int>& member_blocks,
                 const std::vector<Shape>& member_shapes, ItemGeom& geom);

}  // namespace fp
