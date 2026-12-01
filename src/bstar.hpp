// B*-tree over a subset of blocks, and contour packing toward the (0, 0) corner.
//
// Child roles (original B*-tree convention, used everywhere in this project):
//   left child  = placed immediately to the RIGHT of its parent (x = parent.x + parent.w)
//   right child = placed ABOVE its parent at the same x       (x = parent.x)
// y is the lowest position on the contour of already-placed blocks (preorder DFS,
// left subtree before right subtree).
#pragma once

#include <vector>

#include "problem.hpp"
#include "rng.hpp"
#include "shape_model.hpp"

namespace fp {

class BStarTree {
public:
    struct Node {
        int block = -1;
        int parent = -1, left = -1, right = -1;
    };

    // Insert `blocks` one by one at random positions.
    void build_random(const std::vector<int>& blocks, Rng& rng);

    int size() const { return static_cast<int>(nodes_.size()); }
    int root() const { return root_; }
    const Node& node(int slot) const { return nodes_[slot]; }
    int block_at(int slot) const { return nodes_[slot].block; }

    // Exchange the blocks held by two slots (tree structure unchanged).
    void swap_blocks(int a, int b) { std::swap(nodes_[a].block, nodes_[b].block); }

    // Delete the block at `slot` and reinsert it at a random position.
    void move(int slot, Rng& rng);

    // Structural invariants (parent/child links consistent, every slot reachable once).
    bool valid() const;

private:
    void attach_random(int slot, Rng& rng);  // slot must be detached
    std::vector<Node> nodes_;
    int root_ = -1;
};

// Pack the tree's blocks; blocks not in the tree keep `fixed_rects` positions (preplaced)
// and act as obstacles: a block whose contour position collides with one is raised to the
// obstacle's top until clear. Returns one Rect per problem block.
Placement pack_lb(const Problem& p, const BStarTree& tree, const ShapeModel& shapes,
                  const std::vector<int>& obstacle_blocks);

}  // namespace fp
