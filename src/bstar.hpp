// B*-tree forest (one or more trees over disjoint block sets) and contour packing.
//
// Child roles (original B*-tree convention, used everywhere in this project):
//   left child  = placed immediately to the RIGHT of its parent (x = parent.x + parent.w)
//   right child = placed ABOVE its parent at the same x       (x = parent.x)
// y is the lowest position on the contour of already-placed blocks (preorder DFS,
// left subtree before right subtree). Packing is toward the origin of the tree's frame;
// the RT tree is packed in a frame mirrored in both axes.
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

    // The first `n_trees` blocks become roots (n_trees <= blocks.size()); the rest are
    // inserted one by one at random positions in any tree.
    void build_random(const std::vector<int>& blocks, int n_trees, Rng& rng);

    int size() const { return static_cast<int>(nodes_.size()); }
    int num_trees() const { return static_cast<int>(roots_.size()); }
    int root(int t) const { return roots_[t]; }
    const Node& node(int slot) const { return nodes_[slot]; }
    int block_at(int slot) const { return nodes_[slot].block; }

    // Exchange the blocks held by two slots (tree structure unchanged; may cross trees).
    void swap_blocks(int a, int b) { std::swap(nodes_[a].block, nodes_[b].block); }

    // Delete the block at `slot` and reinsert it at a random position in any tree.
    // Returns false (and changes nothing) if that would empty a tree.
    bool move(int slot, Rng& rng);

    // Structural invariants (links consistent, every slot reachable exactly once).
    bool valid() const;

private:
    bool is_root(int s) const;
    bool attached(int s) const { return nodes_[s].parent >= 0 || is_root(s); }
    void attach_random(int slot, Rng& rng);  // slot must be detached
    std::vector<Node> nodes_;
    std::vector<int> roots_;
};

// Pack the tree rooted at `root` toward (0, 0) of its frame, avoiding `obstacles` (frame
// coordinates): a block whose contour position collides with one is raised to the
// obstacle's top until clear. Writes frame-coordinate rects into out[block] and appends
// the packed blocks to `packed` (if non-null).
void pack_tree(const BStarTree& tree, int root, const ShapeModel& shapes,
               const std::vector<Rect>& obstacles, Placement& out,
               std::vector<int>* packed = nullptr);

}  // namespace fp
