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

    // Like build_random, but only creates the roots: slots n_trees.. stay detached, to be
    // placed with attach() (e.g. at positions satisfying boundary requirements).
    void init_roots(const std::vector<int>& blocks, int n_trees);

    // Where a slot sits: which tree, and whether it is on the root's left-chain (the row
    // at the frame's y = 0) and/or right-chain (the column at the frame's x = 0). The root
    // is on both. Detached slots have tree = -1.
    struct SlotInfo {
        int tree = -1;
        bool left_chain = false, right_chain = false;
    };
    void slot_info(std::vector<SlotInfo>& out) const;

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

    // First half of move(): push the block at `slot` down to a leaf (swapping with random
    // children) and detach that leaf. Returns the detached slot, which now holds the block,
    // or -1 (nothing changed) if that would empty a tree. Never takes any OTHER block off a
    // root chain: chain slots stay chain slots, and the push-down path can only enter a
    // chain from its own start.
    int detach(int slot, Rng& rng);
    // Second half: insert detached `slot` as the left/right child of attached `target`;
    // an existing child on that side becomes the new node's child on the same side.
    void attach(int slot, int target, bool as_left);
    bool attached(int s) const { return nodes_[s].parent >= 0 || is_root(s); }

    // Structural invariants (links consistent, every slot reachable exactly once).
    bool valid() const;

private:
    bool is_root(int s) const;
    void attach_random(int slot, Rng& rng);  // slot must be detached
    std::vector<Node> nodes_;
    std::vector<int> roots_;
};

// Pack the tree rooted at `root` toward (0, 0) of its frame, avoiding `obstacles` (frame
// coordinates): a block whose contour position collides with one is raised to the
// obstacle's top until clear. Writes frame-coordinate rects into out[block] and appends
// the packed blocks to `packed` (if non-null).
// `keep_floor` (per block, may be empty): such blocks never get raised over an obstacle,
// only shifted right, so a bottom-row block keeps y = 0 (B / T-coded boundary blocks).
void pack_tree(const BStarTree& tree, int root, const ShapeModel& shapes,
               const std::vector<Rect>& obstacles, Placement& out,
               std::vector<int>* packed = nullptr,
               const std::vector<char>& keep_floor = {});

}  // namespace fp
