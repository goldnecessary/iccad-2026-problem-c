#include <algorithm>
#include <utility>

#include "bstar.hpp"
#include "feasibility.hpp"

namespace fp {

void BStarTree::build_random(const std::vector<int>& blocks, int n_trees, Rng& rng) {
    nodes_.assign(blocks.size(), Node{});
    roots_.clear();
    n_trees = std::min<int>(n_trees, static_cast<int>(blocks.size()));
    for (int s = 0; s < static_cast<int>(blocks.size()); ++s) {
        nodes_[s].block = blocks[s];
        if (s < n_trees)
            roots_.push_back(s);
        else
            attach_random(s, rng);
    }
}

bool BStarTree::is_root(int s) const {
    return std::find(roots_.begin(), roots_.end(), s) != roots_.end();
}

void BStarTree::attach_random(int slot, Rng& rng) {
    // Pick a random attached node t != slot and a side; if that child exists, it becomes
    // the new node's child on the same side (standard B*-tree insertion).
    int t;
    do {
        t = rng.below(size());
    } while (t == slot || !attached(t));
    const bool left = rng.coin();
    int& link = left ? nodes_[t].left : nodes_[t].right;
    const int old = link;
    link = slot;
    nodes_[slot].parent = t;
    nodes_[slot].left = nodes_[slot].right = -1;
    if (old >= 0) {
        (left ? nodes_[slot].left : nodes_[slot].right) = old;
        nodes_[old].parent = slot;
    }
}

bool BStarTree::move(int slot, Rng& rng) {
    if (size() < 2) return false;
    // Push the block down to a leaf by swapping with a random child at each level...
    int cur = slot;
    while (nodes_[cur].left >= 0 || nodes_[cur].right >= 0) {
        int c;
        if (nodes_[cur].left >= 0 && nodes_[cur].right >= 0)
            c = rng.coin() ? nodes_[cur].left : nodes_[cur].right;
        else
            c = nodes_[cur].left >= 0 ? nodes_[cur].left : nodes_[cur].right;
        swap_blocks(cur, c);
        cur = c;
    }
    if (is_root(cur)) {  // a single-node tree: moving its block would empty it
        // Undo the (empty) push-down: cur == slot here, nothing was swapped.
        return false;
    }
    // ...detach that leaf and reinsert it anywhere.
    Node& leaf = nodes_[cur];
    Node& par = nodes_[leaf.parent];
    (par.left == cur ? par.left : par.right) = -1;
    leaf.parent = -1;
    attach_random(cur, rng);
    return true;
}

bool BStarTree::valid() const {
    std::vector<int> seen(nodes_.size(), 0);
    int count = 0;
    for (int r : roots_) {
        if (nodes_[r].parent != -1) return false;
        std::vector<int> stack{r};
        while (!stack.empty()) {
            const int s = stack.back();
            stack.pop_back();
            if (seen[s]++) return false;
            ++count;
            for (int c : {nodes_[s].left, nodes_[s].right})
                if (c >= 0) {
                    if (nodes_[c].parent != s) return false;
                    stack.push_back(c);
                }
        }
    }
    return count == size();
}

void pack_tree(const BStarTree& tree, int root, const ShapeModel& shapes,
               const std::vector<Rect>& obstacles, Placement& out, std::vector<int>* packed) {
    if (root < 0) return;
    std::vector<Rect> placed;  // this tree's blocks so far; their tops form the contour
    struct Item {
        int slot, parent;
        bool is_left;
    };
    std::vector<Item> stack{{root, -1, false}};
    while (!stack.empty()) {
        const Item it = stack.back();
        stack.pop_back();
        const int b = tree.block_at(it.slot);
        const Shape s = shapes.shape(b);

        double x = 0;
        if (it.parent >= 0) {
            const Rect& par = out[tree.block_at(it.parent)];
            x = it.is_left ? par.x + par.w : par.x;
        }
        const auto contour = [&](double x0) {
            double y = 0;
            for (const Rect& r : placed)
                if (r.x < x0 + s.w && r.x2() > x0) y = std::max(y, r.y2());
            return y;
        };

        // Obstacle handling. Right children (vertical stacks, e.g. the x = 0 left column)
        // are RAISED above a colliding obstacle, keeping their x. The root and left children
        // (horizontal chains) either shift RIGHT past it or are raised, whichever displaces
        // the block less: always shifting would push tall bottom-row blocks past every
        // overhead obstacle, always raising cannot get a row past a tall obstacle.
        // Each step strictly increases x or y, so the loop terminates.
        const bool horizontal = it.parent < 0 || it.is_left;
        Rect cand{x, contour(x), s.w, s.h};
        for (bool moved = true; moved;) {
            moved = false;
            for (const Rect& o : obstacles)
                if (overlaps(cand, o)) {
                    const double raise = o.y2() - cand.y;
                    const double shift = o.x2() - cand.x;
                    if (horizontal && shift < raise) {
                        cand.x = o.x2();
                        cand.y = contour(cand.x);
                    } else {
                        cand.y = o.y2();
                    }
                    moved = true;
                }
        }
        out[b] = cand;
        placed.push_back(cand);
        if (packed) packed->push_back(b);

        const auto& n = tree.node(it.slot);
        if (n.right >= 0) stack.push_back({n.right, it.slot, false});
        if (n.left >= 0) stack.push_back({n.left, it.slot, true});  // left subtree first
    }
}

}  // namespace fp
