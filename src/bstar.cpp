#include <algorithm>
#include <utility>

#include "bstar.hpp"
#include "feasibility.hpp"

namespace fp {

void BStarTree::build_random(const std::vector<int>& blocks, Rng& rng) {
    nodes_.assign(blocks.size(), Node{});
    root_ = -1;
    for (int s = 0; s < static_cast<int>(blocks.size()); ++s) {
        nodes_[s].block = blocks[s];
        if (root_ < 0)
            root_ = s;
        else
            attach_random(s, rng);
    }
}

void BStarTree::attach_random(int slot, Rng& rng) {
    // Pick a random attached node t != slot and a side; if that child exists, it becomes
    // the new node's child on the same side (standard B*-tree insertion).
    int t;
    do {
        t = rng.below(size());
    } while (t == slot || (nodes_[t].parent < 0 && t != root_));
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

void BStarTree::move(int slot, Rng& rng) {
    if (size() < 2) return;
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
    // ...detach that leaf (it is never the root, since size() >= 2) and reinsert it.
    Node& leaf = nodes_[cur];
    Node& par = nodes_[leaf.parent];
    (par.left == cur ? par.left : par.right) = -1;
    leaf.parent = -1;
    attach_random(cur, rng);
}

bool BStarTree::valid() const {
    if (nodes_.empty()) return root_ == -1;
    if (root_ < 0 || nodes_[root_].parent != -1) return false;
    std::vector<int> seen(nodes_.size(), 0), stack{root_};
    int count = 0;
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
    return count == size();
}

Placement pack_lb(const Problem& p, const BStarTree& tree, const ShapeModel& shapes,
                  const std::vector<int>& obstacle_blocks) {
    Placement pl(p.n());
    std::vector<Rect> obstacles;
    obstacles.reserve(obstacle_blocks.size());
    for (int b : obstacle_blocks) {
        pl[b] = p.blocks[b].target;
        obstacles.push_back(pl[b]);
    }
    if (tree.size() == 0) return pl;

    std::vector<Rect> placed;  // tree blocks so far; their tops form the contour
    placed.reserve(tree.size());
    struct Item {
        int slot, parent;
        bool is_left;
    };
    std::vector<Item> stack{{tree.root(), -1, false}};
    while (!stack.empty()) {
        const Item it = stack.back();
        stack.pop_back();
        const int b = tree.block_at(it.slot);
        const Shape s = shapes.shape(b);

        double x = 0;
        if (it.parent >= 0) {
            const Rect& par = pl[tree.block_at(it.parent)];
            x = it.is_left ? par.x + par.w : par.x;
        }
        const double x1 = x + s.w;
        double y = 0;
        for (const Rect& r : placed)
            if (r.x < x1 && r.x2() > x) y = std::max(y, r.y2());

        Rect cand{x, y, s.w, s.h};
        for (bool moved = true; moved;) {  // raise above colliding obstacles
            moved = false;
            for (const Rect& o : obstacles)
                if (overlaps(cand, o)) {
                    cand.y = o.y2();
                    moved = true;
                }
        }
        pl[b] = cand;
        placed.push_back(cand);

        const auto& n = tree.node(it.slot);
        if (n.right >= 0) stack.push_back({n.right, it.slot, false});
        if (n.left >= 0) stack.push_back({n.left, it.slot, true});  // left subtree first
    }
    return pl;
}

}  // namespace fp
