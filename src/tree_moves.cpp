#include "tree_moves.hpp"
#include <algorithm>
#include <cmath>

namespace fp {

bool fits(const Req& r, const BStarTree::SlotInfo& s) {
    if (s.tree < 0) return false;
    if (r.tree >= 0 && s.tree != r.tree) return false;
    if (r.row && !s.left_chain) return false;
    if (r.col && !s.right_chain) return false;
    return true;
}

bool can_host(const Req& r, const BStarTree::SlotInfo& host) {
    if (host.tree < 0) return false;
    if (r.tree >= 0 && host.tree != r.tree) return false;
    if (r.locked()) return false;  // roots never move
    if (r.row) return host.left_chain;
    if (r.col) return host.right_chain;
    return true;
}

void TreeMover::build(BStarTree& tree, const std::vector<int>& contents, int n_trees,
                      const std::vector<Req>& req, Rng& rng) {
    std::vector<int> order;
    std::vector<char> used(contents.size(), 0);
    for (int t = 0; t < n_trees; ++t) {
        int pick = -1;
        for (size_t i = 0; i < contents.size() && pick < 0; ++i)  // locked root of t
            if (!used[i] && req[contents[i]].locked() && req[contents[i]].tree == t) pick = int(i);
        for (size_t i = 0; i < contents.size() && pick < 0; ++i)  // anything allowed in t
            if (!used[i] && !req[contents[i]].locked() &&
                (req[contents[i]].tree < 0 || req[contents[i]].tree == t))
                pick = int(i);
        for (size_t i = 0; i < contents.size() && pick < 0; ++i)  // fallback
            if (!used[i]) pick = int(i);
        used[pick] = 1;
        order.push_back(contents[pick]);
    }
    for (size_t i = 0; i < contents.size(); ++i)
        if (!used[i]) order.push_back(contents[i]);
    for (int i = static_cast<int>(order.size()) - 1; i > n_trees; --i)  // shuffle the rest
        std::swap(order[i], order[n_trees + rng.below(i - n_trees + 1)]);

    tree.init_roots(order, n_trees);
    for (int s = n_trees; s < static_cast<int>(order.size()); ++s) {
        tree.slot_info(slots_);
        cand_.clear();
        for (int t = 0; t < s; ++t)
            if (can_host(req[order[s]], slots_[t])) cand_.push_back(t);
        if (cand_.empty())  // unreachable requirement (should not happen): put it anywhere
            for (int t = 0; t < s; ++t)
                if (slots_[t].tree >= 0) cand_.push_back(t);
        tree.attach(s, cand_[rng.below(static_cast<int>(cand_.size()))],
                    insert_as_left(req[order[s]], rng));
    }
}

int TreeMover::random_unlocked_slot(const BStarTree& tree, const std::vector<Req>& req, Rng& rng) {
    for (int tries = 0; tries < 32; ++tries) {
        const int s = rng.below(tree.size());
        if (!req[tree.block_at(s)].locked()) return s;
    }
    return -1;
}

bool TreeMover::swap(BStarTree& tree, const std::vector<Req>& req, Rng& rng) {
    if (tree.size() < 2) return false;
    const int a = random_unlocked_slot(tree, req, rng);
    if (a < 0) return false;
    tree.slot_info(slots_);
    const Req& ra = req[tree.block_at(a)];
    cand_.clear();
    for (int b = 0; b < tree.size(); ++b) {
        const Req& rb = req[tree.block_at(b)];
        if (b != a && !rb.locked() && fits(ra, slots_[b]) && fits(rb, slots_[a])) cand_.push_back(b);
    }
    if (cand_.empty()) return false;
    tree.swap_blocks(a, cand_[rng.below(static_cast<int>(cand_.size()))]);
    return true;
}

int TreeMover::pick_host(int content, const BStarTree& tree, Rng& rng, const MoveHint& hint) const {
    const int m = static_cast<int>(cand_.size());
    if (m == 1) return cand_[0];
    if (!hint.affinity || hint.n <= 0 || hint.prob <= 0 || rng.uniform() >= hint.prob)
        return cand_[rng.below(m)];
    host_score_.resize(m);
    double sum = 0;
    for (int i = 0; i < m; ++i) {
        const int other = tree.block_at(cand_[i]);
        double s = 0;
        if (content >= 0 && content < hint.n && other >= 0 && other < hint.n)
            s = hint.affinity[content * hint.n + other];
        if (hint.gp_xy && content >= 0 && content < hint.n && other >= 0 && other < hint.n) {
            const double dx = hint.gp_xy[2 * content] - hint.gp_xy[2 * other];
            const double dy = hint.gp_xy[2 * content + 1] - hint.gp_xy[2 * other + 1];
            const double dist = std::sqrt(dx * dx + dy * dy);
            // Prefer net-heavy and GP-near hosts; small base keeps a legal fallback.
            s = (s + 1e-3) / (1.0 + dist);
        } else {
            s = s + 1e-3;
        }
        host_score_[i] = s;
        sum += s;
    }
    if (sum <= 0) return cand_[rng.below(m)];
    double u = rng.uniform() * sum;
    for (int i = 0; i < m; ++i) {
        u -= host_score_[i];
        if (u <= 0) return cand_[i];
    }
    return cand_[m - 1];
}

bool TreeMover::move(BStarTree& tree, const std::vector<Req>& req, Rng& rng) {
    return move(tree, req, rng, MoveHint{});
}

bool TreeMover::move(BStarTree& tree, const std::vector<Req>& req, Rng& rng, const MoveHint& hint) {
    if (tree.size() < 2) return false;
    const int a = random_unlocked_slot(tree, req, rng);
    if (a < 0) return false;
    const BStarTree backup = tree;
    const int leaf = tree.detach(a, rng);
    if (leaf < 0) return false;
    tree.slot_info(slots_);
    const int content = tree.block_at(leaf);
    const Req& r = req[content];
    cand_.clear();
    for (int t = 0; t < tree.size(); ++t)
        if (t != leaf && can_host(r, slots_[t])) cand_.push_back(t);
    if (cand_.empty()) {
        tree = backup;
        return false;
    }
    tree.attach(leaf, pick_host(content, tree, rng, hint), insert_as_left(r, rng));
    return true;
}

bool TreeMover::all_fit(const BStarTree& tree, const std::vector<Req>& req) {
    tree.slot_info(slots_);
    for (int s = 0; s < tree.size(); ++s)
        if (!fits(req[tree.block_at(s)], slots_[s])) return false;
    return true;
}

}  // namespace fp
