// Requirement-preserving construction and perturbation of B*-trees.
//
// A requirement says where a slot's content (a block, an island, or an island member) may
// sit: in which tree, and whether it must be on the root's left-chain ("row": the frame's
// y = 0 row) and/or right-chain ("col": the frame's x = 0 column). Row + col = the root,
// which never moves (locked). Moves keep every requirement by construction:
//   - a constrained content is only reinserted under a node of its chain (row: as left
//     child of a row node; col: as right child of a column node);
//   - swaps only pair slots that both contents accept;
//   - BStarTree::detach never takes another content off a chain.
#pragma once

#include <vector>

#include "bstar.hpp"
#include "rng.hpp"

namespace fp {

struct Req {
    int tree = -1;     // required tree index, -1 = any
    bool row = false;  // on the root's left-chain (frame y = 0)
    bool col = false;  // on the root's right-chain (frame x = 0)
    bool locked() const { return row && col; }  // = the root of `tree`
};

bool fits(const Req& r, const BStarTree::SlotInfo& s);
bool can_host(const Req& r, const BStarTree::SlotInfo& host);

class TreeMover {
public:
    // Build `tree` over contents (ids index into `req`), `n_trees` roots. A locked content
    // of tree t becomes its root; otherwise any content allowed in t.
    void build(BStarTree& tree, const std::vector<int>& contents, int n_trees,
               const std::vector<Req>& req, Rng& rng);
    // Requirement-preserving placement of `content` (in tree t) as a child of `host`:
    // whether host may take it, and on which sides (row -> left only, col -> right only).
    static bool side_allowed(const Req& r, bool as_left) { return !((r.row && !as_left) || (r.col && as_left)); }
    // Optional bias for move(): prefer attaching beside a strongly connected neighbor.
    // affinity[content_a * n + content_b] = connection strength (0 = none); n = #contents.
    // gp_xy[2*content + 0/1] = GP (or proxy) center; empty = ignore proximity.
    struct MoveHint {
        const double* affinity = nullptr;  // row-major n x n, or null
        int n = 0;
        const double* gp_xy = nullptr;     // 2 * n, or null
        double prob = 0;                   // 0 = uniform random host (default)
    };

    // Random requirement-preserving swap / move. Return false if nothing changed.
    bool swap(BStarTree& tree, const std::vector<Req>& req, Rng& rng);
    bool move(BStarTree& tree, const std::vector<Req>& req, Rng& rng);
    bool move(BStarTree& tree, const std::vector<Req>& req, Rng& rng, const MoveHint& hint);
    // Safety net: does every slot satisfy its content's requirement?
    bool all_fit(const BStarTree& tree, const std::vector<Req>& req);

private:
    int random_unlocked_slot(const BStarTree& tree, const std::vector<Req>& req, Rng& rng);
    bool insert_as_left(const Req& r, Rng& rng) const { return r.row ? true : r.col ? false : rng.coin(); }
    int pick_host(int content, const BStarTree& tree, Rng& rng, const MoveHint& hint) const;
    std::vector<BStarTree::SlotInfo> slots_;
    std::vector<int> cand_;
    mutable std::vector<double> host_score_;
};

}  // namespace fp
