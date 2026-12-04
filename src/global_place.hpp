// Analytical global placement of rigid items (single blocks or islands) inside a fixed
// outline, used to seed the B*-tree forest before simulated annealing.
//
// Objective (minimized with Adam):
//   WL / WL0                          weighted-average (WA) smooth wirelength; all nets are
//                                     2-pin, where WA(d) = d * tanh(d / 2γ) exactly
//   + λ · overlap / Σ item area       pairwise rectangle overlap (items vs items / obstacles)
//   + μ · outline / Σ item area       squared distance outside [0, W] x [0, H]
//   + β · pull / outline area         squared distance of a boundary-coded item to its edge(s)
// λ ramps up geometrically and γ shrinks, so items first cluster by connectivity and are
// then spread apart. The result still overlaps a little; it only seeds the tree.
#pragma once

#include <cstdint>
#include <vector>

#include "problem.hpp"

namespace fp {

struct GPItem {
    double w = 0, h = 0;  // bounding box of the item
    int pull = 0;         // Side bits: edges the item must touch (boundary requirement)
    int corner = -1;      // tree-aware GP: 0 = pull toward (0, 0), 1 = toward (W, H), -1 none
};

// A 2-pin net between item a (at offset (ax, ay) from its center) and either item b (with
// offset (bx, by)) or, if b < 0, the fixed point (bx, by).
struct GPNet {
    int a = -1, b = -1;
    double ax = 0, ay = 0, bx = 0, by = 0;
    double w = 0;
};

struct GPOptions {
    int iters = 400;
    double lambda0 = 0.02, lambda_max = 200;  // overlap weight ramp
    double mu = 50;                            // outline penalty weight
    double beta = 20;                          // boundary pull weight
    double lr0 = 0.03, lr1 = 0.003;            // step size, x sqrt(W*H), geometric decay
    double gamma0 = 0.1, gamma1 = 0.01;        // WA smoothing, x sqrt(W*H)
    double corner_pull = 0;                    // weight of the corner pull (GPItem::corner)
    double f_begin = 0, f_end = 1;             // run this fraction of the schedule
    const std::vector<Point>* init = nullptr;  // start centers (else near the center)
    std::uint64_t seed = 0;
};

struct GPResult {
    std::vector<Point> center;  // per item
    double wl = 0;              // final exact (HPWL) wirelength of the nets
    double overlap = 0;         // final total pairwise overlap area (items + obstacles)
};

// Legalize + compact rects toward (0, 0): every pair is separated along one axis (the axis it
// is already separated on; if both or neither, the one with the larger relative gap / smaller
// relative overlap), ordered by its current centers, and positions are the longest paths of
// the two constraint graphs. The result never overlaps and keeps the relative order.
// Obstacles: an item that ends up overlapping one gets a lower bound past it (right or
// above, whichever moves it less), and the compaction is repeated.
void constraint_compact(std::vector<Rect>& rects, const std::vector<Rect>& obstacles = {});

GPResult global_place(const std::vector<GPItem>& items, const std::vector<GPNet>& nets,
                      const std::vector<Rect>& obstacles, double W, double H,
                      const GPOptions& opt = {});

}  // namespace fp
