// Trivial always-feasible packers used to bootstrap the pipeline and as a safety net.
#pragma once

#include <vector>

#include "problem.hpp"

namespace fp {

// Preplaced blocks at their targets; all other blocks in height-sorted shelves
// starting at (0, 0), skipping past preplaced blocks. Row width ~ sqrt(1.15 * total area).
Placement shelf_pack(const Problem& p, const std::vector<Shape>& shapes);

// Last-resort fallback: preplaced blocks at their targets, every other block stacked
// in one column above the highest preplaced block. Overlap-free by construction.
Placement stack_fallback(const Problem& p, const std::vector<Shape>& shapes);

}  // namespace fp
