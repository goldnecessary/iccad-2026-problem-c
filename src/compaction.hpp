// Post-process compaction: 1D constraint-graph compaction toward the lower-left, x and y
// alternating, keeping every hard constraint and not adding soft violations by design:
//   - pairs that overlap in the other axis keep their order (no overlap);
//   - preplaced blocks never move (they stop the blocks behind them);
//   - each cluster keeps a spanning tree of its edge contacts (abutting pairs along the
//     axis stay exactly abutting, stacked pairs keep a positive shared length);
//   - R / T blocks that touched the high edge are pulled back to the new edge.
// Shapes never change, so MIB / area / fixed-shape constraints are untouched.
#pragma once

#include "problem.hpp"

namespace fp {

Placement compact(const Problem& p, const Placement& pl, int rounds = 4);

}  // namespace fp
