// Initial block shapes.
#pragma once

#include <vector>

#include "problem.hpp"

namespace fp {

// Fixed / preplaced blocks get their given (w, h). Soft blocks are square with the
// exact target area. Every member of an MIB group gets the same shape: the shape of
// its fixed/preplaced member if it has one, otherwise a shared square. (In the
// validation set all MIB members share one target area, so this is always legal.)
std::vector<Shape> initial_shapes(const Problem& p);

}  // namespace fp
