#include <cmath>
#include <map>

#include "shapes.hpp"

namespace fp {

std::vector<Shape> initial_shapes(const Problem& p) {
    const int n = p.n();
    std::vector<Shape> s(n);
    for (int i = 0; i < n; ++i) {
        const Block& b = p.blocks[i];
        if (b.shaped()) {
            s[i] = {b.target.w, b.target.h};
        } else {
            const double side = std::sqrt(b.area);
            s[i] = {side, side};
        }
    }

    // MIB: propagate the shape of a shaped member (or of the first member) to the rest.
    std::map<int, int> leader;  // mib id -> block whose shape is shared
    for (int i = 0; i < n; ++i) {
        const int g = p.blocks[i].mib;
        if (g <= 0) continue;
        auto it = leader.find(g);
        if (it == leader.end())
            leader[g] = i;
        else if (p.blocks[i].shaped() && !p.blocks[it->second].shaped())
            it->second = i;
    }
    for (int i = 0; i < n; ++i) {
        const int g = p.blocks[i].mib;
        if (g > 0 && !p.blocks[i].shaped()) s[i] = s[leader[g]];
    }
    return s;
}

}  // namespace fp
