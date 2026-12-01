#include <algorithm>
#include <cmath>
#include <map>

#include "grid.hpp"
#include "shape_model.hpp"

namespace fp {

ShapeModel::ShapeModel(const Problem& p) : var_of_(p.n(), -1) {
    std::map<int, int> mib_var;  // MIB id -> var
    for (int i = 0; i < p.n(); ++i) {
        const Block& b = p.blocks[i];
        if (b.mib > 0) {
            auto it = mib_var.find(b.mib);
            if (it != mib_var.end()) {
                var_of_[i] = it->second;
                Var& v = vars_[it->second];
                if (b.shaped() && v.is_mutable) {  // a shaped member dictates the group shape
                    v.is_mutable = false;
                    v.dim = {b.target.w, b.target.h};
                }
                continue;
            }
            mib_var[b.mib] = static_cast<int>(vars_.size());
        }
        var_of_[i] = static_cast<int>(vars_.size());
        Var v;
        v.area = b.area;
        if (b.shaped()) {
            v.dim = {b.target.w, b.target.h};
        } else {
            v.is_mutable = true;
            v.w_min = snap_up(std::sqrt(b.area / kMaxAspect));
            v.w_max = std::max(v.w_min, snap_down(std::sqrt(b.area * kMaxAspect)));
        }
        vars_.push_back(v);
    }
    for (int v = 0; v < static_cast<int>(vars_.size()); ++v)
        if (vars_[v].is_mutable) {
            mutable_.push_back(v);
            set_width(v, std::sqrt(vars_[v].area));  // start square
        }
}

void ShapeModel::set_width(int var, double w) {
    Var& v = vars_[var];
    w = std::clamp(snap(w), v.w_min, v.w_max);
    v.dim = {w, snap_up(kSoftAreaFactor * v.area / w)};
}

}  // namespace fp
