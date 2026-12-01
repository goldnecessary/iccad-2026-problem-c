// Shape variables. Each block maps to one variable:
//   - fixed / preplaced blocks: immutable, the given (w, h);
//   - MIB members: one shared variable per group (immutable if the group has a
//     fixed/preplaced member, whose shape then applies to all), so MIB holds by construction;
//   - other soft blocks: their own mutable variable.
// Mutable variables keep w on the grid and h = snap_up(kSoftAreaFactor * area / w), so the
// area stays within [0.9915 a, 0.9915 a + w*kGrid], inside the 1% tolerance, and every
// block uses ~0.85% less area than its target.
#pragma once

#include <vector>

#include "problem.hpp"

namespace fp {

inline constexpr double kSoftAreaFactor = 0.9915;
inline constexpr double kMaxAspect = 3.0;  // GT soft blocks never exceed 3:1

class ShapeModel {
public:
    explicit ShapeModel(const Problem& p);

    int var_of(int block) const { return var_of_[block]; }
    Shape shape(int block) const { return vars_[var_of_[block]].dim; }
    const std::vector<int>& mutable_vars() const { return mutable_; }

    double width(int var) const { return vars_[var].dim.w; }
    double min_width(int var) const { return vars_[var].w_min; }
    double max_width(int var) const { return vars_[var].w_max; }
    Shape dims(int var) const { return vars_[var].dim; }

    // Snap w to the grid, clamp to [w_min, w_max], and derive h. Mutable vars only.
    void set_width(int var, double w);
    // Restore a previously read (w, h) exactly (for undo).
    void set_dims(int var, Shape d) { vars_[var].dim = d; }

private:
    struct Var {
        double area = 0;
        bool is_mutable = false;
        double w_min = 0, w_max = 0;
        Shape dim;
    };
    std::vector<Var> vars_;
    std::vector<int> var_of_;
    std::vector<int> mutable_;
};

}  // namespace fp
