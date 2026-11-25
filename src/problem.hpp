// Problem model for the FloorSet (ICCAD 2026 Problem C) floorplanner.
#pragma once

#include <cstddef>
#include <vector>

namespace fp {

// Geometric tolerance, matching the official evaluator (overlap / boundary checks use 1e-6).
inline constexpr double kEps = 1e-6;
// Soft-block area tolerance and fixed/preplaced dimension tolerance used by the evaluator.
inline constexpr double kAreaTolerance = 0.01;
inline constexpr double kDimTolerance = 1e-4;

struct Rect {
    double x = 0, y = 0, w = 0, h = 0;
    double x2() const { return x + w; }
    double y2() const { return y + h; }
};

struct Shape {
    double w = 0, h = 0;
};

// Boundary-code bitmask, relative to the solution's own bounding box.
enum Side : int { kLeft = 1, kRight = 2, kTop = 4, kBottom = 8 };

struct Block {
    double area = 0;      // target area a_i
    bool fixed = false;   // (w, h) must equal target.w / target.h exactly (no rotation)
    bool preplaced = false;  // (x, y, w, h) must equal target exactly
    int mib = 0;          // MIB group id (0 = none); members must share (w, h)
    int cluster = 0;      // grouping id (0 = none); members must form one connected component
    int boundary = 0;     // Side bitmask (0 = none)
    Rect target;          // w/h valid if fixed || preplaced; x/y valid if preplaced

    bool shaped() const { return fixed || preplaced; }
};

struct B2BNet {
    int a, b;
    double w;
};

struct P2BNet {
    int pin, block;
    double w;
};

struct Point {
    double x, y;
};

struct Problem {
    std::vector<Block> blocks;
    std::vector<B2BNet> b2b;
    std::vector<P2BNet> p2b;
    std::vector<Point> pins;

    int n() const { return static_cast<int>(blocks.size()); }
};

using Placement = std::vector<Rect>;  // one Rect per block, lower-left origin

}  // namespace fp
