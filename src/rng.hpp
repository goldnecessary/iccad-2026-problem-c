// Seeded random number generator with the helpers the search needs.
#pragma once

#include <cstdint>
#include <random>

namespace fp {

class Rng {
public:
    explicit Rng(std::uint64_t seed = 0) : gen_(seed) {}

    double uniform() { return std::uniform_real_distribution<double>(0.0, 1.0)(gen_); }
    double uniform(double lo, double hi) { return std::uniform_real_distribution<double>(lo, hi)(gen_); }
    int below(int n) { return std::uniform_int_distribution<int>(0, n - 1)(gen_); }
    bool coin() { return below(2) == 1; }

private:
    std::mt19937_64 gen_;
};

}  // namespace fp
