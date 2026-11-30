/// \file random.hpp
/// \brief Portable random numbers: std::mt19937_64 has a sequence fixed by the standard, while the
/// standard distributions do not, so uniform deviates are built here from the raw 64-bit output.
/// The same seed gives the same numbers with any compiler and standard library.

#pragma once

#include <cstdint>
#include <random>

namespace hg {

class Rng {
public:
    explicit Rng(std::uint64_t seed) : eng_(seed) {}
    /// Uniform in [0, 1), 53 random bits.
    double uniform() { return static_cast<double>(eng_() >> 11) * 0x1.0p-53; }
    /// Uniform in [a, b).
    double uniform(double a, double b) { return a + (b - a) * uniform(); }
    std::uint64_t raw() { return eng_(); }
    /// Uniform integer in [0, n), n > 0, by rejection (no modulo bias).
    std::uint64_t below(std::uint64_t n) {
        const std::uint64_t limit = UINT64_MAX - UINT64_MAX % n;
        std::uint64_t r = eng_();
        while (r >= limit) r = eng_();
        return r % n;
    }

private:
    std::mt19937_64 eng_;
};

}  // namespace hg
