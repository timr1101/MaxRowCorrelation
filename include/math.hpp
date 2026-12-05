// ========================================================================================================
// math.hpp
// - Generic inner product:
//      every type for which multiplication is defined
//      std::array and std::vector
//      optimised for tiny, trivially copyable inputs like SpinStates (passed by value)
// - Generic Kronecker delta:
//      equality must be defined
//      optimized for tiny, trivially copyable inputs like SpinStates (passed by value)
// - Linspace:
//      generate n evenly spaced floating point values in the interval [a, b]
// ========================================================================================================


#ifndef MATH_HPP
#define MATH_HPP

#include <array>
#include <vector>
#include <concepts>
#include <numeric>
#include <cassert>

#include "types.hpp"

namespace math {

// Inner product
// The return type is always float and is not derived from the inputs, since some datatypes
// may be promoted to larger ones after multiplication (e.g. int8_t).
struct InnerProduct {
    // General: multiplication must be defined
    template<class S>
        requires requires(const S x, const S y) {
            { x * y }               -> std::convertible_to<float>;
        }
    [[nodiscard]] float operator()(const S a, const S b) const { return static_cast<float>(a * b); }
    
    // Specialization for std::array
    template<class T, Index n>
        requires requires(const std::array<T, n> x,
                          const std::array<T, n> y,
                          Index i)
        {
            { x[i] * y[i] } -> std::convertible_to<float>;
        }
    [[nodiscard]] float operator()(const std::array<T, n> a,
                                   const std::array<T, n> b) const
    {
        float sum = std::inner_product(a.begin(), a.end(), b.begin(), 0.0f);

        return sum;
    }

    // Specialization for std::vector
    template<class T>
        requires requires(const std::vector<T> x,
                          const std::vector<T> y,
                          Index i)
        {
            { x[i] * y[i] } -> std::convertible_to<float>;
        }
    [[nodiscard]] float operator()(const std::vector<T> a,
                                   const std::vector<T> b) const
    {
        assert((a.size() == b.size()) && "InnerProduct: Vectors must be equal in length.");

        float sum = std::inner_product(a.begin(), a.end(), b.begin(), 0.0f);

        return sum;
    }
};

inline InnerProduct inner{}; // One shared callable instance across als TUs

// Kronecker delta
struct KroneckerDelta {
    template<class S>
        requires std::equality_comparable<S>
    [[nodiscard]] float operator()(const S a, const S b) const { return a == b ? 1.0f : 0.0f; }
};

inline KroneckerDelta kronecker{}; // One shared callable instance across als TUs

// Linspace
[[nodiscard]] inline std::vector<float> linspace(float a, float b, int n)
{
    assert((n > 1) && "linspace: Expected more than one interval (n > 1).");

    std::vector<float> ls{};
    ls.reserve(n);
    const float step = (b - a) / static_cast<float>(n - 1);
    for (int i = 0; i < n; ++i) {
        const float x = a + i * step;
        ls.push_back(x);
    }

    return ls;
}

} // namespace math

#endif // MATH_HPP