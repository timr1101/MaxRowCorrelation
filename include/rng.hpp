// =================================================================================================
// rng.hpp
// - Define the random number generator engine and its seed here
// - Access all derived distributions through the rng namespace
// =================================================================================================


#ifndef RNG_HPP
#define RNG_HPP

#include <cstdint>
#include <random>
#include <type_traits>                  // std::is_integral_v, std::is_floating_point_v
#include <array>
#include <cmath>                        // std::sqrt
#include <numeric>                      // std::inner_product
#include <cassert>

#include <boost/random/xoshiro.hpp>

namespace rng {

// Engine alias: change here if needed
using Engine = boost::random::xoshiro256mm;

// Default Seed (one instance across all TUs)
inline std::uint64_t seed = 123456789ULL;

// Seed the engine (one instance across all TUs, shared between all distributions)
inline Engine eng(seed);

// Change seed and reseed the engine
inline void set_seed(std::uint64_t s)
{
    seed = s;
    eng.seed(seed);
}

// Get seed
[[nodiscard]] inline std::uint64_t get_seed() { return seed; }

// ---------- Distributions ----------

// Bernoulli distribution: true or false
class Bernoulli {
public:
    explicit Bernoulli(float p = 0.5f) : dist(p) { assert((p >= 0.0f && p <= 1.0f) && "Bernoulli: Invalid probabilty p."); }
    [[nodiscard]] bool operator()() { return dist(eng); }

private:
    std::bernoulli_distribution dist;
};

// Discrete uniform distribution: [a,b]
template<class Integer = int>
class DiscreteUniform {
    static_assert(std::is_integral_v<Integer> && !std::is_same_v<Integer,bool>,
        "DiscreteUniform: Integer must be an integral type (not bool).");

public:
    explicit DiscreteUniform(Integer a, Integer b) : dist(a, b) { assert((a <= b) && "DiscreteUniform: Invalid interval."); }
    [[nodiscard]] Integer operator()() { return dist(eng); }

private:
    std::uniform_int_distribution<Integer> dist;
};

// Continuous uniform distribution: [a,b)
template<class Real = float>
class ContinuousUniform {
    static_assert(std::is_floating_point_v<Real>,
        "ContinuousUniform: Real must be a floating-point type.");

public:
    explicit ContinuousUniform(Real a, Real b) : dist(a, b) { assert((a < b) && "ContinuousUniform: Invalid interval."); }
    [[nodiscard]] Real operator()() { return dist(eng); }

private:
    std::uniform_real_distribution<Real> dist;
};

// Gaussian distribution: unbound
template<class Real = float>
class Gaussian {
    static_assert(std::is_floating_point_v<Real>,
        "Gaussian: Real must be a floating-point type.");

public:
    explicit Gaussian(Real mu = Real{0}, Real sigma = Real{1}) : dist(mu, sigma) { assert((sigma > Real{0}) && "Gaussian: Standard deviation must be positive."); }
    [[nodiscard]] Real operator()() { return dist(eng); }

private:
    std::normal_distribution<Real> dist;
};

// Uniform n-component unit vector: n-dimensional hypersphere
// The dimension n is a template parameter since it must be known at compile time (array definitions).
// Procedure:
//      i) Generate n standard normal distributed floating point values
//      ii) Normalize the resulting vector (divide by its norm)
template<class Real = float, int n = 3>
class UnitVec {
    static_assert(std::is_floating_point_v<Real>,
        "UnitVec: Real must be a floating-point type.");
    static_assert(n >= 1, "UnitVec: Invalid dimension n.");

public:
    using VecN = std::array<Real, n>;
    [[nodiscard]] VecN operator()()
    {
        // Initialise an empty n-component vector (represented by an array) and it's norm
        VecN x{};
        Real norm_sq{0};

        // Generate standard normal distribution samples until ||x|| > 0
        // The probability of an underflow in all components in almost zero.
        do{
            for (Real& x_i : x) {
                x_i = st_normal_dist();
            }

            norm_sq = std::inner_product(x.begin(), x.end(), x.begin(), Real{0});
        } while(norm_sq == Real{0});

        // Normalize
        const Real inv_norm = Real{1} / std::sqrt(norm_sq);
        for(Real& x_i : x) {
            x_i *= inv_norm;
        }                

        return x;
    }

private:
    Gaussian<Real> st_normal_dist{};
};

} // namespace rng

#endif // RNG_HPP
