// =================================================================================================
// gaussian.hpp
// =================================================================================================


#ifndef GAUSSIAN_HPP
#define GAUSSIAN_HPP

#include <vector>
#include <cassert>

#include "types.hpp"
#include "rng.hpp"

namespace bonds {

template<float mu = 0.0f, float sigma = 1.0f>
class Gaussian {
    static_assert(sigma > 0.0f, "Standard deviation must be positive.");

public:
    // Constructor
    explicit Gaussian(Index N) : N_(N), Js(N)
    {
        // Generate gaussian sampled coupling constants
        for (Index i = 0; i < N_; ++i) {
            Js[i] = gauss_gen();
        }
    }

    // Getter
    template<class IdxProvider>
        requires IsIdxProvider<IdxProvider>
    [[nodiscard]] float getBond(IdxProvider idx_provider) const
    {
        const Index idx = idx_provider();
        assert((idx < N_) && "getBond: Index out of bounds.");
        return Js[idx];
    }
    
    // Reset
    void reset()
    {
        // Resample the coupling constants
        for (Index i = 0; i < N_; ++i) {
            Js[i] = gauss_gen();
        }
    }

private:
    // Private attribute for the number of coupling constants
    const Index N_;

    // Private container for the coupling constants
    std::vector<float> Js;

    // Gaussian distribution instance
    rng::Gaussian<float> gauss_gen{mu, sigma};
};

} // namespace bonds

#endif // GAUSSIAN_HPP
