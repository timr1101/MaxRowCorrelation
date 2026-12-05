// =================================================================================================
// continuous_vec.hpp
// - Possible spin values: n-component unit length vectors
// - Flip parameter: unit vector r, which defines the mirror plane (its normal vector)
// - Flip correlation: 2 * (spin 1 * r) * (spin 2 * r) in multiplication-based Hamiltonians
// =================================================================================================


#ifndef CONTINUOUS_VEC_HPP
#define CONTINUOUS_VEC_HPP

#include <cassert>
#include <array>
#include <vector>
#include <numeric>          // std::inner_product
#include <utility>          // std::pair
#include <string>

#include "types.hpp"
#include "rng.hpp"
#include "hamiltonians/multiplication_nn.hpp"
#include "hamiltonians/multiplication_nnn.hpp"

namespace spin_state {

template<int n>
class ContinuousVec {
    static_assert(n > 1, "For n = 1 use the Binary spin state.");

public:
    // Type aliases
    using SpinType = std::array<float, n>;
    using FlipParamType = std::array<float, n>;
    using ElementType = typename SpinType::value_type;

    // Compatible Hamiltonians
    template<class H>
    static constexpr bool accepts = std::is_same_v<H, hamiltonian::MultiplicationNN> || std::is_same_v<H, hamiltonian::MultiplicationNNN>;

    // Constructor
    explicit ContinuousVec(Index N) : N_(N), spins(N)
    {
        // Fill the vector with random spin values
        for(Index i = 0; i < N_; ++i) {
            spins[i] = vec_gen();
        }
    }

    // Getter
    [[nodiscard]] SpinType getSpin(Index i) const noexcept
    {
        assert((i < N_) && "getSpin: Index out of bounds.");
        return spins[i];
    }

    // Setter
    void setSpin(Index i, SpinType s) noexcept
    {
        assert((i < N_) && "setSpin: Index out of bounds.");
        spins[i] = s;
    }

    // Sample a spin value (for Metropolis update)
    [[nodiscard]] SpinType sampleSpinValue(Index i)
    {
        assert((i < N_) && "sampleSpinValue: Index out of bounds.");

        // Generate a random new spin state
        return vec_gen();
    }

    // Sample a flip parameter
    // Same functionality as sampleSpinValue for this spin state.
    [[nodiscard]] FlipParamType sampleFlipParam(Index i)
    {
        assert((i < N_) && "sampleFlipParam: Index out of bounds.");

        // Generate a random direction (unit vector)
        return vec_gen();
    }
    
    // Translate a flip parameter
    [[nodiscard]] SpinType translateFlipParam(SpinType old_s, FlipParamType fp) const noexcept
    {
        // Reflect the spin vector at the plane with normal vector r (= flip parameter fp)
        // new spin = old spin - 2 * (old spin * r) * r
           
        const float proj = std::inner_product(old_s.begin(), old_s.end(), fp.begin(), 0.0f);
        SpinType new_s = old_s;
        const float coeff = 2.0f * proj; // Cache 2 * (old spin * r)
        for (Index j = 0; j < n; ++j) {
            new_s[j] -= coeff * fp[j];
        }
        
        return new_s;
    }

    // Flip (for Wolff update)
    void flip(Index i, FlipParamType fp) noexcept
    {
        assert((i < N_) && "flip: Index out of bounds.");

        const SpinType old_s = spins[i];
        const SpinType new_s = translateFlipParam(old_s, fp);
        spins[i] = new_s;
    }

    // Flip correlation (for Wolff update)
    [[nodiscard]] float flipCorrelation(Index i, Index j, FlipParamType fp) const noexcept
    {
        assert((i < N_ && j < N_) && "flipCorrelation: Index out of bounds");

        const SpinType s_i = spins[i];
        const SpinType s_j = spins[j];
        const float proj_i = std::inner_product(s_i.begin(), s_i.end(), fp.begin(), 0.0f);
        const float proj_j = std::inner_product(s_j.begin(), s_j.end(), fp.begin(), 0.0f);
        return 2.0f * proj_i * proj_j;
    }

    // Reset
    void reset()
    {
        // Refill the vector with random spin values
        for(Index i = 0; i < N_; ++i) {
            spins[i] = vec_gen();
        }
    }
    
    // ------------------------------------------------ Maximal row correlation ------------------------------------------------
    
    // Element-wise product for the dot product between two rows: inner product (see paper)
    [[nodiscard]] static float mrcElementwiseProduct(SpinType s1, SpinType s2) noexcept
    {
        return std::inner_product(s1.begin(), s1.end(), s2.begin(), 0.0f);
    }
    
    // --------------------------------------------------- Python interface ----------------------------------------------------
    
    // String representation
    [[nodiscard]] static std::string toString() noexcept { return std::string("contvec_") + std::to_string(n); }
    
    // Build the vector for storage of the spins in matrix representation
    template<class MatrixSpinIndex>
        requires IsMatrixSpinIndex<MatrixSpinIndex>
    [[nodiscard]] std::pair<std::vector<ElementType>, std::vector<Index>> getMatrixStorageVec(Index x_size, Index y_size, MatrixSpinIndex&& matrix_spin_index) const
    {
        // Initialize the vector
        std::vector<ElementType> config{};
        config.reserve(x_size * y_size * n);
        
        // Fill with values (row major order)
        for (Index y = 0; y < y_size; ++y) {
            for (Index x = 0; x < x_size; ++x) {
                const Index i = matrix_spin_index(x, y);
                const SpinType s = getSpin(i);
                for (Index idx = 0; idx < n, ++idx) {
                    const ElementType s_idx = s[idx];
                    config.push_back(s_idx);
                }
            }
        }
        
        // Define shape
        const std::vector<Index> shape = {y_size, x_size, n};
        
        return {config, shape};
    }

private:
    // Private attribute for the number of spins
    const Index N_;

    // Internal container for the spin values
    std::vector<SpinType> spins;

    // Distribution to generate the unit vectors (uniformly)
    rng::UnitVec<float, n> vec_gen{};
};

} // namespace spin_state

#endif // CONTINUOUS_VEC_HPP
