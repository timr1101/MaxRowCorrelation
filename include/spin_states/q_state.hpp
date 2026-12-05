// =================================================================================================
// q_state.hpp
// - Possible spin values: q discrete, distinguishable spin states, domain: {0, ..., q - 1}
// - Flip parameter: the newly proposed integer spin value itself
// - Flip correlation: 𝝳(spin 1, spin 2) in delta-based Hamiltonians
// =================================================================================================


#ifndef Q_STATE_HPP
#define Q_STATE_HPP

#include <cassert>
#include <cstdint>      // std::uint8_t
#include <vector>
#include <utility>      // std::pair
#include <string>

#include "types.hpp"
#include "rng.hpp"
#include "hamiltonians/delta_nn.hpp"
#include "hamiltonians/delta_nnn.hpp"

namespace spin_state {

template <int q>
class QState {
    static_assert(q > 2, "For q = 2 use the Binary spin state.");
    static_assert(q <= 255, "q <= 255 assumed (1 Byte storage).");

public:
    // Type aliases
    using SpinType = std::uint8_t;
    using FlipParamType = SpinType; // Flip parameter = new spin value

    // Compatible Hamiltonians
    template<class H>
    static constexpr bool accepts = std::is_same_v<H, hamiltonian::DeltaNN> || std::is_same_v<H, hamiltonian::DeltaNNN>;

    // Constructor
    explicit QState(Index N) : N_(N), spins(N)
    {
        // Fill the vector with random spin values
        for (Index i = 0; i < N_; ++i) {
            spins[i] = int_gen();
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
        assert((s < q) && "setSpin: Invalid spin value.");
        spins[i] = s;
    }

    // Sample a spin value (for Metropolis update)
    [[nodiscard]] SpinType sampleSpinValue(Index i)
    {
        assert((i < N_) && "sampleSpinValue: Index out of bounds.");

        // Generate a random new spin state
        SpinType new_s = int_gen();
        const SpinType old_s = getSpin(i);
        while (old_s == new_s) {
            new_s = int_gen();
        }

        return new_s;
    }

    // Sample a flip parameter (for Wolff update)
    // Same functionality as sampleSpinValue for this spin state.
    [[nodiscard]] FlipParamType sampleFlipParam(Index i)
    {
        assert((i < N_) && "sampleFlipParam: Index out of bounds.");

        // Generate a random new spin state
        FlipParamType fp = int_gen();
        const SpinType old_s = getSpin(i);
        while (old_s == fp) {
            fp = int_gen();
        }

        return fp;
    }
    
    // Translate a flip parameter (for Wolff update)
    [[nodiscard]] SpinType translateFlipParam([[maybe_unused]] SpinType old_s, FlipParamType fp) const noexcept
    {
        assert((old_s < q) && "translateFlipParam: Invalid old spin value.");
        assert((fp < q) && "translateFlipParam: Invalid flip parameter");
        assert((old_s != fp) && "translateFlipParam: Assumed a flip parameter different from the old spin value.");
        return fp; // Flip parameter = new spin value
    }

    // Flip (for Wolff update)
    // Same functionality as setSpin for this spin state.
    void flip(Index i, FlipParamType fp) noexcept
    {
        assert((i < N_) && "flip: Index out of bounds.");
        assert((fp < q) && "flip: Invalid flip parameter.");
        assert((spins[i] != fp) && "flip: Assumed a flip parameter different from the old spin value.");
        spins[i] = fp; // Flip parameter = new spin value
    }

    // Flip correlation (for Wolff update)
    [[nodiscard]] float flipCorrelation(Index i, Index j, FlipParamType) const noexcept
    {
        assert((i < N_ && j < N_) && "flipCorrelation: Index out of bounds");
        return getSpin(i) == getSpin(j) ? 1.0f : 0.0f;
    }

    // Reset
    void reset()
    {
        // Refill the vector with random spin values
        for(Index i = 0; i < N_; ++i) {
            spins[i] = int_gen();
        }
    }
    
    // ------------------------------------------------ Maximal row correlation ------------------------------------------------
    
    // Element-wise product for the dot product between two rows (formula see paper)
    [[nodiscard]] static float mrcElementwiseProduct(SpinType s1, SpinType s2) noexcept
    {
        return s1 == s2 ? 1.0f : 1.0f / (1.0f - static_cast<float>(q));
    }
    
    // --------------------------------------------------- Python interface ----------------------------------------------------
    
    // String representation
    [[nodiscard]] static std::string toString() noexcept { return std::string("qstate_") + std::to_string(q); }
    
    // Build the vector for storage of the spins in matrix representation
    template<class MatrixSpinIndex>
        requires IsMatrixSpinIndex<MatrixSpinIndex>
    [[nodiscard]] std::pair<std::vector<SpinType>, std::vector<Index>> getMatrixStorageVec(Index x_size, Index y_size, MatrixSpinIndex&& matrix_spin_index) const
    {
        // Initialize the vector
        std::vector<SpinType> config{};
        config.reserve(x_size * y_size);
        
        // Fill with values (row major order)
        for (Index y = 0; y < y_size; ++y) {
            for (Index x = 0; x < x_size; ++x) {
                const Index i = matrix_spin_index(x, y);
                const SpinType s = getSpin(i);
                config.push_back(s);
            }
        }
        
        // Define shape
        const std::vector<Index> shape = {y_size, x_size};
        
        return {config, shape};
    }

private:
    // Private attribute for the number of spins
    const Index N_;

    // Internal container for the spin values
    std::vector<SpinType> spins;

    // Distribution instance to generate random spin states
    rng::DiscreteUniform<SpinType> int_gen{0, q - 1};
};

} // namespace spin_state

#endif // Q_STATE_HPP
