// =================================================================================================
// binary.hpp
// - Possible spin values: spin up, spin down
//      --> different encodings: {-1, +1}, {0, 1}, {1, 2}
// - Flip parameter: the newly proposed boolean spin value itself
// - Flip correlation: 2 * 𝝳(spin 1, spin 2) in multiplication-based Hamiltonians (Ising)
//                          for Encodings: {-1, +1}
//                     1 * 𝝳(spin 1, spin 2) in delta-based Hamiltonians (q=2 Potts)
//                          for Encodings: {0, 1}, {1, 2}
// =================================================================================================


#ifndef BINARY_HPP
#define BINARY_HPP

#include <concepts>
#include <cstdint>                          // std::uint8_t, std::int8_t
#include <cassert>
#include <type_traits>                      // std::is_same_v
#include <utility>                          // std::pair
#include <string>

#include <boost/dynamic_bitset.hpp>

#include "types.hpp"
#include "rng.hpp"
#include "hamiltonians/multiplication_nn.hpp"
#include "hamiltonians/multiplication_nnn.hpp"
#include "hamiltonians/delta_nn.hpp"
#include "hamiltonians/delta_nnn.hpp"

namespace spin_state {

// ---------- Encodings for Binary ----------

template<class Encoding>
concept IsEncoding = requires(typename Encoding::storage_type r, typename Encoding::spin_type v, bool e) {
    { Encoding::to_value(r) }                                           -> std::same_as<typename Encoding::spin_type>;
    { Encoding::to_rep(v) }                                             -> std::same_as<typename Encoding::storage_type>;
    { Encoding::to_string() }                                           -> std::same_as<std::string>;
    { Encoding::template accepts<void> }                                -> std::convertible_to<bool>;  // Check existence with dummy type; Note: variable templates return const bool& not bool
    { Encoding::flip_correlation(e) }                                   -> std::same_as<float>;
};

// {false, true} <-> {-1, +1}
struct PosNegOne {
    using storage_type = bool;
    using spin_type = std::int8_t;
    [[nodiscard]] static spin_type to_value(storage_type r) noexcept { return r ? spin_type{1} : spin_type{-1}; }
    [[nodiscard]] static storage_type to_rep(spin_type v) noexcept {
        assert((v == spin_type{-1} || v == spin_type{1}) && "PosNegOne Encoding: unexpected spin value.");
        return v == spin_type{1};
    }
    [[nodiscard]] static std::string to_string() noexcept { return "pno"; }
    template<class H>
    static constexpr bool accepts = std::is_same_v<H, hamiltonian::MultiplicationNN> || std::is_same_v<H, hamiltonian::MultiplicationNNN>;
    [[nodiscard]] static float flip_correlation(bool equal) noexcept { return equal ? 2.0f : 0.0f; }
};

// {false, true} <-> {0, 1}
struct ZeroOne {
    using storage_type = bool;
    using spin_type = std::uint8_t;
    [[nodiscard]] static spin_type to_value(storage_type r) noexcept { return r ? spin_type{1} : spin_type{0}; }
    [[nodiscard]] static storage_type to_rep(spin_type v) noexcept {
        assert((v == spin_type{0} || v == spin_type{1}) && "ZeroOne Encoding: unexpected spin value.");
        return v == spin_type{1};
    }
    [[nodiscard]] static std::string to_string() noexcept { return "zo"; }
    template<class H>
    static constexpr bool accepts = std::is_same_v<H, hamiltonian::DeltaNN> || std::is_same_v<H, hamiltonian::DeltaNNN>;
    [[nodiscard]] static float flip_correlation(bool equal) noexcept { return equal ? 1.0f : 0.0f; }
};

// {false, true} <-> {1, 2}
struct OneTwo {
    using storage_type = bool;
    using spin_type = std::uint8_t;
    [[nodiscard]] static spin_type to_value(storage_type r) noexcept { return r ? spin_type{2} : spin_type{1}; }
    [[nodiscard]] static storage_type to_rep(spin_type v) noexcept {
        assert((v == spin_type{1} || v == spin_type{2}) && "OneTwo Encoding: unexpected spin value.");
        return v == spin_type{2};
    }
    [[nodiscard]] static std::string to_string() noexcept { return "ot"; }
    template<class H>
    static constexpr bool accepts = std::is_same_v<H, hamiltonian::DeltaNN> || std::is_same_v<H, hamiltonian::DeltaNNN>;
    [[nodiscard]] static float flip_correlation(bool equal) noexcept { return equal ? 1.0f : 0.0f; }
};

// -------------- Binary class --------------

template<class Encoding = PosNegOne>
    requires IsEncoding<Encoding>
class Binary {
public:
    // Type aliases
    using StorageType = typename Encoding::storage_type;
    static_assert(std::is_same_v<StorageType, bool>,
        "Binary: Expected 'bool' as the storage type, since the current implementation uses boost::dynamic_bitset for storage.");
    using SpinType = typename Encoding::spin_type;
    using FlipParamType = SpinType; // Flip parameter = new spin value

    // Compatible Hamiltonians
    template<class H>
    static constexpr bool accepts = Encoding::template accepts<H>;

    // Constructor
    explicit Binary(Index N) : N_(N), spins(N)
    {
        // At this point the dynamic bitset is initialised to size N, completely filled with zeroes.
        // Fill the dynamic bitset with random bits
        for (Index i = 0; i < N_; ++i) {
            spins.set(i, bit_gen());
        }
    }

    // Getter
    [[nodiscard]] SpinType getSpin(Index i) const noexcept
    {
        assert((i < N_) && "getSpin: Index out of bounds.");
        return Encoding::to_value(spins.test(i));
    }

    // Setter
    void setSpin(Index i, SpinType s) noexcept
    {
        assert((i < N_) && "setSpin: Index out of bounds.");
        spins.set(i, Encoding::to_rep(s));
    }

    // Sample a spin value (for Metropolis update)
    [[nodiscard]] SpinType sampleSpinValue(Index i) const noexcept
    {
        assert((i < N_) && "sampleSpinValue: Index out of bounds.");
        // Nothing to sample from: only one unoccupied spin value
        return Encoding::to_value(!(spins.test(i)));
    }

    // Sample a flip parameter (for Wolff update)
    // Same functionality as sampleSpinValue for this spin state.
    [[nodiscard]] FlipParamType sampleFlipParam(Index i) const noexcept
    {
        assert((i < N_) && "sampleFlipParam: Index out of bounds.");
        // Nothing to sample from: only one unoccupied spin value
        return Encoding::to_value(!(spins.test(i)));
    }
    
    // Translate a flip parameter (for Wolff update)
    [[nodiscard]] SpinType translateFlipParam([[maybe_unused]] SpinType old_s, FlipParamType fp) const noexcept
    {
        assert((Encoding::to_rep(old_s) != Encoding::to_rep(fp)) &&
            "translateFlipParam: Assumed a flip parameter different from the old spin value.");
        return fp; // Flip parameter = new spin value
    }
    
    // Flip (for Wolff update)
    void flip(Index i, [[maybe_unused]] FlipParamType fp) noexcept
    {
        assert((i < N_) && "flip: Index out of bounds.");
        assert((spins.test(i) != Encoding::to_rep(fp)) && "flip: Assumed a flip parameter different from the old spin value.");
        spins.flip(i);
    }
    
    // Flip correlation (for Wolff update)
    // In general, the flip correlation is a floating point value and a function of the flip parameter (adopt for consistency on the caller side).
    [[nodiscard]] float flipCorrelation(Index i, Index j, FlipParamType) const noexcept {
        assert((i < N_ && j < N_) && "flipCorrelation: Index out of bounds.");
        const bool equal = (spins.test(i) == spins.test(j));
        return Encoding::flip_correlation(equal);
    }
    
    // Reset
    void reset()
    {
        // Refill the dynamic bitset with random bits
        for (Index i = 0; i < N_; ++i) {
            spins.set(i, bit_gen());
        }
    }
    
    // ------------------------------------------------ Maximal row correlation ------------------------------------------------
    
    // Element-wise product for the dot product between two rows
    // Equality gives +1 for aligned spins and -1 otherwise in every binary encoding.
    [[nodiscard]] static float mrcElementwiseProduct(SpinType s1, SpinType s2) noexcept
        requires std::equality_comparable<SpinType>
    {
        return s1 == s2 ? 1.0f : -1.0f;
    }
    
    // --------------------------------------------------- Python interface ----------------------------------------------------
    
    // String representation
    [[nodiscard]] static std::string toString() noexcept { return std::string("binary_") + Encoding::to_string(); }
    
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
    boost::dynamic_bitset<> spins;

    // Distribution instance to generate random bits (booleans)
    rng::Bernoulli bit_gen{};
};

} // namespace spin_state

#endif // BINARY_HPP
