// =================================================================================================
// j1_j2_for_honeycomb_lattice.hpp
// =================================================================================================


#ifndef J1_J2_FOR_HONEYCOMB_LATTICE_HPP
#define J1_J2_FOR_HONEYCOMB_LATTICE_HPP

#include <cassert>

#include "types.hpp"

namespace bonds {

template<float J1, float J2>
class J1J2ForHoneycombLattice {
public:
    // Constructor
    explicit J1J2ForHoneycombLattice(Index N) : N_(N) 
    {
        assert((N_ % 9 == 0) && "Expected 3 (NN) + 6 (NNN) bonds per Bravais lattice site.");
    }

    // Getter
    template<class IdxProvider>
        requires IsIdxProvider<IdxProvider>
    [[nodiscard]] float getBond(IdxProvider idx_provider) const
    {
        const Index idx = idx_provider();
        assert((idx < N_) && "getBond: Index out of bounds.");
        // Return J1 for the NN bonds and J2 for the NNN bonds.
        // This policy matches the odering of bond indices in the HoneycombLattice class (for NNN).
        return idx < N_ / Index{3} ? J1 : J2;
    }
    
    // Reset
    void reset() noexcept {} // no internal state

private:
    // Private attribute for the number of coupling constants
    const Index N_;
};

} // namespace bonds

#endif // J1_J2_FOR_HONEYCOMB_LATTICE_HPP