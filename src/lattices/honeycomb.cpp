// =================================================================================================
// honeycomb.cpp
// =================================================================================================


#include <cassert>

#include "lattices/honeycomb.hpp"

namespace lattice {

Index HoneycombLattice::bondIndexBetween(Index i, Index j) const noexcept
{
    assert((i < sizeS() && j < sizeS()) && "bondIndexBetween: Index out of bounds.");

    // Get the positions in the honeycomb lattice and triangular Bravais lattice
    const auto [xi,yi] = idxInverse(i);
    const auto [xj,yj] = idxInverse(j);
    const Index ai = xi / 2;
    const Index aj = xj / 2;
    const Index bi = yi;
    const Index bj = yj;

    // Detect blue lattice site (owner) and calculate the base index
    const bool i_owner = (xi % 2 == 0);
    if (i_owner) assert((xj % 2 != 0) && "bondIndexBetween: Passed spins are no neighbors.");
    if (!i_owner) assert((xj % 2 == 0) && "bondIndexBetween: Passed spins are no neighbors.");
    const Index a_owner = i_owner ? ai : aj;
    const Index b_owner = i_owner ? bi : bj;
    const Index a_other = i_owner ? aj : ai;
    const Index b_other = i_owner ? bj : bi;
    const Index base = idx_ab(a_owner, b_owner) * 3;

    // Characterise the bond type and compute the final bond index
    const Int32 a_diff = a_owner - a_other;
    const Int32 b_diff = b_owner - b_other;
    if (a_diff == 0) {                                                                                          // 0
        assert((b_diff == 0) && "bondIndexBetween: Passed spins are no neighbors.");
        return base;
    }
    else if (b_diff == -1 || b_diff == L_ - 1) {                                                                // -a +b
        assert((a_diff == 1 || a_diff == 1 - L_) && "bondIndexBetween: Passed spins are no neighbors.");
        return base + 1;
    }
    else {                                                                                                      // -a
        assert((a_diff == 1 || a_diff == 1 - L_) && "bondIndexBetween: Passed spins are no neighbors.");
        assert((b_diff == 0) && "bondIndexBetween: Passed spins are no neighbors.");
        return base + 2;
    }
}

Index HoneycombLattice::bondIndexBetweenNNN(Index i, Index j) const noexcept
{
    assert((i < sizeS() && j < sizeS()) && "bondIndexBetween: Index out of bounds.");

    // Get the positions in the honeycomb lattice and triangular Bravais lattice
    const auto [xi,yi] = idxInverse(i);
    const auto [xj,yj] = idxInverse(j);
    const Index ai = xi / 2;
    const Index aj = xj / 2;
    const Index bi = yi;
    const Index bj = yj;

    // Detect NN or NNN bond
    const bool NNN = (xi % 2 == xj % 2);

    if (!NNN) {
        // Detect blue lattice site (owner) and calculate the base index
        const bool i_owner = (xi % 2 == 0);
        const Index a_owner = i_owner ? ai : aj;
        const Index b_owner = i_owner ? bi : bj;
        const Index a_other = i_owner ? aj : ai;
        const Index b_other = i_owner ? bj : bi;
        const Index base = idx_ab(a_owner, b_owner) * 3;

        // Characterise the bond type and compute the final bond index
        const Int32 a_diff = a_owner - a_other;
        const Int32 b_diff = b_owner - b_other;
        if (a_diff == 0) {                                                                                          // 0
            assert((b_diff == 0) && "bondIndexBetween: Passed spins are no neighbors.");
            return base;
        }
        else if (b_diff == -1 || b_diff == L_ - 1) {                                                                // -a +b
            assert((a_diff == 1 || a_diff == 1 - L_) && "bondIndexBetween: Passed spins are no neighbors.");
            return base + 1;
        }
        else {                                                                                                      // -a
            assert((a_diff == 1 || a_diff == 1 - L_) && "bondIndexBetween: Passed spins are no neighbors.");
            assert((b_diff == 0) && "bondIndexBetween: Passed spins are no neighbors.");
            return base + 2;
        }
    }
    else {
        // Each site owns the bonds in the -a, -b and -a+b directions.
        const Int32 a_diff = ai - aj;
        const Int32 b_diff = bi - bj;
        Index a_owner;
        Index b_owner;
        Index add;
        if (b_diff == 0) {                                                                                          // +a and -a
            a_owner = a_diff > 0 ? ai : aj;
            b_owner = a_diff > 0 ? bi : bj;
            add = 0;
        }
        else if (a_diff == 0) {                                                                                     // +b and -b
            a_owner = b_diff > 0 ? ai : aj;
            b_owner = b_diff > 0 ? bi : bj;
            add = 1;
        }
        else {                                                                                                      // +a -b and -a +b
            a_owner = a_diff > 0 ? ai : aj;
            b_owner = a_diff > 0 ? bi : bj;
            add = 2;
        }

        // Calculate the bond index (NN offset + owner offset + bond type addend)
       return sizeB() + idx_ab(a_owner, b_owner) * 3 + add; 
    }
}

} // namespace lattice
