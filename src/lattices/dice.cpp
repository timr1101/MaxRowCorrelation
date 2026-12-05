// =================================================================================================
// dice.cpp
// =================================================================================================


#include <cassert>

#include "lattices/dice.hpp"

namespace lattice {

Index DiceLattice::wrap(Int32 x_prop, Int32 y_prop) const noexcept
{
    // No exceedance fast path
    if (0 <= x_prop && x_prop <= L_ - 1 && 0 <= y_prop && y_prop <= L_ - 1) {
        return idx(x_prop, y_prop);
    }
    // Exceedance slow path
    else {
        // 1 Map the desired coordinates according to the periodic boundary conditions
        Int32 x_new = x_prop;
        Int32 y_new = y_prop;
        
        if (x_prop < 0) {
            // Left edge
            y_new--;
        }
        else if (x_prop > L_ - 1) {
            // Right edge
            y_new++;
        } 
        if (y_prop < 0) {
            // Lower edge
            x_new--;
        }
        else if (y_prop > L_ - 1) {
            // Upper edge
            x_new++;
        }
        
        // 2 Map the coordinates to their domain {0, ..., L - 1}
        assert((-1 <= x_new && x_new <= L_) && "Assumption: No lattice point is mapped outside the lattice edges according to the periodic boundary conditions.");
        if (!(0 <= x_new && x_new <= L_ - 1)) {
            x_new = x_new == -1 ? L_ - 1 : 0;
        }
        assert((-1 <= y_new && y_new <= L_) && "Assumption: No lattice point is mapped outside the lattice edges according to the periodic boundary conditions.");
        if(!(0 <= y_new && y_new <= L_ - 1)) {
            y_new = y_new == -1 ? L_ - 1 : 0;
        }
    
        // 3 Flatten the indices
        return idx(x_new, y_new);
    }
}

Index DiceLattice::bondIndexBetween(Index i, Index j) const noexcept
{
    assert((i < sizeS() && j < sizeS()) && "bondIndexBetween: Index out of bounds.");
    
    // 1 Retrieve the 1D indices (type: Int32)
    const auto [xi, yi] = idxInverse(i);
    const auto [xj, yj] = idxInverse(j);
    
    // 2 Assign each bonds to exactly one site : the red lattice site is the owner
    // The caller supplies a neighbouring pair from forEachNeighbour.
    const bool i_blue = isBlue(xi, yi);
    const Index idx_owner = i_blue ? j : i;
    
    // 3 Assign a bond index
    // First, calculate the base index based on the owner index.
    const Index base = (idx_owner + 2) / 3 * 3;

    // Then specify based on the index of the non-owning site.
    if (xi != xj && yi == yj) {
        // i: bond along x
        return base;
    }
    else if (yi != yj && xi == xj) {
        // ii: bond along y
        return base + 1;
    }
    else {
        // iii: mixed bond
        return base + 2;
    }
}

} // namespace lattice
