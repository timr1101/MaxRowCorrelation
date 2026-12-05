// =================================================================================================
// simple_cubic.cpp
// =================================================================================================


#include <cassert>

#include "lattices/simple_cubic.hpp"

namespace lattice {

Index SimpleCubicLattice::bondIndexBetween(Index i, Index j) const noexcept
{    
    assert((i < sizeS() && j < sizeS()) && "bondIndexBetween: Index out of bounds.");

    // 1 Retrieve the 1D indices (type: Index)
    const auto [xi, yi, zi] = idxInverse(i);
    const auto [xj, yj, zj] = idxInverse(j);
    
    // 2 Assign each bonds to exactly one site (the one with smaller x,y,z)
    const Int32 xdiff = xi - xj;
    const Int32 ydiff = yi - yj;
    const Int32 zdiff = zi - zj;
    const Int32 wrap_diff = 1 - L_;
    Int32 xowner;
    Int32 yowner;
    Int32 zowner;
    
    if (xdiff == 1 || ydiff == 1 || zdiff == 1) {
        xowner = xi;
        yowner = yi;
        zowner = zi;
    }
    else if (xdiff == -1 || ydiff == -1 || zdiff == -1) {
        xowner = xj;
        yowner = yj;
        zowner = zj;
    }
    else if (xdiff == wrap_diff || ydiff == wrap_diff || zdiff == wrap_diff) {
        xowner = xi;
        yowner = yi;
        zowner = zi;
    }
    else {
        // No claim to completeness: false neighbours can be passed without exception (see also upper branches)
        assert((xdiff == -wrap_diff || ydiff == -wrap_diff || zdiff == -wrap_diff) && "Spin indices used to calculate bond index are not neighbors.");
        xowner = xj;
        yowner = yj;
        zowner = zj;
    }
    
    // 3 Assign a bond index based on the owner index and the index of the non-owning site (order bonds of one owner: x, y, z difference)
    const Index base = 3 * idx(xowner, yowner, zowner);
    if (xdiff != 0) {
        return base;
    }
    else if (ydiff != 0) {
        return base + 1;
    }
    else {
        return base + 2;
    }
}

} // namespace lattice
