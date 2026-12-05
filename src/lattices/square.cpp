// =================================================================================================
// square.cpp
// =================================================================================================


#include <cassert>

#include "lattices/square.hpp"

namespace lattice {

Index SquareLattice::bondIndexBetween(Index i, Index j) const noexcept
{
    assert((i < sizeS() && j < sizeS()) && "bondIndexBetween: Index out of bounds.");
    
    // 1 Retrieve the 1D indices (type: Int32)
    const auto [xi, yi] = idxInverse(i);
    const auto [xj, yj] = idxInverse(j);
    
    // 2 Assign each bonds to exactly one site
    // The site with the greater indices (x,y) is the owner (with periodic boundary conditions).
    // Since there are no diagonals in the squared lattice, exactly one difference is unequal to zero.
    // The differences can be 0, 1 or -1 (inner neighbours) and L - 1 or 1 - L (neighbours because of the periodic boundary conditions).
    // We check for the cross-border bonds at the end, as this is a rare occurrence.
    // For the last branch we know that exactly one difference is L - 1 (last remaining possible value), the other one is zero (no diagonals).
    const Int32 xdiff = xi - xj;
    const Int32 ydiff = yi - yj;
    Int32 xowner;
    Int32 yowner;
    
    if (xdiff == 1 || ydiff == 1) {
        xowner = xi;
        yowner = yi;
    }
    else if (xdiff == -1 || ydiff == -1) {
        xowner = xj;
        yowner = yj;
    }
    else if (xdiff == 1 - L_ || ydiff == 1 - L_) {
        xowner = xi;
        yowner = yi;
    }
    else {
        // No claim to completeness: false neighbors can be passed without exception (see also upper branches)
        assert((xdiff == L_ - 1 || ydiff == L_ - 1) && "Spin indices used to calculate bond index are not neighbours.");
        xowner = xj;
        yowner = yj;
    }
    
    // 3 Assign a bond index based on the owner index and the index of the non-owning site
    // For bonds that belong to the same owning site: first count the horizontal bond, then the vertical one.
    return xdiff != 0 ? 2 * idx(xowner, yowner) : 2 * idx(xowner, yowner) + 1;
}

Index SquareLattice::bondIndexBetweenNNN(Index i, Index j) const noexcept
{
    assert((i < sizeS() && j < sizeS()) && "bondIndexBetweenNNN: Index out of bounds.");

    // 1 Retrieve the 1D indices (type: Int32)
    const auto [xi, yi] = idxInverse(i);
    const auto [xj, yj] = idxInverse(j);
    
    // 2 Assign each bonds to exactly one site
    // Same as for nearest neighbours: owner = site with greater indices (x,y)
    // Tie breaker: y
    Int32 xdiff = xi - xj;
    if (xdiff == 1 - L_) xdiff = 1; // Wrap
    if (xdiff == L_ - 1) xdiff = -1;
    Int32 ydiff = yi - yj;
    if (ydiff == 1 - L_) ydiff = 1; // Wrap
    if (ydiff == L_ - 1) ydiff = -1;
    Int32 xowner;
    Int32 yowner;
    bool diag;
    
    if (xdiff == 1 && ydiff == 0) {                             // +x
        xowner = xi;
        yowner = yi;
        diag = false;
    }
    else if (xdiff == -1 && ydiff == 0) {                       // -x
        xowner = xj;
        yowner = yj;
        diag = false;
    }
    else if (xdiff == 0 && ydiff == 1) {                        // +y
        xowner = xi;
        yowner = yi;
        diag = false;
    }
    else if (xdiff == 0 && ydiff == -1) {                       // -y
        xowner = xj;
        yowner = yj;
        diag = false;
    }
    else if (xdiff == 1 && ydiff == 1) {                        // +x +y
        xowner = xi;
        yowner = yi;
        diag = true;
    }
    else if (xdiff == -1 && ydiff == -1) {                      // -x -y
        xowner = xj;
        yowner = yj;
        diag = true;
    }
    else if (xdiff == 1 && ydiff == -1) {                       // +x -y
        xowner = xj;
        yowner = yj;
        diag = true;
    }
    else {                                                      // -x +y
        assert((xdiff == -1 && ydiff == 1) && "Spin indices used to calculate bond index are no next nearest neighbours.");
        xowner = xi;
        yowner = yi;
        diag = true;
    }
    
    // 3 Assign a bond index based on the owner index, the index of the non-owning site and the information if the bond is a diagonal bond (NNN)
    // i) Diagonal bonds are counted after straight bonds.
    // ii) Horizontal (x) before vertical (y) bonds.
    // iii) Bonds with the same sign (+x +y, -x -y) before bonds with mixed signs.
    if (diag) {
        return sizeB() + 2 * idx(xowner, yowner) + static_cast<Index>(xdiff != ydiff);
    }
    else {
        return 2 * idx(xowner, yowner) + static_cast<Index>(ydiff != 0);
    }
}

} // namespace lattice