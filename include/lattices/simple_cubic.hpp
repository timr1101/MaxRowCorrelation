// =================================================================================================
// simple_cubic.hpp
// =================================================================================================


#ifndef SIMPLE_CUBIC_HPP
#define SIMPLE_CUBIC_HPP

#include <tuple>
#include <cassert>

#include "types.hpp"

namespace lattice {

class SimpleCubicLattice {
public:
    // Constructor
    explicit SimpleCubicLattice(Index L) noexcept : L_(L)
    {
        assert((L_ > 0)  && "SquareLattice: Linear lattice size must be positive.");
    }

    // Linear size, number of sites and bonds in the lattice
    [[nodiscard]] Index L()     const noexcept { return L_; }
    [[nodiscard]] Index sizeS() const noexcept { return L_ * L_ * L_; }
    [[nodiscard]] Index sizeB() const noexcept { return 3 * L_ * L_ * L_; }
    [[nodiscard]] static constexpr int dim() noexcept { return 3; }

    // Neighbours callback
    template<class F>
        requires CallableWithIndex<F>
    void forEachNeighbour(Index i, F&& f) const
    {
        assert((i < sizeS()) && "forEachNeighbour: Index out of bounds.");
    
        // Retrieve (x,y,z) from the 1D index (type: Int32)
        const auto [x,y,z] = idxInverse(i);
        
        // Callback: avoid modulo operations in fast inner paths
        const Index nb_xp = x < L_ - 1 ? idx(x + 1, y, z) : idx(0, y, z);                // +x
        f(nb_xp);
        const Index nb_xm = x > 0 ? idx(x - 1, y, z) : idx(L_ - 1, y, z);                // -x
        f(nb_xm);
        const Index nb_yp = y < L_ - 1 ? idx(x, y + 1, z) : idx(x, 0, z);                // +y
        f(nb_yp);
        const Index nb_ym = y > 0 ? idx(x, y - 1, z) : idx(x, L_ - 1, z);                // -y
        f(nb_ym);
        const Index nb_zp = z < L_ - 1 ? idx(x, y, z + 1) : idx(x, y, 0);                // +z
        f(nb_zp);
        const Index nb_zm = z > 0 ? idx(x, y, z - 1) : idx(x, y, L_ - 1);                // -z
        f(nb_zm);
    }
    
    // Getter for the bond index between two sites of the lattice
    [[nodiscard]] Index bondIndexBetween(Index i, Index j) const noexcept;
    
    // ------------------------------------------------ Matrix representation ------------------------------------------------
    
    // Matrix x size
    // Note: the x-index is always the index iterating inside one row
    // --> rows = xy-planes; L**2 spins in one plane
    [[nodiscard]] Index matrixSizeX() const noexcept { return L_ * L_; }
    
    // Matrix y size
    // Note: the y-index is always the index that alters the rows
    // --> there are L planes in total
    [[nodiscard]] Index matrixSizeY() const noexcept { return L_; }
    
    // Matrix indices spin index map: idx(x % L, x / L, y) simplified
    [[nodiscard]] Index matrixSpinIndex(Index x, Index y) const noexcept { return x + static_cast<Index>(L_) * static_cast<Index>(L_) * y; }

private:
    // Private attribute for the linear size
    const Int32 L_;
    
    // Helper functions: calculate 1D index from (x,y,z) and inverse operation
    [[nodiscard]] Index idx(Int32 x, Int32 y, Int32 z) const noexcept { return x + L_ * y + L_ * L_ * z; }
    [[nodiscard]] std::tuple<Int32, Int32, Int32> idxInverse(Index i) const noexcept {
        const Int32 i_sgn = static_cast<Int32>(i);
        const Int32 z = i_sgn / (L_ * L_);
        const Int32 y = (i_sgn - z * L_ * L_) / L_;
        const Int32 x = i_sgn - z * L_ * L_ - y * L_;
        return {x, y, z};
    }
};

} // namespace lattice

#endif // SIMPLE_CUBIC_HPP