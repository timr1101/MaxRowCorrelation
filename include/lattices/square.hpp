// =================================================================================================
// square.hpp
// =================================================================================================


#ifndef SQUARE_HPP
#define SQUARE_HPP

#include <utility>        // std::pair
#include <cassert>

#include "types.hpp"

namespace lattice {

class SquareLattice {
public:
    // Constructor: takes linear size L of the lattice
    explicit SquareLattice(Index L) noexcept : L_(L)
    {
        assert((L_ > 0)  && "SquareLattice: Linear lattice size must be positive.");
    }

    // Read-only access to the linear size, number of sites and bonds in the lattice
    [[nodiscard]] Index L()     const noexcept { return L_; }
    [[nodiscard]] Index sizeS() const noexcept { return L_ * L_; }
    [[nodiscard]] Index sizeB() const noexcept { return 2 * L_ * L_; }
    [[nodiscard]] Index sizeBNNN() const noexcept { return 4 * L_ * L_; } // Double the number of bonds (total) due to the additional diagonals
    [[nodiscard]] static constexpr int dim() noexcept { return 2; }

    // ------------------------------------------------- Nearest Neighbours --------------------------------------------------

    template<class F>
        requires CallableWithIndex<F>
    void forEachNeighbour(Index i, F&& f) const
    {
        assert((i < sizeS()) && "forEachNeighbour: Index out of bounds.");
    
        // Retrieve (x,y) from the 1D index (type: Int32)
        const auto [x,y] = idxInverse(i);
        
        // Callback: avoid modulo operations in fast inner paths
        const Index nb_right = x < L_ - 1 ? idx(x + 1, y) : idx(0, y);              // +x
        f(nb_right);
        const Index nb_left = x > 0 ? idx(x - 1, y) : idx(L_ - 1, y);               // -x
        f(nb_left);
        const Index nb_up = y < L_ - 1 ? idx(x, y + 1) : idx(x, 0);                 // +y
        f(nb_up);
        const Index nb_down = y > 0 ? idx(x, y - 1) : idx(x, L_ - 1);               // -y
        f(nb_down);
    }

    [[nodiscard]] Index bondIndexBetween(Index i, Index j) const noexcept;

    // ----------------------------------------------- Next Nearest Neighbours -----------------------------------------------

    template<class F>
        requires CallableWithIndex<F>
    void forEachNNNeighbour(Index i, F&& f) const
    {
        assert((i < sizeS()) && "forEachNNNeighbour: Index out of bounds.");

        // Retrieve (x,y) from the 1D index (type: Int32)
        const auto [x,y] = idxInverse(i);

        // Callback: avoid modulo operations in fast inner paths
        const Index nb_right = x < L_ - 1 ? idx(x + 1, y) : idx(0, y);                              // +x
        f(nb_right);
        const Index nb_left = x > 0 ? idx(x - 1, y) : idx(L_ - 1, y);                               // -x
        f(nb_left);
        const Index nb_up = y < L_ - 1 ? idx(x, y + 1) : idx(x, 0);                                 // +y
        f(nb_up);
        const Index nb_down = y > 0 ? idx(x, y - 1) : idx(x, L_ - 1);                               // -y
        f(nb_down);
        const Index nb_xpyp = idx(x < L_ - 1 ? x + 1 : 0, y < L_ - 1 ? y + 1 : 0);                  // +x +y
        f(nb_xpyp);
        const Index nb_xmyp = idx(x > 0 ? x - 1 : L_ - 1, y < L_ - 1 ? y + 1 : 0);                  // -x +y
        f(nb_xmyp);
        const Index nb_xpym = idx(x < L_ - 1  ? x + 1 : 0, y > 0  ? y - 1 : L_ - 1);                // +x -y
        f(nb_xpym);         
        const Index nb_xmym = idx(x > 0 ? x - 1 : L_ - 1, y > 0 ? y - 1 : L_ - 1);                  // -x -y
        f(nb_xmym);
    }

    [[nodiscard]] Index bondIndexBetweenNNN(Index i, Index j) const noexcept;
    
    // ------------------------------------------------ Matrix representation ------------------------------------------------
    
    // Matrix x size: rows = rows of the actual lattice
    [[nodiscard]] Index matrixSizeX() const noexcept { return L_; }
    
    // Matrix y size: there are L rows in total (L x L lattice)
    [[nodiscard]] Index matrixSizeY() const noexcept { return L_; }
    
    // Matrix indices spin index map: idx(x, y) (reuse the internal idx logic)
    [[nodiscard]] Index matrixSpinIndex(Index x, Index y) const noexcept { return x + static_cast<Index>(L_) * y; }

private:
    // Private attribute for the linear size: use Int32 since it's used for internal arithmetic
    const Int32 L_;
    
    // Helper functions: calculate 1D index from (x,y) and inverse operation
    // For (x,y) signed integers are used because the internal arithmetic is performed in them.
    [[nodiscard]] Index idx(Int32 x, Int32 y) const noexcept { return x + L_ * y; }
    [[nodiscard]] std::pair<Int32, Int32> idxInverse(Index i) const noexcept
    {
        return {static_cast<Int32>(i) % L_, static_cast<Int32>(i) / L_};
    }
};

} // namespace lattice

#endif // SQUARE_HPP