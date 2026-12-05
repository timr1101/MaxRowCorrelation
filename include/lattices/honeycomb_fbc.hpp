// =================================================================================================
// honeycomb_fbc.hpp
// =================================================================================================


#ifndef HONEYCOMB_FBC_HPP
#define HONEYCOMB_FBC_HPP

#include <utility>        // std::pair
#include <cassert>

#include "types.hpp"

namespace lattice {

class HoneycombFBCLattice {
public:
    // Constructor: L here is (by definition) the size of the triangular Bravais lattice.
    explicit HoneycombFBCLattice(Index L) noexcept : L_(L)
    {
        assert((L_ > 0) && "HoneycombFBCLattice: Linear Bravais lattice size must be positive.");
    }

    // Read-only access to the linear size, number of sites and bonds in the lattice
    // Bond counts give storage capacity using the periodic lattice indexing scheme.
    // Neighbour iteration skips bonds that would cross the free boundary.
    [[nodiscard]] Index L()     const noexcept          { return L_; }
    [[nodiscard]] Index sizeS() const noexcept          { return 2 * L_ * L_; }
    [[nodiscard]] Index sizeB() const noexcept          { return 3 * L_ * L_; }
    [[nodiscard]] Index sizeBNNN() const noexcept       { return 9 * L_ * L_; }
    [[nodiscard]] static constexpr int dim() noexcept   { return 2; }

    // ------------------------------------------------- Nearest Neighbours --------------------------------------------------

    template<class F>
        requires CallableWithIndex<F>
    void forEachNeighbour(Index i, F&& f) const
    {
        assert((i < sizeS()) && "forEachNeighbour: Index out of bounds.");

        // Retrieve (x,y) from the 1D index (type: Int32)
        const auto [x,y] = idxInverse(i);

        // Retrive the position (a,b) on the triangular Bravais lattice
        const Index a = x / 2; // Floor division
        const Index b = y;

        // Retrieve the sublattice
        const bool blue = (x % 2 == 0);

        // Callback: avoid modulo operations in fast inner paths
        if (blue) {
            if (a > 0) {
                const Index nb_am = idx_ab(a - 1, b) * 2 + 1;                                                   // -a
                f(nb_am);
            }
            const Index nb_0 = idx_ab(a, b) * 2 + 1;                                                            //  0
            f(nb_0);
            if (a > 0 && b < L_ - 1) {
                const Index nb_ambp = idx_ab(a - 1, b + 1) * 2 + 1;                                             // -a +b
                f(nb_ambp);               
            }
        }
        else {
            if (a < L_ - 1) {
                const Index nb_ap = idx_ab(a + 1, b) * 2;                                                       // +a
                f(nb_ap);
            }
            const Index nb_0 = idx_ab(a, b) * 2;                                                                //  0
            f(nb_0);
            if (a < L_ - 1 && b > 0) {
                const Index nb_apbm = idx_ab(a + 1, b - 1) * 2;                                                 // +a -b
                f(nb_apbm);                
            }
        }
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

        // Retrive the position (a,b) on the triangular Bravais lattice
        const Index a = x / 2; // Floor division
        const Index b = y;

        // Retrieve the sublattice
        const bool blue = (x % 2 == 0);

        // Callback: avoid modulo operations in fast inner paths
        if (blue) {
            // NN
            if (a > 0) {
                const Index nb_am = idx_ab(a - 1, b) * 2 + 1;                          // -a
                f(nb_am);
            }
            const Index nb_0 = idx_ab(a, b) * 2 + 1;                                   //  0
            f(nb_0);
            if (a > 0 && b < L_ - 1) {
                const Index nb_ambp = idx_ab(a - 1, b + 1) * 2 + 1;                    // -a +b
                f(nb_ambp);               
            }

            // NNN
            if (a > 0) {
                const Index nb_ma_nnn = idx_ab(a - 1, b) * 2;                           // -a
                f(nb_ma_nnn);
            }
            if (a < L_ - 1) {
                const Index nb_ap_nnn = idx_ab(a + 1, b) * 2;                           // +a
                f(nb_ap_nnn);
            }
            if (b > 0) {
                const Index nb_bm_nnn = idx_ab(a, b - 1) * 2;                           // -b
                f(nb_bm_nnn);
            }
            if (b < L_ - 1) {
                const Index nb_bp_nnn = idx_ab(a, b + 1) * 2;                           // +b
                f(nb_bp_nnn);
            }
            if (a > 0 && b < L_ - 1) {
                const Index nb_ambp_nnn = idx_ab(a - 1, b + 1) * 2;                     // -a +b
                f(nb_ambp_nnn);
            }
            if (a < L_ - 1 && b > 0) {
                const Index nb_apbm_nnn = idx_ab(a + 1, b - 1) * 2;                     // +a -b
                f(nb_apbm_nnn);
            }
        }
        else {
            // NN
            if (a < L_ - 1) {
                const Index nb_ap = idx_ab(a + 1, b) * 2;                               // +a
                f(nb_ap);
            }
            const Index nb_0 = idx_ab(a, b) * 2;                                        //  0
            f(nb_0);
            if (a < L_ - 1 && b > 0) {
                const Index nb_apbm = idx_ab(a + 1, b - 1) * 2;                         // +a -b
                f(nb_apbm);                
            }

            // NNN
            if (a > 0) {
                const Index nb_ma_nnn = idx_ab(a - 1, b) * 2 + 1;                       // -a
                f(nb_ma_nnn);
            }
            if (a < L_ - 1) {
                const Index nb_ap_nnn = idx_ab(a + 1, b) * 2 + 1;                       // +a
                f(nb_ap_nnn);
            }
            if (b > 0) {
                const Index nb_bm_nnn = idx_ab(a, b - 1) * 2 + 1;                       // -b
                f(nb_bm_nnn);
            }
            if (b < L_ - 1) {
                const Index nb_bp_nnn = idx_ab(a, b + 1) * 2 + 1;                       // +b
                f(nb_bp_nnn);
            }
            if (a > 0 && b < L_ - 1) {
                const Index nb_ambp_nnn = idx_ab(a - 1, b + 1) * 2 + 1;                 // -a +b
                f(nb_ambp_nnn);
            }
            if (a < L_ - 1 && b > 0) {
                const Index nb_apbm_nnn = idx_ab(a + 1, b - 1) * 2 + 1;                 // +a -b
                f(nb_apbm_nnn);
            }
        }
    }

    [[nodiscard]] Index bondIndexBetweenNNN(Index i, Index j) const noexcept;

    // ------------------------------------------------ Matrix representation ------------------------------------------------
    
    // Matrix x size: rows = rows of the actual lattice
    [[nodiscard]] Index matrixSizeX() const noexcept { return 2 * L_; }
    
    // Matrix y size: there are L rows in total (L x L lattice)
    [[nodiscard]] Index matrixSizeY() const noexcept { return L_; }
    
    // Matrix indices spin index map: idx(x, y) (reuse the internal idx logic)
    [[nodiscard]] Index matrixSpinIndex(Index x, Index y) const noexcept { return x + 2 * static_cast<Index>(L_) * y; }

private:
    // Private attribute for the linear size: use Int32 since it's used for internal arithmetic 
    const Int32 L_;

    // Helper functions: calculate 1D index from (x,y) and inverse operation
    // For (x,y) signed integers are used because the internal arithmetic is performed in them.
    [[nodiscard]] Index idx(Int32 x, Int32 y) const noexcept { return x + 2 * L_ * y; }
    [[nodiscard]] std::pair<Int32, Int32> idxInverse(Index i) const noexcept
    {
        return {static_cast<Int32>(i) % (2 * L_), static_cast<Int32>(i) / (2 * L_)};
    }

    // Helper function: flatten index on the Bravais lattice
    [[nodiscard]] Index idx_ab(Int32 a, Int32 b) const noexcept { return a + L_ * b; }
};

} // namespace lattice

#endif // HONEYCOMB_FBC_HPP
