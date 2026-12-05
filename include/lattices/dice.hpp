/* ================================================================================================================================================================
dice.hpp

0 Assumptions
    L = 3n + 2 
    --> Necessary for periodic boundary conditions

    As a result, the number of sites in the lattice is N_B = L * L = (3n + 2)(3n + 2) = 9n^2 + 12n + 4, which gives N_B % 3 = 1.
    Since all sites can be enumerated in the order blue - red - red repeatedly (see systematization of the lattice),
    we obtain (N_B - 1) / 3 repetitions of the pattern blue - red - red in total, with one additional blue site.
    Now, counting 3 bonds per red lattice point (and 0 per blue lattice point), we get (N_B - 1) / 3 * 2 * 3 = (N_B - 1) * 2 = (L * L - 1) * 2
    for the total number of bonds in the lattice.

 1 Systematization of the lattice

    1.1 Blue lattice points (z = 6)
        neighbours:
            -x  
            +x  
            -y  
            +y  
            +x -y  
            -x -y
        positions on the lattice:
            (x,y) = n * (1,1) + m * (-2,1)  
            --> x - y = n - 2m - (n + m) = 3m  
            --> (x - y) % 3 == 0  
            --> check for congruence: x - y can be negative

    1.2 Red lattice points (z = 3)

        1.2.1 Red lattice points of type A  
            neighbours:  
                +x  
                -y  
                -x +y  
            positions on the lattice:  
                (x,y) = (0,1) + m * (1,1) + n * (2,-1)  
                --> x - y = m + 2n - (1 + m - n) = 2n - 1 + n = 3n - 1  
                --> (x - y) % 3 = 2  
                --> check for congruence: x - y can be negative

        1.2.2 Red lattice points of type B  
            neighbours:  
                -x  
                +y  
                +x -y  
            positions on the lattice:  
                every lattice point that is neither blue nor a red point of type A
                --> (x - y) % 3 = 1
                --> check for congruence: x - y can be negative 

2 Periodic boundary conditions

    2.1 Idea for the periodic boundary conditions

    Every blue lattice point on an edge of the lattice (but not at a corner) has two open bonds.
    Since we choose L = 3n + 2, there are always two red lattice points with one open bond each on the opposite side of the lattice.
    By connecting them with the blue lattice point, all coordination numbers are satisfied.
    Moreover, the type of each bonding partner is the same as in the regular Dice Lattice.
    The four remaining corner lattice points are also connected to their counterparts on the opposite side.
    By doing so, the red lattice point of type A in the upper left corner is connected to the red lattice point of type B in the lower right corner.
    The blue lattice points in the lower left and upper right corners are connected to each other four times, since they each have four open bonds.
    As this number of irregularities is O(1), finite-size effects should vanish quickly for larger lattice sizes.

    2.2 Implementing the periodic boundary conditions

    We analyse how the coordinates of the lattice points on an edge should be mapped in order to achieve the periodic boundary conditions defined in 2.1:

    2.2.1 Blue lattice points on a lattice edge
        left edge:	-x --> -x -y	and	-x + y --> -x		        |-y	
        right edge:	+x --> +x +y	and	-y + x --> +x		        |+y
        upper edge:	-x +y --> +y	and	+y --> +y +x		        |+x
        lower edge:	-y --> -y -x	and	-y +x --> -y		        |-x

    2.2.2 Red lattice points of type A on a lattice edge
        left edge: 	-x + y --> -x					                |-y
        right edge:	+x --> +x +y					                |+y
        upper edge:	-x +y --> +y					                |+x
        lower edge:	-y --> -y -x					                |-x

    2.2.3 Red lattice points of type B on a lattice edge
        left edge: 	-x --> -x -y					                |-y
        right edge:	-y +x --> +x					                |+y					
        upper edge:	+y --> +y +x					                |+x
        lower edge:	-y +x --> -y					                |-x

    All steps can exceed the lattice.
    Any step that exceeds the lattice receives a correction based solely on the edge that is crossed.

    What happens with the corners?

    2.2.4 Blue lattice point in the lower left corner
        -x --> -x -y				        ==> 2.2.6
        -y --> -y -x				        ==> 2.2.6
        -y + x --> -y				        ==> 2.2.7			    not intended
        -x + y --> -x				        ==> 2.2.5			    not intended

    2.2.5 Red B lattice point in the lower right corner
        -y + x --> -y + x + y - x = 0		==> 2.2.5			    not intended

    2.2.6 Blue lattice point in the upper right corner
        +x --> +x + y				        ==> 2.2.4
        +y --> +x + y				        ==> 2.2.4
        -y + x --> +x				        ==> 2.2.7			    not intended
        -x + y --> +y				        ==> 2.2.5			    not intended

    2.2.7 Red A lattice point in the upper left corner
        -x + y --> -x + y + x - y = 0		==> 2.2.7			    not intended

    Apply the rules for lattice points inside and at the edges of the lattice.
    Hardcode the neighbours for corner lattice points.
================================================================================================================================================================ */


#ifndef DICE_HPP
#define DICE_HPP

#include <utility>        // std::pair
#include <cassert>
#include <stdexcept>
#include <string>

#include "types.hpp"

namespace lattice {

class DiceLattice {
public:
    // Constructor
    explicit DiceLattice(Index L) : L_(L)
    {
        if (L_ % 3 != 2) throw std::runtime_error(std::string("DiceLattice: L = 3n + 2 is assumed. Got L = ") + std::to_string(L_));
    }

    // Linear size, number of sites and bonds in the lattice
    [[nodiscard]] Index L()     const noexcept { return L_; }
    [[nodiscard]] Index sizeS() const noexcept { return L_ * L_; }
    [[nodiscard]] Index sizeB() const noexcept { return (L_ * L_ - 1) * 2; }
    [[nodiscard]] static constexpr int dim() noexcept { return 2; }

    // Neighbours callback
    template<class F>
        requires CallableWithIndex<F>
    void forEachNeighbour(Index i, F&& f) const
    {
        assert((i < sizeS()) && "forEachNeighbour: Index out of bounds.");
    
        // Retrieve (x,y) from the 1D index (type: Int32)
        const auto [x,y] = idxInverse(i);
        
        const bool noCorner = (0 < x && x < L_ - 1) || (0 < y && y < L_ - 1);
        
        if (noCorner) {
            // Interior / edges path
            
            const bool blue = isBlue(x,y);
            
            if(blue) {
                // Blue
                const Index nb_xm =    wrap(x - 1, y    );        // -x
                f(nb_xm);
                const Index nb_xp =    wrap(x + 1, y    );        // +x
                f(nb_xp);
                const Index nb_ym =    wrap(x,     y - 1);        // -y
                f(nb_ym);
                const Index nb_yp =    wrap(x,     y + 1);        // +y
                f(nb_yp);
                const Index nb_xmyp =  wrap(x - 1, y + 1);        // -x +y
                f(nb_xmyp);
                const Index nb_xpym =  wrap(x + 1, y - 1);        // +x -y
                f(nb_xpym);
            }
            else {
                const bool redA = isRedA(x,y);
                
                if(redA) {
                    // Red-A
                    const Index nb_xp =    wrap(x + 1, y    );        // +x
                    f(nb_xp);
                    const Index nb_ym =    wrap(x,     y - 1);        // -y
                    f(nb_ym);
                    const Index nb_xmyp =  wrap(x - 1, y + 1);        // -x +y
                    f(nb_xmyp);
                }
                else {
                    // Red-B
                    const Index nb_xm =    wrap(x - 1, y    );        // -x
                    f(nb_xm);
                    const Index nb_yp =    wrap(x,     y + 1);        // +y
                    f(nb_yp);
                    const Index nb_xpym =  wrap(x + 1, y - 1);        // +x -y
                    f(nb_xpym);
                }
            }
        }
        else {
        // Corners path
        
            if (x == 0 && y == 0) {
                const Index nb_xp = idx(1,         0        );        // +x
                f(nb_xp);
                const Index nb_yp = idx(0,         1        );        // +y
                f(nb_yp);
                const Index nb_LL = idx(L_ - 1,    L_ - 1   );        // -x, -y, -x +y, +x -y
                f(nb_LL);
                f(nb_LL);
                f(nb_LL);
                f(nb_LL);
            }
            else if (x == L_ - 1 && y == 0) {
                const Index nb_xm = idx(L_ - 2,    0        );          // -x
                f(nb_xm);
                const Index nb_yp = idx(L_ - 1,    1        );          // +y
                f(nb_yp);
                const Index nb_OL = idx(0,         L_ - 1   );          // +x -y
                f(nb_OL);
            }
            else if (x == 0 && y == L_ - 1) {
                const Index nb_xp = idx(1,         L_ - 1   );          // +x
                f(nb_xp);
                const Index nb_ym = idx(0,         L_ - 2   );          // -y
                f(nb_ym);  
                const Index nb_L0 = idx(L_ - 1,    0        );          // -x +y
                f(nb_L0);
            }
            else {
                // (x,y) = (L_ - 1, L_ - 1)
                const Index nb_xm = idx(L_ - 2,    L_ - 1   );          // -x
                f(nb_xm);
                const Index nb_ym = idx(L_ - 1,    L_ - 2   );          // -y
                f(nb_ym);
                const Index nb_00 = idx(0,         0        );          // +x, +y, -x +y, +x -y
                f(nb_00);
                f(nb_00);
                f(nb_00);
                f(nb_00);
            }
        }
    }
    
    // Getter for the bond index between two sites of the lattice
    [[nodiscard]] Index bondIndexBetween(Index i, Index j) const noexcept;
    
    // ------------------------------------------------ Matrix representation ------------------------------------------------
    
    // Matrix x size: rows = actual rows of the lattice
    [[nodiscard]] Index matrixSizeX() const noexcept { return L_; }
    
    // Matrix y size: there are L rows in total (L x L lattice)
    [[nodiscard]] Index matrixSizeY() const noexcept { return L_; }
    
    // Matrix indices spin index map: idx(x, y) (reuse the internal idx logic)
    [[nodiscard]] Index matrixSpinIndex(Index x, Index y) const noexcept { return x + static_cast<Index>(L_) * y; }

private:
    // Private attribute for the linear size
    const Int32 L_;
    
    // Helper functions: calculate 1D index from (x,y) and inverse operation
    // The method bondIndexBetween assumes that idx selects indices in the order blue - red - red - ...
    [[nodiscard]] Index idx(Int32 x, Int32 y) const noexcept { return x + L_ * y; }
    [[nodiscard]] std::pair<Int32, Int32> idxInverse(Index i) const noexcept { return {static_cast<Int32>(i) % L_, static_cast<Int32>(i) / L_}; }
    
    // Helper function: modular congruence with respect to 3 for potentially negative integers a --> map into {0, ..., 2}
    [[nodiscard]] Int32 mod3(Int32 a) const noexcept { return (a % 3 + 3) % 3; }
    
    // Helper functions: check for blue, red-A and red-B lattice points
    [[nodiscard]] bool isBlue(Int32 x, Int32 y) const noexcept { return (mod3(x - y) == 0); }
    [[nodiscard]] bool isRedA(Int32 x, Int32 y) const noexcept { return (mod3(x - y) == 2); }
    [[nodiscard]] bool isRedB(Int32 x, Int32 y) const noexcept { return (mod3(x - y) == 1); }
    
    // Helper function: Map desired coordinates to flattened index taking into account the periodic boundary conditions
    [[nodiscard]] Index wrap(Int32 x_new, Int32 y_new) const noexcept;
};

} // namespace lattice

#endif // DICE_HPP
