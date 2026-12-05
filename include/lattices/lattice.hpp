// =================================================================================================
// lattice.hpp
// - Generic lattice concept:
//        pubic methods:
//              getter for the linear size of the lattice
//              getter for the total number of sites and bonds in the lattice
//              neighbour indices callback
//              bond index for each pair of neighbours
// - Concept for lattices with a matrix representation:
//        public methods:
//              getter for the matrix dimensions
//              map between 2 matrix indices and the corresponding spin index
// =================================================================================================


#ifndef LATTICE_HPP
#define LATTICE_HPP

#include <concepts>
#include <utility>

#include "types.hpp"

namespace lattice {

// Lattice concept
template<class Lattice>
concept IsLattice = requires(const Lattice& lat, Index i, Index j) {
    { lat.L() }                                     -> std::same_as<Index>;
    { lat.sizeS() }                                 -> std::same_as<Index>;
    { lat.sizeB() }                                 -> std::same_as<Index>;
    { Lattice::dim() }                              -> std::same_as<int>;
    { lat.forEachNeighbour(i, [](Index){}) }        -> std::same_as<void>;
    { lat.bondIndexBetween(i, j) }                  -> std::same_as<Index>;
};

// Matrix representation concept
template<class Lattice>
concept HasMatrixRepresentation = requires(const Lattice& lat, Index x, Index y) {
    { lat.matrixSizeX() }                -> std::same_as<Index>;
    { lat.matrixSizeY() }                -> std::same_as<Index>;
    { lat.matrixSpinIndex(x, y) }        -> std::same_as<Index>;
};

} // namespace lattice

#endif // LATTICE_HPP
