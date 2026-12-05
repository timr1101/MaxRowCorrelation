// ========================================================================================================
// hamiltonian.hpp
// - Generic Hamiltonian concept:
//      public methods:
//          current total energy
//          energy change for a given spin flip (old and new spin value)
//          energy change for flipping a whole cluster of spins (old and new spin value)
//      A Hamiltonian is a stateless policy.
//      Therefore all methods are static and no instance should be created.
// - Nomenclature for specific hamiltonians:
//      only nearest neighbour interactions (NN) or next nearest neighbour terms (NNN)
//      multiplication (vectors: dot product) of the spin values or check for equality (kronecker delta)
// ========================================================================================================


#ifndef HAMILTONIAN_HPP
#define HAMILTONIAN_HPP

#include <concepts>
#include <span>

#include "types.hpp"

namespace hamiltonian {

// Hamiltonian concept
// We use specific Lattice, SpinState, Bonds, and Field classes (as a test) to verify that the Hamiltonian concept compiles,
// since the static methods of the Hamiltonian are themselves templated.
// In general, a Hamiltonian will not satisfy this concept with every Lattice, SpinState, Bonds and Field.
// For instance, a multiplication based Hamiltonian will require a SpinState whose SpinType supports the generic inner product.
template<class Hamiltonian, class Lattice, class SpinState, class Bonds, class Field>
concept IsHamiltonian = requires(const Lattice& lat,
                                 const SpinState& state,
                                 const Bonds& b,
                                 const Field& h,
                                 Index i,
                                 typename SpinState::SpinType old_s,
                                 typename SpinState::SpinType new_s,
                                 std::span<const Index> indices,
                                 std::span<const typename SpinState::SpinType> old_s_cluster,
                                 std::span<const typename SpinState::SpinType> new_s_cluster)
{
    { Hamiltonian::E(lat, state, b, h) }                                                       -> std::same_as<float>;
    { Hamiltonian::dE(lat, state, b, h, i, old_s, new_s) }                                     -> std::same_as<float>;
    { Hamiltonian::dECluster(lat, state, b, h, indices, old_s_cluster, new_s_cluster) }        -> std::same_as<float>;
};

} // namespace hamiltonian

#endif // HAMILTONIAN_HPP
