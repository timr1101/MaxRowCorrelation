// ==========================================================================================================================
// spin_state.hpp
// - Generic SpinState concept:
//      public methods:
//          get and set the value of a specific spin
//          for the Metropolis update:
//              --> sample a newly proposed spin value
//              --> the setter can be used in order to apply it
//          for the Wolff update:
//              --> sample a flip parameter: the unique description on how to flip all spins of the cluster
//              --> calculate the new spin value based on a given flip parameter and the old spin value
//              --> apply the flip for a specific spin and flip parameter
//              --> calculate the "correlation" between two spins for a given flip parameter:
//                  p ... probability of adding a spin j to the cluster of spin i
//                  f ... we call it "spin correlation", satisfies p = 1 - exp(-β J f)
//                      in general f = f(spin 1, spin 2, flip parameter)
//                      must hold in combination with all Hamiltonians that are accepted by the SpinState
//          reset all spin values (uniformly sampled)
//      public type aliases:
//          data type of a spin and a flip parameter for this spin state
//      public attributes:
//          compile-time check whether a Hamiltonian is accepted by this SpinState
// - Element-wise product concept (for maximal row correlation):
//      public methods:
//          product of two spin values used in the dot product between two rows in the maximal row correlation calculation
// - String representation concept:
//      public methods:
//          getter for a string representing this spin state (for example in filenames)
// - Build vector for storage of the spins in matrix representation (concept):
//      public methods:
//          getter for a vector containing all spin values in row major order
//          --> the storage type of the vector must be compatible with cnpy
//          --> extra dimensions for non-scalar spin values
// ==========================================================================================================================


#ifndef SPIN_STATE_HPP
#define SPIN_STATE_HPP

#include <concepts>
#include <string>

#include "types.hpp"

namespace spin_state {

// Spin state concept
template<class SpinState>
concept IsSpinState = requires(SpinState& state, const SpinState& c_state,
                               Index i, Index j,
                               typename SpinState::SpinType s,
                               typename SpinState::FlipParamType fp)
{
    typename SpinState::SpinType;
    typename SpinState::FlipParamType;

    { SpinState::template accepts<void> }       -> std::convertible_to<bool>;                         // Check existence with dummy type; Note: variable templates return const bool& not bool

    { c_state.getSpin(i) }                      -> std::same_as<typename SpinState::SpinType>;
    { state.setSpin(i, s) }                     -> std::same_as<void>;
    { state.sampleSpinValue(i) }                -> std::same_as<typename SpinState::SpinType>;        // In general not constant because the distribution object may change.
    { state.sampleFlipParam(i) }                -> std::same_as<typename SpinState::FlipParamType>;
    { c_state.translateFlipParam(s, fp) }       -> std::same_as<typename SpinState::SpinType>;
    { state.flip(i, fp) }                       -> std::same_as<void>;
    { c_state.flipCorrelation(i, j, fp) }       -> std::same_as<float>;
    { state.reset() }                           -> std::same_as<void>;
};

// Element-wise product concept (for maximal row correlation)
template<class SpinState>
concept HasMRCElementwiseProduct = requires(typename SpinState::SpinType s1,
                                            typename SpinState::SpinType s2)
{
    { SpinState::mrcElementwiseProduct(s1, s2) }        -> std::same_as<float>;
};

// String representation concept (for filenames)
template<class SpinState>
concept HasStringRepresentation = requires() {
    { SpinState::toString() }        -> std::same_as<std::string>;
};

// Build vector for storage of the spins in matrix representation (concept)
// Note: We expect std::pair<std::vector<T>, std::vector<Index>> as the return type. T must be compatible with cnpy.
// We refrain from checking the return type here since cnpy does not provide a simple method to do so.
template<class SpinState>
concept CanBuildMatrixStorageVec = requires(const SpinState& c_state, Index x_size, Index y_size) {
    c_state.getMatrixStorageVec(x_size,
                                y_size,
                                [](Index x, Index y){ return Index{}; });
};

} // namespace spin_state

#endif // SPIN_STATE_HPP
