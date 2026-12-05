// =================================================================================================
// bonds.hpp
// - Generic Bonds concept:
//      public methods:
//          get the bond value for a specific bond index
//          reset all bond values (regenerate if randomly sampled)
// =================================================================================================


#ifndef BONDS_HPP
#define BONDS_HPP

#include <concepts>

#include "types.hpp"

namespace bonds {

// Bonds concept
template<class Bonds>
concept IsBonds = requires(Bonds& b, const Bonds& c_b) {
    // Provide an index provider instead of a direct bond index. 
    // The provider will only be called when needed, since some Bond classes may not use it.
    { c_b.getBond( [](){ return Index{}; } ) }      -> std::same_as<float>;
    { b.reset() }                                   -> std::same_as<void>;
};

} // namespace bonds

#endif // BONDS_HPP
