// ========================================================================================================
// field.hpp
// - Generic field concept:
//      public methods:
//          additonal engery term for a given spin and its spin value due to the external field
// ========================================================================================================


#ifndef FIELD_HPP
#define FIELD_HPP

#include <concepts>

#include "types.hpp"

namespace field {

// Field concept
// In general, a Field will not satisfy this concept with every given SpinType.
// The SpinType expected by the Field is usually hardcoded.
template<class Field, class SpinType>
concept IsField = requires(Index i, const Field& h, SpinType s) {
    { h.term(i, s) }        -> std::same_as<float>;
};

} // namespace field

#endif // FIELD_HPP
