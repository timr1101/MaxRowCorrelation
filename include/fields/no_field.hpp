// ========================================================================================================
// no_field.hpp
// ========================================================================================================


#ifndef NO_FIELD_HPP
#define NO_FIELD_HPP

#include "types.hpp"

namespace field {

class NoField {
public:
    template<class SpinType>
    [[nodiscard]] constexpr float term(Index, SpinType) const noexcept { return 0.0f; }
};

} // namespace field

#endif // NO_FIELD_HPP
