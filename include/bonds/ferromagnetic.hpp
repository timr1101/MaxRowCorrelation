// =================================================================================================
// ferromagnetic.hpp
// =================================================================================================


#ifndef FERROMAGNETIC_HPP
#define FERROMAGNETIC_HPP

#include "types.hpp"

namespace bonds {

template<float J = 1.0f>
class Ferromagnetic {
    static_assert(J > 0.0f, "J > 0 assumed by definition of a ferromagnetic interaction.");

public:
    // Getter
    template<class IdxProvider>
        requires IsIdxProvider<IdxProvider>
    [[nodiscard]] constexpr float getBond(IdxProvider) const noexcept { return J; }
    
    // Reset
    void reset() noexcept {} // no internal state
};

} // namespace bonds

#endif // FERROMAGNETIC_HPP
