// =================================================================================================
// antiferromagnetic.hpp
// =================================================================================================


#ifndef ANTIFERROMAGNETIC_HPP
#define ANTIFERROMAGNETIC_HPP

#include "types.hpp"

namespace bonds {

template<float J = -1.0f>
class Antiferromagnetic {
    static_assert(J < 0.0f, "J < 0 assumed by definition of an antiferromagnetic interaction.");

public:
    // Getter
    template<class IdxProvider>
        requires IsIdxProvider<IdxProvider>
    [[nodiscard]] constexpr float getBond(IdxProvider) const noexcept { return J; }
    
    // Reset
    void reset() noexcept {} // no internal state
};

} // namespace bonds

#endif // ANTIFERROMAGNETIC_HPP
