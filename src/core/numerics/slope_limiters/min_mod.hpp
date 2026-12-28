#ifndef CORE_NUMERICS_SLOPE_LIMITER_MIN_MOD_HPP
#define CORE_NUMERICS_SLOPE_LIMITER_MIN_MOD_HPP

#include "core/def.hpp"
#include "core/utilities/fixed_fma.hpp"

#include <cmath>
#include <type_traits>

namespace PHARE::core
{
struct MinModLimiter
{
    // without branches, so that a loop over it vectorises
    template<typename T, typename... Args>
    PHARE_ALWAYS_INLINE static auto limit(T const first, Args const... rest)
    {
        using R = std::common_type_t<T, Args...>;

        bool const all_positive = (first > 0) & (... & (rest > 0));
        bool const all_negative = (first < 0) & (... & (rest < 0));

        R smallest = first;
        ((smallest = std::abs(rest) < std::abs(smallest) ? rest : smallest), ...);

        return (all_positive | all_negative) ? smallest : R(0);
    }

    template<Fixed T, typename... Args>
    PHARE_ALWAYS_INLINE static auto limit(T const first, Args const... rest)
    {
        return fixed_fma(limit(raw(first), raw(rest)...));
    }
};
} // namespace PHARE::core

#endif
