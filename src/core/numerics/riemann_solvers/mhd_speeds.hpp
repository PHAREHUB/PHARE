#ifndef PHARE_CORE_NUMERICS_MHD_SPEEDS_HPP
#define PHARE_CORE_NUMERICS_MHD_SPEEDS_HPP

#include "core/utilities/fixed_fma.hpp"

#include <cmath>
#include <limits>
#include <numbers>

namespace PHARE::core
{
PHARE_ALWAYS_INLINE auto compute_fast_magnetosonic_(auto gamma, auto const& rho, auto const& B,
                                                    auto const& BdotB, auto const& P)
{
    // squared sound, Alfven and directional Alfven speeds, without taking their roots
    auto const invRho = fixed_fma(1. / rho);
    auto const c02    = gamma * P * invRho;
    auto const cA2    = BdotB * invRho;
    auto const cAdir2 = fixed_fma(B) * B * invRho;

    auto const fast = raw(sqrt(
        (c02 + cA2) * 0.5 + sqrt(max(0.0, (c02 + cA2) * (c02 + cA2) - 4.0 * c02 * cAdir2)) * 0.5));

    // A negative pressure or density has no wave speed: NaN, as the root of its square gives.
    // Without it the speed can come out finite, and nothing stops the run on the corrupt state.
    // Added rather than selected: GCC would move the speed into a branch of the select, and the
    // face loops would not vectorise.
    bool const negC02 = c02 < 0., negCA2 = cA2 < 0.;
    double const guard = (negC02 | negCA2) ? std::numeric_limits<double>::quiet_NaN() : 0.;
    return fast + guard;
}

auto compute_whistler_(auto const& invMeshSize, auto const& rho, auto const& BdotB)
{
    auto const sqrtRho = std::sqrt(rho);
    auto const vA      = std::sqrt(BdotB) / sqrtRho;
    auto const x       = std::numbers::pi * invMeshSize / (2.0 * sqrtRho);
    return vA * (std::sqrt(1.0 + x * x) + x);
}
} // namespace PHARE::core


#endif
