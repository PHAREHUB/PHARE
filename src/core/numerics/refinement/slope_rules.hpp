#ifndef PHARE_CORE_NUMERICS_REFINEMENT_SLOPE_RULES_HPP
#define PHARE_CORE_NUMERICS_REFINEMENT_SLOPE_RULES_HPP

#include "core/numerics/slope_limiters/min_mod.hpp"

#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>

// Slope rules of the refinement along a dual direction: a coarse cell of value u0 gets the two
// children u0 - s/4 and u0 + s/4, whose mean is u0 whatever the slope s. A rule chooses s.
namespace PHARE::core::refinement
{
/**
 * @brief A slope rule: `slope(u, unlimited, param)` returns s.
 *
 * u holds the coarse values at offsets -width..+width along one direction (u[width] is the cell
 * being refined). `order` is the refinement order the rule limits, and `unlimited` the slope of the
 * unlimited refinement of that order, (u[+1] - u[-1]) / 2 at order 2. `param` is the rule's
 * runtime parameter, `defaultParam` its value when none is given.
 */
template<typename Rule>
concept SlopeRule = requires(std::array<double, 2 * Rule::width + 1> const& u, double s, double p) {
    { Rule::order } -> std::convertible_to<std::size_t>;
    { Rule::width } -> std::convertible_to<int>;
    { Rule::defaultParam } -> std::convertible_to<double>;
    { Rule::slope(u, s, p) } -> std::same_as<double>;
};


//! Monotonized central slope, minmod(2 D-, unlimited, 2 D+) with D-/D+ the one-sided differences:
//! van Leer, B. (1977), "Towards the ultimate conservative difference scheme. IV. A new approach
//! to numerical convection", J. Comput. Phys. 23, 276-299.
inline double monotonizedCentral(double const dMinus, double const unlimited,
                                 double const dPlus) noexcept
{
    return MinModLimiter::limit(2. * dMinus, unlimited, 2. * dPlus);
}


/**
 * @brief "mc_gate": the unlimited slope while the children stay within a fraction `param` of
 * their parent (|s| / 4 <= param |u0|), the monotonized central slope otherwise.
 *
 * The test is relative, so the same parameter serves every variable.
 */
struct MCGateRule
{
    static constexpr std::size_t order   = 2;
    static constexpr int width           = 1;
    static constexpr double defaultParam = 0.06;

    static double slope(std::array<double, 3> const& u, double unlimited, double param) noexcept
    {
        if (std::abs(unlimited) / 4. <= param * std::abs(u[1]))
            return unlimited;
        return monotonizedCentral(u[1] - u[0], unlimited, u[2] - u[1]);
    }
};


static_assert(SlopeRule<MCGateRule>);

} // namespace PHARE::core::refinement

#endif
