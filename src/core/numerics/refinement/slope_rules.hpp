#ifndef PHARE_CORE_NUMERICS_REFINEMENT_SLOPE_RULES_HPP
#define PHARE_CORE_NUMERICS_REFINEMENT_SLOPE_RULES_HPP

#include "core/numerics/slope_limiters/min_mod.hpp"

#include <array>
#include <cfloat>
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
 * being refined). `unlimited` is the slope of the unlimited refinement, (u[+1] - u[-1]) / 2 at
 * order 2; it is an argument so that a rule does not depend on the refinement order. `param` is
 * the rule's runtime parameter, `defaultParam` its value when none is given; a rule with
 * hasParameter == false ignores it.
 */
template<typename Rule>
concept SlopeRule = requires(std::array<double, 2 * Rule::width + 1> const& u, double s, double p) {
    { Rule::width } -> std::convertible_to<int>;
    { Rule::hasParameter } -> std::convertible_to<bool>;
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
    static constexpr int width           = 1;
    static constexpr bool hasParameter   = true;
    static constexpr double defaultParam = 0.06;

    static double slope(std::array<double, 3> const& u, double unlimited, double param) noexcept
    {
        if (std::abs(unlimited) / 4. <= param * std::abs(u[1]))
            return unlimited;
        return monotonizedCentral(u[1] - u[0], unlimited, u[2] - u[1]);
    }
};


/**
 * @brief "ao5z": the WENO-AO(5,3) blend of the unlimited slope with the slopes of the left,
 * centred and right 3-point quadratics.
 *
 * The unlimited slope stands for the 5-point stencil: it carries the smoothness indicator of the
 * quartic through the five values, and is recovered where the data is smooth. The nonlinear
 * weights are of WENO-Z type, with an epsilon at round-off level only.
 *
 * Balsara, D. S., Garain, S. & Shu, C.-W. (2016), "An efficient class of WENO schemes with
 * adaptive order", J. Comput. Phys. 326, 780-804.
 * Borges, R., Carmona, M., Costa, B. & Don, W. S. (2008), "An improved weighted essentially
 * non-oscillatory scheme for hyperbolic conservation laws", J. Comput. Phys. 227, 3191-3211.
 */
struct AO5ZRule
{
    static constexpr int width           = 2;
    static constexpr bool hasParameter   = false;
    static constexpr double defaultParam = 0.;

    static double slope(std::array<double, 5> const& u, double unlimited, double /*param*/) noexcept
    {
        double const um2 = u[0], um1 = u[1], u0 = u[2], u1 = u[3], u2 = u[4];

        // smoothness indicator of the quartic through the five cell averages
        double const m1 = 41. * u1 / 60. - 11. * u2 / 120. - 41. * um1 / 60. + 11. * um2 / 120.;
        double const m2
            = -37. * u0 / 28. + 5. * u1 / 7. - 3. * u2 / 56. + 5. * um1 / 7. - 3. * um2 / 56.;
        double const m3 = -u1 / 6. + u2 / 12. + um1 / 6. - um2 / 12.;
        double const ib
            = (m1 + m3 / 10.) * (m1 + m3 / 10.) + 13. / 3. * (m2 * m2) + 781. / 20. * (m3 * m3);

        // slope and curvature of the left, centred and right 3-point quadratics
        std::array<std::array<double, 2>, 3> const subs{{
            {3. * u0 / 2. - 2. * um1 + um2 / 2., u0 / 2. - um1 + um2 / 2.},
            {u1 / 2. - um1 / 2., -u0 + u1 / 2. + um1 / 2.},
            {-3. * u0 / 2. + 2. * u1 - u2 / 2., u0 / 2. - u1 + u2 / 2.},
        }};
        std::array<double, 3> isub{};
        for (std::size_t i = 0; i < 3; ++i)
            isub[i] = subs[i][0] * subs[i][0] + 13. / 3. * subs[i][1] * subs[i][1];

        double const eps = 1e-28 * u0 * u0 + DBL_MIN;
        double const tau
            = (std::abs(ib - isub[0]) + std::abs(ib - isub[1]) + std::abs(ib - isub[2])) / 3.;

        constexpr double gBig = 0.85, gSub = 0.05;
        auto const zWeight = [&](double gamma, double is) {
            double const r = tau / (is + eps);
            return gamma * (1. + r * r);
        };
        double const a0 = zWeight(gBig, ib);
        std::array<double, 3> a{};
        for (std::size_t i = 0; i < 3; ++i)
            a[i] = zWeight(gSub, isub[i]);
        double const S = a0 + (a[0] + a[1] + a[2]);

        double const subSum = subs[0][0] + subs[1][0] + subs[2][0];
        double const s      = (a0 / S / gBig) * (unlimited - gSub * subSum)
                         + (a[0] / S * subs[0][0] + a[1] / S * subs[1][0] + a[2] / S * subs[2][0]);
        // a sub-stencil with a zero indicator (flat data, u0 = 0 so eps ~ DBL_MIN) overflows its
        // weight; the limit is that sub-stencil's slope, which is 0
        return std::isfinite(s) ? s : 0.;
    }
};


static_assert(SlopeRule<MCGateRule>);
static_assert(SlopeRule<AO5ZRule>);

} // namespace PHARE::core::refinement

#endif
