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
 * being refined). `order` is the refinement order the rule limits, and `unlimited` the slope of the
 * unlimited refinement of that order (unlimitedSlope). `param` is the rule's runtime parameter,
 * `defaultParam` its value when none is given; a rule with hasParameter == false ignores it.
 */
template<typename Rule>
concept SlopeRule = requires(std::array<double, 2 * Rule::width + 1> const& u, double s, double p) {
    { Rule::order } -> std::convertible_to<std::size_t>;
    { Rule::width } -> std::convertible_to<int>;
    { Rule::hasParameter } -> std::convertible_to<bool>;
    { Rule::defaultParam } -> std::convertible_to<double>;
    { Rule::slope(u, s, p) } -> std::same_as<double>;
};


//! Slope of the unlimited refinement at `order`, from the values at offsets -width..+width: that of
//! the quadratic (order 2) or quartic (order 4) with the averages of the 3 or 5 central cells.
template<std::size_t order, std::size_t size>
double unlimitedSlope(std::array<double, size> const& u) noexcept
{
    static_assert(order == 2 or order == 4);
    static_assert(size >= order + 1);
    constexpr std::size_t i0 = size / 2;

    if constexpr (order == 2)
        return (u[i0 + 1] - u[i0 - 1]) / 2.;
    else
        return (22. * (u[i0 + 1] - u[i0 - 1]) - 3. * (u[i0 + 2] - u[i0 - 2])) / 32.;
}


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
 * @brief "weno_ao": the WENO-AO(5,3) blend of the unlimited order-4 slope with the slopes of the
 * left, centred and right 3-cell quadratics.
 *
 * Balsara, D. S., Garain, S. & Shu, C.-W. (2016), "An efficient class of WENO schemes with
 * adaptive order", J. Comput. Phys. 326, 780-804: linear weights Eq. 3.5 with
 * gammaHi = gammaLo = 0.85, nonlinear weights Eqs. 3.6-3.7a, blend Eq. 3.10. The smoothness
 * indicator of the 5-cell stencil is that of the full quartic. The epsilon of the weights is
 * relative to the cell value, so that the rule does not depend on the units.
 */
struct WENOAORule
{
    static constexpr std::size_t order   = 4;
    static constexpr int width           = 2;
    static constexpr bool hasParameter   = false;
    static constexpr double defaultParam = 0.;

    static double slope(std::array<double, 5> const& u, double unlimited, double /*param*/) noexcept
    {
        auto const& [um2, um1, u0, u1, u2] = u;

        // Legendre coefficients of the quartic with the five cell averages
        double const m1 = (82. * (u1 - um1) - 11. * (u2 - um2)) / 120.;
        double const m2 = (-74. * u0 + 40. * (u1 + um1) - 3. * (u2 + um2)) / 56.;
        double const m3 = ((u2 - um2) - 2. * (u1 - um1)) / 12.;
        double const m4 = (6. * u0 - 4. * (u1 + um1) + (u2 + um2)) / 24.;

        double const odd   = m1 + m3 / 10.;
        double const even  = m2 + 123. / 455. * m4;
        double const isBig = odd * odd + 13. / 3. * even * even + 781. / 20. * m3 * m3
                             + 1421461. / 2275. * m4 * m4;

        // left, centred and right quadratics
        std::array<double, 3> const slopes{(3. * u0 - 4. * um1 + um2) / 2., (u1 - um1) / 2.,
                                           (-3. * u0 + 4. * u1 - u2) / 2.};
        std::array<double, 3> const curvatures{(u0 - 2. * um1 + um2) / 2.,
                                               (u1 - 2. * u0 + um1) / 2., (u0 - 2. * u1 + u2) / 2.};
        constexpr double gammaHi = 0.85, gammaLo = 0.85;
        constexpr double side = (1. - gammaHi) * (1. - gammaLo) / 2.;
        constexpr std::array<double, 3> gammas{side, (1. - gammaHi) * gammaLo, side};

        std::array<double, 3> is{};
        double tau = 0.;
        for (std::size_t i = 0; i < 3; ++i)
        {
            is[i] = slopes[i] * slopes[i] + 13. / 3. * curvatures[i] * curvatures[i];
            tau += std::abs(isBig - is[i]) / 3.;
        }

        double const eps  = 1e-28 * u0 * u0 + DBL_MIN;
        auto const weight = [&](double const gamma, double const indicator) {
            double const ratio = tau / (indicator + eps);
            return gamma * (1. + ratio * ratio);
        };

        double const wBig = weight(gammaHi, isBig);
        double sum = wBig, linear = 0., blend = 0.;
        for (std::size_t i = 0; i < 3; ++i)
        {
            double const w = weight(gammas[i], is[i]);
            sum += w;
            linear += gammas[i] * slopes[i];
            blend += w * slopes[i];
        }

        double const s = (wBig / gammaHi * (unlimited - linear) + blend) / sum;
        // next to a flat stencil of zeros eps is DBL_MIN and the weight of that stencil
        // overflows: the limit is its slope, 0
        return std::isfinite(s) ? s : 0.;
    }
};


static_assert(SlopeRule<MCGateRule>);
static_assert(SlopeRule<WENOAORule>);

} // namespace PHARE::core::refinement

#endif
