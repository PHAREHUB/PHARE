#ifndef CORE_NUMERICS_RECONSTRUCTION_WENOZ_HPP
#define CORE_NUMERICS_RECONSTRUCTION_WENOZ_HPP

#include "core/def.hpp"
#include "core/numerics/reconstructions/stencil.hpp"
#include <cmath>
#include <tuple>
#include <utility>

namespace PHARE::core
{
template<typename GridLayout, typename SlopeLimiter = void>
class WENOZReconstruction
{
public:
    static constexpr auto nghosts = 3;

    // lower and upper face values of the centre cell of a 2 * (nghosts - 1) + 1 stencil
    // always inline, helpers included: with a call in it, the loop over the cells is not vectorised
    PHARE_ALWAYS_INLINE static auto faces_of(auto const& u)
    {
        // both faces share the scaled weights x_k, only the linear weights d_k differ; one
        // divide serves both normalisations: 1/sR = sL / (sR * sL)
        auto const [x0, x1, x2] = wenoz_scaled_(u[0], u[1], u[2], u[3], u[4]);

        auto const wR0 = round_once(dR0 * x0), wR1 = round_once(dR1 * x1),
                   wR2 = round_once(dR2 * x2);
        auto const wL0 = round_once(dL0 * x0), wL1 = round_once(dL1 * x1),
                   wL2 = round_once(dL2 * x2);

        auto const sR = wR0 + wR1 + wR2;
        auto const sL = wL0 + wL1 + wL2;
        auto const nR
            = recons_wenoz_R_from_(u[0], u[1], u[2], u[3], u[4], std::make_tuple(wR0, wR1, wR2));
        auto const nL
            = recons_wenoz_L_from_(u[0], u[1], u[2], u[3], u[4], std::make_tuple(wL0, wL1, wL2));

        auto const inv = 1. / (sR * sL);
        return std::make_pair(nR * (sL * inv), nL * (sR * inv));
    }

private:
    static constexpr auto dL0 = 1. / 10.;
    static constexpr auto dL1 = 3. / 5.;
    static constexpr auto dL2 = 3. / 10.;
    static constexpr auto dR0 = 3. / 10.;
    static constexpr auto dR1 = 3. / 5.;
    static constexpr auto dR2 = 1. / 10.;

    PHARE_ALWAYS_INLINE static auto recons_wenoz_L_from_(auto const ull, auto const ul,
                                                         auto const u, auto const ur,
                                                         auto const urr, auto const& w)
    {
        auto const [wL0, wL1, wL2] = w;

        return wL0 * ((1. / 3.) * ull - (7. / 6.) * ul + (11. / 6.) * u)
               + wL1 * (-(1. / 6.) * ul + (5. / 6.) * u + (1. / 3.) * ur)
               + wL2 * ((1. / 3.) * u + (5. / 6.) * ur - (1. / 6.) * urr);
    }

    PHARE_ALWAYS_INLINE static auto recons_wenoz_R_from_(auto const ull, auto const ul,
                                                         auto const u, auto const ur,
                                                         auto const urr, auto const& w)
    {
        auto const [wR0, wR1, wR2] = w;

        return wR0 * ((1. / 3.) * u + (5. / 6.) * ul - (1. / 6.) * ull)
               + wR1 * (-(1. / 6.) * ur + (5. / 6.) * u + (1. / 3.) * ul)
               + wR2 * ((1. / 3.) * urr - (7. / 6.) * ur + (11. / 6.) * u);
    }

    // x_k = (1 + tau5 / (beta_k + eps)) * prod_j (beta_j + eps): the stencil-dependent part of
    // the WENO-Z weights, independent of which face is reconstructed. The common factor
    // prod_j (beta_j + eps) cancels in the normalisation and removes the divides. It stays
    // representable since beta_j + eps >= 1e-40 and beta_j ~ |du|^2 (|du| << 1e25).
    PHARE_ALWAYS_INLINE static auto wenoz_scaled_(auto const ull, auto const ul, auto const u,
                                                  auto const ur, auto const urr)
    {
        static constexpr auto eps = 1.e-40;

        auto const beta0 = (13. / 12.) * (ull - 2. * ul + u) * (ull - 2. * ul + u)
                           + (1. / 4.) * (ull - 4. * ul + 3. * u) * (ull - 4. * ul + 3. * u);
        auto const beta1 = (13. / 12.) * (ul - 2. * u + ur) * (ul - 2. * u + ur)
                           + (1. / 4.) * (ul - ur) * (ul - ur);
        auto const beta2 = (13. / 12.) * (u - 2. * ur + urr) * (u - 2. * ur + urr)
                           + (1. / 4.) * (3. * u - 4. * ur + urr) * (3. * u - 4. * ur + urr);

        using std::abs;
        auto const tau5 = abs(beta0 - beta2);

        auto const D0 = beta0 + eps;
        auto const D1 = beta1 + eps;
        auto const D2 = beta2 + eps;

        return std::make_tuple((D0 + tau5) * (D1 * D2), (D1 + tau5) * (D0 * D2),
                               (D2 + tau5) * (D0 * D1));
    }
};

} // namespace PHARE::core

#endif
