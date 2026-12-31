#ifndef PHARE_CORE_NUMERICS_RIEMANN_SOLVERS_UCT_COEFFICIENTS_HPP
#define PHARE_CORE_NUMERICS_RIEMANN_SOLVERS_UCT_COEFFICIENTS_HPP

#include "core/def.hpp"
#include "core/utilities/fixed_fma.hpp"
#include "core/numerics/godunov_fluxes/godunov_utils.hpp"

namespace PHARE::core
{
// Which of its upwind coefficients (aL, aR, dL, dR) a Riemann solver stores for the constrained
// transport. dL is always stored. When the advective ones are 1/2 on both sides (Rusanov), aL
// and aR are not stored and read as 1/2; when the diffusive ones are equal (Rusanov, HLL), dR
// is not stored and read from dL.
struct UCTCoefficients
{
    bool halfAdvective  = false;
    bool equalDiffusive = false;
};
struct FaceCoefficients
{
    double aL, aR, dL, dR;
};

PHARE_ALWAYS_INLINE auto hll_average(auto const& L, auto const& R, double const sl, double const sr)
{
    auto const SL = fixed_fma(sl), SR = fixed_fma(sr);
    auto const inv     = 1.0 / (SR - SL);
    auto const average = [&](double const l, double const r)
                             PHARE_LAMBDA_ALWAYS_INLINE { return raw((SR * l - SL * r) * inv); };
    return PerIndexVector<double>{average(L.x, R.x), average(L.y, R.y), average(L.z, R.z)};
}
} // namespace PHARE::core

#endif
