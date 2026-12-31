#ifndef CORE_NUMERICS_RIEMANN_SOLVERS_HLL_HPP
#define CORE_NUMERICS_RIEMANN_SOLVERS_HLL_HPP

#include "core/def.hpp"
#include "core/utilities/fixed_fma.hpp"
#include "core/numerics/godunov_fluxes/godunov_utils.hpp"
#include "core/numerics/riemann_solvers/mhd_speeds.hpp"
#include "core/numerics/riemann_solvers/uct_coefficients.hpp"
#include <cstdlib>

namespace PHARE::core
{
class HLL
{
public:
    static constexpr UCTCoefficients uct_coefficients{.halfAdvective  = false,
                                                      .equalDiffusive = true};

    HLL(double const gamma)
        : gamma_{gamma}
    {
    }

    template<auto direction>
    PHARE_ALWAYS_INLINE auto solve(auto& uL, auto& uR, auto const& fL, auto const& fR)
    {
        auto const [hydro_speedL, hydro_speedR] = face_waves<direction>(gamma_, uL, uR).fan();

        // clipped speeds (Mignone & Del Zanna 2021, Eqs. 14 and 32): a supersonic face takes the
        // upwind state instead of extrapolating, so one shared reciprocal replaces a branch and a
        // divide per variable
        auto const sl  = std::min(0.0, hydro_speedL);
        auto const sr  = std::max(0.0, hydro_speedR);
        auto const inv = 1.0 / (sr - sl);

        // this is different from the mignone et al. 2021 formulation, but the same as in the idefix
        // code (Lesur et al. 2023). We could also consider computing the transverse speeds in the
        // uct instead of here (that would allow us to have the exact formulation of Mignone et al.
        // 2021 for vt, at the cost of genericity).
        uct_coefs = {sr * inv, -sl * inv, -sr * sl * inv, -sr * sl * inv};
        vt        = hll_average(uL.V, uR.V, sl, sr);

        uL.to_conservative(gamma_);
        uR.to_conservative(gamma_);

        return componentwise(
            [&](double ul, double ur, double fl, double fr) PHARE_LAMBDA_ALWAYS_INLINE {
                return (sr * fl - sl * fr + sl * sr * (ur - ul)) * inv;
            },
            uL, uR, fL, fR);
    }

    FaceCoefficients uct_coefs;
    PerIndexVector<double> vt{std::nan(""), std::nan(""), std::nan("")};

private:
    double const gamma_;
};
} // namespace PHARE::core

#endif
