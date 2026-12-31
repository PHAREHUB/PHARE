#ifndef CORE_NUMERICS_RIEMANN_SOLVERS_RUSANOV_HPP
#define CORE_NUMERICS_RIEMANN_SOLVERS_RUSANOV_HPP

#include "core/def.hpp"
#include "core/numerics/godunov_fluxes/godunov_utils.hpp"
#include "core/numerics/riemann_solvers/mhd_speeds.hpp"
#include "core/numerics/riemann_solvers/uct_coefficients.hpp"

namespace PHARE::core
{
// gridlayout not used right now as we dont need the inversemeshdir, torm maybe
// do we want to keep supporting whistler waves in the fan ? maybe even then we want a better
// mechanism for the 1/dx
class Rusanov
{
public:
    static constexpr UCTCoefficients uct_coefficients{.halfAdvective  = true,
                                                      .equalDiffusive = true};

    Rusanov(double const gamma)
        : gamma_{gamma}
    {
    }

    template<auto direction>
    PHARE_ALWAYS_INLINE auto solve(auto& uL, auto& uR, auto const& fL, auto const& fR)
    {
        auto const S = face_waves<direction>(gamma_, uL, uR).largest();

        uct_coefs = {0.5, 0.5, 0.5 * S, 0.5 * S};
        vt        = {0.5 * (uL.V.x + uR.V.x), 0.5 * (uL.V.y + uR.V.y), 0.5 * (uL.V.z + uR.V.z)};

        uL.to_conservative(gamma_);
        uR.to_conservative(gamma_);

        return componentwise(
            [&](double ul, double ur, double fl, double fr)
                PHARE_LAMBDA_ALWAYS_INLINE { return (fl + fr) * 0.5 - S * (ur - ul) * 0.5; },
            uL, uR, fL, fR);
    }

    FaceCoefficients uct_coefs;
    PerIndexVector<double> vt{std::nan(""), std::nan(""), std::nan("")};

private:
    double const gamma_;
};
} // namespace PHARE::core

#endif
