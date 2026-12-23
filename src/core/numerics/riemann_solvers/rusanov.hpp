#ifndef CORE_NUMERICS_RIEMANN_SOLVERS_RUSANOV_HPP
#define CORE_NUMERICS_RIEMANN_SOLVERS_RUSANOV_HPP

#include "core/numerics/godunov_fluxes/godunov_utils.hpp"
#include "core/numerics/riemann_solvers/mhd_speeds.hpp"

namespace PHARE::core
{
// upwindWhistler: magnetic signal speed widened to the grid-scale whistler speed (see Godunov)
class Rusanov
{
public:
    Rusanov(double const gamma, bool const upwindWhistler)
        : gamma_{gamma}
        , upwindWhistler_{upwindWhistler}
    {
    }

    template<auto direction>
    auto solve(auto& uL, auto& uR, auto const& fL, auto const& fR, double const invMesh)
    {
        auto const [hydro_speed, mag_speed] = rusanov_speeds_<direction>(uL, uR, invMesh);

        uL.to_conservative(gamma_);
        uR.to_conservative(gamma_);

        if (upwindWhistler_)
        {
            auto split = [](auto const& a) {
                auto hydro = std::make_tuple(a.rho, a.rhoV().x, a.rhoV().y, a.rhoV().z);
                auto mag   = std::make_tuple(a.B.x, a.B.y, a.B.z, a.Etot());
                return std::make_pair(hydro, mag);
            };

            auto const [uLhydro, uLmag] = split(uL);
            auto const [uRhydro, uRmag] = split(uR);
            auto const [fLhydro, fLmag] = split(fL);
            auto const [fRhydro, fRmag] = split(fR);

            auto const [Frho, FrhoVx, FrhoVy, FrhoVz]
                = rusanov_(uLhydro, uRhydro, fLhydro, fRhydro, hydro_speed);
            auto const [FBx, FBy, FBz, FEtot] = rusanov_(uLmag, uRmag, fLmag, fRmag, mag_speed);

            return PerIndex{Frho, {FrhoVx, FrhoVy, FrhoVz}, {FBx, FBy, FBz}, FEtot};
        }
        else
        {
            auto const [Frho, FrhoVx, FrhoVy, FrhoVz, FBx, FBy, FBz, FEtot]
                = rusanov_(uL.as_tuple(), uR.as_tuple(), fL.as_tuple(), fR.as_tuple(), hydro_speed);

            return PerIndex{Frho, {FrhoVx, FrhoVy, FrhoVz}, {FBx, FBy, FBz}, FEtot};
        }
    }

    // the normal component is actually needed for the 1D riemann solver for E in 1D and 2D. We
    // could have an if constexpr on the dimension there, and have an extra template on the
    // direction.
    static auto vector_riemann_averaging(auto const& L, auto const& R)
    {
        return PerIndexVector<double>{0.5 * (L.x + R.x), 0.5 * (L.y + R.y), 0.5 * (L.z + R.z)};
    }


    std::array<double, 4> uct_coefs;
    PerIndexVector<double> vt{std::nan(""), std::nan(""), std::nan("")};

private:
    double const gamma_;
    bool const upwindWhistler_;

    // returns the hydro and the magnetic subsystem's signal speeds
    template<auto direction>
    auto rusanov_speeds_(auto const& uL, auto const& uR, double const invMesh)
    {
        auto const BdotBL = uL.B.x * uL.B.x + uL.B.y * uL.B.y + uL.B.z * uL.B.z;
        auto const BdotBR = uR.B.x * uR.B.x + uR.B.y * uR.B.y + uR.B.z * uR.B.z;

        auto compute_speeds = [&](auto rhoL, auto rhoR, auto PL, auto PR, auto BdotBL, auto BdotBR,
                                  auto VcompL, auto VcompR, auto BcompL, auto BcompR) {
            auto cfastL = compute_fast_magnetosonic_(gamma_, uL.rho, BcompL, BdotBL, uL.P);
            auto cfastR = compute_fast_magnetosonic_(gamma_, uR.rho, BcompR, BdotBR, uR.P);
            auto S      = std::max(std::abs(VcompL) + cfastL, std::abs(VcompR) + cfastR);

            // the magnetic subsystem's signal speed is bounded by both the fast and the grid-scale
            // whistler waves, relative to the flow: |v| + max(c_f, c_w) on each side
            auto Sb = S;

            if (upwindWhistler_)
            {
                auto const cwL = compute_whistler_phase_speed_(invMesh, uL.rho, BcompL, BdotBL);
                auto const cwR = compute_whistler_phase_speed_(invMesh, uR.rho, BcompR, BdotBR);

                Sb = std::max(std::abs(VcompL) + std::max(cfastL, cwL),
                              std::abs(VcompR) + std::max(cfastR, cwR));
            }

            uct_coefs_(uL, uR, Sb);

            return std::make_pair(S, Sb);
        };

        if constexpr (direction == Direction::X)
            return compute_speeds(uL.rho, uR.rho, uL.P, uR.P, BdotBL, BdotBR, uL.V.x, uR.V.x,
                                  uL.B.x, uR.B.x);
        else if constexpr (direction == Direction::Y)
            return compute_speeds(uL.rho, uR.rho, uL.P, uR.P, BdotBL, BdotBR, uL.V.y, uR.V.y,
                                  uL.B.y, uR.B.y);
        else if constexpr (direction == Direction::Z)
            return compute_speeds(uL.rho, uR.rho, uL.P, uR.P, BdotBL, BdotBR, uL.V.z, uR.V.z,
                                  uL.B.z, uR.B.z);
    }

    auto rusanov_(auto const& uL, auto const& uR, auto const& fL, auto const& fR,
                  auto const S) const
    {
        auto constexpr N_elements = std::tuple_size_v<std::decay_t<decltype(uL)>>;

        return for_N<N_elements, for_N_R_mode::make_tuple>([&](auto i) {
            return (std::get<i>(fL) + std::get<i>(fR)) * 0.5
                   - S * (std::get<i>(uR) - std::get<i>(uL)) * 0.5;
        });
    }

    void uct_coefs_(auto const& uL, auto const& uR, auto const S)
    {
        uct_coefs[0] = 0.5;
        uct_coefs[1] = 0.5;
        uct_coefs[2] = 0.5 * S;
        uct_coefs[3] = 0.5 * S;
        vt           = vector_riemann_averaging(uL.V, uR.V);
    }
};
} // namespace PHARE::core

#endif
