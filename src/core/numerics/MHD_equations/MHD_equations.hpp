#ifndef CORE_NUMERICS_MHD_EQUATIONS_HPP
#define CORE_NUMERICS_MHD_EQUATIONS_HPP

#include "core/numerics/godunov_fluxes/godunov_utils.hpp"
#include "core/numerics/primite_conservative_converter/to_conservative_converter.hpp"

// the magnetic fluxes computations should be removed from here
namespace PHARE::core
{
template<bool Hall>
class MHDEquations
{
public:
    constexpr static bool hall = Hall;

    MHDEquations(double const gamma)
        : gamma_{gamma}
    {
    }

    template<auto direction, bool poynting_flux_from_ct = false>
    auto compute(auto const& u) const
    {
        auto const rho = u.rho;
        auto const V   = u.V;
        auto const B   = u.B;
        auto const P   = u.P;

        auto const GeneralisedPressure = P + 0.5 * (B.x * B.x + B.y * B.y + B.z * B.z);

        auto const energy_flux = [&](auto const Vn, [[maybe_unused]] auto const Bn) {
            if constexpr (poynting_flux_from_ct)
            {
                auto const Ehd
                    = 0.5 * rho * (V.x * V.x + V.y * V.y + V.z * V.z) + P / (gamma_ - 1.0);
                return (Ehd + P) * Vn;
            }
            else
            {
                auto const TotalEnergy = eosPToEtot(gamma_, rho, V.x, V.y, V.z, B.x, B.y, B.z, P);
                return (TotalEnergy + GeneralisedPressure) * Vn
                       - Bn * (V.x * B.x + V.y * B.y + V.z * B.z);
            }
        };

        if constexpr (direction == Direction::X)
        {
            auto F_rho   = rho * V.x;
            auto F_rhoVx = rho * V.x * V.x + GeneralisedPressure - B.x * B.x;
            auto F_rhoVy = rho * V.x * V.y - B.x * B.y;
            auto F_rhoVz = rho * V.x * V.z - B.x * B.z;
            auto F_Bx    = 0.0;
            auto F_By    = B.y * V.x - V.y * B.x;
            auto F_Bz    = B.z * V.x - V.z * B.x;
            auto F_Etot  = energy_flux(V.x, B.x);

            return PerIndex{F_rho, {F_rhoVx, F_rhoVy, F_rhoVz}, {F_Bx, F_By, F_Bz}, F_Etot};
        }
        if constexpr (direction == Direction::Y)
        {
            auto F_rho   = rho * V.y;
            auto F_rhoVx = rho * V.y * V.x - B.y * B.x;
            auto F_rhoVy = rho * V.y * V.y + GeneralisedPressure - B.y * B.y;
            auto F_rhoVz = rho * V.y * V.z - B.y * B.z;
            auto F_Bx    = B.x * V.y - V.x * B.y;
            auto F_By    = 0.0;
            auto F_Bz    = B.z * V.y - V.z * B.y;
            auto F_Etot  = energy_flux(V.y, B.y);

            return PerIndex{F_rho, {F_rhoVx, F_rhoVy, F_rhoVz}, {F_Bx, F_By, F_Bz}, F_Etot};
        }
        if constexpr (direction == Direction::Z)
        {
            auto F_rho   = rho * V.z;
            auto F_rhoVx = rho * V.z * V.x - B.z * B.x;
            auto F_rhoVy = rho * V.z * V.y - B.z * B.y;
            auto F_rhoVz = rho * V.z * V.z + GeneralisedPressure - B.z * B.z;
            auto F_Bx    = B.x * V.z - V.x * B.z;
            auto F_By    = B.y * V.z - V.y * B.z;
            auto F_Bz    = 0.0;
            auto F_Etot  = energy_flux(V.z, B.z);

            return PerIndex{F_rho, {F_rhoVx, F_rhoVy, F_rhoVz}, {F_Bx, F_By, F_Bz}, F_Etot};
        }
    }

    template<auto direction, bool poynting_flux_from_ct = false>
    auto compute(auto const& u, auto const& J) const
    {
        PerIndex f = compute<direction, poynting_flux_from_ct>(u);

        if constexpr (Hall)
            hall_contribution_<direction, poynting_flux_from_ct>(u.rho, u.B, J, f.B, f.P);

        return f;
    }

    template<auto direction>
    void dissipative_contributions(auto const& Et, auto const& Bt, auto& F_B, auto& F_Etot) const
    {
        if constexpr (direction == Direction::X)
        {
            F_B.y += -Et.z;
            F_B.z += Et.y;
            F_Etot += Et.y * Bt.z - Et.z * Bt.y;
        }
        if constexpr (direction == Direction::Y)
        {
            F_B.x += Et.z;
            F_B.z += -Et.x;
            F_Etot += Et.z * Bt.x - Et.x * Bt.z;
        }
        if constexpr (direction == Direction::Z)
        {
            F_B.x += -Et.y;
            F_B.y += Et.x;
            F_Etot += Et.x * Bt.y - Et.y * Bt.x;
        }
    }

private:
    double const gamma_;

    template<auto direction, bool poynting_flux_from_ct>
    void hall_contribution_(auto const& rho, auto const& B, auto const& J, auto& F_B,
                            auto& F_Etot) const
    {
        auto const invRho = 1.0 / rho;

        auto const JxB_x = J.y * B.z - J.z * B.y;
        auto const JxB_y = J.z * B.x - J.x * B.z;
        auto const JxB_z = J.x * B.y - J.y * B.x;

        if constexpr (direction == Direction::X)
        {
            F_B.y += -JxB_z * invRho;
            F_B.z += JxB_y * invRho;
        }
        if constexpr (direction == Direction::Y)
        {
            F_B.x += JxB_z * invRho;
            F_B.z += -JxB_x * invRho;
        }
        if constexpr (direction == Direction::Z)
        {
            F_B.x += -JxB_y * invRho;
            F_B.y += JxB_x * invRho;
        }

        if constexpr (!poynting_flux_from_ct)
        {
            auto const BdotJ = B.x * J.x + B.y * J.y + B.z * J.z;
            auto const BdotB = B.x * B.x + B.y * B.y + B.z * B.z;

            if constexpr (direction == Direction::X)
                F_Etot += (BdotJ * B.x - BdotB * J.x) * invRho;
            if constexpr (direction == Direction::Y)
                F_Etot += (BdotJ * B.y - BdotB * J.y) * invRho;
            if constexpr (direction == Direction::Z)
                F_Etot += (BdotJ * B.z - BdotB * J.z) * invRho;
        }
    }
};

} // namespace PHARE::core

#endif
