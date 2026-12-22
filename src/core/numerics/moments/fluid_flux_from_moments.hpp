#ifndef PHARE_CORE_NUMERICS_MOMENTS_FLUID_FLUX_FROM_MOMENTS_HPP
#define PHARE_CORE_NUMERICS_MOMENTS_FLUID_FLUX_FROM_MOMENTS_HPP

#include <array>
#include <cstddef>

namespace PHARE::core
{
/**
 * @brief The ion moments, the electron pressure and the fields at one point of a hybrid level,
 * from which the fluxes of the MHD conserved quantities are built (fluidFluxFromMoments).
 *
 * The moments are sums over the ion populations s of what each one deposits: with n_s its
 * particle density, F_s its particle flux and T_s = sum_p w_p v_p v_p its second velocity moment,
 * all deposited per unit weight, and m_s, q_s its mass and charge.
 */
struct HybridFluidPoint
{
    double rho = 0;                       //!< sum_s m_s n_s
    std::array<double, 3> massFlux{};     //!< sum_s m_s F_s
    std::array<double, 6> momentumFlux{}; //!< sum_s m_s T_s, as xx, xy, xz, yy, yz, zz
    double ne = 0;                        //!< electron density, sum_s q_s n_s
    std::array<double, 3> chargeFlux{};   //!< sum_s q_s F_s
    std::array<double, 3> B{};
    std::array<double, 3> J{};
    double Pe = 0; //!< electron pressure at ne
};


//! the component (i, j) of a symmetric tensor stored as xx, xy, xz, yy, yz, zz
constexpr std::size_t symmetricIndex(std::size_t const i, std::size_t const j)
{
    constexpr std::array<std::array<std::size_t, 3>, 3> index{{{0, 1, 2}, {1, 3, 4}, {2, 4, 5}}};
    return index[i][j];
}


/**
 * @brief The fluxes, through a surface of normal direction d, of the mass, momentum and total
 * energy of the MHD model (Etot = rho u^2 / 2 + P / (gamma - 1) + B^2 / 2, P the total
 * pressure), term by term. The Poynting flux of the total energy is not here (poyntingFlux): it
 * is built with the electric field that advanced B.
 */
struct FluidFluxTerms
{
    double mass = 0;                                  //!< sum_s m_s F_s,d
    std::array<double, 3> momentumBulk{};             //!< rho u_d u_j
    std::array<double, 3> momentumIonPressure{};      //!< ion pressure tensor P_dj
    std::array<double, 3> momentumElectronPressure{}; //!< Pe delta_dj
    std::array<double, 3> momentumMagnetic{};         //!< B^2/2 delta_dj - B_d B_j
    double energyKinetic          = 0;                //!< rho u^2 / 2 u_d
    double energyIonEnthalpy      = 0;                //!< (P.u)_d + Pi / (gamma - 1) u_d
    double energyElectronEnthalpy = 0;                //!< gamma / (gamma - 1) Pe ue_d

    std::array<double, 3> momentum() const
    {
        std::array<double, 3> total;
        for (std::size_t j = 0; j < 3; ++j)
            total[j] = momentumBulk[j] + momentumIonPressure[j] + momentumElectronPressure[j]
                       + momentumMagnetic[j];
        return total;
    }

    //! without the Poynting flux
    double energy() const { return energyKinetic + energyIonEnthalpy + energyElectronEnthalpy; }
};


/**
 * @brief The fluxes of the MHD conserved quantities through a surface of normal direction d,
 * from the moments of a hybrid level at one point (p).
 *
 * With u = massFlux / rho the ion bulk velocity and P = momentumFlux - rho u u the ion pressure
 * tensor, of scalar pressure Pi = tr(P) / 3:
 * - mass: massFlux_d, the deposited flux;
 * - momentum: momentumFlux_dj (= rho u_d u_j + P_dj) + Pe delta_dj + B^2/2 delta_dj - B_d B_j,
 *   the magnetic stress in the form of the MHD flux (MHDEquations);
 * - energy: rho u^2 / 2 u_d + (P.u)_d + Pi / (gamma - 1) u_d + gamma / (gamma - 1) Pe ue_d,
 *   plus the Poynting flux (poyntingFlux).
 *
 * The ion energy flux is the third velocity moment without the heat flux, which is not
 * deposited: it holds for any ion distribution whose heat flux vanishes (a drifting Maxwellian,
 * isotropic or not). Its internal energy is Pi / (gamma - 1), which is tr(P) / 2 at the gamma of
 * the particles (5/3, the value coupled runs require).
 * The electron internal energy is Pe / (gamma - 1), carried at the electron velocity
 * ue = (chargeFlux - J) / ne: with the electric field of the hybrid model
 * E = -ue x B - grad(Pe) / ne (+ resistive terms) in the Poynting flux, the sum is the energy
 * flux of the hybrid model whose electrons are polytropic of index gamma (the work of the
 * electron pressure is in E x B, the transport of their enthalpy in the last term).
 */
template<std::size_t d>
FluidFluxTerms fluidFluxFromMoments(HybridFluidPoint const& p, double const gamma)
{
    static_assert(d < 3);
    FluidFluxTerms f;

    std::array<double, 3> u;
    for (std::size_t j = 0; j < 3; ++j)
        u[j] = p.massFlux[j] / p.rho;

    std::array<double, 6> P;
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = i; j < 3; ++j)
            P[symmetricIndex(i, j)]
                = p.momentumFlux[symmetricIndex(i, j)] - p.massFlux[i] * p.massFlux[j] / p.rho;
    double const Pi
        = (P[symmetricIndex(0, 0)] + P[symmetricIndex(1, 1)] + P[symmetricIndex(2, 2)]) / 3.;
    double const B2 = p.B[0] * p.B[0] + p.B[1] * p.B[1] + p.B[2] * p.B[2];
    double const u2 = u[0] * u[0] + u[1] * u[1] + u[2] * u[2];

    f.mass       = p.massFlux[d];
    double Pdotu = 0;
    for (std::size_t j = 0; j < 3; ++j)
    {
        double const delta            = j == d ? 1. : 0.;
        f.momentumBulk[j]             = p.massFlux[d] * p.massFlux[j] / p.rho;
        f.momentumIonPressure[j]      = P[symmetricIndex(d, j)];
        f.momentumElectronPressure[j] = p.Pe * delta;
        f.momentumMagnetic[j]         = 0.5 * B2 * delta - p.B[d] * p.B[j];
        Pdotu += P[symmetricIndex(d, j)] * u[j];
    }

    double const ued         = (p.chargeFlux[d] - p.J[d]) / p.ne;
    f.energyKinetic          = 0.5 * p.rho * u2 * u[d];
    f.energyIonEnthalpy      = Pdotu + Pi / (gamma - 1.) * u[d];
    f.energyElectronEnthalpy = gamma / (gamma - 1.) * p.Pe * ued;
    return f;
}


//! (E x B)_d
template<std::size_t d>
double poyntingFlux(std::array<double, 3> const& E, std::array<double, 3> const& B)
{
    static_assert(d < 3);
    constexpr std::size_t i = (d + 1) % 3, j = (d + 2) % 3;
    return E[i] * B[j] - E[j] * B[i];
}

} // namespace PHARE::core

#endif
