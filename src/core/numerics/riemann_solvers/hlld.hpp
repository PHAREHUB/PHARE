#ifndef CORE_NUMERICS_RIEMANN_SOLVERS_HLLD_HPP
#define CORE_NUMERICS_RIEMANN_SOLVERS_HLLD_HPP

#include "core/def.hpp"
#include "core/utilities/fixed_fma.hpp"
#include "core/models/quantities/mhd_quantities.hpp"
#include "core/numerics/godunov_fluxes/godunov_utils.hpp"
#include "core/numerics/riemann_solvers/mhd_speeds.hpp"
#include "core/numerics/riemann_solvers/uct_coefficients.hpp"

#include <cstdlib>
#include <type_traits>

namespace PHARE::core
{


class HLLD
{
public:
    static constexpr UCTCoefficients uct_coefficients{};

    HLLD(double const gamma)
        : gamma_{gamma}
    {
    }

    template<auto direction>
    PHARE_ALWAYS_INLINE auto solve(auto& uL, auto& uR, auto const& fL, auto const& fR)
    {
        auto hlld_speeds = hlld_speeds_<direction>(uL, uR);

        bool const fallback = hllc_fallback_(hlld_speeds);

        uct_coefs_<direction>(uL, uR, hlld_speeds, fallback);

        return fluxes_<direction>(uL, uR, fL, fR, hlld_speeds, fallback);
    }

    FaceCoefficients uct_coefs;
    PerIndexVector<double> vt{std::nan(""), std::nan(""), std::nan("")};

private:
    double const gamma_;

    // the star states reach the flux through a continuation rather than a returned tuple, which
    // GCC keeps in memory and which then blocks the face loop's vectorisation
    template<auto direction>
    PHARE_ALWAYS_INLINE auto fluxes_(auto& uL, auto& uR, auto const& fL, auto const& fR,
                                     auto& hlld_speeds, bool const fallback)
    {
        return hlld_intermediate_states_<direction>(
            uL, uR, fL, fR, hlld_speeds, fallback,
            [&](auto const& uL_s, auto const& uL_ss, auto const& uR_ss, auto const& uR_s)
                PHARE_LAMBDA_ALWAYS_INLINE {
                    uL.to_conservative(gamma_);
                    uR.to_conservative(gamma_);

                    return hlld_(uL, uL_s, uL_ss, uR_ss, uR_s, uR, fL, fR, hlld_speeds);
                });
    }

    template<auto direction>
    PHARE_ALWAYS_INLINE auto hlld_speeds_(auto const& uL, auto const& uR) const
    {
        auto const waves    = face_waves<direction>(gamma_, uL, uR);
        auto const [SL, SR] = waves.fan();
        auto const vL       = waves.vL;
        auto const vR       = waves.vR;

        auto const PtL = uL.P + 0.5 * waves.BdotBL;
        auto const PtR = uR.P + 0.5 * waves.BdotBR;

        auto const Bn = uL.B(direction); // is the same on both sides
        // auto const Bn = (SR * uR.B(direction) - SL * uL.B(direction)) / (SR - SL);

        auto const SM_numerator   = uR.rho * vR * (SR - vR) - uL.rho * vL * (SL - vL) - PtR + PtL;
        auto const SM_denominator = uR.rho * (SR - vR) - uL.rho * (SL - vL);
        auto const SM             = SM_numerator / SM_denominator;

        auto const rhoL_s = uL.rho * (SL - vL) / (SL - SM);
        auto const rhoR_s = uR.rho * (SR - vR) / (SR - SM);

        auto const SL_s = SM - std::abs(Bn) / std::sqrt(rhoL_s);
        auto const SR_s = SM + std::abs(Bn) / std::sqrt(rhoR_s);

        return std::make_tuple(SL, SL_s, SM, SR_s, SR);
    }

    PHARE_ALWAYS_INLINE static bool hllc_fallback_(auto const& hlld_speeds)
    {
        auto const [sl, sl_s, sm, sr_s, sr] = hlld_speeds;
        auto const SL = fixed_fma(sl), SL_s = fixed_fma(sl_s), SM = fixed_fma(sm),
                   SR_s = fixed_fma(sr_s), SR = fixed_fma(sr);

        bool const mergedL = (SL_s - SL) < 1.0e-4 * (SM - SL);
        bool const mergedR = (SR_s - SR) > -1.0e-4 * (SR - SM);
        return mergedL | mergedR; // | rather than ||: no branch, the face loop vectorises
    }

    struct StarState
    {
        double rho, vt0, vt1, Bt0, Bt1, Etot;
    };

    template<auto direction>
    PHARE_ALWAYS_INLINE static auto conservative_(double const vn, double const Bn,
                                                  StarState const& s)
    {
        constexpr auto transverse = transverseDirections(direction);
        PerIndexVector<double> rhoV, B;
        rhoV(direction)     = s.rho * vn;
        rhoV(transverse[0]) = s.rho * s.vt0;
        rhoV(transverse[1]) = s.rho * s.vt1;
        B(direction)        = Bn;
        B(transverse[0])    = s.Bt0;
        B(transverse[1])    = s.Bt1;
        return PerIndex{s.rho, rhoV, B, s.Etot};
    }

    template<auto direction>
    PHARE_ALWAYS_INLINE auto
    hlld_intermediate_states_(auto const& uL, auto const& uR, auto const& fL, auto const& fR,
                              auto& hlld_speeds, bool const fallback, auto&& then) const
    {
        constexpr auto transverse = transverseDirections(direction);
        constexpr auto t0 = transverse[0], t1 = transverse[1];

        auto& [SL, SL_s, SM, SR_s, SR] = hlld_speeds;

        auto const Bn     = uL.B(direction); // should be the same on both sides
        double const sgn  = (Bn > 0.0) - (Bn < 0.0);
        auto const invFan = 1.0 / (SR - SL);

        auto const Bhll = [&](auto const dir) PHARE_LAMBDA_ALWAYS_INLINE {
            return (SR * uR.B(dir) - SL * uL.B(dir) + fL.B(dir) - fR.B(dir)) * invFan;
        };
        // Fallback to HLLC as in idefix/PLUTO (Maybe Bn should also use HLL averaging?).
        // Both branches are computed and selected, so the face loop has no control flow and
        // vectorises.
        auto const Bn_s    = fallback ? Bhll(direction) : Bn;
        auto const Bt0_hll = Bhll(t0), Bt1_hll = Bhll(t1);
        SL_s = fallback ? SM : SL_s;
        SR_s = fallback ? SM : SR_s;

        auto const totalPressure = [](auto const& u) PHARE_LAMBDA_ALWAYS_INLINE {
            return u.P + 0.5 * (u.B.x * u.B.x + u.B.y * u.B.y + u.B.z * u.B.z);
        };
        auto const vnL = uL.V(direction), vnR = uR.V(direction);
        auto const PtL = totalPressure(uL), PtR = totalPressure(uR);
        auto const Pt_s = ((SR - vnR) * uR.rho * PtL - (SL - vnL) * uL.rho * PtR
                           + uL.rho * uR.rho * (SL - vnL) * (SR - vnR) * (vnR - vnL))
                          / (uR.rho * (SR - vnR) - uL.rho * (SL - vnL));

        auto const star
            = [&](auto const& u, double const S, double const Pt) PHARE_LAMBDA_ALWAYS_INLINE {
                  auto const vn = u.V(direction);
                  auto const m  = u.rho * (S - vn);
                  auto const bt = (m * (S - vn) - Bn * Bn) / (m * (S - SM) - Bn * Bn);
                  auto const etot
                      = eosPToEtot(gamma_, u.rho, u.V.x, u.V.y, u.V.z, u.B.x, u.B.y, u.B.z, u.P);

                  StarState s;
                  s.rho  = m / (S - SM);
                  s.Bt0  = fallback ? Bt0_hll : u.B(t0) * bt;
                  s.Bt1  = fallback ? Bt1_hll : u.B(t1) * bt;
                  s.vt0  = u.V(t0) - (s.Bt0 - u.B(t0)) * (Bn / m);
                  s.vt1  = u.V(t1) - (s.Bt1 - u.B(t1)) * (Bn / m);
                  s.Etot = ((S - vn) * etot - Pt * vn + Pt_s * SM
                            + Bn
                                  * (Bn * vn + u.B(t0) * u.V(t0) + u.B(t1) * u.V(t1)
                                     - (Bn * SM + s.vt0 * s.Bt0 + s.vt1 * s.Bt1)))
                           / (S - SM);
                  return s;
              };
        auto const L = star(uL, SL, PtL);
        auto const R = star(uR, SR, PtR);

        auto const sqrtL = std::sqrt(L.rho), sqrtR = std::sqrt(R.rho);
        auto const invSum = 1.0 / (sqrtL + sqrtR);
        // tangential velocity and field between the two Alfven waves, v and b: members of L and R
        using Member  = double StarState::*;
        auto const vt = [&](Member v, Member b) PHARE_LAMBDA_ALWAYS_INLINE {
            return (sqrtL * L.*v + sqrtR * R.*v + (R.*b - L.*b) * sgn) * invSum;
        };
        auto const Bt = [&](Member v, Member b) PHARE_LAMBDA_ALWAYS_INLINE {
            return (sqrtL * R.*b + sqrtR * L.*b + sqrtL * sqrtR * (R.*v - L.*v) * sgn) * invSum;
        };
        auto const vt0 = vt(&StarState::vt0, &StarState::Bt0);
        auto const vt1 = vt(&StarState::vt1, &StarState::Bt1);
        auto const Bt0 = Bt(&StarState::vt0, &StarState::Bt0);
        auto const Bt1 = Bt(&StarState::vt1, &StarState::Bt1);

        auto const energyJump = [&](StarState const& s) PHARE_LAMBDA_ALWAYS_INLINE {
            return SM * Bn + s.vt0 * s.Bt0 + s.vt1 * s.Bt1 - (SM * Bn + vt0 * Bt0 + vt1 * Bt1);
        };
        StarState const LL{L.rho, vt0, vt1, Bt0, Bt1, L.Etot - sqrtL * energyJump(L) * sgn};
        StarState const RR{R.rho, vt0, vt1, Bt0, Bt1, R.Etot + sqrtR * energyJump(R) * sgn};

        return then(conservative_<direction>(SM, Bn_s, L), conservative_<direction>(SM, Bn, LL),
                    conservative_<direction>(SM, Bn, RR), conservative_<direction>(SM, Bn_s, R));
    }

    PHARE_ALWAYS_INLINE auto hlld_(auto const& uL, auto const& uL_s, auto const& uL_ss,
                                   auto const& uR_ss, auto const& uR_s, auto const& uR,
                                   auto const& fL, auto const& fR, auto const& hlld_speeds) const
    {
        auto const [SL, SL_s, SM, SR_s, SR] = hlld_speeds;

        auto const hlld = [&](auto const ul, auto const ul_s, auto const ul_ss, auto const ur_ss,
                              auto const ur_s, auto const ur, auto const fl,
                              auto const fr) PHARE_LAMBDA_ALWAYS_INLINE {
            auto const fl_s  = fl + SL * ul_s - SL * ul;
            auto const fr_s  = fr + SR * ur_s - SR * ur;
            auto const fl_ss = fl + SL_s * ul_ss - (SL_s - SL) * ul_s - SL * ul;
            auto const fr_ss = fr + SR_s * ur_ss - (SR_s - SR) * ur_s - SR * ur;

            // innermost region first, one two-way select at a time: a single six-way select is
            // one branch join that GCC cannot if-convert
            auto const f_ss = SM >= 0 ? fl_ss : fr_ss; // L** or R**
            auto const f_sr = SR_s <= 0 ? fr_s : f_ss; // R*
            auto const f_sl = SL_s >= 0 ? fl_s : f_sr; // L*
            auto const f_r  = SR <= 0.0 ? fr : f_sl;   // R
            return SL >= 0.0 ? fl : f_r;               // L
        };

        return componentwise(hlld, uL, uL_s, uL_ss, uR_ss, uR_s, uR, fL, fR);
    }

    // in the hllc fallback used in idefix/pluto, they use hll averages for the magnetic field. we
    // do the same here for consistency.
    template<auto direction>
    PHARE_ALWAYS_INLINE void uct_coefs_(auto const& uL, auto const& uR, auto const& hlld_speeds,
                                        bool const fallback)
    {
        auto const SL   = fixed_fma(std::get<0>(hlld_speeds));
        auto const SL_s = fixed_fma(std::get<1>(hlld_speeds));
        auto const SM   = fixed_fma(std::get<2>(hlld_speeds));
        auto const SR_s = fixed_fma(std::get<3>(hlld_speeds));
        auto const SR   = fixed_fma(std::get<4>(hlld_speeds));

        // clipped speeds, as in hll.hpp
        auto const clippedL = min(0.0, SL);
        auto const clippedR = max(0.0, SR);

        // both branches are computed and selected, so the face loop has no control flow
        auto const inv = 1.0 / (clippedR - clippedL);

        auto const nuL = (SL_s + SL) / (abs(SL_s) + abs(SL));
        auto const nuR = (SR_s + SR) / (abs(SR_s) + abs(SR));

        auto const nu_s_ratio = (SR_s + SL_s) / (abs(SR_s) + abs(SL_s));
        auto const nu_s
            = fixed_fma(abs(SR_s - SL_s) > 1.0e-9 * abs(SR - SL) ? raw(nu_s_ratio) : 0.0);

        auto const xiL = ((uL.V(direction) - SM) * (SL - SM)) / (SL_s + SL - 2. * SM);
        auto const xiR = ((uR.V(direction) - SM) * (SR - SM)) / (SR_s + SR - 2. * SM);

        auto const hll_d = raw(-clippedR * clippedL * inv);

        uct_coefs.aL = fallback ? raw(clippedR * inv) : raw((1. + nu_s) * 0.5);
        uct_coefs.aR = fallback ? raw(-clippedL * inv) : raw((1. - nu_s) * 0.5);
        uct_coefs.dL
            = fallback ? hll_d : raw(0.5 * (nuL - nu_s) * xiL + 0.5 * (abs(SL_s) - nu_s * SL_s));
        uct_coefs.dR
            = fallback ? hll_d : raw(0.5 * (nuR - nu_s) * xiR + 0.5 * (abs(SR_s) - nu_s * SR_s));

        // using HLL averages here following PLUTO and Idefix implementation
        vt = hll_average(uL.V, uR.V, raw(clippedL), raw(clippedR));
    }
};
} // namespace PHARE::core

#endif
