// Signal speeds of the Riemann solvers with the upwind whistler fan (fourth-order Hall): the
// magnetic subsystem's speed is bounded by both the fast and the grid-scale whistler waves,
// |v| + max(c_f, c_w), with the whistler phase speed evaluated at the actual density and, like
// the fast speed, along the face normal: eta_H = |B_n| / rho.

#include "core/numerics/godunov_fluxes/godunov_utils.hpp"
#include "core/numerics/riemann_solvers/hll.hpp"
#include "core/numerics/riemann_solvers/mhd_speeds.hpp"
#include "core/numerics/riemann_solvers/rusanov.hpp"

#include "gtest/gtest.h"

#include <cmath>
#include <numbers>

using namespace PHARE::core;

namespace
{
double constexpr gamma_ = 5. / 3.;

PerIndex<double> state(double rho, double vx, double bx, double by, double P)
{
    return PerIndex<double>{rho, {vx, 0., 0.}, {bx, by, 0.}, P};
}

PerIndex<double> zeroFlux()
{
    return PerIndex<double>{0., {0., 0., 0.}, {0., 0., 0.}, 0.};
}

// a jump across an x face, at a mesh size where the whistler outruns the fast wave
double constexpr jumpInvMesh = 50.;
PerIndex<double> jumpLeft()
{
    return state(4., 0.1, 1., 0.3, 1e-3);
}
PerIndex<double> jumpRight()
{
    return state(3., -0.2, 1., -0.2, 2e-3);
}

struct SideSpeeds
{
    double v, cf, cw;
};

SideSpeeds sideSpeeds(PerIndex<double> const& u)
{
    double const BdotB = u.B.x * u.B.x + u.B.y * u.B.y + u.B.z * u.B.z;
    return {u.V.x, compute_fast_magnetosonic_(gamma_, u.rho, u.B.x, BdotB, u.P),
            compute_whistler_phase_speed_(jumpInvMesh, u.rho, u.B.x, BdotB)};
}

} // namespace


TEST(WhistlerPhaseSpeed, isTheHallDispersionRelationAtTheActualDensity)
{
    double const B = 1.3;
    for (double const rho : {0.25, 1., 4.})
        for (double const k : {0.1, 1., 10., 100.})
        {
            double const cA   = B / std::sqrt(rho);
            double const di   = 1. / std::sqrt(rho);
            double const half = 0.5 * k * di;
            EXPECT_NEAR(compute_whistler_phase_speed_(k, rho, B, B * B),
                        cA * (std::sqrt(1. + half * half) + half), 1e-12 * (1. + B * k / rho));
        }
}

// compute_whistler_, which the time-step estimates use, is the same speed along B at k = pi / dx
TEST(WhistlerPhaseSpeed, matchesTheTimeStepWhistlerSpeedAtTheShortestWave)
{
    for (double const rho : {0.25, 1., 4.})
        for (double const invMesh : {0.1, 1., 10.})
        {
            double const expected = compute_whistler_(invMesh, rho, 2.);
            EXPECT_NEAR(
                compute_whistler_phase_speed_(std::numbers::pi * invMesh, rho, std::sqrt(2.), 2.),
                expected, 1e-12 * expected);
        }
}

TEST(WhistlerPhaseSpeed, tendsToAlfvenAtLowKAndToEtaHKAtHighK)
{
    double const B = 2., rho = 4.;
    EXPECT_NEAR(compute_whistler_phase_speed_(1e-8, rho, B, B * B), B / std::sqrt(rho), 1e-7);
    double const k = 1e6;
    EXPECT_NEAR(compute_whistler_phase_speed_(k, rho, B, B * B) / (B * k / rho), 1., 1e-6);
}

// the dispersive term takes the field component along the wave vector: it vanishes with B_n,
// leaving c_A, and it scales as cos(theta) for a field at angle theta to the normal
TEST(WhistlerPhaseSpeed, isDirectionalLikeTheFastSpeed)
{
    double const B = 1.3, rho = 4., k = 50.;
    EXPECT_DOUBLE_EQ(compute_whistler_phase_speed_(k, rho, 0., B * B), B / std::sqrt(rho));

    double const theta = std::numbers::pi / 3.;
    double const half  = 0.5 * k * B * std::cos(theta) / rho;
    EXPECT_NEAR(compute_whistler_phase_speed_(k, rho, -B * std::cos(theta), B * B),
                half + std::sqrt(B * B / rho + half * half), 1e-12 * B * k / rho);
}


TEST(RusanovHall, magneticSpeedNeverDropsBelowTheFastSpeed)
{
    // high beta, weak field: c_f >> c_w at this mesh size
    double const rho = 1., P = 100., bx = 0.01, invMesh = 1.;
    auto uL = state(rho, 0., bx, 0., P), uR = state(rho, 0., bx, 0., P);
    double const cf = compute_fast_magnetosonic_(gamma_, rho, bx, bx * bx, P);
    double const cw = compute_whistler_phase_speed_(invMesh, rho, bx, bx * bx);
    ASSERT_GT(cf, cw);

    Rusanov rusanov{gamma_, /*upwindWhistler=*/true};
    rusanov.solve<Direction::X>(uL, uR, zeroFlux(), zeroFlux(), invMesh);
    EXPECT_NEAR(rusanov.uct_coefs[2], 0.5 * cf, 1e-12);
}

TEST(RusanovHall, magneticSpeedTakesTheWhistlerWhenItDominates)
{
    double const rho = 4., P = 1e-3, bx = 1., invMesh = 50.;
    auto uL = state(rho, 0., bx, 0., P), uR = state(rho, 0., bx, 0., P);
    double const cw = compute_whistler_phase_speed_(invMesh, rho, bx, bx * bx);
    ASSERT_GT(cw, compute_fast_magnetosonic_(gamma_, rho, bx, bx * bx, P));

    Rusanov rusanov{gamma_, /*upwindWhistler=*/true};
    rusanov.solve<Direction::X>(uL, uR, zeroFlux(), zeroFlux(), invMesh);
    EXPECT_NEAR(rusanov.uct_coefs[2], 0.5 * cw, 1e-12);
}

TEST(RusanovHall, magneticSpeedIsTheFastSpeedWithoutTheWhistlerFan)
{
    double const rho = 4., P = 1e-3, bx = 1., invMesh = 50.;
    auto uL = state(rho, 0., bx, 0., P), uR = state(rho, 0., bx, 0., P);

    Rusanov rusanov{gamma_, /*upwindWhistler=*/false};
    rusanov.solve<Direction::X>(uL, uR, zeroFlux(), zeroFlux(), invMesh);
    EXPECT_NEAR(rusanov.uct_coefs[2], 0.5 * compute_fast_magnetosonic_(gamma_, rho, bx, 1., P),
                1e-12);
}

// B_n = 0 (field in the face): the whistler does not propagate across the face, c_w = c_A <= c_f,
// and the fan does not widen the magnetic speed, whatever the mesh size
TEST(RusanovHall, noWideningWithoutNormalField)
{
    double const rho = 4., P = 1e-3, by = 1., invMesh = 50.;
    auto uL = state(rho, 0., 0., by, P), uR = state(rho, 0., 0., by, P);
    double const cf = compute_fast_magnetosonic_(gamma_, rho, 0., by * by, P);
    ASSERT_GT(compute_whistler_phase_speed_(invMesh, rho, by, by * by), cf); // |B| fan would widen

    Rusanov rusanov{gamma_, /*upwindWhistler=*/true};
    rusanov.solve<Direction::X>(uL, uR, zeroFlux(), zeroFlux(), invMesh);
    EXPECT_NEAR(rusanov.uct_coefs[2], 0.5 * cf, 1e-12);
}


// with zero physical fluxes, the flux is the dissipation of the jump: rho and rhoV take the fast
// speed, B and Etot the widened magnetic speed
TEST(RusanovHall, onlyTheMagneticFluxesTakeTheWidenedSpeed)
{
    auto uL = jumpLeft(), uR = jumpRight();
    auto const L = sideSpeeds(uL), R = sideSpeeds(uR);
    double const S = std::max(std::abs(L.v) + L.cf, std::abs(R.v) + R.cf);
    double const Sb
        = std::max(std::abs(L.v) + std::max(L.cf, L.cw), std::abs(R.v) + std::max(R.cf, R.cw));
    ASSERT_GT(Sb, 2. * S);

    Rusanov rusanov{gamma_, /*upwindWhistler=*/true};
    auto const F = rusanov.solve<Direction::X>(uL, uR, zeroFlux(), zeroFlux(), jumpInvMesh);

    // uL and uR now hold the conservative states
    auto dissipation
        = [](double const speed, double const l, double const r) { return -0.5 * speed * (r - l); };
    double constexpr tol = 1e-12;
    EXPECT_NEAR(F.rho, dissipation(S, uL.rho, uR.rho), tol);
    EXPECT_NEAR(F.rhoV().x, dissipation(S, uL.rhoV().x, uR.rhoV().x), tol);
    EXPECT_NEAR(F.B.y, dissipation(Sb, uL.B.y, uR.B.y), tol);
    EXPECT_NEAR(F.Etot(), dissipation(Sb, uL.Etot(), uR.Etot()), tol);
}

TEST(HLLHall, onlyTheMagneticFluxesTakeTheWidenedSpeeds)
{
    auto uL = jumpLeft(), uR = jumpRight();
    auto const L = sideSpeeds(uL), R = sideSpeeds(uR);
    double const SL  = std::min(L.v - L.cf, R.v - R.cf);
    double const SR  = std::max(L.v + L.cf, R.v + R.cf);
    double const SLb = std::min(L.v - std::max(L.cf, L.cw), R.v - std::max(R.cf, R.cw));
    double const SRb = std::max(L.v + std::max(L.cf, L.cw), R.v + std::max(R.cf, R.cw));
    ASSERT_LT(SL, 0.);
    ASSERT_GT(SR, 0.);
    ASSERT_GT(SRb - SLb, 2. * (SR - SL));

    HLL hll{gamma_, /*upwindWhistler=*/true};
    auto const F = hll.solve<Direction::X>(uL, uR, zeroFlux(), zeroFlux(), jumpInvMesh);

    // uL and uR now hold the conservative states
    auto dissipation = [](double const sl, double const sr, double const l, double const r) {
        return sl * sr * (r - l) / (sr - sl);
    };
    double constexpr tol = 1e-12;
    EXPECT_NEAR(F.rho, dissipation(SL, SR, uL.rho, uR.rho), tol);
    EXPECT_NEAR(F.rhoV().x, dissipation(SL, SR, uL.rhoV().x, uR.rhoV().x), tol);
    EXPECT_NEAR(F.B.y, dissipation(SLb, SRb, uL.B.y, uR.B.y), tol);
    EXPECT_NEAR(F.Etot(), dissipation(SLb, SRb, uL.Etot(), uR.Etot()), tol);
}


TEST(HLLHall, staysFiniteWithoutMagneticFieldOrFlow)
{
    // B = 0 gives c_w = 0: the magnetic fan must still be bounded by the sound speed
    double const rho = 1., P = 1., invMesh = 10.;
    auto uL = state(rho, 0., 0., 0., P), uR = state(rho, 0., 0., 0., P);

    HLL hll{gamma_, /*upwindWhistler=*/true};
    auto const F = hll.solve<Direction::X>(uL, uR, zeroFlux(), zeroFlux(), invMesh);

    for (auto const c : hll.uct_coefs)
        EXPECT_TRUE(std::isfinite(c));
    auto const [a, b, c, d, e, f, g, h] = F.as_tuple();
    for (auto const v : {a, b, c, d, e, f, g, h})
        EXPECT_TRUE(std::isfinite(v));

    double const cs = std::sqrt(gamma_ * P / rho);
    EXPECT_NEAR(hll.uct_coefs[2], 0.5 * cs, 1e-12); // -SR SL / (SR - SL) with SR = -SL = c_s
}

TEST(HLLHall, noWideningWithoutNormalField)
{
    double const rho = 4., P = 1e-3, by = 1., invMesh = 50.;
    auto uL = state(rho, 0., 0., by, P), uR = state(rho, 0., 0., by, P);
    double const cf = compute_fast_magnetosonic_(gamma_, rho, 0., by * by, P);

    HLL hll{gamma_, /*upwindWhistler=*/true};
    hll.solve<Direction::X>(uL, uR, zeroFlux(), zeroFlux(), invMesh);
    EXPECT_NEAR(hll.uct_coefs[2], 0.5 * cf, 1e-12); // -SR SL / (SR - SL) with SR = -SL = c_f
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
