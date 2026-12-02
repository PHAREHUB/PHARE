#include "core/numerics/riemann_solvers/mhd_speeds.hpp"

#include "gtest/gtest.h"

#include <cmath>
#include <numbers>

using namespace PHARE::core;

TEST(WhistlerSpeed, MatchesDispersionRelation)
{
    for (double rho : {0.01, 0.25, 1.0, 4.0})
        for (double dx : {1e-3, 0.05, 0.375, 10.0, 104.0})
        {
            double const B2 = 0.49, vA = std::sqrt(B2 / rho);
            double const x = std::numbers::pi / (2.0 * dx * std::sqrt(rho));
            EXPECT_NEAR(compute_whistler_(1.0 / dx, rho, B2), vA * (std::sqrt(1 + x * x) + x),
                        1e-14 * vA * (1 + 2 * x));
        }
}

TEST(WhistlerSpeed, HallDominatedLimit)
{
    double const dx = 1e-4, rho = 1.0, B2 = 1.0;
    EXPECT_NEAR(compute_whistler_(1.0 / dx, rho, B2) / (std::numbers::pi / dx), 1.0, 1e-3);
}

TEST(WhistlerSpeed, CoarseLimitIsAlfven)
{
    double const dx = 1e4, rho = 1.0, B2 = 1.0;
    EXPECT_NEAR(compute_whistler_(1.0 / dx, rho, B2), 1.0, 1e-3);
}

TEST(FastMagnetosonicSpeed, FiniteWhenSoundSpeedEqualsAlfvenSpeedAlongTheField)
{
    double const gamma = 5.0 / 3.0;
    for (int i = 0; i < 40; ++i)
        for (int j = 0; j < 40; ++j)
        {
            double const rho = 0.05 + 0.1 * i, B = 0.1 + 0.05 * j, P = B * B / gamma;
            double const vA = std::sqrt(B * B / rho);
            auto const cf   = compute_fast_magnetosonic_(gamma, 0.0, rho, B, B * B, P);
            ASSERT_TRUE(std::isfinite(cf)) << "rho = " << rho << ", B = " << B;
            EXPECT_NEAR(cf, vA, 1e-6 * vA);
        }
}

// the pre-electron-temperature speed, inlined to check bitwise equality at te = 0
auto const old_fast_magnetosonic
    = [](double const gamma, double const rho, double const B, double const BdotB, double const P) {
          auto const Sound     = std::sqrt((gamma * P) / rho);
          auto const AlfvenDir = std::sqrt(B * B / rho); // directionnal alfven
          auto const Alfven    = std::sqrt(BdotB / rho);

          auto const c02    = Sound * Sound;
          auto const cA2    = Alfven * Alfven;
          auto const cAdir2 = AlfvenDir * AlfvenDir;

          return std::sqrt(
              (c02 + cA2) * 0.5
              + std::sqrt(std::max(0.0, (c02 + cA2) * (c02 + cA2) - 4.0 * c02 * cAdir2)) * 0.5);
      };

TEST(FastMagnetosonicSpeed, BitwiseEqualWithTheColdSpeedWhenTeIsZero)
{
    double const gamma = 5.0 / 3.0;
    for (int i = 0; i < 40; ++i)
        for (int j = 0; j < 40; ++j)
        {
            double const rho = 0.05 + 0.1 * i, B = 0.1 + 0.05 * j, P = 0.01 + 0.03 * i * j;
            EXPECT_EQ(compute_fast_magnetosonic_(gamma, 0.0, rho, B, B * B, P),
                      old_fast_magnetosonic(gamma, rho, B, B * B, P));
        }
}

// the same closed form as the cold one, but with c0^2 = (gamma P + te rho)/rho. The operations
// are mirrored exactly (including the sqrt-square round trip of the Alfven speeds) because the
// fast-mode discriminant cancels near c0 ~ cA and amplifies any input perturbation by hundreds
// of ulps.
TEST(FastMagnetosonicSpeed, SoundSpeedCarriesTheIsothermalElectronPressure)
{
    double const gamma = 5.0 / 3.0, te = 0.25;
    for (int i = 0; i < 40; ++i)
        for (int j = 0; j < 40; ++j)
        {
            double const rho = 0.05 + 0.1 * i, B = 0.1 + 0.05 * j, P = 0.01 + 0.03 * i * j;

            auto const c02 = (gamma * P + te * rho) / rho;
            auto const cA2 = std::sqrt(B * B / rho) * std::sqrt(B * B / rho);
            auto const cf  = std::sqrt(
                (c02 + cA2) * 0.5
                + std::sqrt(std::max(0.0, (c02 + cA2) * (c02 + cA2) - 4.0 * c02 * cA2)) * 0.5);

            EXPECT_EQ(compute_fast_magnetosonic_(gamma, te, rho, B, B * B, P), cf);
        }
}

int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
