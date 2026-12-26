#include "core/numerics/primite_conservative_converter/to_conservative_converter.hpp"
#include "core/numerics/primite_conservative_converter/to_primitive_converter.hpp"
#include "core/numerics/MHD_equations/MHD_equations.hpp"
#include "core/numerics/riemann_solvers/hlld.hpp"

#include "gtest/gtest.h"

#include <array>
#include <cmath>
#include <vector>

using namespace PHARE::core;

// the pre-electron-temperature expressions, inlined to check bitwise equality at te = 0
auto const old_eosPToEtot
    = [](double const gamma, double const rho, double const vx, double const vy, double const vz,
         double const bx, double const by, double const bz, double const p) {
          auto const v2 = vx * vx + vy * vy + vz * vz;
          auto const b2 = bx * bx + by * by + bz * bz;
          return p / (gamma - 1.0) + 0.5 * rho * v2 + 0.5 * b2;
      };

auto const old_eosEtotToP
    = [](double const gamma, double const rho, double const vx, double const vy, double const vz,
         double const bx, double const by, double const bz, double const etot) {
          auto const v2 = vx * vx + vy * vy + vz * vz;
          auto const b2 = bx * bx + by * by + bz * bz;
          return (gamma - 1.0) * (etot - 0.5 * rho * v2 - 0.5 * b2);
      };

// a set of primitive states: sub/supersonic speeds, various B and P
auto const states = []() {
    std::vector<std::array<double, 8>> s; // {rho, vx, vy, vz, bx, by, bz, P}
    for (double rho : {0.05, 1.0, 12.0})
        for (double v : {0.0, 0.3, 3.0})
            for (double B : {0.0, 0.7, 2.5})
                for (double P : {0.02, 1.0, 4.0})
                    s.push_back({rho, v, -0.5 * v, 0.0, B, 0.4 * B, -0.2 * B, P});
    return s;
}();

TEST(Eos, BitwiseEqualWithTheColdExpressionsWhenTeIsZero)
{
    for (double gamma : {5.0 / 3.0, 1.4, 2.0})
    {
        for (auto const& s : states)
        {
            auto const [rho, vx, vy, vz, bx, by, bz, P] = s;

            EXPECT_EQ(eosPToEtot(gamma, 0.0, rho, vx, vy, vz, bx, by, bz, P),
                      old_eosPToEtot(gamma, rho, vx, vy, vz, bx, by, bz, P));

            auto const etot = old_eosPToEtot(gamma, rho, vx, vy, vz, bx, by, bz, P);
            EXPECT_EQ(eosEtotToP(gamma, 0.0, rho, vx, vy, vz, bx, by, bz, etot),
                      old_eosEtotToP(gamma, rho, vx, vy, vz, bx, by, bz, etot));
        }
    }
}

TEST(Eos, PToEtotCarriesTheIsothermalElectronTerm)
{
    double const gamma = 5.0 / 3.0, te = 0.25;
    for (auto const& s : states)
    {
        auto const [rho, vx, vy, vz, bx, by, bz, P] = s;
        auto const v2                               = vx * vx + vy * vy + vz * vz;
        auto const b2                               = bx * bx + by * by + bz * bz;

        auto const expected
            = P / (gamma - 1.0) + 0.5 * rho * v2 + 0.5 * b2 + te * rho * std::log(rho);
        EXPECT_DOUBLE_EQ(eosPToEtot(gamma, te, rho, vx, vy, vz, bx, by, bz, P), expected);
    }
}

TEST(Eos, RoundTripWithTe)
{
    double const gamma = 5.0 / 3.0, te = 0.25;
    for (auto const& s : states)
    {
        auto const [rho, vx, vy, vz, bx, by, bz, P] = s;

        auto const etot = eosPToEtot(gamma, te, rho, vx, vy, vz, bx, by, bz, P);
        auto const P2   = eosEtotToP(gamma, te, rho, vx, vy, vz, bx, by, bz, etot);

        EXPECT_NEAR(P2, P, 1e-14 * std::max(1.0, P));
    }
}

TEST(Eos, EtotToPSubtractsTheIsothermalElectronTerm)
{
    double const gamma = 5.0 / 3.0, te = 0.25;
    for (auto const& s : states)
    {
        auto const [rho, vx, vy, vz, bx, by, bz, P] = s;

        auto const etot  = eosPToEtot(gamma, te, rho, vx, vy, vz, bx, by, bz, P);
        auto const coldP = eosEtotToP(gamma, 0.0, rho, vx, vy, vz, bx, by, bz, etot);
        auto const hotP  = eosEtotToP(gamma, te, rho, vx, vy, vz, bx, by, bz, etot);

        EXPECT_DOUBLE_EQ(coldP - (gamma - 1.0) * te * rho * std::log(rho), hotP);
    }
}

// a density jump at rest, ions and electrons in balance, across a uniform normal B: a contact,
// which HLLD resolves exactly. The electron pressure must be in the speed of the contact too
TEST(Riemann, HLLDKeepsAContactAtRestWithWarmElectrons)
{
    using State        = PerIndex<double>;
    double const gamma = 5.0 / 3.0, te = 0.2, Ptot = 1.0;
    auto const side = [&](double const rho) {
        return State{rho, {0., 0., 0.}, {0.5, 0., 0.}, Ptot - te * rho};
    };
    auto uL = side(1.), uR = side(3.);
    MHDEquations const equations{gamma, te};
    auto const fL = equations.compute<Direction::X>(uL);
    auto const fR = equations.compute<Direction::X>(uR);

    HLLD hlld{gamma, te};
    auto const f = hlld.solve<Direction::X>(uL, uR, fL, fR);
    EXPECT_NEAR(f.rho, 0., 1e-15);
    EXPECT_NEAR(f.P, 0., 1e-15); // the energy flux
    EXPECT_NEAR(f.V.x, Ptot + 0.5 * 0.25 - 0.25, 1e-14);
}

int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
