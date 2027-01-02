// Fast speed and Riemann solvers. States are primitive: rho, V, B, P; fluxes are conservative.
// The reference values come from an independent implementation of the published solvers.

#include "mhd_kernels.hpp"

#include "gtest/gtest.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <random>
#include <utility>

namespace PHARE::core::mhd_kernels
{
void expectNear(Values8 const& actual, Values8 const& expected, double const tolerance)
{
    for (std::size_t i = 0; i < 8; ++i)
        EXPECT_NEAR(actual[i], expected[i], tolerance) << "component " << i;
}

// seen from a frame moving at -boost along x
Values8 boosted(Values8 u, double const boost)
{
    u[1] += boost;
    return u;
}

// seen with the opposite normal axis, which reverses the fluxes of all but the normal momentum
Values8 mirrored(Values8 u)
{
    u[1] = -u[1];
    u[4] = -u[4];
    return u;
}

template<typename Solver>
void expectMirrorSymmetry(Values8 const& L, Values8 const& R)
{
    auto const [flux, c] = solveRiemann<Solver>(L, R, 0);
    auto const actual    = solveRiemann<Solver>(mirrored(R), mirrored(L), 0);
    auto expected        = mirrored(flux);
    for (auto& component : expected)
        component = -component;
    expectNear(actual.flux, expected, 1e-12);

    std::array<double, 7> const swapped{c[1], c[0], c[3], c[2], -c[4], c[5], c[6]};
    for (std::size_t i = 0; i < 7; ++i)
        EXPECT_NEAR(actual.coefficients[i], swapped[i], 1e-12) << "coefficient " << i;
}

Values8 const referenceL{1., 0., 0.4, -0.3, 0.7, 1., 0.5, 1.};
Values8 const referenceR{0.4, -0.5, -0.2, 0.6, 0.7, -0.6, 0.9, 0.5};

struct RandomStates
{
    std::pair<Values8, Values8> operator()()
    {
        auto const side = [&]() {
            return Values8{positive(gen), any(gen), any(gen),     any(gen), 0.,
                           any(gen),      any(gen), positive(gen)};
        };
        auto L = side(), R = side();
        L[4] = R[4] = any(gen);
        return {L, R};
    }

    std::mt19937 gen{7};
    std::uniform_real_distribution<double> positive{0.5, 2.}, any{-1., 1.};
};


TEST(FastSpeed, isTheLargestRootOfTheMagnetosonicPolynomial)
{
    RandomStates random;
    for (int n = 0; n < 200; ++n)
    {
        auto const [u, other] = random();
        double const B2       = u[4] * u[4] + u[5] * u[5] + u[6] * u[6];
        double const a2 = gamma * u[7] / u[0], b2 = B2 / u[0], bn2 = u[4] * u[4] / u[0];
        double const c2 = std::pow(fastSpeed(u[0], u[4], B2, u[7]), 2);
        EXPECT_NEAR(c2 * c2 - (a2 + b2) * c2 + a2 * bn2, 0., 1e-13 * (1. + c2 * c2));
        EXPECT_GE(c2, 0.5 * (a2 + b2));
    }
}


// the stable time step is computed from it, and stops a run when it is not finite
TEST(FastSpeed, isNaNForANegativePressureOrDensity)
{
    for (double const B : {0., 0.5, 2.})
    {
        EXPECT_TRUE(std::isnan(fastSpeed(1., B, B * B + 1., -0.1)));
        EXPECT_TRUE(std::isnan(fastSpeed(-0.1, B, B * B + 1., 1.)));
    }
}


template<typename Solver>
struct RiemannTest : ::testing::Test
{
};

using Solvers = ::testing::Types<Rusanov, HLL, HLLD>;
TYPED_TEST_SUITE(RiemannTest, Solvers);

// Rusanov is central
template<typename Solver>
struct UpwindRiemannTest : ::testing::Test
{
};

using UpwindSolvers = ::testing::Types<HLL, HLLD>;
TYPED_TEST_SUITE(UpwindRiemannTest, UpwindSolvers);

// HLLD is left out: its averaged velocity is that of HLL
template<typename Solver>
struct RiemannCoefficientsTest : ::testing::Test
{
};

using SolversWithTheirOwnVelocity = ::testing::Types<Rusanov, HLL>;
TYPED_TEST_SUITE(RiemannCoefficientsTest, SolversWithTheirOwnVelocity);


TYPED_TEST(RiemannTest, sameStateOnBothSidesGivesItsFlux)
{
    RandomStates random;
    for (int n = 0; n < 100; ++n)
    {
        auto const u = random().first;
        for (std::size_t direction = 0; direction < 3; ++direction)
        {
            auto const [flux, c] = solveRiemann<TypeParam>(u, u, direction);
            expectNear(flux, idealFlux(u, direction), 1e-12);
            for (std::size_t i = 0; i < 3; ++i)
                EXPECT_NEAR(c[4 + i], u[1 + i], 1e-14);
        }
    }
}

TYPED_TEST(RiemannTest, isTheSameAlongEveryAxis)
{
    RandomStates random;
    for (int n = 0; n < 100; ++n)
    {
        auto [L, R]                   = random();
        auto [expected, coefficients] = solveRiemann<TypeParam>(L, R, 0);
        for (std::size_t direction : {1, 2})
        {
            L = rotated(L), R = rotated(R), expected = rotated(expected);
            std::rotate(&coefficients[4], &coefficients[6], &coefficients[6] + 1);
            auto const actual = solveRiemann<TypeParam>(L, R, direction);
            expectNear(actual.flux, expected, 1e-12);
            for (std::size_t i = 0; i < 7; ++i)
                EXPECT_NEAR(actual.coefficients[i], coefficients[i], 1e-12) << "coefficient " << i;
        }
    }
}

TYPED_TEST(RiemannTest, isMirrorSymmetric)
{
    RandomStates random;
    for (int n = 0; n < 100; ++n)
    {
        auto const [L, R] = random();
        expectMirrorSymmetry<TypeParam>(L, R);
    }
}

TYPED_TEST(UpwindRiemannTest, supersonicFlowTakesTheUpwindFlux)
{
    auto const expectUpwind = [](Values8 const& L, Values8 const& R, double const speed) {
        auto const l = boosted(L, speed), r = boosted(R, speed);
        auto const [flux, c] = solveRiemann<TypeParam>(l, r, 0);
        auto const& upwind   = speed > 0 ? l : r;
        expectNear(flux, idealFlux(upwind, 0), 1e-11);

        std::array<double, 7> const expected{speed > 0 ? 1. : 0., speed > 0 ? 0. : 1., 0.,       0.,
                                             upwind[1],           upwind[2],           upwind[3]};
        for (std::size_t i = 0; i < 7; ++i)
            EXPECT_NEAR(c[i], expected[i], 1e-13) << "coefficient " << i;
    };
    RandomStates random;
    for (int n = 0; n < 100; ++n)
    {
        auto const [L, R] = random();
        expectUpwind(L, R, 10.);
        expectUpwind(L, R, -10.);
    }
    // barely supersonic: the slowest wave moves at 0.5
    expectUpwind(referenceL, referenceR, 3.35);
    expectUpwind(referenceL, referenceR, -2.35);
}

// aL FL + aR FR - (dR BR - dL BL), with FL = BL vnL - Bn vt and vt the averaged velocity, is the
// flux of a transverse B
TYPED_TEST(RiemannCoefficientsTest, rebuildTheFluxOfB)
{
    RandomStates random;
    for (int n = 0; n < 100; ++n)
    {
        auto const [L, R]    = random();
        auto const [flux, c] = solveRiemann<TypeParam>(L, R, 0);
        for (std::size_t t : {1, 2})
        {
            double const FL = L[4 + t] * L[1] - L[4] * c[4 + t];
            double const FR = R[4 + t] * R[1] - R[4] * c[4 + t];
            EXPECT_NEAR(c[0] * FL + c[1] * FR - (c[3] * R[4 + t] - c[2] * L[4 + t]), flux[4 + t],
                        1e-13);
        }
    }
}


TEST(RusanovAndHLL, referenceFlux)
{
    auto const L = boosted(referenceL, 0.33), R = boosted(referenceR, 0.33);
    expectNear(solveRiemann<Rusanov>(L, R, 0).flux,
               {0.886265936678761, 1.67122307133024, 0.537012749343009, -1.23963934301088, 0.,
                2.16004249781003, -0.602510624452507, 1.9810993143405},
               1e-13);
    expectNear(solveRiemann<HLL>(L, R, 0).flux,
               {0.817161980011301, 1.61186649242913, 0.529524029611134, -1.19844637174442, 0.,
                2.02114586474324, -0.600373588187236, 1.76717703046312},
               1e-13);
}

// The same Riemann problem seen from moving frames: the face falls in turn in each of the six
// regions of the fan. aL, aR, dL and dR are those of Mignone & Del Zanna (2021), Eqs. 39-46.
TEST(HLLD, referenceInEveryRegionOfTheFan)
{
    struct Reference
    {
        double boost;
        Values8 flux;
        std::array<double, 4> coefficients;
    };
    std::array<Reference, 6> const references{{
        {3.35, {3.35, 12.6025, 0.64, -1.355, 0., 3.07, 1.885, 34.9539375}, {1., 0., 0., 0.}},
        {1.77,
         {1.7769986473153, 4.50535858573379, 0.0126179026310803, -0.882190372342109, 0.,
          1.4974456664011, 1.09872283320055, 11.2368121043179},
         {1., 0., 0.00744566640109534, 0.}},
        {0.33,
         {0.346351366847927, 1.44773456533874, -0.119823564748928, -0.701022191821384, 0.,
          0.506210472257653, 0.133643462551617, 1.35800804663722},
         {0.789383350718604, 0.210616649281396, 0.290983079731908, 0.20798165977286}},
        {-0.51,
         {-0.252288765160823, 1.45096183584145, 0.386924223335699, -0.94555950144731, 0.,
          0.714245160643095, -0.877359619774109, -2.63588801706753},
         {0.289146953782219, 0.710853046217781, 0.349469007024199, 0.104843124380641}},
        {-1.42,
         {-0.71950501983198, 2.3352941801849, 0.602856741080263, -1.12013661756999, 0.,
          1.19021770129733, -1.995326551946, -7.3077751614599},
         {0., 1., 0., -0.169637164504449}},
        {-2.35, {-1.14, 4.089, 0.648, -1.314, 0., 1.85, -2.985, -13.641825}, {0., 1., 0., 0.}},
    }};

    for (auto const& [boost, flux, coefficients] : references)
    {
        SCOPED_TRACE(boost);
        auto const L = boosted(referenceL, boost), R = boosted(referenceR, boost);
        auto const actual = solveRiemann<HLLD>(L, R, 0), hll = solveRiemann<HLL>(L, R, 0);
        expectNear(actual.flux, flux, 1e-12);
        for (std::size_t i = 0; i < 4; ++i)
            EXPECT_NEAR(actual.coefficients[i], coefficients[i], 1e-12) << "coefficient " << i;
        for (std::size_t i = 4; i < 7; ++i)
            EXPECT_NEAR(actual.coefficients[i], hll.coefficients[i], 1e-13);
    }
}

// contact, rotational and tangential discontinuities: the flux is that of the side where the face
// is, there is no diffusion
TEST(HLLD, isExactOnIsolatedDiscontinuities)
{
    auto const expectUpwind = [](Values8 const& L, Values8 const& R, double const waveSpeed) {
        for (double const frame : {-0.3, -1e-3, 1e-3, 0.3})
        {
            auto const l = boosted(L, frame - waveSpeed), r = boosted(R, frame - waveSpeed);
            auto const upwind = frame > 0 ? l : r;
            expectNear(solveRiemann<HLLD>(l, r, 0).flux, idealFlux(upwind, 0), 1e-12);
        }
    };

    double const rho = 1.5;
    Values8 const L{rho, 0.2, 0.4, -0.3, 0.7, 0.8, 0.5, 1.};

    auto contact = L;
    contact[0]   = 0.3;
    expectUpwind(L, contact, L[1]);

    // Bt turns by one radian in a wave moving at -+ Bn / sqrt(rho), where dv = +- dB / sqrt(rho)
    for (double const Bn : {-0.7, 0.7})
        for (double const side : {-1., 1.})
        {
            auto left = L, right = L;
            left[4] = right[4] = Bn;
            right[5]           = 0.8 * std::cos(1.) - 0.5 * std::sin(1.);
            right[6]           = 0.8 * std::sin(1.) + 0.5 * std::cos(1.);
            for (std::size_t t : {1, 2})
                right[1 + t]
                    -= side * std::copysign(1., Bn) * (right[4 + t] - left[4 + t]) / std::sqrt(rho);
            expectUpwind(left, right, L[1] + side * std::abs(Bn) / std::sqrt(rho));
        }

    // Bn = 0: any jump of density, vt and Bt at the same total pressure
    Values8 const tangentialL{1., 0.2, 0.4, -0.3, 0., 0.8, 0.5, 1.};
    Values8 const tangentialR{0.5, 0.2, -0.7, 0.9, 0., -0.3, 0.2, 1. + 0.5 * (0.89 - 0.13)};
    expectUpwind(tangentialL, tangentialR, L[1]);
    for (double const boost : {-0.2, 0.3}) // the contact is still, or not
    {
        auto const coefficients
            = solveRiemann<HLLD>(boosted(tangentialL, boost), boosted(tangentialR, boost), 0)
                  .coefficients;
        EXPECT_DOUBLE_EQ(coefficients[0], 0.5);
        EXPECT_DOUBLE_EQ(coefficients[1], 0.5);
    }
}

// The right Alfven wave would overtake the outer wave: single star states whose transverse B is the
// HLL average, and which obey the Rankine-Hugoniot relations of the outer waves
TEST(HLLD, fallsBackToSingleStatesWhenAnAlfvenWaveReachesTheOuterWave)
{
    Values8 const L{1., 0.2, 0.4, -0.3, 3., 0.02, 0.01, 0.6};
    Values8 const R{0.5, -0.1, -0.2, 0.6, 3., -0.01, 0.03, 0.4};
    std::array<std::pair<double, Values8>, 2> const references{{
        {-0.3,
         {-0.0876039795619151, -3.58757423009425, 0.612425770933668, -1.0299385099714, 0.,
          -0.150791658270342, -0.626342014273355, -0.464633388811767}},
        {0.3,
         {0.440832998960806, -3.41054420371212, 0.729658613397709, -1.05220766065105, 0.,
          -0.274639100437955, -0.423222373147905, 1.36771891714705}},
    }};
    for (auto const& [boost, flux] : references)
    {
        auto const l = boosted(L, boost), r = boosted(R, boost);
        auto const hlld = solveRiemann<HLLD>(l, r, 0), hll = solveRiemann<HLL>(l, r, 0);
        expectNear(hlld.flux, flux, 1e-12);
        for (std::size_t i = 0; i < 7; ++i)
            EXPECT_NEAR(hlld.coefficients[i], hll.coefficients[i], 1e-13);
        expectMirrorSymmetry<HLLD>(l, r);
    }
}

// It does when the distance of the Alfven wave to the outer wave is less than 1e-4 of that of the
// contact. For the left states below this ratio is Bt^2 / 16.3.
TEST(HLLD, fallbackThreshold)
{
    double const boost = -1.;
    for (auto const& [Bt, fallsBack] : {std::pair{0.02, true}, std::pair{0.05, false}})
    {
        Values8 const L{1., boost, 0.4, -0.3, 3., Bt, 0., 0.6};
        Values8 const R{2., boost, -0.2, 0.6, 3., 0.5, 0., 0.6 + 0.5 * (Bt * Bt - 0.25)};
        for (auto const& [l, r] : {std::pair{L, R}, std::pair{mirrored(R), mirrored(L)}})
        {
            auto const hlld = solveRiemann<HLLD>(l, r, 0), hll = solveRiemann<HLL>(l, r, 0);
            double const fluxDifference = std::abs(hlld.flux[5] - hll.flux[5]);
            double const coefDifference = std::abs(hlld.coefficients[2] - hll.coefficients[2]);
            if (fallsBack)
            {
                EXPECT_LT(fluxDifference, 1e-12);
                EXPECT_LT(coefDifference, 1e-12);
            }
            else
            {
                EXPECT_GT(fluxDifference, 0.1);
                EXPECT_GT(coefDifference, 0.1);
            }
        }
    }
}

} // namespace PHARE::core::mhd_kernels
