// relaxation of homogeneous plasmas under collisions only, against the NRL formulary rates,
// in PHARE units (nu0 = Coulomb logarithm times e^4 n0 / (4 pi eps0^2 mp^2 VA^3 Omega_p))

#include "core/numerics/collisions/collisions.hpp"

#include "test_collisions_fixtures.hpp"

#include "gtest/gtest.h"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <numeric>
#include <random>
#include <tuple>
#include <vector>

using namespace PHARE::core;

namespace
{
auto constexpr nbrCells = 20;
auto constexpr seed     = std::uint64_t{2026};


// particles moved at random among the cells, as many per cell as before: fresh partners, as when
// particles cross many cells per collision time in a run. Velocities and weights go together, so
// the total momentum and energy are kept.
void mixCells(TestIons& ions, std::mt19937_64& rng)
{
    for (auto& pop : ions)
    {
        auto& particles = pop.domainParticles();
        std::vector<std::pair<std::array<double, 3>, double>> states;
        for (auto const& particle : particles)
            states.emplace_back(particle.v, particle.weight);
        std::shuffle(states.begin(), states.end(), rng);
        std::size_t i = 0;
        for (auto& particle : particles)
            std::tie(particle.v, particle.weight) = states[i++];
    }
}

// collides every cell of the populations, which all span the same cells
void advance(Collisions<TestIons>& collide, TestIons& ions, int const steps, int& step,
             double const dt, std::mt19937_64* mixRng = nullptr)
{
    auto const box = ions.populations[0].domainParticles().box();
    for (auto const end = step + steps; step < end; ++step)
    {
        collide(ions, box, collisions::combine(seed, static_cast<std::uint64_t>(step)), dt);
        if (mixRng)
            mixCells(ions, *mixRng);
    }
}


// NRL: dT_perp/dt = -1/2 dT_par/dt = -nu_T (T_perp - T_par)
struct Isotropization
{
    double nu0, density, mass;

    std::array<double, 2> operator()(std::array<double, 2> const& T) const // {T_par, T_perp}
    {
        auto const A = T[1] / T[0] - 1.;
        auto const F = [&]() {
            if (std::abs(A) < 1e-6)
                return 4. / 15.;
            auto const r = std::sqrt(std::abs(A));
            auto const g = A > 0 ? std::atan(r) / r : std::atanh(r) / r;
            return (-3. + (A + 3.) * g) / (A * A);
        }();
        auto const nuT
            = nu0 * density
              / (2. * std::sqrt(std::numbers::pi) * std::sqrt(mass) * std::pow(T[0], 1.5)) * F;
        auto const dTperp = -nuT * (T[1] - T[0]);
        return {-2. * dTperp, dTperp};
    }
};


// {T_par, T_perp} in the frame of each cell. Collisions keep the momentum of a cell, so the
// spread of the cell mean velocities, about T / ppc and as anisotropic as T, never relaxes in a
// plasma that does not move between cells: the anisotropy that relaxes is this one. It is
// smaller than the temperature by the factor 1 - sum w^2 / (sum w)^2 of a finite sample, which
// cancels in the relaxed fraction, while the NRL rate uses the temperature itself
std::array<double, 2> cellFrameTemperatures(TestPopulation const& pop, int const nCells)
{
    std::vector<std::array<double, 4>> cell(nCells); // weight, momentum
    for (auto const& p : pop.domainParticles())
    {
        auto& c = cell[p.iCell[0]];
        c[0] += p.weight;
        for (std::size_t i = 0; i < 3; ++i)
            c[i + 1] += p.weight * p.v[i];
    }
    double w = 0;
    std::array<double, 3> sq{};
    for (auto const& p : pop.domainParticles())
    {
        auto const& c = cell[p.iCell[0]];
        w += p.weight;
        for (std::size_t i = 0; i < 3; ++i)
            sq[i] += p.weight * std::pow(p.v[i] - c[i + 1] / c[0], 2);
    }
    return {pop.mass() * sq[0] / w, pop.mass() * 0.5 * (sq[1] + sq[2]) / w};
}


// ln of the relaxed fraction of the anisotropy, simulated over reference, at an early time
// (NRL assumes bi-maxwellians, true only at first). Binary collisions converge to the NRL rate
// as dt -> 0, unequal weights roughly doubling the dt error (Wang et al. 2008 for the first).
double isotropizationRatio(double const dt, Weights const weights, std::uint64_t const rngSeed,
                           std::size_t const ppc = 2000, int const nCells = nbrCells,
                           bool const exact = false, bool const mix = false)
{
    auto const nu0 = 0.1, mass = 1.;
    std::mt19937_64 rng{rngSeed};
    TestIons ions;
    ions.populations.emplace_back(mass, 1., nCells);
    ions.populations[0].load(ppc, 1., {0., 0., 0.}, {0.2, 0.3, 0.3}, rng, weights);
    Collisions<TestIons> collide{{nu0, 1, ScatteringLaw::nanbu, exact, seed}};

    auto const m0 = Moments{ions.populations[0], static_cast<std::size_t>(nCells)};
    std::array<double, 2> T{m0.parallel(), m0.perpendicular()};
    auto const dT0      = T[1] - T[0];
    auto const cellsT0  = cellFrameTemperatures(ions.populations[0], nCells);
    auto const cellsDT0 = cellsT0[1] - cellsT0[0];
    auto const rate     = Isotropization{nu0, m0.density, mass};

    // about a quarter of the anisotropy relaxes
    auto const initialRate = -3. * rate(T)[1] / dT0;
    auto const steps       = static_cast<int>(0.3 / initialRate / dt);
    int step               = 0;
    advance(collide, ions, steps, step, dt, mix ? &rng : nullptr);
    for (int i = 0; i < 10 * steps; ++i)
        T = rk4(T, dt / 10., rate);

    auto const cellsT = cellFrameTemperatures(ions.populations[0], nCells);
    return std::log((cellsT[1] - cellsT[0]) / cellsDT0) / std::log((T[1] - T[0]) / dT0);
}


// the ratio fluctuates by about 0.04 (0.05 with random weights) from one initial sampling to
// another
double meanIsotropizationRatio(double const dt, bool const randomWeights,
                               std::uint64_t const samplings = 4)
{
    double sum = 0;
    for (std::uint64_t rngSeed = 1; rngSeed <= samplings; ++rngSeed)
        sum += isotropizationRatio(dt, randomWeights ? Weights::twoDecades : Weights::equal,
                                   rngSeed);
    return sum / samplings;
}


// NRL: dT_a/dt = nu_ab (T_b - T_a), nu_ab = 2/3 sqrt(2/pi) nu0 Za^2 Zb^2 n_b sqrt(ma mb)
//                                           / (ma Tb + mb Ta)^(3/2)
double equilibrationRate(double const nu0, double const za, double const zb, double const nb,
                         double const ma, double const mb, double const Ta, double const Tb)
{
    return 2. / 3. * std::sqrt(2. / std::numbers::pi) * nu0 * za * za * zb * zb * nb
           * std::sqrt(ma * mb) / std::pow(ma * Tb + mb * Ta, 1.5);
}

} // namespace



TEST(CollisionRelaxation, temperatureAnisotropyRelaxesAtTheNRLRate)
{
    EXPECT_NEAR(meanIsotropizationRatio(0.0025, false), 1., 0.1);
}

TEST(CollisionRelaxation, temperatureAnisotropyRelaxesAtTheNRLRateWithUnequalWeights)
{
    // weights over two decades double the dt error, measured 0.947 +- 0.019 here
    EXPECT_NEAR(meanIsotropizationRatio(0.0025, true), 1., 0.11);
}

TEST(CollisionRelaxation, unequalWeightsRateConvergesInDt)
{
    // the error, always a slower rate, was measured over 32 samplings at 0.43 sqrt(s_th) for
    // s_th 0.02 to 0.3: 0.28 at dt = 0.04 and 0.12 at dt = 0.01, a ratio of 2.4 for an exponent
    // of 0.6 in dt. The bounds take exponents 0.25 to 1, the ratio of the means of 16 samplings
    // fluctuating by about 0.3
    auto const coarse = 1. - meanIsotropizationRatio(0.04, true, 16);
    auto const fine   = 1. - meanIsotropizationRatio(0.01, true, 16);
    EXPECT_GT(fine, 0.);
    EXPECT_GT(coarse / fine, std::pow(4., 0.25));
    EXPECT_LT(coarse / fine, 4.);
}

TEST(CollisionRelaxation, rateAtFewParticlesPerCell)
{
    // the same 40000 particles in cells of 7, 33 and 129. Each particle sees the density of the
    // others times n_eff / (n_eff - 1) (movingParticlesFactor), so the rate does not depend on the
    // number of particles per cell once particles change cells: here they are moved at random
    // among the cells after every step. With equal weights, n - 1 alone would slow the rate by 1/7
    // at 7 per cell. With unequal weights the conservation fix slows it a little: the expected
    // ratios to 129 per cell were measured over 32 samplings (17 % slower at 7 per cell with
    // weights over two decades, not tested). The ratio of means of 8 samplings fluctuates by
    // about 0.02.
    auto const ratio = [](std::size_t const ppc, Weights const weights, bool const exact,
                          bool const mix, std::uint64_t const samplings = 8) {
        double sum = 0;
        for (std::uint64_t rngSeed = 1; rngSeed <= samplings; ++rngSeed)
            sum += isotropizationRatio(0.0025, weights, rngSeed, ppc, static_cast<int>(40000 / ppc),
                                       exact, mix);
        return sum / static_cast<double>(samplings);
    };
    struct Case
    {
        Weights weights;
        bool exact;
        double at7, at33; // ratio to 129 per cell, measured
        char const* name;
    };
    for (auto const& c : {Case{Weights::equal, false, 1.00, 1.00, "equal"},
                          Case{Weights::halves, true, 0.97, 0.985, "1 and 1/2, fix"},
                          Case{Weights::nineThreeOne, true, 0.955, 1.02, "9, 3 and 1, fix"}})
    {
        auto const many = ratio(129, c.weights, c.exact, true);
        EXPECT_NEAR(many, 1., 0.1) << c.name;
        EXPECT_NEAR(ratio(7, c.weights, c.exact, true) / many, c.at7, 0.08)
            << "7 per cell, " << c.name;
        EXPECT_NEAR(ratio(33, c.weights, c.exact, true) / many, c.at33, 0.08)
            << "33 per cell, " << c.name;
    }

    // weights over two decades, no fix: n_eff is about 3 at 7 per cell, and the factor taken from
    // the count n instead of n_eff gives 0.84 here (measured 0.95, 32 samplings; +- 0.025 with 16)
    auto const wide = ratio(129, Weights::twoDecades, false, true, 16);
    EXPECT_NEAR(ratio(7, Weights::twoDecades, false, true, 16) / wide, 0.95, 0.08);

    // cells that keep their particles (lambda_mfp < dx): the factor speeds the relaxation up,
    // measured 1.07 at 7 per cell and 1.00 at 33 (regression values, not theory)
    auto const closed = ratio(129, Weights::equal, false, false);
    EXPECT_NEAR(ratio(7, Weights::equal, false, false) / closed, 1.07, 0.08);
}


namespace
{
// Chandrasekhar's function, x = m_b v^2 / (2 T_b): the fraction of the background slower than v
double psi(double const x)
{
    return std::erf(std::sqrt(x)) - 2. * std::sqrt(x / std::numbers::pi) * std::exp(-x);
}

double psiPrime(double const x)
{
    return 2. * std::sqrt(x / std::numbers::pi) * std::exp(-x);
}

// NRL test particle rates of a proton at speed v in a maxwellian background (mass mb, charge zb,
// density nb, temperature Tb), in PHARE units: nu_0 = nu0 zb^2 nb / v^3, slowing down
// nu_s = (1 + 1/mb) psi(x) nu_0, transverse diffusion nu_perp = 2 ((1 - 1/(2x)) psi + psi') nu_0,
// parallel diffusion nu_par = psi / x nu_0. For a cold background (psi -> 1) the operator's own
// mean deflection, <du_par> = -s u and <du_perp^2> = 2 s u^2, gives these nu_s and nu_perp: s and
// the NRL nu_0 share the normalization
struct TestParticleRates
{
    double nu0, mb, zb, nb, Tb;

    double x(double const v) const { return mb * v * v / (2. * Tb); }
    double nu_0(double const v) const { return nu0 * zb * zb * nb / (v * v * v); }
    double slowing(double const v) const { return (1. + 1. / mb) * psi(x(v)) * nu_0(v); }
    double transverse(double const v) const
    {
        return 2. * ((1. - 0.5 / x(v)) * psi(x(v)) + psiPrime(x(v))) * nu_0(v);
    }
    double parallel(double const v) const { return psi(x(v)) / x(v) * nu_0(v); }

    // for a beam of mean speed v along x and transverse spread <v_perp^2> = y[1], to leading
    // order in the spread: the drag at the larger speed of particles off the axis, and the
    // drag and frame rotation acting on the spread already acquired
    std::array<double, 2> operator()(std::array<double, 2> const& y) const
    {
        auto const v = y[0], h = 1e-4 * v;
        auto const slowingPrime = (slowing(v + h) - slowing(v - h)) / (2. * h);
        return {-slowing(v) * v - 0.5 * slowingPrime * y[1],
                transverse(v) * v * v
                    - (2. * slowing(v) + 0.5 * transverse(v) - parallel(v)) * y[1]};
    }
};


// a cold proton beam at speed u along x through a maxwellian background a thousand times
// denser, the beam's macro-particles 500 times lighter than the background's: the beam's mean
// velocity and transverse spread, simulated over the NRL test particle values, when 3% of the
// beam velocity is lost (second order terms stay below 1-2%). Mean of 4 samplings.
// Returns {slowing down, transverse diffusion}.
std::array<double, 2> beamRatios(double const u, double const mb, double const zb, double const nb,
                                 double const Tb)
{
    auto constexpr nu0       = 0.1;
    auto constexpr nCells    = 40;
    auto constexpr samplings = 4;
    TestParticleRates const rates{nu0, mb, zb, nb, Tb};

    // s of a beam pair about 0.005
    auto const mab   = mb / (1. + mb);
    auto const dt    = 0.005 * mab * mab * u * u * u / (nu0 * zb * zb * nb);
    auto const steps = static_cast<int>(std::ceil(0.03 / (rates.slowing(u) * dt)));

    std::array<double, 2> sum{};
    for (std::uint64_t rngSeed = 1; rngSeed <= samplings; ++rngSeed)
    {
        std::mt19937_64 rng{rngSeed};
        TestIons ions;
        ions.populations.emplace_back(mb, zb, nCells);
        ions.populations.emplace_back(1., 1., nCells);
        auto const vthb = std::sqrt(Tb / mb);
        auto const cold = 0.01 * u;
        ions.populations[0].load(1000, nb, {0., 0., 0.}, {vthb, vthb, vthb}, rng, Weights::equal);
        ions.populations[1].load(500, 1e-3, {u, 0., 0.}, {cold, cold, cold}, rng, Weights::equal);
        Collisions<TestIons> collide{{nu0, 1, ScatteringLaw::nanbu, true, rngSeed}};

        auto const perpSq = [](Moments const& m) {
            return m.temperature[1] + m.temperature[2] + m.velocity[1] * m.velocity[1]
                   + m.velocity[2] * m.velocity[2];
        };
        auto const m0 = Moments{ions.populations[1], nCells};
        int step      = 0;
        advance(collide, ions, steps, step, dt);
        auto const m = Moments{ions.populations[1], nCells};

        std::array y{m0.velocity[0], perpSq(m0)};
        for (int i = 0; i < 10 * steps; ++i)
            y = rk4(y, dt / 10., rates);

        sum[0] += std::log(m.velocity[0] / m0.velocity[0]) / std::log(y[0] / m0.velocity[0]);
        sum[1] += (perpSq(m) - perpSq(m0)) / (y[1] - perpSq(m0));
    }
    return {sum[0] / samplings, sum[1] / samplings};
}
} // namespace


// Coulomb collisions are in the speed dependence: through psi, the rates change by a factor of
// 2 between 1.5 and 5 thermal speeds of the background, on top of the 1/v^3
TEST(CollisionRelaxation, aFastBeamSlowsDownAndSpreadsAtTheNRLRatesOnProtons)
{
    auto const Tb = 0.04, vthb = std::sqrt(Tb);
    for (auto const u : {1.5 * vthb, 3. * vthb, 5. * vthb})
    {
        auto const [slowing, transverse] = beamRatios(u, 1., 1., 1., Tb);
        EXPECT_NEAR(slowing, 1., 0.08) << "u/vth " << u / vthb;
        EXPECT_NEAR(transverse, 1., 0.08) << "u/vth " << u / vthb;
    }
}

TEST(CollisionRelaxation, aFastBeamSlowsDownAndSpreadsAtTheNRLRatesOnAlphas)
{
    auto const Tb = 0.04, vthb = std::sqrt(Tb / 4.);
    for (auto const u : {1.5 * vthb, 5. * vthb})
    {
        auto const [slowing, transverse] = beamRatios(u, 4., 2., 0.25, Tb);
        EXPECT_NEAR(slowing, 1., 0.08) << "u/vth " << u / vthb;
        EXPECT_NEAR(transverse, 1., 0.08) << "u/vth " << u / vthb;
    }
}


namespace
{
// protons (n = 1) and alphas (n = 0.25), between groups only since each is a maxwellian
struct ProtonsAndAlphas
{
    double nu0;
    TestIons ions;
    Collisions<TestIons> collide;
    int step = 0;

    ProtonsAndAlphas(double const nu0_, std::array<double, 3> const& protonDrift,
                     double const protonVth, std::array<double, 3> const& alphaDrift,
                     double const alphaVth, bool const randomWeights, bool const exact)
        : nu0{nu0_}
        , collide{{nu0_, 1, ScatteringLaw::nanbu, exact, seed}}
    {
        std::mt19937_64 rng{11};
        ions.populations.emplace_back(1., 1., nbrCells);
        ions.populations.emplace_back(4., 2., nbrCells);
        auto const iso     = [](double v) { return std::array{v, v, v}; };
        auto const weights = randomWeights ? Weights::twoDecades : Weights::equal;
        ions.populations[0].load(5000, 1., protonDrift, iso(protonVth), rng, weights);
        ions.populations[1].load(2500, 0.25, alphaDrift, iso(alphaVth), rng, weights);
    }

    auto moments() const
    {
        return std::array{Moments{ions.populations[0], nbrCells},
                          Moments{ions.populations[1], nbrCells}};
    }

    void advance(int const steps, double const dt) { ::advance(collide, ions, steps, step, dt); }
};


// ln of the relaxed fraction of the temperature difference, simulated over NRL, early time
double equilibrationRatio(bool const randomWeights, bool const exact = false)
{
    auto const nu0 = 0.01, dt = 0.0025;
    ProtonsAndAlphas plasma{nu0, {0., 0., 0.}, 0.2, {0., 0., 0.}, 0.05, randomWeights, exact};

    auto const m0 = plasma.moments();
    std::array const T0{m0[0].isotropic(), m0[1].isotropic()};
    auto T = T0;

    auto const rate = [&](std::array<double, 2> const& t) {
        return std::array{
            equilibrationRate(nu0, 1., 2., m0[1].density, 1., 4., t[0], t[1]) * (t[1] - t[0]),
            equilibrationRate(nu0, 2., 1., m0[0].density, 4., 1., t[1], t[0]) * (t[0] - t[1])};
    };

    // about a tenth of the temperature difference relaxes
    auto constexpr steps = 52;
    plasma.advance(steps, dt);
    for (int i = 0; i < 10 * steps; ++i)
        T = rk4(T, dt / 10., rate);

    auto const m         = plasma.moments();
    auto const reference = std::log((T[0] - T[1]) / (T0[0] - T0[1]));
    EXPECT_LT(reference, -0.05);
    return std::log((m[0].isotropic() - m[1].isotropic()) / (T0[0] - T0[1])) / reference;
}


// friction between maxwellians at the same temperature with a small relative drift:
// dU_a/dt = nu_ab (U_b - U_a), the momentum transfer frequency being
// nu_ab = nu_eps^{a|b} (ma + mb) / (2 ma) (Burgers 1969, Schunk 1977)
double frictionRatio(bool const randomWeights, bool const exact = false, double const boost = 0.)
{
    auto const nu0 = 0.01, dt = 0.0025;
    // T = 0.04 for both, zero total momentum, drift small against the relative thermal speed;
    // `boost` moves the whole plasma, which must not change anything
    ProtonsAndAlphas plasma{nu0, {boost + 0.03, 0., 0.}, 0.2,  {boost - 0.03, 0., 0.},
                            0.1, randomWeights,          exact};

    auto const m0 = plasma.moments();
    auto const T  = m0[0].isotropic();
    auto const nuPA
        = equilibrationRate(nu0, 1., 2., m0[1].density, 1., 4., T, T) * (1. + 4.) / (2. * 1.);
    auto const nuAP
        = equilibrationRate(nu0, 2., 1., m0[0].density, 4., 1., T, T) * (4. + 1.) / (2. * 4.);
    auto const dU0 = m0[0].velocity[0] - m0[1].velocity[0];

    // about a fifth of the relative drift is lost
    auto const steps = static_cast<int>(0.2 / (nuPA + nuAP) / dt);
    plasma.advance(steps, dt);

    auto const m = plasma.moments();
    return std::log((m[0].velocity[0] - m[1].velocity[0]) / dU0) / (-(nuPA + nuAP) * steps * dt);
}
} // namespace


TEST(CollisionRelaxation, protonsAndAlphasEquilibrateAtTheNRLRate)
{
    EXPECT_NEAR(equilibrationRatio(false), 1., 0.1);
}

TEST(CollisionRelaxation, protonsAndAlphasEquilibrateAtTheNRLRateWithUnequalWeights)
{
    EXPECT_NEAR(equilibrationRatio(true), 1., 0.1);
}

TEST(CollisionRelaxation, protonsAndAlphasDriftRelaxesAtTheMomentumTransferRate)
{
    EXPECT_NEAR(frictionRatio(false), 1., 0.15);
}

TEST(CollisionRelaxation, protonsAndAlphasDriftRelaxesAtTheMomentumTransferRateWithUnequalWeights)
{
    EXPECT_NEAR(frictionRatio(true), 1., 0.15);
}


// with the momentum and energy fix, which must keep the exchanges between groups
TEST(CollisionRelaxation, protonsAndAlphasEquilibrateAtTheNRLRateWithTheConservationFix)
{
    EXPECT_NEAR(equilibrationRatio(true, true), 1., 0.1);
}

TEST(CollisionRelaxation, protonsAndAlphasDriftRelaxesAtTheMomentumTransferRateWithTheFix)
{
    EXPECT_NEAR(frictionRatio(true, true), 1., 0.15);
}

TEST(CollisionRelaxation, aBoostedPlasmaRelaxesTheSameWithTheFix)
{
    EXPECT_NEAR(frictionRatio(true, true, 2.), 1., 0.15);
}


// Angus et al. 2025, Test 1: a beam of 1/10 of the density, macro-particles ten times lighter,
// in one species. It must end at rest in the frame of the centre of mass and at the temperature
// given by the conservation of energy. This checks the weighted scattering: the tolerances do
// not resolve the fix, whose absence costs 0.5-1.5% (Angus Fig. 6); the round-off conservation
// tests check the fix
TEST(CollisionRelaxation, beamAndBackgroundReachTheConservedEndState)
{
    auto constexpr cells = 4;
    std::mt19937_64 rng{31};
    TestIons ions;
    ions.populations.emplace_back(1., 1., cells);
    ions.populations.emplace_back(1., 1., cells); // the beam, same species
    ions.populations[0].load(1000, 1., {0., 0., 0.}, {0.1, 0.1, 0.1}, rng, Weights::equal);
    ions.populations[1].load(1000, 0.1, {0.5, 0., 0.}, {0.1, 0.1, 0.1}, rng, Weights::equal);
    Collisions<TestIons> collide{{1., 1, ScatteringLaw::nanbu, true, seed}};

    auto const m0
        = std::array{Moments{ions.populations[0], cells}, Moments{ions.populations[1], cells}};
    auto const n  = m0[0].density + m0[1].density;
    auto const Uf = (m0[0].density * m0[0].velocity[0] + m0[1].density * m0[1].velocity[0]) / n;
    auto const kinetic = [&](auto const& m) {
        return 0.5 * m.density
               * (std::pow(m.velocity[0], 2) + std::pow(m.velocity[1], 2)
                  + std::pow(m.velocity[2], 2));
    };
    auto const Tf = (1.5 * (m0[0].density * m0[0].isotropic() + m0[1].density * m0[1].isotropic())
                     + kinetic(m0[0]) + kinetic(m0[1]) - 0.5 * n * Uf * Uf)
                    / (1.5 * n);

    for (int step = 0; step < 400; ++step)
        collide(ions, Box<int, 1>{{0}, {cells - 1}}, collisions::combine(seed, step), 0.01);

    // at equilibrium the beam's mean velocity has the thermal noise of its particles, 4.5% of Uf;
    // the background's is ten times smaller since the total momentum is exact
    auto const m
        = std::array{Moments{ions.populations[0], cells}, Moments{ions.populations[1], cells}};
    auto const noise
        = std::sqrt(Tf / static_cast<double>(ions.populations[1].domainParticles().size()));
    EXPECT_NEAR(m[0].velocity[0], Uf, 4. * m0[1].density / m0[0].density * noise);
    EXPECT_NEAR(m[1].velocity[0], Uf, 4. * noise);
    for (auto const& mi : m)
        EXPECT_NEAR(mi.isotropic(), Tf, 0.05 * Tf);
}


TEST(CollisionRelaxation, equalWeightsConserveMomentumAndEnergyExactly)
{
    std::mt19937_64 rng{17};
    TestIons ions;
    ions.populations.emplace_back(1., 1., nbrCells);
    ions.populations.emplace_back(4., 2., nbrCells);
    ions.populations[0].load(200, 1., {0.1, 0., 0.}, {0.2, 0.3, 0.3}, rng, Weights::equal);
    ions.populations[1].load(200, 1., {-0.1, 0., 0.}, {0.1, 0.1, 0.1}, rng, Weights::equal);
    Collisions<TestIons> collide{{0.05, 1, ScatteringLaw::nanbu, false, seed}};

    auto totals = [&]() {
        std::array<double, 4> sum{};
        for (auto const& pop : ions)
            for (auto const& p : pop.domainParticles())
            {
                for (std::size_t i = 0; i < 3; ++i)
                    sum[i] += pop.mass() * p.weight * p.v[i];
                sum[3] += 0.5 * pop.mass() * p.weight
                          * (p.v[0] * p.v[0] + p.v[1] * p.v[1] + p.v[2] * p.v[2]);
            }
        return sum;
    };

    auto const before = totals();
    int step          = 0;
    advance(collide, ions, 50, step, 0.01);
    auto const after = totals();
    for (std::size_t i = 0; i < 4; ++i)
        EXPECT_NEAR(after[i], before[i], 1e-12 * std::abs(before[3]));
}


TEST(CollisionRelaxation, maxwellianStaysMaxwellianWithUnequalWeights)
{
    std::mt19937_64 rng{23};
    TestIons ions;
    ions.populations.emplace_back(1., 1., nbrCells);
    ions.populations[0].load(1000, 1., {0., 0., 0.}, {0.2, 0.2, 0.2}, rng, Weights::twoDecades);
    Collisions<TestIons> collide{{0.1, 1, ScatteringLaw::nanbu, false, seed}};

    auto const T0 = Moments{ions.populations[0], nbrCells}.isotropic();
    int step      = 0;
    advance(collide, ions, 200, step, 0.01);
    auto const m = Moments{ions.populations[0], nbrCells};

    // weighted scattering conserves only on average: T and the anisotropy random-walk by
    // 1.2% and 2.1% of T0 (standard deviations over seeds), the tolerances are four of those
    EXPECT_NEAR(m.isotropic(), T0, 0.05 * T0);
    EXPECT_NEAR(m.parallel(), m.perpendicular(), 0.08 * T0);
}


namespace
{
// beyond the temperature: the kurtosis <|v - V|^4> / <|v - V|^2>^2 of a population, 5/3 for a
// maxwellian, and the temperature of its heavier half minus that of its lighter half
struct Shape
{
    double kurtosis, heavyMinusLight;
};

Shape shapeOf(TestPopulation const& pop)
{
    auto const& particles = pop.domainParticles();
    std::vector<double> weights;
    for (auto const& p : particles)
        weights.push_back(p.weight);
    std::nth_element(weights.begin(), weights.begin() + weights.size() / 2, weights.end());
    auto const median = weights[weights.size() / 2];

    double w = 0;
    std::array<double, 3> V{};
    for (auto const& p : particles)
    {
        w += p.weight;
        for (std::size_t i = 0; i < 3; ++i)
            V[i] += p.weight * p.v[i];
    }
    for (auto& x : V)
        x /= w;

    double s2 = 0, s4 = 0, wHeavy = 0, eHeavy = 0, wLight = 0, eLight = 0;
    for (auto const& p : particles)
    {
        auto const u2 = (p.v[0] - V[0]) * (p.v[0] - V[0]) + (p.v[1] - V[1]) * (p.v[1] - V[1])
                        + (p.v[2] - V[2]) * (p.v[2] - V[2]);
        s2 += p.weight * u2;
        s4 += p.weight * u2 * u2;
        if (p.weight >= median)
        {
            wHeavy += p.weight;
            eHeavy += p.weight * u2;
        }
        else
        {
            wLight += p.weight;
            eLight += p.weight * u2;
        }
    }
    return {s4 * w / (s2 * s2), pop.mass() * (eHeavy / wHeavy - eLight / wLight) / 3.};
}

// isotropic flat top, uniform in a sphere, of temperature T per direction: kurtosis 25/21
void loadFlatTop(TestPopulation& pop, std::size_t const ppc, double const T,
                 bool const randomWeights, std::mt19937_64& rng)
{
    std::uniform_real_distribution<double> uniform{0., 1.};
    auto const radius = std::sqrt(5. * T / pop.mass());
    for_each_point(pop.domainParticles().box(), [&](auto const& cell) {
        std::vector<double> weights(ppc, 1.);
        if (randomWeights)
            for (auto& w : weights)
                w = std::pow(10., 2. * uniform(rng));
        auto const total = std::accumulate(weights.begin(), weights.end(), 0.);
        for (auto const w : weights)
        {
            Particle<1> particle;
            particle.weight   = w / total;
            particle.iCell[0] = cell[0];
            particle.delta[0] = uniform(rng);
            do
                for (auto& v : particle.v)
                    v = radius * (2. * uniform(rng) - 1.);
            while (particle.v[0] * particle.v[0] + particle.v[1] * particle.v[1]
                       + particle.v[2] * particle.v[2]
                   > radius * radius);
            pop.domainParticles().push_back(particle);
        }
    });
}

// Braginskii's ion collision time of a one species plasma at n = 1, in 1/Omega_p
double tau_i(double const nu0, double const T)
{
    return 3. * std::sqrt(std::numbers::pi) / std::sqrt(2.) * std::pow(T, 1.5) / nu0;
}
} // namespace


// with weights spread over two decades and the conservation fix, over 10 tau_i: the shape stays
// maxwellian and the heavy and light particles keep one temperature. Measured on 48 samplings
// against equal weights, which need no fix: kurtosis 5/3 +- 0.015 and heavy minus light
// 0 +- 0.012 T for one sampling, the same with unequal weights
TEST(CollisionRelaxation, unequalWeightsKeepTheMaxwellianShapeAndOneTemperature)
{
    auto constexpr nu0 = 0.1, T = 0.04, dt = 0.01;
    auto constexpr samplings = 4;
    auto const steps         = static_cast<int>(10. * tau_i(nu0, T) / dt);
    Shape mean{0., 0.};
    for (std::uint64_t rngSeed = 1; rngSeed <= samplings; ++rngSeed)
    {
        std::mt19937_64 rng{rngSeed};
        TestIons ions;
        ions.populations.emplace_back(1., 1., nbrCells);
        auto const vth = std::sqrt(T);
        ions.populations[0].load(1000, 1., {0., 0., 0.}, {vth, vth, vth}, rng, Weights::twoDecades);
        Collisions<TestIons> collide{{nu0, 1, ScatteringLaw::nanbu, true, rngSeed}};
        int step = 0;
        advance(collide, ions, steps, step, dt);
        auto const shape = shapeOf(ions.populations[0]);
        mean.kurtosis += shape.kurtosis / samplings;
        mean.heavyMinusLight += shape.heavyMinusLight / samplings;
    }
    EXPECT_NEAR(mean.kurtosis, 5. / 3., 0.03);
    EXPECT_NEAR(mean.heavyMinusLight, 0., 0.025 * T);
}

// a flat top relaxes to a maxwellian: after one tau_i the kurtosis has gone 2/3 of the way from
// 25/21, the same with unequal weights within their larger time step error, and it is 5/3 after
// 10 tau_i. Measured on 48 samplings: 1.468 +- 0.005 at tau_i with equal weights, 1.442 +- 0.008
// with weights over two decades
TEST(CollisionRelaxation, aFlatTopBecomesMaxwellianAtTheEqualWeightRate)
{
    auto constexpr nu0 = 0.1, T = 0.04, dt = 0.01;
    auto const tau      = tau_i(nu0, T);
    auto const kurtosis = [&](bool const randomWeights, double const time) {
        auto constexpr samplings = 2;
        double sum               = 0;
        for (std::uint64_t rngSeed = 1; rngSeed <= samplings; ++rngSeed)
        {
            std::mt19937_64 rng{rngSeed};
            TestIons ions;
            ions.populations.emplace_back(1., 1., nbrCells);
            loadFlatTop(ions.populations[0], 1000, T, randomWeights, rng);
            Collisions<TestIons> collide{{nu0, 1, ScatteringLaw::nanbu, true, rngSeed}};
            int step = 0;
            advance(collide, ions, static_cast<int>(std::lround(time / dt)), step, dt);
            sum += shapeOf(ions.populations[0]).kurtosis;
        }
        return sum / samplings;
    };
    auto const equal = kurtosis(false, tau);
    EXPECT_NEAR(equal, 1.468, 0.02);
    EXPECT_NEAR(kurtosis(true, tau), equal, 0.05);
    EXPECT_NEAR(kurtosis(true, 10. * tau), 5. / 3., 0.03);
}



int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
