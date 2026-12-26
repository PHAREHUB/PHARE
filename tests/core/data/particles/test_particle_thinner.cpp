#include "core/data/particles/particle.hpp"
#include "core/data/particles/particle_thinner.hpp"
#include "core/utilities/random.hpp"

#include "gtest/gtest.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <random>
#include <vector>

using namespace PHARE::core;

namespace
{
constexpr std::size_t nbrParticles = 400;
constexpr std::size_t nbrKept      = 100;

template<std::size_t dim>
using Particles = std::vector<Particle<dim>>;


// a core and a cold beam, with unequal weights
template<std::size_t dim>
Particles<dim> makeCoreAndBeam(std::uint64_t const seed = 1337)
{
    std::mt19937_64 generator{seed};
    std::normal_distribution<double> thermal;
    std::uniform_real_distribution<double> uniform;

    Particles<dim> particles(nbrParticles);
    for (std::size_t i = 0; i < nbrParticles; ++i)
    {
        auto& particle    = particles[i];
        bool const inBeam = i % 5 == 0;
        particle.weight   = 1 + uniform(generator);
        for (auto& delta : particle.delta)
            delta = uniform(generator);
        for (auto& v : particle.v)
            v = (inBeam ? 0.1 : 1.) * thermal(generator);
        if (inBeam)
            particle.v[0] += 6;
    }
    return particles;
}


template<std::size_t dim>
Particles<dim> thinned(Particles<dim> const& particles, std::uint64_t const seed,
                       std::size_t const kept = nbrKept)
{
    Particles<dim> out;
    ParticleThinner<dim>{}(particles, kept, SplitMix64{seed},
                           [&](auto const& particle) { out.push_back(particle); });
    return out;
}


template<std::size_t dim>
double sumOver(Particles<dim> const& particles, auto&& quantity)
{
    double sum = 0;
    for (auto const& particle : particles)
        sum += particle.weight * quantity(particle);
    return sum;
}

auto const one     = [](auto const&) { return 1.; };
auto const vx      = [](auto const& particle) { return particle.v[0]; };
auto const energy  = [](auto const& p) { return norm(p.v) * norm(p.v) / 2; };
auto const heatX   = [](auto const& p) { return p.v[0] * p.v[0] * p.v[0]; };
auto const centerX = [](auto const& p) { return p.delta[0]; };
} // namespace


template<typename Dimension>
struct AParticleThinner : public ::testing::Test
{
    static constexpr auto dim      = Dimension::value;
    Particles<dim> const particles = makeCoreAndBeam<dim>();
};

using Dimensions = ::testing::Types<std::integral_constant<std::size_t, 1>,
                                    std::integral_constant<std::size_t, 2>,
                                    std::integral_constant<std::size_t, 3>>;
TYPED_TEST_SUITE(AParticleThinner, Dimensions);


TYPED_TEST(AParticleThinner, keepsTheTotalWeightAndTheNumberAskedFor)
{
    auto const total = sumOver(this->particles, one);
    for (std::uint64_t seed = 0; seed < 50; ++seed)
    {
        auto const kept = thinned(this->particles, seed);
        EXPECT_EQ(kept.size(), nbrKept);
        EXPECT_NEAR(sumOver(kept, one), total, 1e-12 * total);
    }
}


TYPED_TEST(AParticleThinner, keepsPositionsAndVelocitiesOfTheParticles)
{
    for (auto const& kept : thinned(this->particles, 1))
        EXPECT_TRUE(std::ranges::any_of(this->particles, [&](auto const& particle) {
            return particle.v == kept.v and particle.delta == kept.delta
                   and particle.iCell == kept.iCell;
        }));
}


// Right on average over many draws, and each draw less noisy than an independent pick of the
// particles, for which the variance of a sum of w q is (n / kept - 1) sum (w q)^2.
TYPED_TEST(AParticleThinner, keepsTheOtherMomentsOnAverageWithLittleNoise)
{
    constexpr std::size_t nbrDraws = 4000;

    auto const check = [&](auto const& quantity, double const largestNoiseRatio) {
        auto const exact = sumOver(this->particles, quantity);

        double meanError = 0, variance = 0, independentVariance = 0;
        for (std::uint64_t seed = 0; seed < nbrDraws; ++seed)
        {
            auto const error = sumOver(thinned(this->particles, seed), quantity) - exact;
            meanError += error / nbrDraws;
            variance += error * error / nbrDraws;
        }
        for (auto const& particle : this->particles)
        {
            double const wq = particle.weight * quantity(particle);
            independentVariance += (double{nbrParticles} / nbrKept - 1) * wq * wq;
        }

        EXPECT_LT(std::abs(meanError), 4 * std::sqrt(variance / nbrDraws));
        EXPECT_LT(std::sqrt(variance / independentVariance), largestNoiseRatio);
    };

    check(vx, 0.3);
    check(energy, 0.3);
    check(heatX, 0.3);
    check(centerX, 0.75);
}


// the order in memory depends on the patches and on the ranks
TYPED_TEST(AParticleThinner, doesNotDependOnTheOrderOfTheParticles)
{
    auto shuffled = this->particles;
    std::ranges::shuffle(shuffled, std::mt19937_64{42});
    EXPECT_EQ(thinned(this->particles, 7), thinned(shuffled, 7));
}


// ions split from the same one may follow each other closely
TYPED_TEST(AParticleThinner, doesNotDependOnTheOrderOfNearTwins)
{
    auto particles = this->particles;
    for (auto const& particle : this->particles)
    {
        auto& twin = particles.emplace_back(particle);
        twin.v[0] += 1e-9;
    }
    auto shuffled = particles;
    std::ranges::shuffle(shuffled, std::mt19937_64{42});
    EXPECT_EQ(thinned(particles, 7), thinned(shuffled, 7));
}


// they depend on the patches and on the ranks too: sums are not done in the same order
TYPED_TEST(AParticleThinner, keepsTheSameParticlesIfTheirLastDigitsChange)
{
    std::mt19937_64 generator{42};
    std::uniform_real_distribution<double> lastDigits{-1e-15, 1e-15};

    for (std::uint64_t seed = 0; seed < 200; ++seed)
    {
        auto const particles = makeCoreAndBeam<TestFixture::dim>(seed);
        auto perturbed       = particles;
        for (auto& particle : perturbed)
            for (auto& v : particle.v)
                v += lastDigits(generator);

        auto const kept          = thinned(particles, seed);
        auto const keptPerturbed = thinned(perturbed, seed);
        ASSERT_EQ(kept.size(), keptPerturbed.size());
        for (std::size_t i = 0; i < kept.size(); ++i)
            for (std::size_t component = 0; component < 3; ++component)
                ASSERT_NEAR(kept[i].v[component], keptPerturbed[i].v[component], 1e-14);
    }
}


TYPED_TEST(AParticleThinner, doesNotDependOnTheOrderOfAColdBeam)
{
    auto beam = this->particles;
    for (auto& particle : beam)
        particle.v = {-6, 0, 0};
    auto shuffled = beam;
    std::ranges::shuffle(shuffled, std::mt19937_64{42});

    auto const kept = thinned(beam, 7);
    EXPECT_EQ(kept.size(), nbrKept);
    EXPECT_EQ(kept, thinned(shuffled, 7));
}


TYPED_TEST(AParticleThinner, keepsTheWeightOfAParticleHeavierThanAllOthers)
{
    auto particles      = this->particles;
    particles[3].weight = 1e4;
    auto const total    = sumOver(particles, one);

    auto const kept = thinned(particles, 1);
    EXPECT_LT(kept.size(), nbrKept);
    EXPECT_NEAR(sumOver(kept, one), total, 1e-12 * total);
}


TYPED_TEST(AParticleThinner, acceptsACellWithOneParticleOrNone)
{
    Particles<TestFixture::dim> const single{this->particles.front()};
    EXPECT_EQ(thinned(single, 1, 1), single);
    EXPECT_TRUE(thinned(Particles<TestFixture::dim>{}, 1, 0).empty());
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
