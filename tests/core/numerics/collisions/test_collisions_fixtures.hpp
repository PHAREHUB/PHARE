#ifndef PHARE_TEST_CORE_NUMERICS_COLLISIONS_FIXTURES_HPP
#define PHARE_TEST_CORE_NUMERICS_COLLISIONS_FIXTURES_HPP

#include "core/data/particles/particle_array.hpp"
#include "core/numerics/collisions/collisions.hpp"

#include <array>
#include <cmath>
#include <random>
#include <string>
#include <vector>


namespace PHARE::core
{
// macro-particle weights within a cell: all equal (as the default refinement splits make
// them), log-uniform over two decades, alternately 1 and 1/2 (1D split into 3), or 9, 3 and 1 in
// the proportions 1:2:1 (2D split into 16)
enum class Weights { equal, twoDecades, halves, nineThreeOne };

// the population interface Collisions uses: mass, charge and domain particles
template<std::size_t dim>
struct TestPopulationND
{
    using ParticleArray_t = ParticleArray<dim>;

    TestPopulationND(double const mass, double const charge, Box<int, dim> const& cells)
        : mass_{mass}
        , charge_{charge}
        , particles_{cells}
    {
    }

    TestPopulationND(double const mass, double const charge, int const nbrCells)
        requires(dim == 1)
        : TestPopulationND{mass, charge, Box<int, 1>{{0}, {nbrCells - 1}}}
    {
    }

    NO_DISCARD double mass() const { return mass_; }
    NO_DISCARD double charge() const { return charge_; }
    NO_DISCARD auto& domainParticles() { return particles_; }
    NO_DISCARD auto const& domainParticles() const { return particles_; }

    // `ppc` particles per cell of density `density`, drifting maxwellian of thermal speeds vth
    void load(std::size_t const ppc, double const density, std::array<double, 3> const& drift,
              std::array<double, 3> const& vth, std::mt19937_64& rng, Weights const spread)
    {
        std::uniform_real_distribution<double> uniform{0., 1.};
        std::normal_distribution<double> normal{0., 1.};

        for_each_point(particles_.box(), [&](auto const& cell) {
            std::vector<double> weights(ppc, 1.);
            for (std::size_t i = 0; i < ppc; ++i)
                if (spread == Weights::twoDecades)
                    weights[i] = std::pow(10., 2. * uniform(rng));
                else if (spread == Weights::halves and i % 2 == 1)
                    weights[i] = 0.5;
                else if (spread == Weights::nineThreeOne)
                    weights[i] = i % 4 == 0 ? 9. : i % 4 == 2 ? 1. : 3.;
            double total = 0;
            for (auto const w : weights)
                total += w;

            for (auto const w : weights)
            {
                Particle<dim> particle;
                particle.weight = w * density / total;
                for (std::size_t d = 0; d < dim; ++d)
                {
                    particle.iCell[d] = cell[d];
                    particle.delta[d] = uniform(rng);
                }
                for (std::size_t i = 0; i < 3; ++i)
                    particle.v[i] = drift[i] + vth[i] * normal(rng);
                particles_.push_back(particle);
            }
        });
    }

    double mass_;
    double charge_;
    ParticleArray_t particles_;
};

using TestPopulation = TestPopulationND<1>;

template<std::size_t dim>
struct TestIonsND
{
    using particle_array_type = ParticleArray<dim>;

    NO_DISCARD auto begin() { return populations.begin(); }
    NO_DISCARD auto end() { return populations.end(); }
    NO_DISCARD auto begin() const { return populations.begin(); }
    NO_DISCARD auto end() const { return populations.end(); }

    std::vector<TestPopulationND<dim>> populations;
};

using TestIons = TestIonsND<1>;


// density weighted moments of one population, over all its particles
struct Moments
{
    double density = 0;
    std::array<double, 3> velocity{};
    std::array<double, 3> temperature{}; // m <(v - V)^2> per direction

    Moments(TestPopulation const& pop, std::size_t const nbrCells)
    {
        double w = 0;
        std::array<double, 3> sum{}, sq{};
        for (auto const& p : pop.domainParticles())
        {
            w += p.weight;
            for (std::size_t i = 0; i < 3; ++i)
            {
                sum[i] += p.weight * p.v[i];
                sq[i] += p.weight * p.v[i] * p.v[i];
            }
        }
        density = w / nbrCells;
        for (std::size_t i = 0; i < 3; ++i)
        {
            velocity[i]    = sum[i] / w;
            temperature[i] = pop.mass() * (sq[i] / w - velocity[i] * velocity[i]);
        }
    }

    NO_DISCARD double parallel() const { return temperature[0]; }
    NO_DISCARD double perpendicular() const { return 0.5 * (temperature[1] + temperature[2]); }
    NO_DISCARD double isotropic() const
    {
        return (temperature[0] + temperature[1] + temperature[2]) / 3.;
    }
};


// classical 4th order Runge-Kutta for y' = f(y), y an array
template<std::size_t N>
auto rk4(std::array<double, N> y, double const dt, auto&& f)
{
    auto axpy = [](auto const& a, double const s, auto const& b) {
        auto r = a;
        for (std::size_t i = 0; i < N; ++i)
            r[i] += s * b[i];
        return r;
    };
    auto const k1 = f(y);
    auto const k2 = f(axpy(y, 0.5 * dt, k1));
    auto const k3 = f(axpy(y, 0.5 * dt, k2));
    auto const k4 = f(axpy(y, dt, k3));
    for (std::size_t i = 0; i < N; ++i)
        y[i] += dt / 6. * (k1[i] + 2. * k2[i] + 2. * k3[i] + k4[i]);
    return y;
}

} // namespace PHARE::core

#endif
