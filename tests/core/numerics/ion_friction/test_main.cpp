#include "phare_core.hpp"
#include "simulator/simulator_def.hpp"

#include "core/numerics/interpolator/interpolator.hpp"
#include "core/numerics/ion_friction/ion_friction.hpp"
#include "core/numerics/ohm/ohm.hpp"

#include "tests/core/data/vecfield/test_vecfield_fixtures.hpp"

#include "gtest/gtest.h"

#include <cmath>
#include <limits>
#include <deque>
#include <memory>
#include <random>
#include <vector>

using namespace PHARE::core;


// the electric field seen by the ions of each population (IonFriction: yeeField on the E points +
// populationField K on the moment nodes), against the friction force of ion_friction.hpp:
// F_s = eta q_s^2 n_e^2 / S (Ve - V_s), S = sum_k q_k^2 n_k, Ve = (sum_k q_k F_k - J) / n_e,
// n_e = sum_k q_k n_k
template<typename TypeInfo>
struct IonFrictionTest : public ::testing::Test
{
    static constexpr auto dim    = typename TypeInfo::first_type{}();
    static constexpr auto interp = typename TypeInfo::second_type{}();

    using Hybrid_t        = PHARE::core::PHARE_Types<PHARE::SimOpts{dim, interp}>::Hybrid;
    using GridLayout_t    = Hybrid_t::GridLayout_t;
    using ParticleArray_t = Hybrid_t::ParticleArray_t;
    using Grid_t          = Grid<NdArrayVector<dim>, HybridQuantity::Scalar>;
    using VecField_t      = UsableVecField<dim>;

    static constexpr double eta = 0.7;

    struct YeeFields // what the Interpolator reads of an Electromag
    {
        using vecfield_type = VecField_t;
        VecField_t E, B;
    };

    // the test vector fields point to their own grids: built in place, never moved
    struct Pop
    {
        Pop(double const q_, GridLayout_t const& layout)
            : q{q_}
            , n{"n", HybridQuantity::Scalar::rho, layout.allocSize(HybridQuantity::Scalar::rho)}
            , F{"F", layout, HybridQuantity::Vector::V}
        {
        }

        double q;
        Grid_t n;
        VecField_t F;

        double charge() const { return q; }
        auto& particleDensity() const { return n; }
        auto& flux() const { return F; }
    };

    struct Ions
    {
        explicit Ions(GridLayout_t const& layout)
            : ne{"ne", HybridQuantity::Scalar::rho, layout.allocSize(HybridQuantity::Scalar::rho)}
            , Fq{"Fq", layout, HybridQuantity::Vector::V}
        {
        }

        std::deque<Pop> pops;
        Grid_t ne;
        VecField_t Fq;

        auto size() const { return pops.size(); }
        auto begin() const { return pops.begin(); }
        auto end() const { return pops.end(); }
        auto& chargeDensity() const { return ne; }
        auto& chargeFlux() const { return Fq; }
    };

    GridLayout_t const layout{ConstArray<double, dim>(0.25), ConstArray<std::uint32_t, dim>(12),
                              ConstArray<double, dim>(0.)};

    Grid_t scalar(std::string const& name) const
    {
        return Grid_t{name, HybridQuantity::Scalar::rho,
                      layout.allocSize(HybridQuantity::Scalar::rho)};
    }

    VecField_t vector(std::string const& name, HybridQuantity::Vector qty) const
    {
        return VecField_t{name, layout, qty};
    }

    // noise-like values in [lo, lo + width), different on every node and for every seed
    template<typename Field>
    void fill(Field& field, double const lo, double const width, int const seed) const
    {
        auto k = 0;
        layout.evalOnGhostBox(field, [&](auto const&... ijk) {
            auto const hash = std::sin(12.9898 * ++k + 78.233 * seed) * 43758.5453;
            field(ijk...)   = lo + width * (hash - std::floor(hash));
        });
    }

    template<typename Field>
    void fill(Field& field, double const value) const
    {
        layout.evalOnGhostBox(field, [&](auto const&... ijk) { field(ijk...) = value; });
    }

    // the charge moments of the ions, from those of the populations
    void sumMoments(Ions& ions) const
    {
        fill(ions.ne, 0.);
        for (auto const c : {Component::X, Component::Y, Component::Z})
            fill(ions.Fq(c), 0.);
        for (auto const& pop : ions.pops)
        {
            layout.evalOnGhostBox(ions.ne, [&](auto const&... ijk) {
                ions.ne(ijk...) += pop.q * pop.n(ijk...);
                for (auto const c : {Component::X, Component::Y, Component::Z})
                    ions.Fq(c)(ijk...) += pop.q * pop.F(c)(ijk...);
            });
        }
    }

    // noisy populations of charges q, seeds 1, 2, ...; moments summed
    std::unique_ptr<Ions> ions(std::vector<double> const& charges) const
    {
        auto ions = std::make_unique<Ions>(layout);
        for (std::size_t s = 0; s < charges.size(); ++s)
        {
            auto& pop       = ions->pops.emplace_back(charges[s], layout);
            auto const seed = static_cast<int>(s) + 1;
            fill(pop.n, 0.5, 1., seed);
            for (auto const c : {Component::X, Component::Y, Component::Z})
                fill(pop.F(c), -0.4, 0.8, seed + 10 + static_cast<int>(c));
        }
        sumMoments(*ions);
        return ions;
    }

    // E and J noisy everywhere
    VecField_t E  = vector("E", HybridQuantity::Vector::E);
    VecField_t J  = vector("J", HybridQuantity::Vector::J);
    VecField_t Es = vector("Es", HybridQuantity::Vector::E);
    VecField_t Q  = vector("Q", HybridQuantity::Vector::V);
    VecField_t K  = vector("K", HybridQuantity::Vector::V);

    IonFriction<GridLayout_t> const friction{layout, eta};

    // Es and K of pop from the current moments, as the solver
    void fields(Pop const& pop, Ions const& ions, FrictionPush const push = FrictionPush::trial)
    {
        IonDrift::drift(ions, Q, push);
        friction.populationField(pop, ions, J, K, push);
        friction.yeeField(J, Q, E, Es);
    }

    IonFrictionTest()
    {
        for (auto const c : {Component::X, Component::Y, Component::Z})
        {
            fill(E(c), -1., 2., 40 + static_cast<int>(c));
            fill(J(c), -1., 2., 50 + static_cast<int>(c));
        }
    }

    // max(a, b), NaN if one is not finite: an error reduced with it fails every comparison when
    // a value is NaN (std::max(a, NaN) gives a)
    static double maxOrNaN(double const a, double const b)
    {
        return std::isfinite(a) and std::isfinite(b) ? std::max(a, b)
                                                     : std::numeric_limits<double>::quiet_NaN();
    }

    // largest |value(ijk)| over the ghost box of `where` shrunk by one, NaN if one is not finite
    template<typename Where, typename Value>
    double maxAbsInner(Where const& where, Value&& value) const
    {
        auto max = 0.;
        layout.evalOnShrinkedGhostBox(
            where, ConstArray<std::uint32_t, dim>(1),
            [&](auto const&... ijk) { max = maxOrNaN(max, std::abs(value(ijk...))); });
        return max;
    }
};

using TypeInfos
    = testing::Types<std::pair<DimConst<1>, InterpConst<1>>, std::pair<DimConst<2>, InterpConst<1>>,
                     std::pair<DimConst<3>, InterpConst<1>>,
                     std::pair<DimConst<1>, InterpConst<2>>>;

TYPED_TEST_SUITE(IonFrictionTest, TypeInfos);



// one population: the ions feel E - eta J, whatever their charge and moments, by the short path
// (no moment) as by the general one, where K = 0
TYPED_TEST(IonFrictionTest, OnePopulationFeelsEMinusEtaJ)
{
    auto const expectEMinusEtaJ = [&]() {
        for (auto const c : {Component::X, Component::Y, Component::Z})
            EXPECT_LT(this->maxAbsInner(this->Es(c),
                                        [&](auto... ijk) {
                                            return this->Es(c)(ijk...)
                                                   - (this->E(c)(ijk...)
                                                      - TestFixture::eta * this->J(c)(ijk...));
                                        }),
                      1e-13);
    };

    this->friction.yeeField(this->J, this->E, this->Es);
    expectEMinusEtaJ();

    for (auto const q : {1., 2.})
    {
        auto const ions = this->ions({q});
        this->fields(ions->pops[0], *ions);
        expectEMinusEtaJ();
        for (auto const c : {Component::X, Component::Y, Component::Z})
            EXPECT_LT(
                this->maxAbsInner(this->K(c), [&](auto... ijk) { return this->K(c)(ijk...); }),
                1e-13);
    }
}



// curl B is not known on the outermost ghost layer of J: the next layer inward is copied there
TYPED_TEST(IonFrictionTest, OuterGhostsOfJTakeTheNextLayer)
{
    auto const nan = std::numeric_limits<double>::quiet_NaN();
    for (auto const c : {Component::X, Component::Y, Component::Z})
    {
        this->fill(this->J(c), nan);
        this->layout.evalOnShrinkedGhostBox(this->J(c),
                                            ConstArray<std::uint32_t, TestFixture::dim>(1),
                                            [&](auto const&... ijk) { this->J(c)(ijk...) = 0.3; });
    }
    this->friction.fillOuterGhosts(this->J);
    for (auto const c : {Component::X, Component::Y, Component::Z})
        this->layout.evalOnGhostBox(
            this->J(c), [&](auto const&... ijk) { EXPECT_EQ(this->J(c)(ijk...), 0.3); });
}



// eta varying in space (damping layer): one population feels E - eta(x) J at each E point
TYPED_TEST(IonFrictionTest, OnePopulationFeelsLocalEta)
{
    auto const etaAt = [](auto const& /*Ec*/, auto const& i, auto const&... /*jk*/) {
        return 0.1 + 0.05 * static_cast<double>(i);
    };
    IonFriction<typename TestFixture::GridLayout_t, decltype(etaAt)> const friction{this->layout,
                                                                                    etaAt};
    friction.yeeField(this->J, this->E, this->Es);

    for (auto const c : {Component::X, Component::Y, Component::Z})
        EXPECT_LT(this->maxAbsInner(this->Es(c),
                                    [&](auto i, auto... jk) {
                                        return this->Es(c)(i, jk...)
                                               - (this->E(c)(i, jk...)
                                                  - etaAt(this->E(c), i, jk...)
                                                        * this->J(c)(i, jk...));
                                    }),
                  1e-12);
}



// uniform moments, two or three populations: the force on one ion is the friction F_s above, and
// the total friction on the ions is - n_e (eta J + D), the reaction of the friction in Ohm's law,
// D = eta Q from IonDrift::drift, D = (eta n_e / S) sum_s q_s^2 n_s (V_s - U). D = 0
// when the charges are equal
TYPED_TEST(IonFrictionTest, UniformPopulationsFeelTheirOwnDrag)
{
    struct Case
    {
        std::vector<double> q, n;
        std::vector<std::array<double, 3>> V;
        bool sameCharge;
    };
    auto const cases = std::vector<Case>{
        {{1., 1.}, {1., 0.3}, {{0.1, -0.2, 0.05}, {1.5, 0.4, -0.3}}, true},
        {{1., 1., 1.}, {0.8, 0.1, 0.4}, {{0., 0., 0.}, {2., 0., 0.}, {-0.5, 0.7, 0.2}}, true},
        {{1., 2.}, {1., 0.2}, {{0.1, 0., 0.}, {-0.3, 0.5, 0.}}, false},
        {{1., 2., 1.},
         {0.8, 0.1, 0.05},
         {{0.1, 0., 0.2}, {-0.25, 0.3, 0.}, {0.3, -0.1, 0.4}},
         false},
    };
    auto const Jv = std::array{0.3, -0.25, 0.6};

    for (auto const& cs : cases)
    {
        auto const ionsPtr = this->ions(cs.q);
        auto& ions         = *ionsPtr;
        for (std::size_t s = 0; s < cs.q.size(); ++s)
        {
            auto& pop = ions.pops[s];
            this->fill(pop.n, cs.n[s]);
            for (std::size_t c = 0; c < 3; ++c)
                this->fill(pop.F(static_cast<Component>(c)), cs.n[s] * cs.V[s][c]);
        }
        this->sumMoments(ions);
        for (std::size_t c = 0; c < 3; ++c)
        {
            this->fill(this->E(static_cast<Component>(c)), 0.);
            this->fill(this->J(static_cast<Component>(c)), Jv[c]);
        }

        auto ne = 0., S = 0.;
        auto Fq = std::array{0., 0., 0.};
        for (std::size_t s = 0; s < cs.q.size(); ++s)
        {
            ne += cs.q[s] * cs.n[s];
            S += cs.q[s] * cs.q[s] * cs.n[s];
            for (std::size_t c = 0; c < 3; ++c)
                Fq[c] += cs.q[s] * cs.n[s] * cs.V[s][c];
        }

        auto total = std::array{0., 0., 0.};
        for (std::size_t s = 0; s < cs.q.size(); ++s)
        {
            this->fields(ions.pops[s], ions);
            for (std::size_t c = 0; c < 3; ++c)
            {
                auto const comp     = static_cast<Component>(c);
                auto const Ve       = (Fq[c] - Jv[c]) / ne;
                auto const expected = TestFixture::eta * cs.q[s] * cs.q[s] * ne * ne / S
                                      * (Ve - cs.V[s][c]); // force on one ion
                // E = 0 here: the force on one ion is q_s (Es + K), both uniform
                auto const K  = this->K(comp).data()[0];
                auto maxError = 0.;
                this->layout.evalOnGhostBox(this->Es(comp), [&](auto const&... ijk) {
                    maxError = TestFixture::maxOrNaN(
                        maxError, std::abs(cs.q[s] * (this->Es(comp)(ijk...) + K) - expected));
                });
                this->layout.evalOnGhostBox(this->K(comp), [&](auto const&... ijk) {
                    maxError = TestFixture::maxOrNaN(maxError, std::abs(this->K(comp)(ijk...) - K));
                });
                EXPECT_LT(maxError, 1e-13);
                total[c] += cs.n[s] * expected;
            }
        }

        // D by hand, and by IonDrift::drift (Q on every moment node)
        auto D = std::array{0., 0., 0.};
        for (std::size_t s = 0; s < cs.q.size(); ++s)
            for (std::size_t c = 0; c < 3; ++c)
                D[c] += TestFixture::eta * ne / S * cs.q[s] * cs.q[s] * cs.n[s]
                        * (cs.V[s][c] - Fq[c] / ne);
        auto Q = this->vector("Q", HybridQuantity::Vector::V);
        IonDrift::drift(ions, Q);
        for (std::size_t c = 0; c < 3; ++c)
        {
            auto const comp = static_cast<Component>(c);
            auto maxError   = 0.;
            this->layout.evalOnGhostBox(Q(comp), [&](auto const&... ijk) {
                maxError = TestFixture::maxOrNaN(
                    maxError, std::abs(TestFixture::eta * Q(comp)(ijk...) - D[c]));
            });
            EXPECT_LT(maxError, 1e-14);
            if (cs.sameCharge)
            {
                EXPECT_LT(std::abs(D[c]), 1e-14);
            }

            EXPECT_NEAR(total[c], -ne * (TestFixture::eta * Jv[c] + D[c]), 1e-13);
        }
        if (!cs.sameCharge) // the mixed cases do test D
        {
            EXPECT_GT(std::hypot(D[0], D[1], D[2]), 1e-3);
        }
    }
}



// a population absent from some nodes and a vacuum node: finite fields, no friction in vacuum
TYPED_TEST(IonFrictionTest, EmptyNodesGiveFiniteFields)
{
    auto const ionsPtr = this->ions({1., 1.});
    auto& ions         = *ionsPtr;
    auto& pop1         = ions.pops[0];
    auto& pop2         = ions.pops[1];
    auto k             = 0;
    this->layout.evalOnGhostBox(pop2.n, [&](auto const&... ijk) {
        if (++k % 3 == 0)
        {
            pop2.n(ijk...) = 0.;
            for (auto const c : {Component::X, Component::Y, Component::Z})
                pop2.F(c)(ijk...) = 0.;
        }
    });
    this->fill(pop1.n, 0.);
    for (auto const c : {Component::X, Component::Y, Component::Z})
        this->fill(pop1.F(c), 0.);
    this->sumMoments(ions);

    for (auto const& pop : ions.pops)
    {
        this->fields(pop, ions);
        for (auto const c : {Component::X, Component::Y, Component::Z})
        {
            this->layout.evalOnGhostBox(this->Es(c), [&](auto const&... ijk) {
                EXPECT_TRUE(std::isfinite(this->Es(c)(ijk...)));
            });
            this->layout.evalOnGhostBox(this->K(c), [&](auto const&... ijk) {
                EXPECT_TRUE(std::isfinite(this->K(c)(ijk...)));
            });
        }
    }

    // all populations empty: nothing to exchange
    auto const vacuumPtr = this->ions({1., 2.});
    auto& vacuum         = *vacuumPtr;
    for (auto& pop : vacuum.pops)
    {
        this->fill(pop.n, 0.);
        for (auto const c : {Component::X, Component::Y, Component::Z})
            this->fill(pop.F(c), 0.);
    }
    this->sumMoments(vacuum);
    this->fields(vacuum.pops[0], vacuum);
    for (auto const c : {Component::X, Component::Y, Component::Z})
        this->layout.evalOnGhostBox(this->K(c),
                                    [&](auto const&... ijk) { EXPECT_EQ(this->K(c)(ijk...), 0.); });
}



// the differential drift term of Ohm's law is computed only when the charges differ
TYPED_TEST(IonFrictionTest, IonDriftOnlyWithMixedCharges)
{
    EXPECT_FALSE(IonDrift::hasMixedCharges(*this->ions({1.})));
    EXPECT_FALSE(IonDrift::hasMixedCharges(*this->ions({2.})));
    EXPECT_FALSE(IonDrift::hasMixedCharges(*this->ions({1., 1., 1.})));
    EXPECT_TRUE(IonDrift::hasMixedCharges(*this->ions({1., 2.})));
    EXPECT_TRUE(IonDrift::hasMixedCharges(*this->ions({1., 1., 2.})));
}



// Q stays finite on nodes without ions, and is zero there
TYPED_TEST(IonFrictionTest, IonDriftIsZeroInVacuum)
{
    auto const ionsPtr = this->ions({1., 2.});
    auto& ions         = *ionsPtr;
    auto k             = 0;
    this->layout.evalOnGhostBox(ions.pops[0].n, [&](auto const&... ijk) {
        if (++k % 4 == 0)
            for (auto& pop : ions.pops)
            {
                pop.n(ijk...) = 0.;
                for (auto const c : {Component::X, Component::Y, Component::Z})
                    pop.F(c)(ijk...) = 0.;
            }
    });
    this->sumMoments(ions);

    auto Q = this->vector("Q", HybridQuantity::Vector::V);
    IonDrift::drift(ions, Q);
    for (auto const c : {Component::X, Component::Y, Component::Z})
        this->layout.evalOnGhostBox(Q(c), [&](auto const&... ijk) {
            EXPECT_TRUE(std::isfinite(Q(c)(ijk...)));
            if (ions.ne(ijk...) == 0.)
            {
                EXPECT_EQ(Q(c)(ijk...), 0.);
            }
        });
}


// noisy moments, mixed charges: the real push with unchanged moments gives the trial terms again
// (average of two equal terms)
TYPED_TEST(IonFrictionTest, RealPushWithUnchangedMomentsKeepsTheTrialTerms)
{
    auto const ions = this->ions({1., 2., 1.});
    for (auto const& pop : ions->pops)
    {
        this->fields(pop, *ions);
        auto trialQ = this->vector("trialQ", HybridQuantity::Vector::V);
        auto trialK = this->vector("trialK", HybridQuantity::Vector::V);
        for (auto const c : {Component::X, Component::Y, Component::Z})
            this->layout.evalOnGhostBox(trialK(c), [&](auto const&... ijk) {
                trialQ(c)(ijk...) = this->Q(c)(ijk...);
                trialK(c)(ijk...) = this->K(c)(ijk...);
            });

        this->fields(pop, *ions, FrictionPush::real);
        for (auto const c : {Component::X, Component::Y, Component::Z})
            this->layout.evalOnGhostBox(trialK(c), [&](auto const&... ijk) {
                EXPECT_NEAR(this->Q(c)(ijk...), trialQ(c)(ijk...), 1e-14);
                EXPECT_NEAR(this->K(c)(ijk...), trialK(c)(ijk...), 1e-14);
            });
    }
}



/* The momentum exchanged between the populations cancels on the particles, not only on the nodes:
 * with K gathered where the moments were deposited, sum_p q w K(x_p) = 0 to rounding, whatever the
 * density (here random cells, a single population in half of the box) and J.
 */
TYPED_TEST(IonFrictionTest, PopulationKicksCancelOnTheParticles)
{
    using ParticleArray_t     = TestFixture::ParticleArray_t;
    static constexpr auto dim = TestFixture::dim;

    typename TestFixture::YeeFields yee{this->vector("E0", HybridQuantity::Vector::E),
                                        this->vector("B0", HybridQuantity::Vector::B)};
    for (auto const c : {Component::X, Component::Y, Component::Z})
    {
        this->fill(yee.E(c), 0.);
        this->fill(yee.B(c), 0.);
    }

    Interpolator<dim, TestFixture::interp> interpolator;
    std::mt19937_64 rng{1337};
    std::uniform_real_distribution<double> unit{0., 1.};
    std::uniform_int_distribution<int> cell{0, 11}; // the layout has 12 cells per direction
    auto const box = this->layout.AMRBox();

    for (auto const& charges : {std::vector{1., 1.}, std::vector{1., 2., 1.}})
    {
        auto const ions = this->ions(charges);
        std::vector<ParticleArray_t> particles;
        for (std::size_t s = 0; s < charges.size(); ++s)
        {
            auto& pop   = ions->pops[s];
            auto& array = particles.emplace_back(grow(box, 1));
            for (int i = 0; i < 1000; ++i)
            {
                auto& particle = array.emplace_back();
                for (std::size_t d = 0; d < dim; ++d)
                {
                    particle.iCell[d] = box.lower[d] + cell(rng);
                    particle.delta[d] = unit(rng);
                }
                if (s > 0) // only the first population in the lower half
                    particle.iCell[0] = std::max(particle.iCell[0], box.upper[0] / 2);
                particle.weight = unit(rng);
                particle.v      = {unit(rng) + s, unit(rng) - s, unit(rng)};
            }
            this->fill(pop.n, 0.);
            for (auto const c : {Component::X, Component::Y, Component::Z})
                this->fill(pop.F(c), 0.);
            interpolator(makeIndexRange(array), pop.n, pop.F, this->layout);
        }
        this->sumMoments(*ions);

        auto sum = std::array{0., 0., 0.}, sumAbs = std::array{0., 0., 0.};
        for (std::size_t s = 0; s < charges.size(); ++s)
        {
            this->fields(ions->pops[s], *ions);
            PushFields<typename TestFixture::YeeFields> const fields{yee, &this->K};
            for (auto const& particle : particles[s])
            {
                auto const [pE, pB] = interpolator(particle, fields, this->layout);
                for (std::size_t c = 0; c < 3; ++c)
                {
                    auto const kick = charges[s] * particle.weight * pE[c];
                    sum[c] += kick;
                    sumAbs[c] += std::abs(kick);
                }
            }
        }
        for (std::size_t c = 0; c < 3; ++c)
        {
            EXPECT_GT(sumAbs[c], 0.1);
            EXPECT_LT(std::abs(sum[c]), 1e-13 * sumAbs[c]);
        }
    }
}



/* Two uniform counterstreams, q = m = 1, n = 1/2 each, V = +v and -v: the ion flux is zero and
 * each population feels -eta V_s, so v(t) = v0 exp(-eta t). E holds eta J (Ohm's law, no other
 * term here), which the ions must not feel: Es + K = -eta V_s whatever J.
 * One step, as the solver does it: a trial push from the time-n moments (its terms are kept),
 * then the real push from the time-n velocity with the average of the kept terms and of those of
 * the predicted moments. With x = eta dt: trial v (1 - x), real v (1 - x + x^2 / 2) (midpoint).
 * Pushing the real particles with the predicted terms alone gives v (1 - x + x^2): first order.
 */
TYPED_TEST(IonFrictionTest, CounterstreamsDecayAtSecondOrderInTime)
{
    auto constexpr eta = TestFixture::eta;
    auto const v0      = 0.4;
    auto const Jv      = std::array{0.3, -0.25, 0.6};

    auto const ionsPtr = this->ions({1., 1.});
    auto& ions         = *ionsPtr;
    for (auto& pop : ions.pops)
        this->fill(pop.n, 0.5);
    for (std::size_t c = 0; c < 3; ++c)
    {
        this->fill(this->J(static_cast<Component>(c)), Jv[c]);
        this->fill(this->E(static_cast<Component>(c)), eta * Jv[c]);
    }

    auto K = std::array{this->vector("K0", HybridQuantity::Vector::V),
                        this->vector("K1", HybridQuantity::Vector::V)};

    // the moments of velocities v (+v, -v along every axis)
    auto const setMoments = [&](std::array<double, 2> const& v) {
        for (std::size_t s = 0; s < 2; ++s)
            for (auto const c : {Component::X, Component::Y, Component::Z})
                this->fill(ions.pops[s].F(c), 0.5 * v[s]);
        this->sumMoments(ions);
    };

    // dv_s/dt = Es + K (q = m = 1, no B), the same along every axis and on every node; Q = 0
    auto const kick = [&](std::size_t const s, FrictionPush const push) {
        this->friction.populationField(ions.pops[s], ions, this->J, K[s], push);
        this->friction.yeeField(this->J, this->E, this->Es);
        auto const value = this->Es(Component::X).data()[0] + K[s](Component::X).data()[0];
        for (auto const c : {Component::X, Component::Y, Component::Z})
        {
            this->layout.evalOnGhostBox(this->Es(c), [&](auto const&... ijk) {
                EXPECT_NEAR(this->Es(c)(ijk...), 0., 1e-14);
            });
            this->layout.evalOnGhostBox(
                K[s](c), [&](auto const&... ijk) { EXPECT_NEAR(K[s](c)(ijk...), value, 1e-14); });
        }
        return value;
    };

    // one step from v; centered = false: the real push with the predicted terms alone
    auto const step = [&](std::array<double, 2> const& v, double const dt, bool const centered) {
        setMoments(v);
        std::array<double, 2> predicted;
        for (std::size_t s = 0; s < 2; ++s)
            predicted[s] = v[s] + dt * kick(s, FrictionPush::trial);

        setMoments(predicted);
        auto const real = centered ? FrictionPush::real : FrictionPush::trial;
        std::array<double, 2> next;
        for (std::size_t s = 0; s < 2; ++s)
            next[s] = v[s] + dt * kick(s, real);
        return next;
    };

    // one step: the midpoint formula
    {
        auto const dt = 0.1, x = eta * dt;
        auto const v = step({v0, -v0}, dt, true);
        EXPECT_NEAR(v[0], v0 * (1 - x + x * x / 2), 1e-14);
        EXPECT_NEAR(v[1], -v0 * (1 - x + x * x / 2), 1e-14);
        auto const vOld = step({v0, -v0}, dt, false);
        EXPECT_NEAR(vOld[0], v0 * (1 - x + x * x), 1e-14);
    }

    // timestep refinement up to t = 1: the error is divided by 4 when dt is halved (by 2 for the
    // predicted terms alone)
    auto const error = [&](int const nSteps, bool const centered) {
        std::array<double, 2> v{v0, -v0};
        for (int i = 0; i < nSteps; ++i)
            v = step(v, 1. / nSteps, centered);
        auto const exact = v0 * std::exp(-eta);
        EXPECT_NEAR(v[0], -v[1], 1e-14);
        return std::abs(v[0] - exact);
    };
    for (int const nSteps : {10, 20, 40})
    {
        auto const ratio = error(nSteps, true) / error(2 * nSteps, true);
        EXPECT_GT(ratio, 3.8);
        EXPECT_LT(ratio, 4.2);
        auto const ratioOld = error(nSteps, false) / error(2 * nSteps, false);
        EXPECT_GT(ratioOld, 1.8);
        EXPECT_LT(ratioOld, 2.2);
    }
}



// yeeField takes back exactly what Ohm's law added: Ohm's E with eta J + eta Q, minus them, is
// Ohm's E without resistivity, at each E point. J and Q are noisy: Q read from the moment nodes
// with any other projection than Ohm's would not cancel
TYPED_TEST(IonFrictionTest, YeeFieldTakesBackWhatOhmAdded)
{
    using Ohm_t = Ohm<typename TestFixture::GridLayout_t>;

    auto const ions = this->ions({1., 2., 1.});
    IonDrift::drift(*ions, this->Q);

    auto const Ve           = this->vector("Ve", HybridQuantity::Vector::V);
    auto const pressureTerm = this->vector("pressureTerm", HybridQuantity::Vector::E);
    auto const B            = this->vector("B", HybridQuantity::Vector::B);
    auto ideal              = this->vector("ideal", HybridQuantity::Vector::E);
    for (auto const c : {Component::X, Component::Y, Component::Z})
    {
        this->fill(Ve(c), -1., 2., 60 + static_cast<int>(c));
        this->fill(pressureTerm(c), -1., 2., 70 + static_cast<int>(c));
        this->fill(B(c), -1., 2., 80 + static_cast<int>(c));
    }
    auto const ohm = [&](double const eta, auto& Enew) {
        Ohm_t{OhmInfo{eta, 0., HyperMode::constant}, this->layout}(ions->ne, Ve, pressureTerm, B,
                                                                   this->J, &this->Q, Enew);
    };
    ohm(0., ideal);
    ohm(TestFixture::eta, this->E);

    this->friction.yeeField(this->J, this->Q, this->E, this->Es);
    for (auto const c : {Component::X, Component::Y, Component::Z})
        this->layout.evalOnBox(this->Es(c), [&](auto const&... ijk) {
            EXPECT_NEAR(this->Es(c)(ijk...), ideal(c)(ijk...), 1e-13);
        });
}



// K reads J on its own moment node. J is linear in space, so its projection is exact; the ions are
// at rest, so only the J part is left: K_s = eta (1 - q_s w) J
TYPED_TEST(IonFrictionTest, PopulationFieldReadsJOnTheMomentNodes)
{
    auto const& layout = this->layout;
    auto const Jof     = [&](Component const c, auto const& field, auto const&... ijk) {
        auto const x
            = layout.fieldNodeCoordinates(field, layout.localToAMR(Point{ijk...}.as_signed()));
        auto value = 0.3 + 0.1 * static_cast<double>(c);
        for (std::size_t d = 0; d < TestFixture::dim; ++d)
            value += 0.2 * static_cast<double>(d + 1) * x[d];
        return value;
    };

    auto const ions = this->ions({1., 2.});
    for (auto& pop : ions->pops)
        for (auto const c : {Component::X, Component::Y, Component::Z})
            this->fill(pop.F(c), 0.);
    this->sumMoments(*ions);
    for (auto const c : {Component::X, Component::Y, Component::Z})
        layout.evalOnGhostBox(this->J(c), [&](auto const&... ijk) {
            this->J(c)(ijk...) = Jof(c, this->J(c), ijk...);
        });

    auto const& n1 = ions->pops[0].n;
    auto const& n2 = ions->pops[1].n;
    for (auto const& pop : ions->pops)
    {
        this->friction.populationField(pop, *ions, this->J, this->K, FrictionPush::trial);
        for (auto const c : {Component::X, Component::Y, Component::Z})
            EXPECT_LT(this->maxAbsInner(this->K(c),
                                        [&](auto... ijk) {
                                            auto const w = (n1(ijk...) + 2. * n2(ijk...))
                                                           / (n1(ijk...) + 4. * n2(ijk...));
                                            return this->K(c)(ijk...)
                                                   - TestFixture::eta * (1. - pop.q * w)
                                                         * Jof(c, this->K(c), ijk...);
                                        }),
                      1e-13);
    }
}



// the reductions above must fail on NaN: maxOrNaN keeps it, std::max would drop it
TEST(IonFrictionTestHelpers, MaxOrNaNKeepsNaN)
{
    using Fixture  = IonFrictionTest<std::pair<DimConst<1>, InterpConst<1>>>;
    auto const nan = std::numeric_limits<double>::quiet_NaN();
    auto const inf = std::numeric_limits<double>::infinity();
    EXPECT_TRUE(std::isnan(Fixture::maxOrNaN(0., nan)));
    EXPECT_TRUE(std::isnan(Fixture::maxOrNaN(nan, 0.)));
    EXPECT_TRUE(std::isnan(Fixture::maxOrNaN(0., inf)));
    EXPECT_EQ(Fixture::maxOrNaN(1., 2.), 2.);
    EXPECT_FALSE(Fixture::maxOrNaN(0., nan) < 1.); // EXPECT_LT on it fails
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
