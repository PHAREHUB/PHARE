#include "phare_core.hpp"
#include "simulator/simulator_def.hpp"

#include "core/numerics/ion_friction/ion_friction.hpp"
#include "core/numerics/ohm/ohm.hpp"

#include "tests/core/data/vecfield/test_vecfield_fixtures.hpp"

#include "gtest/gtest.h"

#include <cmath>
#include <limits>
#include <deque>
#include <memory>
#include <vector>

using namespace PHARE::core;


// the electric field seen by the ions of each population (IonFriction), against the friction
// force of ion_friction.hpp: F_s = eta q_s^2 n_e^2 / S (Ve - V_s), S = sum_k q_k^2 n_k,
// Ve = (sum_k q_k F_k - J) / n_e, n_e = sum_k q_k n_k. The fluxes F live on the E nodes (fluxE),
// the densities on the moment nodes
template<typename TypeInfo>
struct IonFrictionTest : public ::testing::Test
{
    static constexpr auto dim    = typename TypeInfo::first_type{}();
    static constexpr auto interp = typename TypeInfo::second_type{}();

    using GridLayout_t
        = PHARE::core::PHARE_Types<PHARE::SimOpts{dim, interp}>::Hybrid::GridLayout_t;
    using Grid_t     = Grid<NdArrayVector<dim>, HybridQuantity::Scalar>;
    using VecField_t = UsableVecField<dim>;

    static constexpr double eta = 0.7;

    // the test vector fields point to their own grids: built in place, never moved
    struct Pop
    {
        Pop(double const q_, GridLayout_t const& layout)
            : q{q_}
            , n{"n", HybridQuantity::Scalar::rho, layout.allocSize(HybridQuantity::Scalar::rho)}
            , F{"F", layout, HybridQuantity::Vector::J}
        {
        }

        double q;
        Grid_t n;
        VecField_t F;

        double charge() const { return q; }
        auto& particleDensity() const { return n; }
        auto& fluxE() const { return F; }
    };

    struct Ions
    {
        explicit Ions(GridLayout_t const& layout)
            : ne{"ne", HybridQuantity::Scalar::rho, layout.allocSize(HybridQuantity::Scalar::rho)}
            , Fq{"Fq", layout, HybridQuantity::Vector::J}
        {
        }

        std::deque<Pop> pops;
        Grid_t ne;
        VecField_t Fq;

        auto size() const { return pops.size(); }
        auto begin() const { return pops.begin(); }
        auto end() const { return pops.end(); }
        auto& chargeDensity() const { return ne; }
        auto& chargeFluxE() const { return Fq; }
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
            layout.evalOnGhostBox(
                ions.ne, [&](auto const&... ijk) { ions.ne(ijk...) += pop.q * pop.n(ijk...); });
            for (auto const c : {Component::X, Component::Y, Component::Z})
                layout.evalOnGhostBox(ions.Fq(c), [&](auto const&... ijk) {
                    ions.Fq(c)(ijk...) += pop.q * pop.F(c)(ijk...);
                });
        }
    }

    // zero density and flux of pop on every k-th node (k > 0), or everywhere (k = 1)
    void empty(Pop& pop, int const k) const
    {
        auto i = 0;
        layout.evalOnGhostBox(pop.n, [&](auto const&... ijk) {
            if (++i % k == 0)
                pop.n(ijk...) = 0.;
        });
        for (auto const c : {Component::X, Component::Y, Component::Z})
        {
            i = 0;
            layout.evalOnGhostBox(pop.F(c), [&](auto const&... ijk) {
                if (++i % k == 0)
                    pop.F(c)(ijk...) = 0.;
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

    // E and J noisy everywhere (only the shrunk ghost box of J is read)
    VecField_t E  = vector("E", HybridQuantity::Vector::E);
    VecField_t J  = vector("J", HybridQuantity::Vector::J);
    VecField_t Es = vector("Es", HybridQuantity::Vector::E);
    Grid_t S      = scalar("S"); // sum_k q_k^2 n_k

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
        layout.evalOnShrinkedGhostBox(where, ConstArray<std::uint32_t, dim>(1),
                                      [&](auto const&... ijk) {
                                          max = maxOrNaN(max, std::abs(value(ijk...)));
                                      });
        return max;
    }
};

using TypeInfos
    = testing::Types<std::pair<DimConst<1>, InterpConst<1>>, std::pair<DimConst<2>, InterpConst<1>>,
                     std::pair<DimConst<3>, InterpConst<1>>,
                     std::pair<DimConst<1>, InterpConst<2>>>;

TYPED_TEST_SUITE(IonFrictionTest, TypeInfos);



// one population: the ions feel E - eta J, whatever their charge and moments
TYPED_TEST(IonFrictionTest, OnePopulationFeelsEMinusEtaJ)
{
    for (auto const q : {1., 2.})
    {
        auto const ionsPtr = this->ions({q});
        auto const& ions   = *ionsPtr;
        IonFriction<typename TestFixture::GridLayout_t> const friction{this->layout,
                                                                       TestFixture::eta};
        IonDrift::chargeSquaredDensity(ions, this->S);
        friction(ions.pops[0], ions, this->S, this->J, this->E, this->Es);

        for (auto const c : {Component::X, Component::Y, Component::Z})
            EXPECT_LT(this->maxAbsInner(this->Es(c),
                                        [&](auto... ijk) {
                                            return this->Es(c)(ijk...)
                                                   - (this->E(c)(ijk...)
                                                      - TestFixture::eta * this->J(c)(ijk...));
                                        }),
                      1e-13);
    }
}



// a single population takes the short path: S and the moments are never read
TYPED_TEST(IonFrictionTest, OnePopulationDoesNotReadMoments)
{
    auto const ionsPtr = this->ions({1.});
    auto& ions         = *ionsPtr;
    auto const nan     = std::numeric_limits<double>::quiet_NaN();
    this->fill(this->S, nan);
    this->fill(ions.pops[0].n, nan);
    this->fill(ions.ne, nan);
    for (auto const c : {Component::X, Component::Y, Component::Z})
    {
        this->fill(ions.pops[0].F(c), nan);
        this->fill(ions.Fq(c), nan);
    }

    IonFriction<typename TestFixture::GridLayout_t> const friction{this->layout, TestFixture::eta};
    friction(ions.pops[0], ions, this->S, this->J, this->E, this->Es);

    for (auto const c : {Component::X, Component::Y, Component::Z})
        EXPECT_LT(this->maxAbsInner(this->Es(c),
                                    [&](auto... ijk) {
                                        return this->Es(c)(ijk...)
                                               - (this->E(c)(ijk...)
                                                  - TestFixture::eta * this->J(c)(ijk...));
                                    }),
                  1e-14);
}



// eta varying in space (damping layer): one population feels E - eta(x) J at each E point
TYPED_TEST(IonFrictionTest, OnePopulationFeelsLocalEta)
{
    auto const ionsPtr = this->ions({1.});
    auto const& ions   = *ionsPtr;
    auto const etaAt   = [](auto const& /*Ec*/, auto const& i, auto const&... /*jk*/) {
        return 0.1 + 0.05 * static_cast<double>(i);
    };
    IonFriction<typename TestFixture::GridLayout_t, decltype(etaAt)> const friction{this->layout,
                                                                                    etaAt};
    IonDrift::chargeSquaredDensity(ions, this->S);
    friction(ions.pops[0], ions, this->S, this->J, this->E, this->Es);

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

        IonFriction<typename TestFixture::GridLayout_t> const friction{this->layout,
                                                                       TestFixture::eta};
        IonDrift::chargeSquaredDensity(ions, this->S);

        auto total = std::array{0., 0., 0.};
        for (std::size_t s = 0; s < cs.q.size(); ++s)
        {
            friction(ions.pops[s], ions, this->S, this->J, this->E, this->Es);
            for (std::size_t c = 0; c < 3; ++c)
            {
                auto const comp     = static_cast<Component>(c);
                auto const Ve       = (Fq[c] - Jv[c]) / ne;
                auto const expected = TestFixture::eta * cs.q[s] * cs.q[s] * ne * ne / S
                                      * (Ve - cs.V[s][c]); // force on one ion
                // E = 0 here: the force on one ion is q_s Es, on the whole ghost box
                auto maxError = 0.;
                this->layout.evalOnGhostBox(this->Es(comp), [&](auto const&... ijk) {
                    maxError = TestFixture::maxOrNaN(
                        maxError, std::abs(cs.q[s] * this->Es(comp)(ijk...) - expected));
                });
                EXPECT_LT(maxError, 1e-13);
                total[c] += cs.n[s] * expected;
            }
        }

        // D by hand, and by IonDrift::drift (Q on the E nodes of the domain)
        auto D = std::array{0., 0., 0.};
        for (std::size_t s = 0; s < cs.q.size(); ++s)
            for (std::size_t c = 0; c < 3; ++c)
                D[c] += TestFixture::eta * ne / S * cs.q[s] * cs.q[s] * cs.n[s]
                        * (cs.V[s][c] - Fq[c] / ne);
        auto Q = this->vector("Q", HybridQuantity::Vector::J);
        IonDrift::drift(this->layout, ions, Q);
        for (std::size_t c = 0; c < 3; ++c)
        {
            auto const comp = static_cast<Component>(c);
            auto maxError   = 0.;
            this->layout.evalOnBox(Q(comp), [&](auto const&... ijk) {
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
    this->empty(ions.pops[0], 1);
    this->empty(ions.pops[1], 3);
    this->sumMoments(ions);

    IonFriction<typename TestFixture::GridLayout_t> const friction{this->layout, TestFixture::eta};
    IonDrift::chargeSquaredDensity(ions, this->S);
    for (auto const& pop : ions.pops)
    {
        friction(pop, ions, this->S, this->J, this->E, this->Es);
        for (auto const c : {Component::X, Component::Y, Component::Z})
            this->layout.evalOnGhostBox(this->Es(c), [&](auto const&... ijk) {
                EXPECT_TRUE(std::isfinite(this->Es(c)(ijk...)));
            });
    }

    // all populations empty: E is left as it is
    auto const vacuumPtr = this->ions({1., 2.});
    auto& vacuum         = *vacuumPtr;
    for (auto& pop : vacuum.pops)
        this->empty(pop, 1);
    this->sumMoments(vacuum);
    IonDrift::chargeSquaredDensity(vacuum, this->S);
    friction(vacuum.pops[0], vacuum, this->S, this->J, this->E, this->Es);
    for (auto const c : {Component::X, Component::Y, Component::Z})
        this->layout.evalOnGhostBox(this->Es(c), [&](auto const&... ijk) {
            EXPECT_EQ(this->Es(c)(ijk...), this->E(c)(ijk...));
        });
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



// Q stays finite on nodes without ions, and is zero where there is no ion at all
TYPED_TEST(IonFrictionTest, IonDriftIsZeroInVacuum)
{
    auto Q = this->vector("Q", HybridQuantity::Vector::J);

    auto const someEmptyPtr = this->ions({1., 2.});
    auto& someEmpty         = *someEmptyPtr;
    for (auto& pop : someEmpty.pops)
        this->empty(pop, 4);
    this->sumMoments(someEmpty);
    IonDrift::drift(this->layout, someEmpty, Q);
    for (auto const c : {Component::X, Component::Y, Component::Z})
        this->layout.evalOnBox(
            Q(c), [&](auto const&... ijk) { EXPECT_TRUE(std::isfinite(Q(c)(ijk...))); });

    auto const vacuumPtr = this->ions({1., 2.});
    auto& vacuum         = *vacuumPtr;
    for (auto& pop : vacuum.pops)
        this->empty(pop, 1);
    this->sumMoments(vacuum);
    IonDrift::drift(this->layout, vacuum, Q);
    for (auto const c : {Component::X, Component::Y, Component::Z})
        this->layout.evalOnBox(Q(c), [&](auto const&... ijk) { EXPECT_EQ(Q(c)(ijk...), 0.); });
}



// noisy moments, mixed charges: at each E node of the domain, the friction on all the ions,
// sum_s n_s q_s (Es - E) with n_s averaged to the node, is - n_e eta (J + Q): the reaction of the
// resistive and drift terms of Ohm's law, node by node
TYPED_TEST(IonFrictionTest, FrictionOnAllIonsIsTheReactionOfOhmNodeByNode)
{
    using GridLayout_t = TestFixture::GridLayout_t;
    using Scalar       = HybridQuantity::Scalar;
    constexpr auto dim = TestFixture::dim;

    auto const ionsPtr = this->ions({1., 2., 1.});
    auto const& ions   = *ionsPtr;
    IonFriction<GridLayout_t> const friction{this->layout, TestFixture::eta};
    IonDrift::chargeSquaredDensity(ions, this->S);
    auto Q = this->vector("Q", HybridQuantity::Vector::J);
    IonDrift::drift(this->layout, ions, Q);

    auto total = this->vector("total", HybridQuantity::Vector::E);
    for (auto const c : {Component::X, Component::Y, Component::Z})
        this->fill(total(c), 0.);

    auto const addPopulation = [&]<auto component, auto eQty>(auto const& pop) {
        auto& Tc = total(component);
        this->layout.evalOnBox(Tc, [&](auto const&... ijk) {
            auto const nsOnE
                = GridLayout_t::template project<Scalar::rho, eQty>(pop.n, MeshIndex<dim>{ijk...});
            Tc(ijk...)
                += nsOnE * pop.q * (this->Es(component)(ijk...) - this->E(component)(ijk...));
        });
    };
    for (auto const& pop : ions.pops)
    {
        friction(pop, ions, this->S, this->J, this->E, this->Es);
        addPopulation.template operator()<Component::X, Scalar::Ex>(pop);
        addPopulation.template operator()<Component::Y, Scalar::Ey>(pop);
        addPopulation.template operator()<Component::Z, Scalar::Ez>(pop);
    }

    auto const check = [&]<auto component, auto eQty>() {
        auto& Tc      = total(component);
        auto maxError = 0., maxValue = 0.;
        this->layout.evalOnBox(Tc, [&](auto const&... ijk) {
            auto const neOnE = GridLayout_t::template project<Scalar::rho, eQty>(
                ions.ne, MeshIndex<dim>{ijk...});
            auto const expected
                = -neOnE * TestFixture::eta * (this->J(component)(ijk...) + Q(component)(ijk...));
            maxError = TestFixture::maxOrNaN(maxError, std::abs(Tc(ijk...) - expected));
            maxValue = TestFixture::maxOrNaN(maxValue, std::abs(expected));
        });
        EXPECT_GT(maxValue, 0.1);
        EXPECT_LT(maxError, 1e-13 * maxValue);
    };
    check.template operator()<Component::X, Scalar::Ex>();
    check.template operator()<Component::Y, Scalar::Ey>();
    check.template operator()<Component::Z, Scalar::Ez>();
}



// noisy moments, mixed charges: the trial terms W and P give the same field as operator(), and
// the real push with unchanged moments gives it again (average of two equal terms)
TYPED_TEST(IonFrictionTest, KeptTermsGiveTheSameField)
{
    auto const ionsPtr = this->ions({1., 2., 1.});
    auto const& ions   = *ionsPtr;
    IonFriction<typename TestFixture::GridLayout_t> const friction{this->layout,
                                                                   TestFixture::eta};
    IonDrift::chargeSquaredDensity(ions, this->S);
    auto W  = this->vector("W", HybridQuantity::Vector::E);
    auto P  = this->vector("P", HybridQuantity::Vector::E);
    auto Es = this->vector("EsFromTerms", HybridQuantity::Vector::E);

    for (auto const push : {FrictionPush::trial, FrictionPush::real})
    {
        friction.weight(ions, this->S, W, push);
        for (auto const& pop : ions.pops)
        {
            if (push == FrictionPush::trial)
                friction.populationTerm(pop, ions, this->S, P, push);
            else // P must hold the trial terms of this population
            {
                friction.populationTerm(pop, ions, this->S, P, FrictionPush::trial);
                friction.populationTerm(pop, ions, this->S, P, push);
            }
            friction(pop, ions, this->S, this->J, this->E, this->Es);
            friction.field(pop.charge(), W, P, this->J, this->E, Es);
            for (auto const c : {Component::X, Component::Y, Component::Z})
            {
                auto maxError = 0.;
                this->layout.evalOnGhostBox(Es(c), [&](auto const&... ijk) {
                    maxError = TestFixture::maxOrNaN(
                        maxError, std::abs(Es(c)(ijk...) - this->Es(c)(ijk...)));
                });
                EXPECT_LT(maxError, 1e-14);
            }
        }
    }
}



/* Two uniform counterstreams, q = m = 1, n = 1/2 each, V = +v and -v: the ion flux is zero and
 * each population feels -eta V_s, so v(t) = v0 exp(-eta t). E holds eta J (Ohm's law, no other
 * term here), which the ions must not feel: Es = -eta V_s whatever J.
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

    IonFriction<typename TestFixture::GridLayout_t> const friction{this->layout, eta};
    auto W = this->vector("W", HybridQuantity::Vector::E);
    auto P = std::array{this->vector("P0", HybridQuantity::Vector::E),
                        this->vector("P1", HybridQuantity::Vector::E)};

    // the moments of velocities v (+v, -v along every axis)
    auto const setMoments = [&](std::array<double, 2> const& v) {
        for (std::size_t s = 0; s < 2; ++s)
            for (auto const c : {Component::X, Component::Y, Component::Z})
                this->fill(ions.pops[s].F(c), 0.5 * v[s]);
        this->sumMoments(ions);
        IonDrift::chargeSquaredDensity(ions, this->S);
    };

    // dv_s/dt = Es (q = m = 1, no B), the same along every axis and on every node
    auto const kick = [&](std::size_t const s, FrictionPush const push) {
        friction.populationTerm(ions.pops[s], ions, this->S, P[s], push);
        friction.field(1., W, P[s], this->J, this->E, this->Es);
        auto value = std::numeric_limits<double>::quiet_NaN(); // on the first node
        for (auto const c : {Component::X, Component::Y, Component::Z})
            this->layout.evalOnGhostBox(this->Es(c), [&](auto const&... ijk) {
                if (std::isnan(value))
                    value = this->Es(c)(ijk...);
                EXPECT_NEAR(this->Es(c)(ijk...), value, 1e-14);
            });
        return value;
    };

    // one step from v; centered = false: the real push with the predicted terms alone
    auto const step = [&](std::array<double, 2> const& v, double const dt, bool const centered) {
        setMoments(v);
        friction.weight(ions, this->S, W, FrictionPush::trial);
        std::array<double, 2> predicted;
        for (std::size_t s = 0; s < 2; ++s)
            predicted[s] = v[s] + dt * kick(s, FrictionPush::trial);

        setMoments(predicted);
        auto const real = centered ? FrictionPush::real : FrictionPush::trial;
        friction.weight(ions, this->S, W, real);
        std::array<double, 2> next;
        for (std::size_t s = 0; s < 2; ++s)
            next[s] = v[s] + dt * kick(s, real);
        return next;
    };

    // one step: the midpoint formula
    {
        auto const dt = 0.1, x = eta * dt;
        auto const v  = step({v0, -v0}, dt, true);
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



// the reductions above must fail on NaN: maxOrNaN keeps it, std::max would drop it
TEST(IonFrictionTestHelpers, MaxOrNaNKeepsNaN)
{
    using Fixture    = IonFrictionTest<std::pair<DimConst<1>, InterpConst<1>>>;
    auto const nan   = std::numeric_limits<double>::quiet_NaN();
    auto const inf   = std::numeric_limits<double>::infinity();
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
