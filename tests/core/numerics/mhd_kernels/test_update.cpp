// Finite volume update and combination of the Runge-Kutta stages.

#include "mhd_kernels.hpp"

#include "gtest/gtest.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <random>
#include <tuple>
#include <type_traits>

namespace PHARE::core::mhd_kernels
{
template<typename Dim>
struct UpdateTest : ::testing::Test
{
    static constexpr std::size_t dim = Dim::value;

    UpdateTest()
    {
        for (auto* s : {&state, &other, &third})
            for (auto* field : conserved(*s))
                fillRandom(layout, *field, gen, -1., 1.);
    }

    static auto conserved(State<dim>& s)
    {
        return std::array{&s.rho,  &s.rhoV[0], &s.rhoV[1], &s.rhoV[2],
                          &s.B[0], &s.B[1],    &s.B[2],    &s.Etot};
    }

    void expectOnDomain(auto const& actual, auto const& expectedAt)
    {
        layout.evalOnBox(actual, [&](auto const&... ijk) {
            EXPECT_NEAR(actual(ijk...), expectedAt(MeshIndex<dim>{ijk...}), roundOff);
        });
    }

    std::mt19937 gen{5};
    Layout_t<dim, LinearVanLeer> layout = makeLayout<dim, LinearVanLeer>();
    State<dim> state{layout}, other{layout}, third{layout}, updated{layout};
};

using Dimensions = ::testing::Types<std::integral_constant<std::size_t, 1>,
                                    std::integral_constant<std::size_t, 2>,
                                    std::integral_constant<std::size_t, 3>>;
TYPED_TEST_SUITE(UpdateTest, Dimensions);


// what crosses a face during dt leaves the cell below it and enters the cell above it
TYPED_TEST(UpdateTest, facesExchangeTheirFluxBetweenTheirTwoCells)
{
    auto constexpr dim = TestFixture::dim;
    double const dt    = 0.03;
    Fluxes<dim> fluxes{this->layout};
    for (std::size_t direction = 0; direction < dim; ++direction)
        for (std::size_t i : storedFluxes)
            fillRandom(this->layout, *fluxes.components(direction)[i], this->gen, -1., 1.);

    finiteVolumeUpdate(this->layout, this->state, this->updated, fluxes, dt);
    // the integrators also update a state in place
    auto const before = this->conserved(this->state), expected = this->conserved(this->other);
    for (std::size_t i = 0; i < 8; ++i)
        expected[i]->copyData(*before[i]);
    finiteVolumeUpdate(this->layout, this->state, this->state, fluxes, dt);

    for (std::size_t i : {0, 1, 2, 3, 7})
        for (std::size_t direction = 0; direction < dim; ++direction)
        {
            auto const& flux = *fluxes.components(direction)[i];
            this->layout.evalOnBox(flux, [&](auto const&... ijk) {
                MeshIndex<dim> const above{ijk...};
                double const exchanged = dt * flux(above) / this->layout.meshSize()[direction];
                (*expected[i])(above) += exchanged;
                (*expected[i])(shifted<dim>(above, direction, -1)) -= exchanged;
            });
        }
    // the magnetic field is left to the constrained transport
    for (std::size_t i = 0; i < 8; ++i)
        this->expectOnDomain(*before[i], *expected[i]);
    auto const after = this->conserved(this->updated);
    for (std::size_t i : {0, 1, 2, 3, 7})
        this->expectOnDomain(*after[i], *expected[i]);
}

// on the domain only: the ghosts are filled on their own, at the time of the stage
TYPED_TEST(UpdateTest, stagesAreCombinedOnTheDomain)
{
    using State_t = State<TestFixture::dim>;
    using Term    = std::tuple<double, State_t&>;

    combineStates(this->layout, this->updated, Term{0.75, this->state}, Term{0.25, this->other},
                  Term{-0.5, this->third});

    auto const a = this->conserved(this->state), b = this->conserved(this->other),
               c = this->conserved(this->third), result = this->conserved(this->updated);
    for (std::size_t i = 0; i < 8; ++i)
    {
        this->expectOnDomain(*result[i], [&](auto const& index) {
            return 0.75 * (*a[i])(index) + 0.25 * (*b[i])(index)-0.5 * (*c[i])(index);
        });
        std::size_t domain = 0, written = 0;
        this->layout.evalOnBox(*result[i], [&](auto const&...) { ++domain; });
        this->layout.evalOnGhostBox(*result[i], [&](auto const&... ijk) {
            written += not std::isnan((*result[i])(ijk...));
        });
        EXPECT_EQ(written, domain);
    }
}

TYPED_TEST(UpdateTest, fluxesOfTheStagesAreAccumulated)
{
    auto constexpr dim = TestFixture::dim;
    Fluxes<dim> total{this->layout}, first{this->layout}, second{this->layout};
    for (std::size_t direction = 0; direction < dim; ++direction)
        for (auto* fluxes : {&first, &second})
            for (std::size_t i : storedFluxes)
                fillRandom(this->layout, *fluxes->components(direction)[i], this->gen, -1., 1.);

    resetFluxes(total);
    accumulateFluxes(total, first, 0.25);
    accumulateFluxes(total, second, 2. / 3.);

    for (std::size_t direction = 0; direction < dim; ++direction)
        for (std::size_t i : storedFluxes)
            this->expectOnDomain(*total.components(direction)[i], [&](auto const& index) {
                return 0.25 * (*first.components(direction)[i])(index)
                       + 2. / 3. * (*second.components(direction)[i])(index);
            });
}

} // namespace PHARE::core::mhd_kernels
