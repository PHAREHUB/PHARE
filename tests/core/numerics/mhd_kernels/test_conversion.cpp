// Primitive to conservative conversion and back, ideal and non-ideal fluxes of a state.

#include "mhd_kernels.hpp"

#include "gtest/gtest.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <random>
#include <type_traits>
#include <vector>

namespace PHARE::core::mhd_kernels
{
template<typename Dim>
struct ConversionTest : ::testing::Test
{
    static constexpr std::size_t dim = Dim::value;

    ConversionTest()
    {
        std::mt19937 gen{1};
        fillPrimitives(layout, state, gen);
        fillRandom(layout, state.P, gen, -0.1, 2.); // there is no pressure floor
    }

    // B at the cell centers: mean of the two faces where B is face-centered
    double centeredB(std::size_t const c, MeshIndex<dim> const index) const
    {
        auto const& Bc = state.B[c];
        return c < dim ? 0.5 * (Bc(index) + Bc(shifted<dim>(index, c, 1))) : Bc(index);
    }

    Layout_t<dim, WENOZ> layout = makeLayout<dim, WENOZ>();
    State<dim> state{layout};
};

using Dimensions = ::testing::Types<std::integral_constant<std::size_t, 1>,
                                    std::integral_constant<std::size_t, 2>,
                                    std::integral_constant<std::size_t, 3>>;
TYPED_TEST_SUITE(ConversionTest, Dimensions);


TYPED_TEST(ConversionTest, conservativeVariablesOnTheGhostBox)
{
    auto constexpr dim = TestFixture::dim;
    auto& s            = this->state;
    toConservative(this->layout, s);

    this->layout.evalOnGhostBox(s.rho, [&](auto const&... ijk) {
        MeshIndex<dim> const index{ijk...};
        double kinetic = 0., magnetic = 0.;
        for (std::size_t c = 0; c < 3; ++c)
        {
            EXPECT_DOUBLE_EQ(s.rhoV[c](index), s.rho(index) * s.V[c](index));
            kinetic += s.rho(index) * std::pow(s.V[c](index), 2) / 2.;
            magnetic += std::pow(this->centeredB(c, index), 2) / 2.;
        }
        // gamma = 1.4
        EXPECT_NEAR(s.Etot(index), 2.5 * s.P(index) + kinetic + magnetic, 1e-14);
    });
}

TYPED_TEST(ConversionTest, roundTripOnTheGhostBox)
{
    auto& s = this->state;
    toConservative(this->layout, s);

    std::vector<double> expected, actual;
    auto const collect = [&](auto& values) {
        for (auto* field : {&s.V[0], &s.V[1], &s.V[2], &s.P})
            this->layout.evalOnGhostBox(*field, [&](auto const&... ijk) {
                values.push_back((*field)(ijk...));
                (*field)(ijk...) = nan;
            });
    };
    collect(expected);
    toPrimitive(this->layout, s);
    collect(actual);

    ASSERT_EQ(actual.size(), expected.size());
    for (std::size_t i = 0; i < actual.size(); ++i)
        EXPECT_NEAR(actual[i], expected[i], 1e-14);
}


Values8 const someState{2., 1., -2., 3., 0.5, 4., -1.5, 0.75};

TEST(ConservativeState, referenceValues)
{
    // rho v^2 / 2 = 14, B^2 / 2 = 9.25, p / (gamma - 1) = 1.875
    Values8 const expected{2., 2., -4., 6., 0.5, 4., -1.5, 25.125};
    auto const actual = conservative(someState);
    for (std::size_t i = 0; i < 8; ++i)
        EXPECT_DOUBLE_EQ(actual[i], expected[i]);

    auto const rhoV = momentum(someState[0], {someState[1], someState[2], someState[3]});
    for (std::size_t c = 0; c < 3; ++c)
        EXPECT_DOUBLE_EQ(rhoV[c], expected[1 + c]);
}

TEST(IdealFlux, alongX)
{
    // total pressure 10, v.B = -12
    Values8 const expected{2.,                        //
                           2. + 10. - 0.25,           // rho vx vx + p* - Bx Bx
                           -4. - 2.,                  // rho vx vy - Bx By
                           6. + 0.75,                 // rho vx vz - Bx Bz
                           0.,                        //
                           4. + 1.,                   // By vx - Bx vy
                           -1.5 - 1.5,                // Bz vx - Bx vz
                           25.125 + 10. + 0.5 * 12.}; // (E + p*) vx - Bx v.B
    auto const actual = idealFlux(someState, 0);
    for (std::size_t i = 0; i < 8; ++i)
        EXPECT_NEAR(actual[i], expected[i], 1e-13) << "component " << i;
}

TEST(IdealFlux, isTheSameAlongEveryAxis)
{
    auto state = someState, expected = idealFlux(someState, 0);
    for (std::size_t direction : {1, 2})
    {
        state             = rotated(state);
        expected          = rotated(expected);
        auto const actual = idealFlux(state, direction);
        for (std::size_t i = 0; i < 8; ++i)
            EXPECT_NEAR(actual[i], expected[i], 1e-13) << "component " << i;
    }
}

// dB/dt = -curl E is a flux n x E of B, and the energy flux is E x B. The components of E and B
// normal to the face are not used: they are not defined there.
TEST(NonIdealFlux, addsTheElectricFieldAndPoyntingFluxes)
{
    Vec3 const E{0.3, -0.7, 1.1}, B{2., 3., 5.};
    auto const cross = [](Vec3 const& a, Vec3 const& b) {
        return Vec3{a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
                    a[0] * b[1] - a[1] * b[0]};
    };
    Values8 const ideal{1., 2., 3., 4., 5., 6., 7., 8.};

    for (std::size_t direction = 0; direction < 3; ++direction)
    {
        Vec3 normal{}, faceE = E, faceB = B;
        normal[direction] = 1.;
        faceE[direction] = faceB[direction] = nan;

        auto expected = ideal, actual = ideal;
        for (std::size_t c = 0; c < 3; ++c)
            expected[4 + c] += cross(normal, E)[c];
        expected[7] += cross(E, B)[direction];

        addNonIdealFlux(faceE, faceB, direction, actual);
        for (std::size_t i = 0; i < 8; ++i)
            EXPECT_NEAR(actual[i], expected[i], 1e-14)
                << "direction " << direction << " component " << i;
    }
}

} // namespace PHARE::core::mhd_kernels
