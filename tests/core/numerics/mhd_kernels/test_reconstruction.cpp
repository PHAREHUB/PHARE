// Slope limiters and reconstructions. A stencil is u[0..5], the face lies between u[2] and u[3].

#include "mhd_kernels.hpp"

#include "gtest/gtest.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <random>

namespace PHARE::core::mhd_kernels
{
using Stencil = std::array<double, 6>;


TEST(MinMod, isTheSmallestSlopeWhenAllSignsAgreeAndZeroOtherwise)
{
    EXPECT_EQ(minmod(2., 3.), 2.);
    EXPECT_EQ(minmod(3., 2.), 2.);
    EXPECT_EQ(minmod(-2., -3.), -2.);
    EXPECT_EQ(minmod(-3., -2.), -2.);
    for (auto const& [a, b] :
         {std::array{-1., 2.}, {1., -2.}, {0., 2.}, {2., 0.}, {0., -2.}, {-2., 0.}})
        EXPECT_EQ(minmod(a, b), 0.);

    for (double const sign : {-1., 1.})
        for (std::size_t smallest = 0; smallest < 4; ++smallest)
        {
            std::array<double, 4> s{4. * sign, 5. * sign, 6. * sign, 7. * sign};
            s[smallest] = sign;
            EXPECT_EQ(minmod(s[0], s[1], s[2], s[3]), sign);
            s[smallest] = -sign;
            EXPECT_EQ(minmod(s[0], s[1], s[2], s[3]), 0.);
        }
}

TEST(VanLeer, isTheHarmonicMeanWhenSignsAgreeAndZeroOtherwise)
{
    EXPECT_DOUBLE_EQ(vanLeer(1., 3.), 1.5);
    EXPECT_DOUBLE_EQ(vanLeer(3., 1.), 1.5);
    EXPECT_DOUBLE_EQ(vanLeer(-1., -3.), -1.5);
    for (auto const& [a, b] : {std::array{-1., 3.}, {1., -3.}, {0., 3.}, {3., 0.}, {0., 0.}})
        EXPECT_EQ(vanLeer(a, b), 0.);
}


// cell averages of the primitive's derivative over unit cells, the face at x
template<typename Primitive>
Stencil cellAverages(Primitive const& primitive, double const x, double const h = 1.)
{
    Stencil u;
    for (int k = 0; k < 6; ++k)
        u[k] = (primitive(x + (k - 2) * h) - primitive(x + (k - 3) * h)) / h;
    return u;
}

template<typename Scheme_t, int exactDegree_, int order_>
struct Expected
{
    using scheme                     = Scheme_t;
    static constexpr int exactDegree = exactDegree_; // highest polynomial reproduced exactly
    static constexpr int order       = order_;
};

template<typename Param>
struct ReconstructionTest : ::testing::Test
{
};

using Schemes = ::testing::Types<Expected<Constant, 0, 1>, Expected<LinearVanLeer, 1, 2>,
                                 Expected<LinearMinMod, 1, 2>, Expected<WENO3, 1, 3>,
                                 Expected<WENOZ, 2, 5>, Expected<MP5, 4, 5>>;
TYPED_TEST_SUITE(ReconstructionTest, Schemes);


TYPED_TEST(ReconstructionTest, declaresItsStencilWidth)
{
    EXPECT_EQ(stencilWidth<typename TypeParam::scheme>,
              declaredStencilWidth<typename TypeParam::scheme>);
}

TYPED_TEST(ReconstructionTest, reproducesPolynomials)
{
    for (int degree = 0; degree <= TypeParam::exactDegree; ++degree)
        for (double const sign : {-1., 1.})
        {
            double const x       = 8.; // no extremum in the stencil
            auto const primitive = [&](double y) { return sign * std::pow(y, degree + 1); };
            auto const exact     = sign * (degree + 1) * std::pow(x, degree);
            auto const [L, R] = reconstruct<typename TypeParam::scheme>(cellAverages(primitive, x));
            // round-off of the averages: differences of the primitive at x + 3
            double const tolerance = 1e-14 * std::pow(x + 3, degree + 1);
            EXPECT_NEAR(L, exact, tolerance) << "degree " << degree;
            EXPECT_NEAR(R, exact, tolerance) << "degree " << degree;
        }
}

TYPED_TEST(ReconstructionTest, convergesAtTheDesignOrder)
{
    auto const errors = [](double const h) {
        double const x    = 0.3;
        auto const [L, R] = reconstruct<typename TypeParam::scheme>(
            cellAverages([](double y) { return std::exp(y); }, x, h));
        return std::array{std::abs(L - std::exp(x)), std::abs(R - std::exp(x))};
    };
    auto const coarse = errors(0.08), fine = errors(0.04);
    for (std::size_t side = 0; side < 2; ++side)
        EXPECT_NEAR(std::log2(coarse[side] / fine[side]), TypeParam::order, 0.25);
}

TYPED_TEST(ReconstructionTest, isMirrorSymmetric)
{
    std::mt19937 gen{42};
    std::uniform_real_distribution<double> dist{-1., 1.};
    for (int n = 0; n < 200; ++n)
    {
        Stencil u, mirrored;
        for (auto& value : u)
            value = dist(gen);
        std::reverse_copy(u.begin(), u.end(), mirrored.begin());
        auto const [L, R]                 = reconstruct<typename TypeParam::scheme>(u);
        auto const [mirroredL, mirroredR] = reconstruct<typename TypeParam::scheme>(mirrored);
        EXPECT_NEAR(mirroredL, R, roundOff);
        EXPECT_NEAR(mirroredR, L, roundOff);
    }
}

// Rough data, where the nonlinear weights are far from the linear ones and where each bound of MP5
// acts. Values from an independent implementation of Jiang & Shu (1996), Borges et al. (2008) and
// Suresh & Huynh (1997).
template<typename Scheme_t>
void expectReferences(std::array<FaceValues, 5> const& references)
{
    std::array<Stencil, 5> constexpr stencils{{{-9., -4., -4., -5., -1., 9.},
                                               {-9., 5., 9., -3., -4., -7.},
                                               {4., -9., 4., 3., -2., 7.},
                                               {5., -5., -9., 8., 8., 5.},
                                               {4., 24., 33., 34., 35., 55.}}};
    for (std::size_t n = 0; n < stencils.size(); ++n)
        for (double const sign : {-1., 1.})
        {
            auto u = stencils[n];
            for (auto& value : u)
                value *= sign;
            auto const [L, R] = reconstruct<Scheme_t>(u);
            EXPECT_NEAR(L, sign * references[n].L, roundOff) << "stencil " << n;
            EXPECT_NEAR(R, sign * references[n].R, roundOff) << "stencil " << n;
        }
}

TEST(Reconstructions, referencesOnRoughData)
{
    expectReferences<LinearMinMod>({{{-4., -5.}, {9., -2.5}, {4., 3.5}, {-9., 8.}, {33.5, 33.5}}});
    expectReferences<LinearVanLeer>(
        {{{-4., -5.}, {9., -2.076923076923077}, {4., 3.833333333333333}, {-9., 8.}, {33.9, 33.5}}});
    expectReferences<WENO3>({{{-4.000000000001, -4.504873303466598},
                              {10.80722889475976, -2.499469571711586},
                              {3.500122542827178, 3.501598724090274},
                              {-10.93602512547537, 8.},
                              {33.50030480895379, 33.5}}});
    expectReferences<WENOZ>({{{-4.467001708231635, -4.620745542949757},
                              {4.955116263023529, -2.228280112432699},
                              {4.51875834977987, 4.637136298784066},
                              {-5.785044656559202, 5.636535685479322},
                              {33.5463822765908, 33.51509499306569}}});
    expectReferences<MP5>(
        {{{-4., -5.}, {4.516666666666667, 1.}, {4.5, 4.5}, {-7., 8.}, {34., 34.}}});
}


// in every direction of a 1D, 2D or 3D grid, the face value is that of the stencil of cells
// aligned with the direction, for a cell-centered field and for a face-centered B averaged to
// the cell centers
template<typename Scheme_t, std::size_t dim>
void expectStencilsAlongEachDirection()
{
    auto const layout = makeLayout<dim, Scheme_t>();
    State<dim> state{layout};
    std::mt19937 gen{44};
    fillPrimitives(layout, state, gen);

    auto const expectSame = [](FaceValues const& actual, FaceValues const& expected) {
        EXPECT_NEAR(actual.L, expected.L, 1e-13);
        EXPECT_NEAR(actual.R, expected.R, 1e-13);
    };
    auto const stencil = [](auto const& cellValue, MeshIndex<dim> const index, std::size_t d) {
        Stencil u;
        u.fill(nan);
        int const width = stencilWidth<Scheme_t>;
        for (int k = 3 - width; k < 3 + width; ++k)
            u[k] = cellValue(shifted<dim>(index, d, k - 3));
        return u;
    };

    layout.evalOnBox(state.rho, [&](auto const&... ijk) {
        MeshIndex<dim> const index{ijk...};
        for (std::size_t d = 0; d < dim; ++d)
        {
            auto const density = [&](auto const& at) { return state.rho(at); };
            expectSame(reconstructAt<Scheme_t>(layout, d, state.rho, index),
                       reconstruct<Scheme_t>(stencil(density, index, d)));

            for (std::size_t c = 0; c < 3; ++c)
            {
                if (c == d)
                    continue;
                auto const centeredB = [&](auto const& at) {
                    auto const& Bc = state.B[c];
                    return c < dim ? 0.5 * (Bc(at) + Bc(shifted<dim>(at, c, 1))) : Bc(at);
                };
                expectSame(reconstructCenteredB<Scheme_t>(layout, d, c, state.B, index),
                           reconstruct<Scheme_t>(stencil(centeredB, index, d)));
            }
        }
    });
}

TYPED_TEST(ReconstructionTest, readsTheStencilOfItsDirection)
{
    for_N<3>(
        [](auto i) { expectStencilsAlongEachDirection<typename TypeParam::scheme, i() + 1>(); });
}

} // namespace PHARE::core::mhd_kernels
