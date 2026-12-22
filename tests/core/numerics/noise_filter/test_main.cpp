
#include "phare_core.hpp"
#include "simulator/simulator_def.hpp"

#include "core/numerics/noise_filter/noise_filter.hpp"

#include "tests/core/data/vecfield/test_vecfield_fixtures.hpp"

#include "gtest/gtest.h"

#include <cmath>
#include <limits>
#include <random>

using namespace PHARE::core;


template<typename Dim>
struct NoiseFilterTest : public ::testing::Test
{
    static constexpr auto dim    = Dim{}();
    static constexpr auto interp = 1;

    using GridLayout_t
        = PHARE::core::PHARE_Types<PHARE::SimOpts{dim, interp}>::Hybrid::GridLayout_t;
    using Grid_t     = Grid<NdArrayVector<dim>, HybridQuantity::Scalar>;
    using VecField_t = UsableVecField<dim>;
    using Filter_t   = NoiseFilter<GridLayout_t>;
    using Node       = Point<int, dim>;

    static constexpr auto ghostWidth = GridLayout_t::options.field_ghost_width;
    static constexpr auto unwritten  = 1234.;

    static GridLayout_t layoutOf(std::array<std::uint32_t, dim> const& nbrCells,
                                 Point<int, dim> const& lower = {ConstArray<int, dim>(0)})
    {
        auto upper = lower;
        for (std::size_t iDim = 0; iDim < dim; ++iDim)
            upper[iDim] += nbrCells[iDim] - 1;
        return {ConstArray<double, dim>(1.), nbrCells, ConstArray<double, dim>(0.),
                Box<int, dim>{lower, upper}};
    }

    GridLayout_t const layout = layoutOf(ConstArray<std::uint32_t, dim>(16));

    static Grid_t gridOf(GridLayout_t const& layout, HybridQuantity::Scalar const quantity)
    {
        return {"a", quantity, layout.allocSize(quantity), unwritten};
    }

    // values on every node of the ghost box, from a function of the AMR node index
    template<typename Fn>
    static Grid_t gridFrom(GridLayout_t const& layout, HybridQuantity::Scalar const quantity,
                           Fn&& valueAt)
    {
        auto grid = gridOf(layout, quantity);
        layout.ghost_amr_lcl_idx(
            grid, [&](auto const& node, auto const& local) { grid(local) = valueAt(node); });
        return grid;
    }

    static Grid_t filtered(GridLayout_t const& layout, Grid_t const& a,
                           std::uint32_t const nbrGhostLayers = 0)
    {
        auto Fa = gridOf(layout, a.physicalQuantity());
        Filter_t{layout}(a, Fa, nbrGhostLayers);
        return Fa;
    }

    // noise, a function of the node: two layouts covering a node agree on its value
    static double noiseAt(Node const& node)
    {
        std::seed_seq seed(node.begin(), node.end());
        std::mt19937 generator{seed};
        return std::uniform_real_distribution<double>{-1., 1.}(generator);
    }
};

using Dimensions = testing::Types<DimConst<1>, DimConst<2>, DimConst<3>>;
TYPED_TEST_SUITE(NoiseFilterTest, Dimensions, );

// a node, a face and an edge quantity: primal and dual directions
auto constexpr quantities = std::array{HybridQuantity::Scalar::rho, HybridQuantity::Scalar::Bx,
                                       HybridQuantity::Scalar::Ey};


// the filter's error is 4th order: a cubic in every direction is unchanged
TYPED_TEST(NoiseFilterTest, ThatACubicPolynomialIsUnchanged)
{
    auto const cubicAt = [](auto const& node) {
        auto value = 1.;
        for (std::size_t iDim = 0; iDim < TestFixture::dim; ++iDim)
        {
            auto const x = .1 * node[iDim];
            value *= 2. - x + .5 * x * x - .3 * x * x * x;
        }
        return value;
    };
    for (auto const quantity : quantities)
    {
        auto const a  = TestFixture::gridFrom(this->layout, quantity, cubicAt);
        auto const Fa = TestFixture::filtered(this->layout, a);
        this->layout.evalOnBox(a, [&](auto const&... ijk) {
            EXPECT_NEAR(Fa(ijk...), a(ijk...), 1e-14 * (1. + std::abs(a(ijk...))) * 10);
        });
    }
}


// a wave of theta = k dx along one direction is multiplied by F = (1 - s)^2 (1 + 2 s),
// s = sin^2(theta/2): 0 for the 2-cell wave
TYPED_TEST(NoiseFilterTest, ThatAWaveIsMultipliedByTheTransferFunction)
{
    for (std::size_t direction = 0; direction < TestFixture::dim; ++direction)
        for (auto const cellsPerWave : {2., 3., 4., 8.})
        {
            auto const theta = 2 * M_PI / cellsPerWave;
            auto const s     = std::pow(std::sin(theta / 2), 2);
            auto const F     = (1 - s) * (1 - s) * (1 + 2 * s);

            for (auto const quantity : quantities)
            {
                auto const a = TestFixture::gridFrom(this->layout, quantity, [&](auto const& node) {
                    return std::cos(theta * node[direction]);
                });
                auto const Fa = TestFixture::filtered(this->layout, a);
                this->layout.evalOnBox(
                    a, [&](auto const&... ijk) { EXPECT_NEAR(Fa(ijk...), F * a(ijk...), 1e-14); });
            }
        }
}


// sum (F a) b = sum a (F b) for a and b that vanish near the domain border: what keeps the work of
// E on the ions equal to the one Ohm's law accounts for
TYPED_TEST(NoiseFilterTest, ThatItIsSymmetric)
{
    auto const noiseInside = [](int const salt) {
        return [=](auto const& node) {
            for (std::size_t iDim = 0; iDim < TestFixture::dim; ++iDim)
                if (node[iDim] < 4 or node[iDim] > 11)
                    return 0.;
            auto salted = node;
            salted[0] += salt;
            return TestFixture::noiseAt(salted);
        };
    };
    for (auto const quantity : quantities)
    {
        auto const a  = TestFixture::gridFrom(this->layout, quantity, noiseInside(0));
        auto const b  = TestFixture::gridFrom(this->layout, quantity, noiseInside(100));
        auto const Fa = TestFixture::filtered(this->layout, a);
        auto const Fb = TestFixture::filtered(this->layout, b);

        auto sumFaTimesB = 0., sumATimesFb = 0., scale = 0.;
        this->layout.evalOnBox(a, [&](auto const&... ijk) {
            sumFaTimesB += Fa(ijk...) * b(ijk...);
            sumATimesFb += a(ijk...) * Fb(ijk...);
            scale += std::abs(Fa(ijk...) * b(ijk...));
        });
        EXPECT_NEAR(sumFaTimesB, sumATimesFb, 1e-14 * scale);
        EXPECT_GT(scale, 0.);
    }
}


// a patch and a neighbour covering the same nodes, filtered separately, hold the same bits on the
// first ghost layer Ohm's law reads, and no other node is written
TYPED_TEST(NoiseFilterTest, ThatTwoPatchesAgreeToTheLastBitOnTheLayersAskedFor)
{
    auto constexpr dim            = TestFixture::dim;
    auto constexpr nbrGhostLayers = 1u;
    auto const neighbour
        = TestFixture::layoutOf(ConstArray<std::uint32_t, dim>(8), {ConstArray<int, dim>(5)});
    auto const noiseAt = [](auto const& node) { return TestFixture::noiseAt(node); };

    for (auto const quantity : quantities)
    {
        auto const onPatch = TestFixture::filtered(
            this->layout, TestFixture::gridFrom(this->layout, quantity, noiseAt), nbrGhostLayers);
        auto const onNeighbour = TestFixture::filtered(
            neighbour, TestFixture::gridFrom(neighbour, quantity, noiseAt), nbrGhostLayers);

        auto const filteredNodes = grow(neighbour.AMRBoxFor(onNeighbour), int{nbrGhostLayers});
        neighbour.ghost_amr_lcl_idx(onNeighbour, [&](auto const& node, auto const& local) {
            auto const expected = isIn(node, filteredNodes) ? onPatch(this->layout.AMRToLocal(node))
                                                            : TestFixture::unwritten;
            EXPECT_EQ(onNeighbour(local), expected) << node;
        });
    }
}


TYPED_TEST(NoiseFilterTest, ThatTheThreeComponentsOfAVectorAreFiltered)
{
    using VecField_t = TestFixture::VecField_t;
    VecField_t E{"E", this->layout, HybridQuantity::Vector::E};
    VecField_t FE{"FE", this->layout, HybridQuantity::Vector::E};
    for (auto& component : E)
        this->layout.ghost_amr_lcl_idx(component, [&](auto const& node, auto const& local) {
            component(local) = TestFixture::noiseAt(node);
        });

    typename TestFixture::Filter_t{this->layout}(E.super(), FE.super());

    for (std::size_t iComponent = 0; iComponent < 3; ++iComponent)
    {
        auto const quantity = E[iComponent].physicalQuantity();
        auto const expected = TestFixture::filtered(
            this->layout, TestFixture::gridFrom(this->layout, quantity, [](auto const& node) {
                return TestFixture::noiseAt(node);
            }));
        this->layout.evalOnBox(expected, [&](auto const&... ijk) {
            EXPECT_EQ(FE[iComponent](ijk...), expected(ijk...));
        });
    }
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);

    return RUN_ALL_TESTS();
}
