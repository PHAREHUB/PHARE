
#include "phare_mpi.hpp"
#include "phare_core.hpp"
#include "simulator/simulator_def.hpp"

#include "core/data/grid/grid.hpp"
#include "core/data/grid/gridlayout.hpp"
#include "core/data/grid/gridlayoutimplyee.hpp"

#include "amr/data/field/refine/field_refine_operator.hpp"
#include "amr/data/field/refine/coarse_cell_round_out.hpp"
#include "amr/data/field/refine/composite_field_refiner.hpp"
#include "amr/data/field/refine/magnetic_composite_refiner.hpp"
#include "amr/data/field/refine/parent_cell_field_refiner.hpp"
#include "amr/data/field/refine/magnetic_refine_patch_strategy.hpp"
#include "amr/messengers/refinement_config.hpp"
#include "amr/data/tensorfield/tensor_field_data.hpp"

#include "core/utilities/box/box.hpp"
#include "core/utilities/index/index.hpp"
#include "core/boundary/boundary_manager.hpp"

#include <SAMRAI/tbox/SAMRAI_MPI.h>
#include <SAMRAI/tbox/SAMRAIManager.h>

#include "gmock/gmock.h"
#include "gtest/gtest.h"

#include <array>
#include <cmath>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>



using namespace PHARE::core;
using namespace PHARE::amr;

using testing::Eq;



template<typename TypeInfo /*= std::pair<DimConst<1>, InterpConst<1>>*/>
struct aFieldRefineOperator : public ::testing::Test
{
};

using aFieldRefineOperatorInfos
    = testing::Types<std::pair<DimConst<1>, InterpConst<1>>, std::pair<DimConst<1>, InterpConst<2>>,
                     std::pair<DimConst<1>, InterpConst<3>>, std::pair<DimConst<2>, InterpConst<1>>,
                     std::pair<DimConst<2>, InterpConst<2>>, std::pair<DimConst<2>, InterpConst<3>>,
                     std::pair<DimConst<3>, InterpConst<1>>, std::pair<DimConst<3>, InterpConst<2>>,
                     std::pair<DimConst<3>, InterpConst<3>>>;

TYPED_TEST_SUITE(aFieldRefineOperator, aFieldRefineOperatorInfos);


// Instantiates both typed stencil ladders for every supported dimension and interpolation order.
TYPED_TEST(aFieldRefineOperator, kernelRefineOperatorCanBeCreated)
{
    static constexpr auto dim    = typename TypeParam::first_type{}();
    static constexpr auto interp = typename TypeParam::second_type{}();

    using GridYee = PHARE::core::PHARE_Types<PHARE::SimOpts{dim, interp}>::Hybrid::GridLayout_t;
    using GridT   = Grid<NdArrayVector<dim>, HybridQuantity::Scalar>;

    auto linearKernel = makeRefineKernel<GridYee, GridT>(FieldRefinementOrder::Linear);
    EXPECT_NE(linearKernel, nullptr);
    EXPECT_EQ(linearKernel->coarseStencilWidth(), 1);

    auto cubicKernel = makeRefineKernel<GridYee, GridT>(FieldRefinementOrder::Cubic);
    EXPECT_NE(cubicKernel, nullptr);
    EXPECT_EQ(cubicKernel->coarseStencilWidth(), 2);

    KernelFieldRefineOperator<GridYee, GridT> kernelRefine{std::move(linearKernel)};

    auto magLinearKernel = makeMagneticRefineKernel<GridYee, GridT>(FieldRefinementOrder::Linear);
    EXPECT_NE(magLinearKernel, nullptr);
    EXPECT_EQ(magLinearKernel->coarseStencilWidth(), 1);
    auto magCubicKernel = makeMagneticRefineKernel<GridYee, GridT>(FieldRefinementOrder::Cubic);
    EXPECT_NE(magCubicKernel, nullptr);
    EXPECT_EQ(magCubicKernel->coarseStencilWidth(), 2);
}


namespace
{
// the limiter of a dict holding the given keys
RefinementLimiter limiterOf(std::string const& limiter, std::optional<double> param = std::nullopt)
{
    PHARE::initializer::PHAREDict dict;
    auto& node      = dict["simulation"]["AMR"]["refinement"];
    node["limiter"] = limiter;
    if (param)
        node["limiter_param"] = *param;
    return RefinementConfig::limiterFROM(dict);
}

// the message of the exception thrown for the given keys, empty when none is
std::string rejectionOf(std::string const& limiter, std::optional<double> param = std::nullopt)
{
    try
    {
        limiterOf(limiter, param);
    }
    catch (std::exception const& e)
    {
        return e.what();
    }
    return "";
}
} // namespace


TEST(aRefinementConfig, hasNoLimiterWhenTheDictSaysNothing)
{
    PHARE::initializer::PHAREDict empty;
    EXPECT_EQ(RefinementConfig::limiterFROM(empty), RefinementLimiter{});
    EXPECT_EQ(RefinementLimiter{}.rule(), FieldRefinementLimiter::None);
}


TEST(aRefinementConfig, parsesEveryLimiterName)
{
    for (auto const& [name, rule] : std::vector<std::pair<std::string, FieldRefinementLimiter>>{
             {"none", FieldRefinementLimiter::None},
             {"mc_gate", FieldRefinementLimiter::MCGate},
             {"weno_ao", FieldRefinementLimiter::WENOAO}})
    {
        EXPECT_EQ(limiterFromName(name), rule);
        EXPECT_EQ(limiterName(rule), name);
        EXPECT_EQ(limiterOf(name), RefinementLimiter{rule}) << name;
    }
}


TEST(aRefinementConfig, readsTheLimiterParameterOfMCGate)
{
    EXPECT_EQ(limiterOf("mc_gate", 0.05).param(), 0.05);
    // without it, the rule's default
    EXPECT_EQ(limiterOf("mc_gate").param(), PHARE::core::refinement::MCGateRule::defaultParam);
}


TEST(aRefinementConfig, rejectsAnUnknownLimiterNameAndListsTheKnownOnes)
{
    PHARE::initializer::PHAREDict dict;
    dict["simulation"]["AMR"]["refinement"]["limiter"] = std::string{"minmod"};
    EXPECT_THROW(RefinementConfig::limiterFROM(dict), std::exception);

    auto const what = rejectionOf("minmod");
    EXPECT_NE(what.find("unknown refinement limiter"), std::string::npos) << what;
    for (auto const name : {"none", "mc_gate", "weno_ao"})
    {
        EXPECT_NE(what.find(name), std::string::npos) << what;
    }
}


TEST(aRefinementConfig, rejectsAParameterWithoutALimiter)
{
    EXPECT_THROW(limiterOf("none", 0.05), std::exception);
    auto const none = rejectionOf("none", 0.05);
    EXPECT_NE(none.find("takes no parameter"), std::string::npos) << none;
}


TEST(aRefinementConfig, rejectsANegativeMCGateParameter)
{
    EXPECT_THROW(limiterOf("mc_gate", -0.05), std::exception);
}




// ----- value-level refineBox tests for the composite kernel --------------------------------------
//
// Boxes are placed with lower=0 so AMR == local indexing; ratio 2. The fine destination is filled
// with NaN so the kernel's NaN-guard writes every targeted index. The numeric core is separable, so
// 1-D exercises both primitives (dual ±¼ ladder, primal half-point); one 2-D magnetic
// case covers the fill-all-faces stage-1 kernel + the runtime tensor product of the 1-D rows.

namespace
{
using GridYee1D = PHARE::core::PHARE_Types<PHARE::SimOpts{1, 1}>::Hybrid::GridLayout_t;
using Grid1D    = Grid<NdArrayVector<1>, HybridQuantity::Scalar>;
using GridYee2D = PHARE::core::PHARE_Types<PHARE::SimOpts{2, 1}>::Hybrid::GridLayout_t;
using Grid2D    = Grid<NdArrayVector<2>, HybridQuantity::Scalar>;

template<std::size_t dim>
SAMRAI::hier::Box boxOf(std::array<int, dim> lo, std::array<int, dim> up)
{
    SAMRAI::tbox::Dimension d{dim};
    SAMRAI::hier::Index loi{d, 0}, upi{d, 0};
    for (std::size_t k = 0; k < dim; ++k)
    {
        loi(k) = lo[k];
        upi(k) = up[k];
    }
    return SAMRAI::hier::Box{loi, upi, SAMRAI::hier::BlockId{0}};
}

SAMRAI::hier::IntVector ratio2(std::size_t dim)
{
    return SAMRAI::hier::IntVector{SAMRAI::tbox::Dimension{static_cast<unsigned short>(dim)}, 2};
}

constexpr double NaN = std::numeric_limits<double>::quiet_NaN();

std::string boxStr(SAMRAI::hier::Box const& box)
{
    auto const dim = box.getDim().getValue();
    std::string s  = "[(";
    for (unsigned short d = 0; d < dim; ++d)
        s += std::to_string(box.lower(d)) + (d + 1 < dim ? "," : "),(");
    for (unsigned short d = 0; d < dim; ++d)
        s += std::to_string(box.upper(d)) + (d + 1 < dim ? "," : ")]");
    return s;
}

// gtest's EXPECT_EQ cannot see PHARE::amr's operator== for SAMRAI boxes (it is not found by ADL
// from testing::internal), and a raw byte comparison would also compare BoxIds.
::testing::AssertionResult boxesEqual(SAMRAI::hier::Box const& lhs, SAMRAI::hier::Box const& rhs)
{
    if (PHARE::amr::operator==(lhs, rhs))
        return ::testing::AssertionSuccess();
    return ::testing::AssertionFailure() << boxStr(lhs) << " != " << boxStr(rhs);
}
} // namespace


// the two fine children of a coarse dual cell always mean back to its average (conservation)
TEST(compositeRefiner1D, dualChildrenConserveCoarseAverage)
{
    std::array<double, 8> coarse = {1.0, 1.3, 0.4, 2.0, -0.5, 0.7, 0.9, 0.2};
    std::array<QtyCentering, 1> centering{QtyCentering::dual};

    auto run = [&](auto refiner) {
        Grid1D src{"c", HybridQuantity::Scalar::rho, 8u};
        Grid1D dst{"f", HybridQuantity::Scalar::rho, std::array<std::uint32_t, 1>{16u}, NaN};
        for (std::size_t i = 0; i < src.shape()[0]; ++i)
            src(i) = coarse[i];

        refiner.refineBox(src, dst, boxOf<1>({4}, {11}), centering, boxOf<1>({0}, {15}),
                          boxOf<1>({0}, {7}), ratio2(1));

        for (int ix = 2; ix <= 5; ++ix)
            EXPECT_NEAR(0.5 * (dst(2 * ix) + dst(2 * ix + 1)), coarse[ix], 1e-12);
    };

    run(CompositeFieldRefiner<GridYee1D, Grid1D, 2>{});
    run(CompositeFieldRefiner<GridYee1D, Grid1D, 4>{});
}


// a flag is copied from the coarse cell to its children, never interpolated, and a child a
// same-level copy already set keeps its value
TEST(parentCellRefiner2D, childrenTakeTheFlagOfTheirCoarseCell)
{
    std::array<QtyCentering, 2> centering{QtyCentering::dual, QtyCentering::dual};

    Grid2D src{"c", HybridQuantity::Scalar::rho, std::array<std::uint32_t, 2>{6u, 6u}};
    Grid2D dst{"f", HybridQuantity::Scalar::rho, std::array<std::uint32_t, 2>{12u, 12u}, NaN};
    auto const flagOf
        = [](std::size_t const i, std::size_t const j) { return (3 * i + j) % 4 == 0 ? 1. : 0.; };
    for (std::size_t i = 0; i < 6; ++i)
        for (std::size_t j = 0; j < 6; ++j)
            src(i, j) = flagOf(i, j);
    dst(4, 5) = 0.5; // already set

    ParentCellFieldRefiner<GridYee2D, Grid2D> refiner;
    EXPECT_EQ(refiner.coarseStencilWidth(), 0);
    refiner.refineBox(src, dst, boxOf<2>({2, 2}, {9, 9}), centering, boxOf<2>({0, 0}, {11, 11}),
                      boxOf<2>({0, 0}, {5, 5}), ratio2(2));

    for (std::size_t i = 0; i < 12; ++i)
        for (std::size_t j = 0; j < 12; ++j)
        {
            bool const inside = i >= 2 && i <= 9 && j >= 2 && j <= 9;
            if (i == 4 && j == 5)
                EXPECT_EQ(dst(i, j), 0.5);
            else if (inside)
                EXPECT_EQ(dst(i, j), flagOf(i / 2, j / 2)) << i << "," << j;
            else
                EXPECT_TRUE(std::isnan(dst(i, j))) << i << "," << j;
        }

    std::array<QtyCentering, 2> const face{QtyCentering::primal, QtyCentering::dual};
    EXPECT_THROW(refiner.refineBox(src, dst, boxOf<2>({2, 2}, {9, 9}), face,
                                   boxOf<2>({0, 0}, {11, 11}), boxOf<2>({0, 0}, {5, 5}), ratio2(2)),
                 std::runtime_error);
}


// row sum ≡ 1 (partition of unity): on a constant coarse field every fine child equals the
// constant.
TEST(compositeRefiner1D, dualRowSumsToOne)
{
    constexpr double konst = 3.7;
    std::array<QtyCentering, 1> centering{QtyCentering::dual};

    auto run = [&](auto refiner) {
        Grid1D src{"c", HybridQuantity::Scalar::rho, 8u};
        Grid1D dst{"f", HybridQuantity::Scalar::rho, std::array<std::uint32_t, 1>{16u}, NaN};
        for (std::size_t i = 0; i < src.shape()[0]; ++i)
            src(i) = konst;
        refiner.refineBox(src, dst, boxOf<1>({4}, {11}), centering, boxOf<1>({0}, {15}),
                          boxOf<1>({0}, {7}), ratio2(1));
        for (int f = 4; f <= 11; ++f)
            EXPECT_NEAR(dst(f), konst, 1e-14);
    };

    run(CompositeFieldRefiner<GridYee1D, Grid1D, 2>{});
    run(CompositeFieldRefiner<GridYee1D, Grid1D, 4>{});
}


TEST(compositeRefiner1D, cubicReproducesCubicDualPolynomial)
{
    std::array<QtyCentering, 1> centering{QtyCentering::dual};
    auto primitive
        = [](double x) { return 0.175 * x * x * x * x - 0.4 * x * x * x + 0.2 * x * x + 2.3 * x; };
    auto coarseAverage = [&](int i) { return primitive(i + 0.5) - primitive(i - 0.5); };
    auto fineAverage   = [&](int i) {
        double const hi = 0.5 * i;
        return 2.0 * (primitive(hi) - primitive(hi - 0.5));
    };
    Grid1D src{"c", HybridQuantity::Scalar::rho, 8u};
    Grid1D dst{"f", HybridQuantity::Scalar::rho, std::array<std::uint32_t, 1>{16u}, NaN};
    for (int i = 0; i < 8; ++i)
        src(i) = coarseAverage(i);

    CompositeFieldRefiner<GridYee1D, Grid1D, 4> refiner{};
    refiner.refineBox(src, dst, boxOf<1>({4}, {11}), centering, boxOf<1>({0}, {15}),
                      boxOf<1>({0}, {7}), ratio2(1));

    for (int i = 4; i <= 11; ++i)
        EXPECT_NEAR(dst(i), fineAverage(i), 1e-12);
}


// B (Bx: primal-x normal, dual-y tangential). Two assertions on the stage-1 fill:
//   - shared (even-x) faces: the two tangential (y) children are antisymmetric about the coarse
//     value ⇒ sum = 2·C ⇒ ∇·B-neutral;
//   - interior (odd-x) faces: filled with the tensor-product stencil value, recomputed here from
//     the primitive weight tables independently of CompositeFieldRefiner's orchestration.
// divB-safety of the interior faces belongs to the stage-2 touch-up, not exercised by this test.
TEST(magneticCompositeRefiner2D, sharedFaceTangentialChildrenAreDivBNeutral)
{
    auto src_at = [](int ix, int iy) { return 1.0 * ix + 0.5 * iy + 0.1 * ix * iy; };
    std::array<QtyCentering, 2> centering{QtyCentering::primal, QtyCentering::dual}; // Bx

    auto rowX = [](int parity) {
        std::vector<WeightPoint<2>> row;
        if (parity == 0)
            row.push_back({Point<int, 2>{}, 1.0});
        else
            for (auto const& w : directionalInterp<2, 0, InterpDir::PrimalToDual, 2>())
                row.push_back(w);
        return row;
    };
    auto rowY = [](int parity) {
        std::vector<WeightPoint<2>> row;
        if (parity == 0)
            for (auto const& w : directionalProlongation<2, 1, -1, 2>())
                row.push_back(w);
        else
            for (auto const& w : directionalProlongation<2, 1, +1, 2>())
                row.push_back(w);
        return row;
    };
    auto expectedAt = [&](int Ix, int Iy, int px, int py) {
        double v = 0.0;
        for (auto const& wx : rowX(px))
            for (auto const& wy : rowY(py))
                v += wx.coef * wy.coef * src_at(Ix + wx.indexes[0], Iy + wy.indexes[1]);
        return v;
    };

    Grid2D src{"c", HybridQuantity::Scalar::Bx, 6u, 6u};
    Grid2D dst{"f", HybridQuantity::Scalar::Bx, std::array<std::uint32_t, 2>{12u, 12u}, NaN};
    for (std::size_t ix = 0; ix < src.shape()[0]; ++ix)
        for (std::size_t iy = 0; iy < src.shape()[1]; ++iy)
            src(ix, iy) = src_at(ix, iy);

    MagneticRefiner<GridYee2D, Grid2D> refiner{
        std::make_unique<CompositeFieldRefiner<GridYee2D, Grid2D, 2>>()};
    refiner.refineBox(src, dst, boxOf<2>({4, 4}, {5, 7}), centering, boxOf<2>({0, 0}, {11, 11}),
                      boxOf<2>({0, 0}, {5, 5}), ratio2(2));

    // fine x=4 is a shared (even) face, coarse anchor Ix=2
    for (int iy = 2; iy <= 3; ++iy)
    {
        double const c0 = dst(4, 2 * iy);
        double const c1 = dst(4, 2 * iy + 1);
        EXPECT_NEAR(c0 + c1, 2.0 * src_at(2, iy), 1e-12);
    }

    // fine x=5 is interior (odd-x, normal-direction), coarse anchor Ix=2: filled (non-NaN) and
    // matching the tensor-product stencil value built from the primitive weight tables above
    for (int iy = 4; iy <= 7; ++iy)
    {
        int const Iy = iy / 2;
        int const py = iy - 2 * Iy;
        EXPECT_FALSE(std::isnan(dst(5, iy)));
        EXPECT_NEAR(dst(5, iy), expectedAt(2, Iy, 1, py), 1e-12);
    }
}


// ----- the whole-coarse-cell round-out -----------------------------------------------------------

TEST(coarseCellRoundOut, parityHelpersAreFloorBasedOnNegativeIndices)
{
    // `i % 2` is -1 on odd negatives, so a `== 1` parity test would silently invert there, and
    // fill boxes with negative lower indices do occur.
    EXPECT_TRUE(isOddIndex(-3));
    EXPECT_FALSE(isOddIndex(-2));
    EXPECT_TRUE(isOddIndex(-1));
    EXPECT_FALSE(isOddIndex(0));
    EXPECT_TRUE(isOddIndex(1));

    EXPECT_EQ(roundDownToEven(-3), -4);
    EXPECT_EQ(roundDownToEven(-2), -2);
    EXPECT_EQ(roundDownToEven(-1), -2);
    EXPECT_EQ(roundDownToEven(0), 0);
    EXPECT_EQ(roundDownToEven(1), 0);

    EXPECT_EQ(roundUpToOddIndex(-4), -3);
    EXPECT_EQ(roundUpToOddIndex(-3), -3);
    EXPECT_EQ(roundUpToOddIndex(-2), -1);
    EXPECT_EQ(roundUpToOddIndex(-1), -1);
    EXPECT_EQ(roundUpToOddIndex(0), 1);

    EXPECT_EQ(roundUpToEvenIndex(-3), -2);
    EXPECT_EQ(roundUpToEvenIndex(-2), -2);
    EXPECT_EQ(roundUpToEvenIndex(-1), 0);
    EXPECT_EQ(roundUpToEvenIndex(0), 0);
    EXPECT_EQ(roundUpToEvenIndex(1), 2);
}


TEST(coarseCellRoundOut, cellAndFieldBoxesAgreeOnWholeCoarseCells)
{
    // one cell row, the lower half of coarse row 32
    auto const fill    = boxOf<2>({-2, 64}, {81, 64});
    auto const rounded = roundCellBoxOutToCoarseCells<2>(fill);
    EXPECT_TRUE(boxesEqual(rounded, boxOf<2>({-2, 64}, {81, 65})));

    // negative, odd on both lower edges (the shape a coarse-interpolation temporary takes)
    EXPECT_TRUE(boxesEqual(roundCellBoxOutToCoarseCells<2>(boxOf<2>({-1, 47}, {80, 63})),
                           boxOf<2>({-2, 46}, {81, 63})));

    // a field box rounds to the field box of the rounded cell box: dual rows 2I..2J+1, primal
    // nodes 2I..2J+2
    std::array<QtyCentering, 2> bxCentering{QtyCentering::primal, QtyCentering::dual}; // Bx
    EXPECT_TRUE(
        boxesEqual(roundFieldBoxOutToCoarseCells<2>(boxOf<2>({-2, 64}, {82, 64}), bxCentering),
                   boxOf<2>({-2, 64}, {82, 65})));

    std::array<QtyCentering, 2> byCentering{QtyCentering::dual, QtyCentering::primal}; // By
    EXPECT_TRUE(
        boxesEqual(roundFieldBoxOutToCoarseCells<2>(boxOf<2>({-2, 64}, {81, 65}), byCentering),
                   boxOf<2>({-2, 64}, {81, 66})));
}


TEST(coarseCellRoundOut, wholeCoarseCellsMeansLowerEvenAndUpperOdd)
{
    EXPECT_TRUE(isWholeCoarseCells<2>(boxOf<2>({-2, 64}, {81, 65})));
    EXPECT_TRUE(isWholeCoarseCells<2>(boxOf<2>({0, 0}, {1, 1})));      // a single coarse cell
    EXPECT_FALSE(isWholeCoarseCells<2>(boxOf<2>({-3, 64}, {81, 65}))); // lower x odd
    EXPECT_FALSE(isWholeCoarseCells<2>(boxOf<2>({-2, 64}, {80, 65}))); // upper x even
    EXPECT_FALSE(isWholeCoarseCells<2>(boxOf<2>({-2, 64}, {81, 64}))); // upper y even
    // a rounded-out box always satisfies it, negative indices included
    EXPECT_TRUE(isWholeCoarseCells<2>(roundCellBoxOutToCoarseCells<2>(boxOf<2>({-3, -1}, {4, 6}))));
}


// ----- magnetic prolongation over a misaligned fill box ------------------------------------------
//
// The regression these two guard: SAMRAI fill boxes are not unions of whole coarse cells, so a
// magnetic postprocess reaching one coarse cell reads shared faces outside the box that were never
// written — NaN B on the fine level, then NaN E, then a particle out of its patch.

namespace
{
// Coarse data that is *exactly* discretely divergence-free (unit spacing):
//   dBx/di + dBy/dj = A + (-A) = 0
// and non-trivial in both directions, so the touch-up's transverse terms are exercised.
constexpr double coefA = 0.7, coefG = 0.35, coefD = -0.2, coefC1 = 1.1, coefC2 = -0.4;

double coarseBxAt(int I, int J)
{
    return coefA * I + coefG * J + coefC1;
}
double coarseByAt(int I, int J)
{
    return -coefA * J + coefD * I + coefC2;
}

// What the two stages must produce. The dual ±¼ ladder is exact on a linear profile, so the shared
// face at (2I, 2J+p) is coarseBxAt(I,J) ± G/4; the touch-up's correction is a mixed second
// difference, which vanishes on data with no cross term. Both fine components are again linear,
// with fine divergence A/2 - A/2 = 0.
double fineBxAt(int i, int j)
{
    return 0.5 * coefA * i + 0.5 * coefG * j - 0.25 * coefG + coefC1;
}
double fineByAt(int i, int j)
{
    return -0.5 * coefA * j + 0.5 * coefD * i - 0.25 * coefD + coefC2;
}

constexpr int fieldGhosts = static_cast<int>(GridYee2D::options.field_ghost_width);

using BoundaryManager2D = BoundaryManager<GridYee2D, Grid2D::field_type>;
using VecFieldData2D    = PHARE::amr::TensorFieldData<1, GridYee2D, Grid2D, HybridQuantity>;
using MagStrategy2D     = MagneticRefinePatchStrategy<VecFieldData2D, BoundaryManager2D>;
using FieldGeom2D       = FieldGeometry<GridYee2D, HybridQuantity::Scalar>;

GridYee2D layoutOf(SAMRAI::hier::Box const& cellBox, double dl)
{
    std::array<std::uint32_t, 2> nbrCells{static_cast<std::uint32_t>(cellBox.numberCells(0)),
                                          static_cast<std::uint32_t>(cellBox.numberCells(1))};
    return GridYee2D{{dl, dl}, nbrCells, Point<double, 2>{0., 0.}, phare_box_from<2>(cellBox)};
}

//! allocated field box of a layout, in AMR field indices
SAMRAI::hier::Box ghostFieldBoxOf(GridYee2D const& layout, HybridQuantity::Scalar qty)
{
    auto const cells = samrai_box_from(grow(layout.AMRBox(), fieldGhosts));
    return FieldGeom2D::toFieldBox(cells, qty, layout);
}

//! the local index of an AMR field index; identical for both centerings (local = amr - lower + g)
auto localOf(GridYee2D const& layout, int i, int j)
{
    return layout.AMRToLocal(Point<int, 2>{i, j});
}

std::array<Grid2D, 3> nanBFields(GridYee2D const& layout)
{
    return {Grid2D{"Bx", layout, HybridQuantity::Scalar::Bx, NaN},
            Grid2D{"By", layout, HybridQuantity::Scalar::By, NaN},
            Grid2D{"Bz", layout, HybridQuantity::Scalar::Bz, NaN}};
}
} // namespace


// A 1-cell-thick fill strip whose lower x is odd and whose single cell row is odd: every edge cuts
// a coarse cell in half. Round-out (gather side and postprocess side) must make every reconstructed
// interior face exist, be finite, and be div-free.
TEST(magneticProlongation2D, misalignedFillBoxReconstructsFiniteDivBFreeInteriorFaces)
{
    auto const finePatch   = boxOf<2>({0, 0}, {15, 15});
    auto const coarsePatch = boxOf<2>({0, 0}, {7, 7});

    auto const fineLayout   = layoutOf(finePatch, 0.1);
    auto const coarseLayout = layoutOf(coarsePatch, 0.2);

    // deliberately misaligned: lower x odd, upper x even, one cell row at odd y
    auto const fill = boxOf<2>({1, 3}, {12, 3});

    auto fields = nanBFields(fineLayout);

    // ---- gather the shared faces, exactly as KernelTensorFieldRefineOperator::refine does
    MagneticRefiner<GridYee2D, Grid2D> refiner{
        std::make_unique<CompositeFieldRefiner<GridYee2D, Grid2D, 2>>()};
    std::array bQties{HybridQuantity::Scalar::Bx, HybridQuantity::Scalar::By};
    for (std::size_t c = 0; c < bQties.size(); ++c)
    {
        Grid2D coarse{"c", coarseLayout, bQties[c], NaN};
        auto const srcFieldBox = ghostFieldBoxOf(coarseLayout, bQties[c]);
        for (std::uint32_t lx = 0; lx < coarse.shape()[0]; ++lx)
            for (std::uint32_t ly = 0; ly < coarse.shape()[1]; ++ly)
            {
                int const I    = static_cast<int>(lx) + srcFieldBox.lower(0);
                int const J    = static_cast<int>(ly) + srcFieldBox.lower(1);
                coarse(lx, ly) = c == 0 ? coarseBxAt(I, J) : coarseByAt(I, J);
            }

        auto const dstFieldBox = ghostFieldBoxOf(fineLayout, bQties[c]);
        auto const overlapBox  = FieldGeom2D::toFieldBox(fill, bQties[c], fineLayout);

        refiner.refineBox(coarse, fields[c], dstFieldBox * overlapBox,
                          fineLayout.centering(bQties[c]), dstFieldBox, srcFieldBox, ratio2(2));
    }

    // ---- reconstruct the interior faces, exactly as postprocessRefine does
    auto const region = MagStrategy2D::reconstructionRegion(
        fill, samrai_box_from(grow(fineLayout.AMRBox(), fieldGhosts)));
    EXPECT_TRUE(boxesEqual(region, boxOf<2>({0, 2}, {13, 3}))); // rounded out, no clip needed

    MagStrategy2D::DivScratch scratch;
    MagStrategy2D::touchUpInteriorFaces(fields, fineLayout, region, scratch);

    // every fine face of the region — shared (gathered) and interior (reconstructed) alike — is
    // finite and equal to the exact prolongation
    auto const& bx         = fields[0];
    auto const& by         = fields[1];
    std::size_t interiorBx = 0, interiorBy = 0;

    for_each_point(
        phare_box_from<2>(FieldGeom2D::toFieldBox(region, HybridQuantity::Scalar::Bx, fineLayout)),
        [&](auto const& idx) {
            auto const loc = localOf(fineLayout, idx[0], idx[1]);
            ASSERT_TRUE(std::isfinite(bx(loc[0], loc[1])))
                << "Bx not written at amr (" << idx[0] << "," << idx[1] << ")";
            EXPECT_NEAR(bx(loc[0], loc[1]), fineBxAt(idx[0], idx[1]), 1e-12);
            if (idx[0] % 2 != 0)
                ++interiorBx;
        });

    for_each_point(
        phare_box_from<2>(FieldGeom2D::toFieldBox(region, HybridQuantity::Scalar::By, fineLayout)),
        [&](auto const& idx) {
            auto const loc = localOf(fineLayout, idx[0], idx[1]);
            ASSERT_TRUE(std::isfinite(by(loc[0], loc[1])))
                << "By not written at amr (" << idx[0] << "," << idx[1] << ")";
            EXPECT_NEAR(by(loc[0], loc[1]), fineByAt(idx[0], idx[1]), 1e-12);
            if (idx[1] % 2 != 0)
                ++interiorBy;
        });

    EXPECT_GT(interiorBx, 0u); // the test is only meaningful if faces were reconstructed
    EXPECT_GT(interiorBy, 0u);

    // and the discrete divergence of every fine cell of the region is zero
    for_each_point(phare_box_from<2>(region), [&](auto const& cell) {
        auto const bxLo = localOf(fineLayout, cell[0], cell[1]);
        auto const bxHi = localOf(fineLayout, cell[0] + 1, cell[1]);
        auto const byHi = localOf(fineLayout, cell[0], cell[1] + 1);

        double const divB = (bx(bxHi[0], bxHi[1]) - bx(bxLo[0], bxLo[1]))
                            + (by(byHi[0], byHi[1]) - by(bxLo[0], bxLo[1]));
        EXPECT_NEAR(divB, 0., 1e-12) << "divB at fine cell (" << cell[0] << "," << cell[1] << ")";
    });
}


// When the fill box already reaches the allocation, round-out is clipped back and can leave a
// coarse cell half-covered. There is no well-posed reconstruction for such a cell — some of its
// inputs are faces nothing ever wrote — so it is rejected rather than silently skipped. Reaching
// it needs a misaligned allocation: field_ghost_width >= fill_ring + 1 holds in every supported
// configuration.
TEST(magneticProlongation2D, halfCoveredCoarseCellsAreRejected)
{
    // a coarse-interpolation temporary: its box is coarsen(unfilled), so its parity is arbitrary.
    // lower x odd and upper x even ⇒ the allocated box is misaligned in x whatever the ghost width,
    // and a fill box reaching that edge cannot be rounded out inside the allocation.
    auto const fineLayout = layoutOf(boxOf<2>({-1, 0}, {14, 15}), 0.1);
    auto const ghostBox   = samrai_box_from(grow(fineLayout.AMRBox(), fieldGhosts));

    EXPECT_FALSE(isWholeCoarseCells<2>(ghostBox));
    EXPECT_THROW(MagStrategy2D::reconstructionRegion(ghostBox, ghostBox), std::runtime_error);

    // an aligned allocation of the same size is accepted, so it really is the parity that is
    // rejected
    auto const alignedLayout = layoutOf(boxOf<2>({0, 0}, {15, 15}), 0.1);
    auto const alignedGhosts = samrai_box_from(grow(alignedLayout.AMRBox(), fieldGhosts));
    EXPECT_NO_THROW(MagStrategy2D::reconstructionRegion(alignedGhosts, alignedGhosts));
}


// =================================================================================================
// MagneticRefinePatchStrategy stage-2 touch-up tests (Balsara divB-free prolongation)
// =================================================================================================
//
// Exercises the public static correctFace directly: it is a plain static function, so no SAMRAI
// Patch/ResourcesManager machinery is needed. Stage 1 (CompositeFieldRefiner, reused
// from the value-level tests above) fills every fine face of Bx/By from coarse data; these statics
// then apply the stage-2 divergence-equalizing correction, sharing one DivScratch per postprocess
// pass -- the same contract as MagneticRefinePatchStrategy::postprocessRefine.
//
// Order 2 only: CompositeFieldRefiner static_asserts order == 2. The touch-up statics are
// order-independent, so order 2 exercises the whole stage-2 contract (the stage-1 snapshot,
// per-zone equalization).
namespace
{
using TouchUp2D = MagStrategy2D;

// A GridLayout whose AMRToLocal is the identity (AMR index == array-local index): avoids
// depending on GridLayoutImplYee's internal ghost-width value, matching the "lower=0 =>
// AMR==local" convention the CompositeFieldRefiner value tests above already rely on.
GridYee2D identityLayout2D(std::array<double, 2> meshSize = {1., 1.})
{
    using CoreBox = PHARE::core::Box<int, 2>;
    GridYee2D probe{meshSize, {40u, 40u}, {{0., 0.}}, CoreBox{Point{0, 0}, Point{39, 39}}};
    auto const g0 = probe.AMRToLocal(Point{0, 0});
    int const G   = static_cast<int>(g0[0]);
    return GridYee2D{meshSize, {40u, 40u}, {{0., 0.}}, CoreBox{Point{G, G}, Point{G + 39, G + 39}}};
}

// raw ("flux") divergence of fine cell (cx,cy). The strategy's subzoneDiv_ weights each face
// difference by 1/D_c, so this is that same quantity on the unit mesh these cases run on
// (identityLayout2D), which is what makes equalizing one equivalent to equalizing the other.
double rawDiv2d(Grid2D& bx, Grid2D& by, int cx, int cy)
{
    return (bx(cx + 1, cy) - bx(cx, cy)) + (by(cx, cy + 1) - by(cx, cy));
}

double weightedDiv2d(Grid2D& bx, Grid2D& by, int cx, int cy, std::array<double, 2> const& D)
{
    return (bx(cx + 1, cy) - bx(cx, cy)) / D[dirX] + (by(cx, cy + 1) - by(cx, cy)) / D[dirY];
}

Grid2D makeGrid2D(HybridQuantity::Scalar qty, int n)
{
    return Grid2D{"g", qty, static_cast<std::uint32_t>(n), static_cast<std::uint32_t>(n)};
}

constexpr int coarseN_ = 12;
constexpr int fineN_   = 2 * coarseN_;

// fills every fine face of bx (primal-x/dual-y) and by (dual-x/primal-y) inside fine indices
// [6,17]^2 (coarse cells [3,8]) from full [0,coarseN_)^2 coarse arrays, via CompositeFieldRefiner.
template<int order>
void fillFaces2D(Grid2D& bxCoarse, Grid2D& byCoarse, Grid2D& bxFine, Grid2D& byFine)
{
    std::array<QtyCentering, 2> const bxCentering{QtyCentering::primal, QtyCentering::dual};
    std::array<QtyCentering, 2> const byCentering{QtyCentering::dual, QtyCentering::primal};

    auto const destBox   = boxOf<2>({6, 6}, {17, 17});
    auto const destGhost = boxOf<2>({0, 0}, {fineN_ - 1, fineN_ - 1});
    auto const srcGhost  = boxOf<2>({0, 0}, {coarseN_ - 1, coarseN_ - 1});

    CompositeFieldRefiner<GridYee2D, Grid2D, order> refiner{};
    refiner.refineBox(bxCoarse, bxFine, destBox, bxCentering, destGhost, srcGhost, ratio2(2));
    refiner.refineBox(byCoarse, byFine, destBox, byCentering, destGhost, srcGhost, ratio2(2));
}

// applies the stage-2 touch-up over the same fine box used to fill the faces (matches
// MagneticRefinePatchStrategy::postprocessRefine's per-component loop shape: the parity
// gate inside correctFace selects only the interior/odd faces).
void touchUp2D(std::array<Grid2D, 2>& fine, GridYee2D const& layout = identityLayout2D())
{
    auto const destBox = boxOf<2>({6, 6}, {17, 17});

    TouchUp2D::DivScratch scratch;
    scratch.reset(destBox, layout);

    for_each_point(phare_box_from<2>(destBox),
                   [&](auto const& i) { TouchUp2D::correctFace<dirX>(scratch, fine, layout, i); });
    for_each_point(phare_box_from<2>(destBox),
                   [&](auto const& i) { TouchUp2D::correctFace<dirY>(scratch, fine, layout, i); });
}

void fillNaN2D(Grid2D& bxFine, Grid2D& byFine)
{
    for (int i = 0; i < fineN_; ++i)
        for (int j = 0; j < fineN_; ++j)
        {
            bxFine(i, j) = NaN;
            byFine(i, j) = NaN;
        }
}
} // namespace


// Coarse B built from a stream function psi (bx = y-difference, by = -x-difference of psi at the
// same 4 corner nodes bounding the cell) is discretely divergence-free by construction, at ANY
// grid resolution, independently of psi's shape -- the corner-algebra telescopes to zero
// regardless of mesh spacing. psi here is a generic (non-affine) cubic, so the order-2 stage-1
// fill is not already exact: the stage-2 touch-up is what must zero the fine divergence.
template<int order>
static void runDivFreeCase()
{
    auto psi = [](int x, int y) { return 0.7 * x * x * y - 0.3 * x * y * y + 1.3 * x - 0.6 * y; };

    Grid2D bxCoarse = makeGrid2D(HybridQuantity::Scalar::Bx, coarseN_);
    Grid2D byCoarse = makeGrid2D(HybridQuantity::Scalar::By, coarseN_);
    std::array fine{makeGrid2D(HybridQuantity::Scalar::Bx, fineN_),
                    makeGrid2D(HybridQuantity::Scalar::By, fineN_)};
    auto& [bxFine, byFine] = fine;

    for (int I = 0; I < coarseN_; ++I)
        for (int J = 0; J < coarseN_; ++J)
        {
            bxCoarse(I, J) = psi(I, J + 1) - psi(I, J);
            byCoarse(I, J) = -(psi(I + 1, J) - psi(I, J));
        }
    fillNaN2D(bxFine, byFine);

    fillFaces2D<order>(bxCoarse, byCoarse, bxFine, byFine);
    touchUp2D(fine);

    for (int cx = 8; cx <= 15; ++cx)
        for (int cy = 8; cy <= 15; ++cy)
            EXPECT_NEAR(rawDiv2d(bxFine, byFine, cx, cy), 0.0, 1e-12)
                << "order=" << order << " cx=" << cx << " cy=" << cy;
}

TEST(MagneticTouchUp2D, correctsToExactDivBFreeOnGenericDivFreeCoarseData)
{
    runDivFreeCase<2>();
    runDivFreeCase<4>();
}


// Same flow but the coarse field is NOT divergence-free: the touch-up doesn't (and can't) zero
// out the divergence: it equalizes the 4 subzone divergences of the coarse cell they split, which
// all become the transported zone divergence q0 != 0. Assert equality within each complete coarse
// zone, not zero.
template<int order>
static void runEqualizeCase()
{
    auto bxOf = [](int I, int J) { return I * I - 0.3 * J + 0.2 * I * J; };
    auto byOf = [](int I, int J) { return 0.5 * J * J + 0.1 * I - I * J; };

    Grid2D bxCoarse = makeGrid2D(HybridQuantity::Scalar::Bx, coarseN_);
    Grid2D byCoarse = makeGrid2D(HybridQuantity::Scalar::By, coarseN_);
    std::array fine{makeGrid2D(HybridQuantity::Scalar::Bx, fineN_),
                    makeGrid2D(HybridQuantity::Scalar::By, fineN_)};
    auto& [bxFine, byFine] = fine;

    for (int I = 0; I < coarseN_; ++I)
        for (int J = 0; J < coarseN_; ++J)
        {
            bxCoarse(I, J) = bxOf(I, J);
            byCoarse(I, J) = byOf(I, J);
        }
    fillNaN2D(bxFine, byFine);

    fillFaces2D<order>(bxCoarse, byCoarse, bxFine, byFine);
    touchUp2D(fine);

    for (int I = 4; I <= 7; ++I)
        for (int J = 4; J <= 7; ++J)
        {
            double const d00 = rawDiv2d(bxFine, byFine, 2 * I, 2 * J);
            double const d10 = rawDiv2d(bxFine, byFine, 2 * I + 1, 2 * J);
            double const d01 = rawDiv2d(bxFine, byFine, 2 * I, 2 * J + 1);
            double const d11 = rawDiv2d(bxFine, byFine, 2 * I + 1, 2 * J + 1);

            EXPECT_NEAR(d10, d00, 1e-12) << "order=" << order << " I=" << I << " J=" << J;
            EXPECT_NEAR(d01, d00, 1e-12) << "order=" << order << " I=" << I << " J=" << J;
            EXPECT_NEAR(d11, d00, 1e-12) << "order=" << order << " I=" << I << " J=" << J;
        }
}

TEST(MagneticTouchUp2D, equalizesSubzoneDivergenceOnGenericNonDivFreeCoarseData)
{
    runEqualizeCase<2>();
    runEqualizeCase<4>();
}


TEST(ADPTMagneticTouchUp2D, anisotropicCorrectionEqualizesPhysicalDivergence)
{
    std::array<double, 2> const D{0.2, 3.0};
    auto bxOf = [](int I, int J) { return 0.8 * I * I - 0.4 * J + 0.3 * I * J; };
    auto byOf = [](int I, int J) { return -0.6 * J * J + 0.2 * I + 0.5 * I * J; };

    Grid2D bxCoarse = makeGrid2D(HybridQuantity::Scalar::Bx, coarseN_);
    Grid2D byCoarse = makeGrid2D(HybridQuantity::Scalar::By, coarseN_);
    std::array fine{makeGrid2D(HybridQuantity::Scalar::Bx, fineN_),
                    makeGrid2D(HybridQuantity::Scalar::By, fineN_)};
    auto& [bxFine, byFine] = fine;
    for (int I = 0; I < coarseN_; ++I)
        for (int J = 0; J < coarseN_; ++J)
        {
            bxCoarse(I, J) = bxOf(I, J);
            byCoarse(I, J) = byOf(I, J);
        }
    fillNaN2D(bxFine, byFine);
    fillFaces2D<4>(bxCoarse, byCoarse, bxFine, byFine);

    // keep the uncorrected stage-1 faces: the equal-mesh correction applied to them is the
    // negative control
    auto old             = fine;
    auto& [bxOld, byOld] = old;

    touchUp2D(fine, identityLayout2D(D));
    touchUp2D(old, identityLayout2D());

    double maxObsoletePhysicalMismatch = 0.;
    for (int I = 4; I <= 7; ++I)
        for (int J = 4; J <= 7; ++J)
        {
            double const d00 = weightedDiv2d(bxFine, byFine, 2 * I, 2 * J, D);
            double const d10 = weightedDiv2d(bxFine, byFine, 2 * I + 1, 2 * J, D);
            double const d01 = weightedDiv2d(bxFine, byFine, 2 * I, 2 * J + 1, D);
            double const d11 = weightedDiv2d(bxFine, byFine, 2 * I + 1, 2 * J + 1, D);
            EXPECT_NEAR(d10, d00, 1e-11);
            EXPECT_NEAR(d01, d00, 1e-11);
            EXPECT_NEAR(d11, d00, 1e-11);

            maxObsoletePhysicalMismatch
                = std::max(maxObsoletePhysicalMismatch,
                           std::abs(weightedDiv2d(bxOld, byOld, 2 * I + 1, 2 * J, D)
                                    - weightedDiv2d(bxOld, byOld, 2 * I, 2 * J, D)));
        }
    EXPECT_GT(maxObsoletePhysicalMismatch, 1e-3);
}


// ----- 3D fourth-order magnetic prolongation ----------------------------------------------------
//
// The production path in 3D at order 4: MagneticRefiner fills every fine face from the
// coarse faces, then touchUpInteriorFaces equalizes the divergence of the fine cells of each
// coarse cell. B is built as the curl of a vector potential A: every face average is the
// circulation of A around the face over its area (Stokes), so the coarse data is discretely
// divergence-free to round-off and every fine face has an exact value to compare with.
namespace
{
using GridYee3D         = PHARE::core::PHARE_Types<PHARE::SimOpts{3, 1}>::Hybrid::GridLayout_t;
using Grid3D            = Grid<NdArrayVector<3>, HybridQuantity::Scalar>;
using BoundaryManager3D = BoundaryManager<GridYee3D, Grid3D::field_type>;
using VecFieldData3D    = PHARE::amr::TensorFieldData<1, GridYee3D, Grid3D, HybridQuantity>;
using MagStrategy3D     = MagneticRefinePatchStrategy<VecFieldData3D, BoundaryManager3D>;
using FieldGeom3D       = FieldGeometry<GridYee3D, HybridQuantity::Scalar>;

constexpr int fieldGhosts3D = static_cast<int>(GridYee3D::options.field_ghost_width);

using Vec3       = std::array<double, 3>;
using Potential3 = Vec3 (*)(Vec3 const&);

GridYee3D layoutOf3D(SAMRAI::hier::Box const& cellBox, double const dl)
{
    std::array<std::uint32_t, 3> nbrCells;
    for (std::size_t d = 0; d < 3; ++d)
        nbrCells[d] = static_cast<std::uint32_t>(cellBox.numberCells(d));
    return GridYee3D{
        {dl, dl, dl}, nbrCells, Point<double, 3>{0., 0., 0.}, phare_box_from<3>(cellBox)};
}

SAMRAI::hier::Box ghostFieldBoxOf3D(GridYee3D const& layout, HybridQuantity::Scalar qty)
{
    auto const cells = samrai_box_from(grow(layout.AMRBox(), fieldGhosts3D));
    return FieldGeom3D::toFieldBox(cells, qty, layout);
}

// integral of A_d along d from `from` over `length`: 3-point Gauss-Legendre, exact up to degree 5
double lineIntegral(Potential3 A, std::size_t const d, Vec3 from, double const length)
{
    constexpr std::array<double, 3> nodes{-0.7745966692414834, 0.0, 0.7745966692414834};
    constexpr std::array<double, 3> weights{5. / 9., 8. / 9., 5. / 9.};
    double sum = 0.;
    auto point = from;
    for (std::size_t q = 0; q < 3; ++q)
    {
        point[d] = from[d] + 0.5 * length * (1. + nodes[q]);
        sum += weights[q] * A(point)[d];
    }
    return 0.5 * length * sum;
}

// average of (curl A)_c over the face of component c at AMR index `face` on a mesh of spacing h:
// the circulation of A around the face, counterclockwise seen from +c, over its area
double faceAverage(Potential3 A, std::size_t const c, Point<int, 3> const& face, double const h)
{
    auto const a = (c + 1) % 3, b = (c + 2) % 3;
    Vec3 lo{face[0] * h, face[1] * h, face[2] * h};
    auto shifted = [&](std::size_t d) {
        auto x = lo;
        x[d] += h;
        return x;
    };
    double const circulation = lineIntegral(A, a, lo, h) + lineIntegral(A, b, shifted(a), h)
                               - lineIntegral(A, a, shifted(b), h) - lineIntegral(A, b, lo, h);
    return circulation / (h * h);
}

// B on the fine patch {0..15}^3 prolonged from the coarse patch {0..7}^3 (unit coarse spacing)
// over the fine cells {4..11}^3 (coarse cells {2..5}^3), and the region the touch-up ran on
struct Prolonged3D
{
    GridYee3D fineLayout = layoutOf3D(boxOf<3>({0, 0, 0}, {15, 15, 15}), 0.5);
    std::array<Grid3D, 3> fields{Grid3D{"Bx", fineLayout, HybridQuantity::Scalar::Bx, NaN},
                                 Grid3D{"By", fineLayout, HybridQuantity::Scalar::By, NaN},
                                 Grid3D{"Bz", fineLayout, HybridQuantity::Scalar::Bz, NaN}};
    SAMRAI::hier::Box region{SAMRAI::tbox::Dimension{3}};

    Prolonged3D(Potential3 A, bool const touchUp)
    {
        auto const coarseLayout = layoutOf3D(boxOf<3>({0, 0, 0}, {7, 7, 7}), 1.0);
        auto const fill         = boxOf<3>({4, 4, 4}, {11, 11, 11});
        std::array const qties{HybridQuantity::Scalar::Bx, HybridQuantity::Scalar::By,
                               HybridQuantity::Scalar::Bz};

        auto const refiner
            = makeMagneticRefineKernel<GridYee3D, Grid3D>(FieldRefinementOrder::Cubic);
        for (std::size_t c = 0; c < 3; ++c)
        {
            Grid3D coarse{"c", coarseLayout, qties[c], NaN};
            auto const srcFieldBox = ghostFieldBoxOf3D(coarseLayout, qties[c]);
            auto const lower
                = Point<int, 3>{srcFieldBox.lower(0), srcFieldBox.lower(1), srcFieldBox.lower(2)};
            for (std::uint32_t lx = 0; lx < coarse.shape()[0]; ++lx)
                for (std::uint32_t ly = 0; ly < coarse.shape()[1]; ++ly)
                    for (std::uint32_t lz = 0; lz < coarse.shape()[2]; ++lz)
                        coarse(lx, ly, lz)
                            = faceAverage(A, c,
                                          Point<int, 3>{lower[0] + static_cast<int>(lx),
                                                        lower[1] + static_cast<int>(ly),
                                                        lower[2] + static_cast<int>(lz)},
                                          1.0);

            auto const dstFieldBox = ghostFieldBoxOf3D(fineLayout, qties[c]);
            auto const overlapBox  = FieldGeom3D::toFieldBox(fill, qties[c], fineLayout);
            refiner->refineBox(coarse, fields[c], dstFieldBox * overlapBox,
                               fineLayout.centering(qties[c]), dstFieldBox, srcFieldBox, ratio2(3));
        }

        region = MagStrategy3D::reconstructionRegion(
            fill, samrai_box_from(grow(fineLayout.AMRBox(), fieldGhosts3D)));
        if (touchUp)
        {
            MagStrategy3D::DivScratch scratch;
            MagStrategy3D::touchUpInteriorFaces(fields, fineLayout, region, scratch);
        }
    }

    double& at(std::size_t const c, Point<int, 3> const& amr)
    {
        auto const local = fineLayout.AMRToLocal(amr);
        return fields[c](local[0], local[1], local[2]);
    }

    // the faces of component c over the region, in AMR indices
    auto faces(std::size_t const c) const
    {
        return phare_box_from<3>(
            FieldGeom3D::toFieldBox(region, fields[c].physicalQuantity(), fineLayout));
    }

    // the largest |divergence| of the fine cells of the region, in face-average differences
    double maxDivergence()
    {
        double maxDiv = 0.;
        for_each_point(phare_box_from<3>(region), [&](auto const& cell) {
            double div = 0.;
            for (std::size_t c = 0; c < 3; ++c)
            {
                auto upper = cell;
                upper[c] += 1;
                div += at(c, upper) - at(c, cell);
            }
            maxDiv = std::max(maxDiv, std::abs(div));
        });
        return maxDiv;
    }
};

// A of degree 4: B = curl A is a cubic polynomial in each coordinate, with cross terms in every
// component
Vec3 quarticPotential(Vec3 const& x)
{
    auto const [X, Y, Z] = x;
    return {0.01 * Y * Y * Y * Z + 0.02 * X * Y * Z * Z - 0.03 * Y * Y,
            0.015 * X * Z * Z * Z - 0.01 * X * X * Y * Z + 0.04 * X * Z,
            0.012 * X * X * X * Y + 0.02 * X * Y * Y * Z - 0.05 * X * Y};
}

// a smooth potential no cubic reproduces
Vec3 smoothPotential(Vec3 const& x)
{
    auto const [X, Y, Z] = x;
    return {std::sin(0.7 * Y) * std::cos(0.4 * Z) + 0.3 * std::sin(0.5 * X * Y),
            std::cos(0.6 * Z) * std::sin(0.3 * X) + 0.2 * std::cos(0.4 * Y * Z),
            std::sin(0.5 * X) * std::cos(0.8 * Y) + 0.1 * std::sin(0.3 * X * Z)};
}
} // namespace


// Fourth-order prolongation reproduces a cubic B: every fine face of the region, those on coarse
// faces and the interior ones, is the exact average of B over it, and the fine cells keep zero
// divergence (the touch-up has nothing to correct).
TEST(magneticProlongation3D, cubicIsReproducedExactly)
{
    Prolonged3D prolonged{quarticPotential, /*touchUp=*/true};

    for (std::size_t c = 0; c < 3; ++c)
    {
        std::size_t interior = 0;
        for_each_point(prolonged.faces(c), [&](auto const& face) {
            auto const value = prolonged.at(c, face);
            ASSERT_TRUE(std::isfinite(value)) << "component " << c << " face not written";
            EXPECT_NEAR(value, faceAverage(quarticPotential, c, face, 0.5), 1e-12)
                << "component " << c << " at (" << face[0] << "," << face[1] << "," << face[2]
                << ")";
            if (face[c] % 2 != 0)
                ++interior;
        });
        EXPECT_GT(interior, 0u);
    }
    EXPECT_LT(prolonged.maxDivergence(), 1e-12);
}


// On a divergence-free B no cubic reproduces, the fine faces the stencils fill do not close: the
// touch-up brings the divergence of every fine cell of the region back to zero.
TEST(magneticProlongation3D, divergenceFreeCoarseDataGivesDivergenceFreeFineData)
{
    EXPECT_GT((Prolonged3D{smoothPotential, /*touchUp=*/false}.maxDivergence()), 1e-6);
    EXPECT_LT((Prolonged3D{smoothPotential, /*touchUp=*/true}.maxDivergence()), 1e-12);
}

int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);

    SAMRAI::tbox::SAMRAI_MPI::init(&argc, &argv);
    SAMRAI::tbox::SAMRAIManager::initialize();
    SAMRAI::tbox::SAMRAIManager::startup();


    int testResult = RUN_ALL_TESTS();

    SAMRAI::tbox::SAMRAIManager::shutdown();
    SAMRAI::tbox::SAMRAIManager::finalize();
    SAMRAI::tbox::SAMRAI_MPI::finalize();

    return testResult;
}
