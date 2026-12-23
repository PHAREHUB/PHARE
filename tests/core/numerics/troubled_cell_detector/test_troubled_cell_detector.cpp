#include "phare_core.hpp"
#include "simulator/simulator_def.hpp"
#include "core/numerics/point_values_handler/point_value_converter.hpp"
#include "core/numerics/point_values_handler/troubled_cell_detector.hpp"

#include "gtest/gtest.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>

namespace PHARE::core
{
namespace
{
    constexpr double NaN = std::numeric_limits<double>::quiet_NaN();
    constexpr double pi  = std::numbers::pi;

    constexpr std::uint32_t nCells = 32;
    constexpr double meshSize      = 1. / nCells;
    constexpr std::uint32_t jump   = nCells / 2; // first physical cell of the right state, along x

    constexpr SimOpts fourthOrder(std::size_t const dim)
    {
        return SimOpts{dim,
                       0,
                       0,
                       MHDOpts::MHDOrder::O4,
                       MHDOpts::ReconstructionType::WENOZ,
                       MHDOpts::SlopeLimiterType::None,
                       MHDOpts::RiemannSolverType::Rusanov};
    }

    template<std::size_t dim>
    struct Types
    {
        using Model    = PHARE_Types<fourthOrder(dim)>::MHD;
        using Layout   = Model::GridLayout_t;
        using Grid     = Model::Grid_t;
        using Field    = Model::Field_t;
        using VecField = Model::VecField_t;
    };

    template<typename T>
    struct OwnedField
    {
        OwnedField(typename T::Layout const& layout, MHDQuantity::Scalar const qty)
            : grid{"f", layout, qty, NaN}
            , field{"f", qty}
        {
            field.setBuffer(&grid);
        }

        OwnedField(OwnedField const&)            = delete;
        OwnedField& operator=(OwnedField const&) = delete;

        typename T::Grid grid;
        typename T::Field field;
    };

    template<typename T>
    struct OwnedVecField
    {
        OwnedVecField(typename T::Layout const& layout, MHDQuantity::Vector const qty)
            : view{"v", qty}
            , grids{make_(layout, 0), make_(layout, 1), make_(layout, 2)}
        {
            view.setBuffer(&grids);
        }

        OwnedVecField(OwnedVecField const&)            = delete;
        OwnedVecField& operator=(OwnedVecField const&) = delete;

        typename T::VecField view;
        std::array<typename T::Grid, 3> grids;

    private:
        auto make_(typename T::Layout const& layout, std::size_t const i) const
        {
            return typename T::Grid{view[i].name(), layout, view[i].physicalQuantity(), NaN};
        }
    };

    template<typename T>
    auto makeLayout()
    {
        constexpr auto dim = T::Layout::dimension;
        std::array<double, dim> dl;
        std::array<std::uint32_t, dim> cells;
        dl.fill(meshSize);
        cells.fill(nCells);
        return typename T::Layout{dl, cells, Point<double, dim>{}};
    }

    // position of a local index in units of the domain length, 0 on the lower physical boundary
    template<typename Layout, typename Field>
    auto position(Layout const& layout, Field const& field, MeshIndex<Layout::dimension> const& idx)
    {
        auto const centering = layout.centering(field.physicalQuantity());
        std::array<double, Layout::dimension> x;
        for (std::size_t d = 0; d < Layout::dimension; ++d)
        {
            auto const dir   = static_cast<Direction>(d);
            auto const start = static_cast<double>(layout.physicalStartIndex(centering[d], dir));
            auto const shift = centering[d] == QtyCentering::dual ? 0.5 : 0.;
            x[d]             = (static_cast<double>(idx[d]) - start + shift) * meshSize;
        }
        return x;
    }

    // fn(position, first index) on the whole ghost box
    template<typename Layout, typename Field, typename Fn>
    void fill(Layout const& layout, Field& field, Fn&& fn)
    {
        layout.evalOnGhostBox(field, [&](auto&... args) mutable {
            MeshIndex<Layout::dimension> const idx{args...};
            field(idx) = fn(position(layout, field, idx), idx[0]);
        });
    }

    // a wave along the diagonal, with extrema inside the domain
    template<std::size_t dim>
    double wave(std::array<double, dim> const& x)
    {
        double phase = 0.3;
        for (std::size_t d = 0; d < dim; ++d)
            phase += 2. * pi * x[d];
        return std::sin(phase);
    }

    template<typename Layout>
    bool isRightState(Layout const& layout, std::size_t const xIndex)
    {
        return xIndex >= layout.physicalStartIndex(QtyCentering::dual, Direction::X) + jump;
    }

    // the primitives of a state, the detector's scratch and its flags
    template<typename T>
    struct Primitives
    {
        explicit Primitives(typename T::Layout const& layout)
            : rho{layout, MHDQuantity::Scalar::rho}
            , P{layout, MHDQuantity::Scalar::P}
            , V{layout, MHDQuantity::Vector::V}
            , sensed{layout, MHDQuantity::Scalar::rho}
            , troubled{layout, MHDQuantity::Scalar::rho}
        {
        }

        void detect(typename T::Layout const& layout, ConversionLimiterInfo const& info)
        {
            TroubledCellDetector<typename T::Layout>{layout, info}(rho.field, V.view, P.field,
                                                                   sensed.field, troubled.field);
        }

        OwnedField<T> rho, P;
        OwnedVecField<T> V;
        OwnedField<T> sensed, troubled;
    };

    ConversionLimiterInfo const limiter{TroubledCellDetectorType::DerivativeRatio,
                                        ConversionLimiterInfo::defaultThreshold};
} // namespace


TEST(TroubledCellSensors, areSilentOnAResolvedWaveExtremaIncluded)
{
    auto const u = [](int const i) { return 1. + 0.5 * std::sin(2. * pi * i / nCells); };

    for (int i = 0; i < static_cast<int>(nCells); ++i)
        EXPECT_LT(derivativeRatioSensor({u(i - 2), u(i - 1), u(i), u(i + 1), u(i + 2)}, u(i)),
                  ConversionLimiterInfo::defaultThreshold);
}

TEST(TroubledCellSensors, fireOnAJump)
{
    // a x10 density jump: the cells of the light side whose five-point stencil holds it fire, those
    // of the dense side, which compare it to their own larger density, do not
    auto constexpr threshold = ConversionLimiterInfo::defaultThreshold;
    EXPECT_GT(derivativeRatioSensor({1., 1., 1., 1., 10.}, 1.), threshold);
    EXPECT_GT(derivativeRatioSensor({1., 1., 1., 10., 10.}, 1.), threshold);
    EXPECT_LT(derivativeRatioSensor({1., 1., 10., 10., 10.}, 10.), threshold);
    EXPECT_LT(derivativeRatioSensor({1., 10., 10., 10., 10.}, 10.), threshold);
    EXPECT_DOUBLE_EQ(derivativeRatioSensor({1., 1., 1., 1., 1.}, 1.), 0.);
}

TEST(ConversionLimiterInfo, isReadFromTheAlgoDict)
{
    initializer::PHAREDict dict;
    EXPECT_FALSE(ConversionLimiterInfo::FROM(dict).enabled());

    dict["conversion_limiter"]["detector"] = std::string{"derivative_ratio"};
    auto const ratio                       = ConversionLimiterInfo::FROM(dict);
    EXPECT_EQ(ratio.detector, TroubledCellDetectorType::DerivativeRatio);
    EXPECT_DOUBLE_EQ(ratio.threshold, 0.7);
    EXPECT_TRUE(ratio.enabled());

    dict["conversion_limiter"]["threshold"] = 0.2;
    EXPECT_DOUBLE_EQ(ConversionLimiterInfo::FROM(dict).threshold, 0.2);

    dict["conversion_limiter"]["detector"] = std::string{"none"};
    EXPECT_FALSE(ConversionLimiterInfo::FROM(dict).enabled());

    dict["conversion_limiter"]["detector"] = std::string{"minmod"};
    EXPECT_THROW(ConversionLimiterInfo::FROM(dict), std::runtime_error);
}


template<typename T>
struct TroubledCells : public ::testing::Test
{
    using Layout                    = typename T::Layout;
    static constexpr auto dimension = Layout::dimension;

    Layout layout = makeLayout<T>();
};

using Dimensions = ::testing::Types<Types<1>, Types<2>, Types<3>>;
TYPED_TEST_SUITE(TroubledCells, Dimensions);


TYPED_TEST(TroubledCells, noneOnASmoothStateAndGhostsAreLeftAlone)
{
    constexpr auto dim = TestFixture::dimension;
    auto const& layout = this->layout;

    Primitives<TypeParam> s{layout};
    fill(layout, s.rho.field, [](auto const& x, auto) { return 1. + 0.3 * wave<dim>(x); });
    fill(layout, s.P.field, [](auto const& x, auto) { return 1. - 0.3 * wave<dim>(x); });
    for (auto& component : s.V.view)
        fill(layout, component, [](auto const& x, auto) { return 0.5 * wave<dim>(x); });

    s.detect(layout, limiter);

    std::size_t flagged = 0, cells = 0;
    layout.evalOnBox(s.troubled.field, [&](auto&... args) mutable {
        ++cells;
        flagged += s.troubled.field(args...) != 0.;
    });
    EXPECT_EQ(flagged, 0u);

    std::size_t untouched = 0;
    for (auto const v : s.troubled.grid)
        untouched += std::isnan(v);
    EXPECT_EQ(untouched, s.troubled.grid.size() - cells);
}

TYPED_TEST(TroubledCells, areTheCellsThatSenseADensityJumpAndTheirFaceNeighbours)
{
    auto const& layout = this->layout;
    auto const first   = layout.physicalStartIndex(QtyCentering::dual, Direction::X) + jump;

    Primitives<TypeParam> s{layout};
    fill(layout, s.rho.field,
         [&](auto const&, auto const i) { return isRightState(layout, i) ? 10. : 1.; });
    fill(layout, s.P.field, [](auto const&, auto) { return 1.; });
    for (auto& component : s.V.view)
        fill(layout, component, [](auto const&, auto) { return 0.; });

    s.detect(layout, limiter);

    // only the light-side cells within reach of the jump sense it (see fireOnAJump); the flags are
    // those cells and their face neighbours, the first dense cell included
    auto constexpr reach = TroubledCellDetector<typename TypeParam::Layout>::sensorReach;
    layout.evalOnBox(s.troubled.field, [&](auto&... args) mutable {
        MeshIndex<TestFixture::dimension> const idx{args...};
        bool const expected = idx[0] + reach + 1 >= first && idx[0] <= first;
        EXPECT_EQ(s.troubled.field(idx), expected ? 1. : 0.) << "x index " << idx[0];
    });
}

TYPED_TEST(TroubledCells, pressureAndVelocityJumpsAreSensed)
{
    auto const& layout = this->layout;
    auto const first   = layout.physicalStartIndex(QtyCentering::dual, Direction::X) + jump;

    auto const flaggedAtJump = [&](bool const inPressure) {
        // 1 everywhere, or stepping to 5 at the jump
        auto const profile = [&](bool const stepped) {
            return [&layout, stepped](auto const&, auto const i) {
                return stepped && isRightState(layout, i) ? 5. : 1.;
            };
        };

        Primitives<TypeParam> s{layout};
        fill(layout, s.rho.field, profile(false));
        fill(layout, s.P.field, profile(inPressure));
        for (auto& component : s.V.view)
            fill(layout, component, profile(!inPressure));
        s.detect(layout, limiter);

        MeshIndex<TestFixture::dimension> idx;
        for (std::size_t d = 0; d < TestFixture::dimension; ++d)
            idx[d] = layout.physicalStartIndex(QtyCentering::dual, static_cast<Direction>(d)) + 3;
        idx[0] = first;
        return s.troubled.field(idx) == 1.;
    };

    EXPECT_TRUE(flaggedAtJump(true));
    EXPECT_TRUE(flaggedAtJump(false));
}


// what PointValueConverter::toPointValues reads and writes
template<typename T>
struct ConservedFields
{
    explicit ConservedFields(typename T::Layout const& layout)
        : rhoOwner{layout, MHDQuantity::Scalar::rho}
        , EtotOwner{layout, MHDQuantity::Scalar::Etot}
        , troubledOwner{layout, MHDQuantity::Scalar::rho}
        , rhoVOwner{layout, MHDQuantity::Vector::rhoV}
        , BOwner{layout, MHDQuantity::Vector::B}
        , rho{rhoOwner.field}
        , Etot{EtotOwner.field}
        , troubled{troubledOwner.field}
        , rhoV{rhoVOwner.view}
        , B{BOwner.view}
    {
    }

    OwnedField<T> rhoOwner, EtotOwner, troubledOwner;
    OwnedVecField<T> rhoVOwner, BOwner;
    typename T::Field &rho, &Etot, &troubled;
    typename T::VecField &rhoV, &B;
};

// A troubled cell keeps its averages, and B its face averages on every face of that cell; every
// other point value is that of the unlimited conversion.
TYPED_TEST(TroubledCells, keepTheirAveragesAndThoseOfBOnTheirFaces)
{
    constexpr auto dim = TestFixture::dimension;
    using Layout       = typename TypeParam::Layout;
    auto const& layout = this->layout;

    ConservedFields<TypeParam> state{layout}, pv{layout}, unlimited{layout};
    auto const profile = [](auto const& x, auto) { return 1. + 0.3 * wave<dim>(x); };
    fill(layout, state.rho, profile);
    fill(layout, state.Etot, [](auto const& x, auto) { return 3. + 0.3 * wave<dim>(x); });
    for (auto& component : state.rhoV)
        fill(layout, component, profile);
    for (auto& component : state.B)
        fill(layout, component, profile);

    MeshIndex<dim> troubledCell;
    for (std::size_t d = 0; d < dim; ++d)
        troubledCell[d]
            = layout.physicalStartIndex(QtyCentering::dual, static_cast<Direction>(d)) + 7 + d;
    fill(layout, pv.troubled, [](auto const&, auto) { return 0.; });
    pv.troubled(troubledCell) = 1.;

    PointValueConverter<Layout>{layout}.toPointValues(unlimited, state);
    PointValueConverter<Layout>{layout, limiter}.toPointValues(pv, state);

    // `isLimited` tells whether the point value at an index must be the average
    auto const check = [&](auto const& average, auto const& pointValue, auto const& free,
                           auto const& isLimited, std::size_t const expected) {
        std::size_t limitedValues = 0, corrected = 0;
        layout.evalOnBox(average, [&](auto&... args) {
            MeshIndex<dim> const idx{args...};
            bool const averaged = isLimited(idx);
            EXPECT_EQ(pointValue(idx), averaged ? average(idx) : free(idx));
            limitedValues += averaged;
            corrected += averaged and free(idx) != average(idx);
        });
        EXPECT_EQ(limitedValues, expected);
        return corrected;
    };

    auto const inCell = [&](auto const& idx) { return idx == troubledCell; };
    EXPECT_EQ(check(state.rho, pv.rho, unlimited.rho, inCell, 1u), 1u);
    EXPECT_EQ(check(state.Etot, pv.Etot, unlimited.Etot, inCell, 1u), 1u);
    for (auto const c : {Component::X, Component::Y, Component::Z})
        EXPECT_EQ(check(state.rhoV(c), pv.rhoV(c), unlimited.rhoV(c), inCell, 1u), 1u);

    for (std::size_t c = 0; c < 3; ++c)
    {
        auto const component = static_cast<Component>(c);
        bool const hasNormal = c < dim; // otherwise cell-centred in this dimension
        auto otherFace       = troubledCell;
        if (hasNormal)
            ++otherFace[c];
        auto const onFace
            = [&](auto const& idx) { return idx == troubledCell or idx == otherFace; };

        std::size_t const nFaces = hasNormal ? 2 : 1;
        auto const corrected
            = check(state.B(component), pv.B(component), unlimited.B(component), onFace, nFaces);
        // without transverse direction (Bx in 1D) the conversion is the identity
        EXPECT_EQ(corrected, dim == 1 and c == 0 ? 0u : nFaces) << "B component " << c;
    }
}

} // namespace PHARE::core


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
