#include "phare_core.hpp"
#include "initializer/data_provider.hpp"
#include "simulator/simulator_def.hpp"

#include "core/data/grid/grid.hpp"
#include "core/data/vecfield/vecfield.hpp"
#include "core/data/vecfield/magnetic_field_initializer.hpp"
#include "core/numerics/differential_operators.hpp"
#include "core/data/field/initializers/field_user_initializer.hpp"
#include "core/utilities/span.hpp"

#include "gtest/gtest.h"

#include <array>
#include <cmath>
#include <memory>
#include <optional>
#include <string>
#include <vector>
#include <algorithm>
#include <limits>

using namespace PHARE::core;
using namespace PHARE::initializer;


// MHD layouts need consistent MHD options, hybrid ones only an interpolation order
constexpr PHARE::SimOpts mhdOpts(std::size_t dim)
{
    return PHARE::SimOpts{dim,
                          0,
                          0,
                          PHARE::MHDOpts::ReconstructionType::WENOZ,
                          PHARE::MHDOpts::SlopeLimiterType::None,
                          PHARE::MHDOpts::RiemannSolverType::Rusanov};
}

template<std::size_t dim_, typename Layout_, typename Quantity_>
struct Case
{
    static constexpr std::size_t dim = dim_;
    using Layout                     = Layout_;
    using Quantity                   = Quantity_;
};

template<std::size_t dim>
using HybridCase
    = Case<dim, typename PHARE_Types<PHARE::SimOpts{dim, 1}>::Hybrid::GridLayout_t, HybridQuantity>;

template<std::size_t dim>
using MHDCase = Case<dim, typename PHARE_Types<mhdOpts(dim)>::MHD::GridLayout_t, MHDQuantity>;


// analytic, non periodic, with a linear part (as a uniform-field vector potential would have)
double ax_fn(double x, double y, double z)
{
    return 0.7 * std::cos(1.3 * y + 0.4 * z) + 0.2 * x * y;
}
double ay_fn(double x, double /*y*/, double z)
{
    return 1.1 * std::sin(0.9 * x - 0.5 * z) - 0.3 * z + 0.15 * x;
}
double az_fn(double x, double y, double /*z*/)
{
    return 2.0 * std::sin(1.7 * x) * std::cos(0.8 * y) + 0.5 * y + 3.0;
}
double bz_fn(double x, double y, double /*z*/)
{
    return 0.4 + 0.1 * x * y;
}
double bx_fn(double x, double y, double z)
{
    return 1.0 + 0.3 * std::sin(x + 2 * y + z);
}
double by_fn(double x, double y, double z)
{
    return -0.2 * std::cos(x * y) + 0.1 * z;
}


double cax_fn(double x, double y, double z)
{
    return std::cos(1.3 * y + 0.4 * z + 1.1 * x) + 0.2 * x * x * y;
}
double cay_fn(double x, double y, double z)
{
    return std::sin(0.9 * x - 0.5 * z + 1.7 * y) + 0.15 * x * z * y * y;
}
double caz_fn(double x, double y, double z)
{
    return 2.0 * std::sin(1.7 * x + 0.9 * z) * std::cos(0.8 * y) + 3.0 * x * z * z;
}


template<std::size_t dim, typename F>
InitFunction<dim> make_fn(F f)
{
    using Param  = InitFunctionHelper<double, dim>::param_type;
    using Return = std::shared_ptr<Span<double>>;

    if constexpr (dim == 2)
        return [f](Param x, Param y) -> Return {
            std::vector<double> v(x.size());
            for (std::size_t i = 0; i < x.size(); ++i)
                v[i] = f(x[i], y[i], 0.);
            return std::make_shared<VectorSpan<double>>(std::move(v));
        };
    else
        return [f](Param x, Param y, Param z) -> Return {
            std::vector<double> v(x.size());
            for (std::size_t i = 0; i < x.size(); ++i)
                v[i] = f(x[i], y[i], z[i]);
            return std::make_shared<VectorSpan<double>>(std::move(v));
        };
}


template<typename CaseT>
struct MagneticFieldInitializerTest : public ::testing::Test
{
    static constexpr auto dim = CaseT::dim;
    using Layout              = typename CaseT::Layout;
    using Quantity            = typename CaseT::Quantity;
    using Scalar              = typename Quantity::Scalar;
    using Grid_t              = Grid<NdArrayVector<dim, double>, Scalar>;
    using Field_t             = Field<dim, Scalar>;
    using VecField_t          = VecField<Field_t, Quantity>;

    static Layout make_layout()
    {
        // non-zero AMR offset so AMR <-> local index conversions are exercised
        if constexpr (dim == 2)
            return {{{0.1, 0.2}}, {{20, 16}}, {0.5, -0.3}, Box<int, 2>{{3, 5}, {22, 20}}};
        else
            return {{{0.1, 0.2, 0.3}},
                    {{12, 10, 8}},
                    {0.5, -0.3, 0.2},
                    Box<int, 3>{{3, 5, 1}, {14, 14, 8}}};
    }

    Layout layout = make_layout();

    std::array<Grid_t, 3> bgrids{Grid_t{"B_x", layout, Scalar::Bx, 0.},
                                 Grid_t{"B_y", layout, Scalar::By, 0.},
                                 Grid_t{"B_z", layout, Scalar::Bz, 0.}};
    VecField_t B{"B", Quantity::Vector::B};

    // A sampled independently of the code under test, for the reference stencil
    std::array<Grid_t, 3> agrids{Grid_t{"A_x", layout, Scalar::Ex, 0.},
                                 Grid_t{"A_y", layout, Scalar::Ey, 0.},
                                 Grid_t{"A_z", layout, Scalar::Ez, 0.}};
    VecField_t A{"A", Quantity::Vector::E};

    MagneticFieldInitializerTest()
    {
        for (std::size_t i = 0; i < 3; ++i)
        {
            B[i].setBuffer(&bgrids[i]);
            A[i].setBuffer(&agrids[i]);
        }
    }

    void sample_A(bool with_in_plane = true)
    {
        auto fx = with_in_plane ? make_fn<dim>(ax_fn) : make_fn<dim>([](auto...) { return 0.; });
        auto fy = with_in_plane ? make_fn<dim>(ay_fn) : make_fn<dim>([](auto...) { return 0.; });
        FieldUserFunctionInitializer::initialize(*&agrids[0], layout, fx);
        FieldUserFunctionInitializer::initialize(*&agrids[1], layout, fy);
        FieldUserFunctionInitializer::initialize(*&agrids[2], layout, make_fn<dim>(az_fn));
    }

    double A_scale() const
    {
        double m = 0;
        for (auto const& g : agrids)
            for (std::size_t i = 0; i < g.size(); ++i)
                m = std::max(m, std::abs(g.data()[i]));
        return m;
    }

    double min_dl() const
    {
        auto const dl = layout.meshSize();
        return *std::min_element(dl.begin(), dl.end());
    }

    auto range(Scalar qty, Direction dir) const
    {
        auto const [s, e] = layout.ghostStartToEnd(qty, dir);
        return std::array<std::uint32_t, 2>{s, e};
    }

    // hand-written edge -> face two-point curl, independent of the curl operator
    double ref_B(std::size_t c, std::uint32_t i, std::uint32_t j, std::uint32_t k = 0) const
    {
        auto const& Ax  = *&agrids[0];
        auto const& Ay  = *&agrids[1];
        auto const& Az  = *&agrids[2];
        auto const idx  = layout.inverseMeshSize();
        auto const idx_ = idx[0], idy = idx[1];
        if constexpr (dim == 2)
        {
            if (c == 0)
                return idy * (Az(i, j + 1) - Az(i, j));
            if (c == 1)
                return -(idx_ * (Az(i + 1, j) - Az(i, j)));
            return idx_ * (Ay(i + 1, j) - Ay(i, j)) - idy * (Ax(i, j + 1) - Ax(i, j));
        }
        else
        {
            auto const idz = idx[2];
            if (c == 0)
                return idy * (Az(i, j + 1, k) - Az(i, j, k))
                       - idz * (Ay(i, j, k + 1) - Ay(i, j, k));
            if (c == 1)
                return idz * (Ax(i, j, k + 1) - Ax(i, j, k))
                       - idx_ * (Az(i + 1, j, k) - Az(i, j, k));
            return idx_ * (Ay(i + 1, j, k) - Ay(i, j, k)) - idy * (Ax(i, j + 1, k) - Ax(i, j, k));
        }
    }

    // B component c equals the reference curl at every ghost-box node, returns nbr nodes checked
    std::size_t expect_B_is_curl(std::size_t c)
    {
        auto const qty   = std::array{Scalar::Bx, Scalar::By, Scalar::Bz}[c];
        auto const& Bc   = *&bgrids[c];
        auto const rx    = range(qty, Direction::X);
        auto const ry    = range(qty, Direction::Y);
        auto const tol   = curl_tolerance();
        std::size_t n    = 0;
        auto const check = [&](double actual, double expected, auto... ijk) {
            ++n;
            EXPECT_NEAR(actual, expected, tol)
                << "B" << c << " mismatch at (" << ((std::to_string(ijk) + ",") + ...) << ")";
        };
        for (auto i = rx[0]; i <= rx[1]; ++i)
            for (auto j = ry[0]; j <= ry[1]; ++j)
            {
                if constexpr (dim == 2)
                {
                    check(Bc(i, j), ref_B(c, i, j), i, j);
                }
                else
                {
                    auto const rz = range(qty, Direction::Z);
                    for (auto k = rz[0]; k <= rz[1]; ++k)
                    {
                        check(Bc(i, j, k), ref_B(c, i, j, k), i, j, k);
                    }
                }
            }
        return n;
    }

    // max |div B| over every cell whose faces all lie in the ghost box
    double max_divB() const
    {
        auto const& Bx  = *&bgrids[0];
        auto const& By  = *&bgrids[1];
        auto const idx  = layout.inverseMeshSize();
        auto const cx   = range(Scalar::Bz, Direction::X); // dual in x
        auto const cy   = range(Scalar::Bz, Direction::Y); // dual in y
        double max_divB = 0;
        for (auto i = cx[0]; i <= cx[1]; ++i)
            for (auto j = cy[0]; j <= cy[1]; ++j)
            {
                if constexpr (dim == 2)
                {
                    auto const d
                        = idx[0] * (Bx(i + 1, j) - Bx(i, j)) + idx[1] * (By(i, j + 1) - By(i, j));
                    max_divB = std::max(max_divB, std::abs(d));
                }
                else
                {
                    auto const& Bz = *&bgrids[2];
                    auto const cz  = range(Scalar::Bx, Direction::Z); // dual in z
                    for (auto k = cz[0]; k <= cz[1]; ++k)
                    {
                        auto const d = idx[0] * (Bx(i + 1, j, k) - Bx(i, j, k))
                                       + idx[1] * (By(i, j + 1, k) - By(i, j, k))
                                       + idx[2] * (Bz(i, j, k + 1) - Bz(i, j, k));
                        max_divB = std::max(max_divB, std::abs(d));
                    }
                }
            }
        return max_divB;
    }

    double divB_tolerance() const { return 1e-12 * A_scale() / (min_dl() * min_dl()); }

    double curl_tolerance() const
    {
        return 4 * std::numeric_limits<double>::epsilon() * A_scale() / min_dl();
    }

    // B component c equals the user function sampled at its own centring
    void expect_B_is_sampled(std::size_t c, InitFunction<dim> const& fn)
    {
        auto const qty = std::array{Scalar::Bx, Scalar::By, Scalar::Bz}[c];
        Grid_t expected{"expected", layout, qty, 0.};
        FieldUserFunctionInitializer::initialize(*&expected, layout, fn);
        auto const& actual = bgrids[c];
        ASSERT_EQ(actual.size(), expected.size());
        for (std::size_t i = 0; i < actual.size(); ++i)
        {
            EXPECT_EQ(actual.data()[i], expected.data()[i]) << "B" << c << " flat index " << i;
        }
    }

    PHAREDict vecpot_dict(bool with_in_plane = true) const
    {
        PHAREDict dict;
        auto zero                               = make_fn<dim>([](auto...) { return 0.; });
        dict["vector_potential"]["x_component"] = with_in_plane ? make_fn<dim>(ax_fn) : zero;
        dict["vector_potential"]["y_component"] = with_in_plane ? make_fn<dim>(ay_fn) : zero;
        dict["vector_potential"]["z_component"] = make_fn<dim>(az_fn);
        return dict;
    }
};


template<typename Layout_, typename Quantity_, std::size_t dim_>
struct LevelData
{
    using Scalar     = Quantity_::Scalar;
    using Grid_t     = Grid<NdArrayVector<dim_, double>, Scalar>;
    using Field_t    = Field<dim_, Scalar>;
    using VecField_t = VecField<Field_t, Quantity_>;

    LevelData(Layout_ const& l)
        : layout{l}
        , grids{Grid_t{"B_x", layout, Scalar::Bx, 0.}, Grid_t{"B_y", layout, Scalar::By, 0.},
                Grid_t{"B_z", layout, Scalar::Bz, 0.}}
        , B{"B", Quantity_::Vector::B}
    {
        for (std::size_t i = 0; i < 3; ++i)
            B[i].setBuffer(&grids[i]);
    }

    LevelData(LevelData const&) = delete;

    Layout_ layout;
    std::array<Grid_t, 3> grids;
    VecField_t B;
};


template<typename CaseT>
struct SubEdgeMeanTest : public ::testing::Test
{
    static constexpr auto dim = CaseT::dim;
    using Layout              = CaseT::Layout;
    using Quantity            = CaseT::Quantity;
    using Level               = LevelData<Layout, Quantity, dim>;
    using Scalar              = Quantity::Scalar;

    static Layout make_layout(int level)
    {
        double const f        = level == 0 ? 1. : 0.5;
        std::uint32_t const n = level == 0 ? 1 : 2;
        int const lo_f        = level == 0 ? 1 : 2;
        if constexpr (dim == 2)
            return {
                {{0.1 * f, 0.2 * f}},
                {{20 * n, 16 * n}},
                {0.5, -0.3},
                Box<int, 2>{{3 * lo_f, 5 * lo_f}, {22 * lo_f + (lo_f - 1), 20 * lo_f + (lo_f - 1)}},
                level};
        else
            return {{{0.1 * f, 0.2 * f, 0.3 * f}},
                    {{12 * n, 10 * n, 8 * n}},
                    {0.5, -0.3, 0.2},
                    Box<int, 3>{
                        {3 * lo_f, 5 * lo_f, 1 * lo_f},
                        {14 * lo_f + (lo_f - 1), 14 * lo_f + (lo_f - 1), 8 * lo_f + (lo_f - 1)}},
                    level};
    }

    static PHAREDict dict(int finest_level, std::optional<bool> given = std::nullopt)
    {
        PHAREDict d;
        d["vector_potential"]["x_component"]  = make_fn<dim>(cax_fn);
        d["vector_potential"]["y_component"]  = make_fn<dim>(cay_fn);
        d["vector_potential"]["z_component"]  = make_fn<dim>(caz_fn);
        d["vector_potential"]["finest_level"] = finest_level;
        if (given)
            for (auto const c : {"x", "y", "z"})
                d["vector_potential"][std::string{c} + "_given"] = *given;
        return d;
    }

    static std::unique_ptr<Level> init(int level, int finest_level,
                                       std::optional<bool> given = std::nullopt)
    {
        auto data = std::make_unique<Level>(make_layout(level));
        MagneticFieldInitializer<dim> initializer{dict(finest_level, given)};
        initializer.initialize(data->B, data->layout);
        return data;
    }

    static double max_divB(Level const& data)
    {
        auto const& layout = data.layout;
        auto const idx     = layout.inverseMeshSize();
        auto const range
            = [&](Scalar qty, Direction dir) { return layout.ghostStartToEnd(qty, dir); };
        auto const& Bx  = data.grids[0];
        auto const& By  = data.grids[1];
        auto const cx   = range(Scalar::Bz, Direction::X);
        auto const cy   = range(Scalar::Bz, Direction::Y);
        double max_divB = 0;
        for (auto i = std::get<0>(cx); i <= std::get<1>(cx); ++i)
            for (auto j = std::get<0>(cy); j <= std::get<1>(cy); ++j)
            {
                if constexpr (dim == 2)
                {
                    auto const d
                        = idx[0] * (Bx(i + 1, j) - Bx(i, j)) + idx[1] * (By(i, j + 1) - By(i, j));
                    max_divB = std::max(max_divB, std::abs(d));
                }
                else
                {
                    auto const& Bz = data.grids[2];
                    auto const cz  = range(Scalar::Bx, Direction::Z);
                    for (auto k = std::get<0>(cz); k <= std::get<1>(cz); ++k)
                    {
                        auto const d = idx[0] * (Bx(i + 1, j, k) - Bx(i, j, k))
                                       + idx[1] * (By(i, j + 1, k) - By(i, j, k))
                                       + idx[2] * (Bz(i, j, k + 1) - Bz(i, j, k));
                        max_divB = std::max(max_divB, std::abs(d));
                    }
                }
            }
        return max_divB;
    }

    static double divB_tolerance(Level const& data)
    {
        auto const dl = data.layout.meshSize();
        auto const h  = *std::min_element(dl.begin(), dl.end());
        return 1e-12 * 60. / (h * h);
    }

    static double max_abs(Level const& data)
    {
        double m = 0;
        for (auto const& g : data.grids)
            for (std::size_t i = 0; i < g.size(); ++i)
                m = std::max(m, std::abs(g.data()[i]));
        return m;
    }
};

using MHDCases = ::testing::Types<MHDCase<2>, MHDCase<3>>;
TYPED_TEST_SUITE(SubEdgeMeanTest, MHDCases);


TYPED_TEST(SubEdgeMeanTest, subEdgeMeansMakeCoarseFacesTheMeanOfFineFaces)
{
    constexpr auto dim = TestFixture::dim;
    using Scalar       = TestFixture::Scalar;

    auto const coarse = TestFixture::init(0, 1);
    auto const fine   = TestFixture::init(1, 1);
    auto const bmax   = TestFixture::max_abs(*coarse);
    ASSERT_GT(bmax, 0.);

    std::size_t checked = 0;
    for (std::size_t c = 0; c < 3; ++c)
    {
        auto const qty = std::array{Scalar::Bx, Scalar::By, Scalar::Bz}[c];
        auto const& Bc = coarse->grids[c];
        auto const& Bf = fine->grids[c];

        std::array<std::uint32_t, dim> ps{}, pe{}, pf{};
        for (std::size_t d = 0; d < dim; ++d)
        {
            auto const dir = static_cast<Direction>(d);
            ps[d]          = coarse->layout.physicalStartIndex(qty, dir);
            pe[d]          = coarse->layout.physicalEndIndex(qty, dir);
            pf[d]          = fine->layout.physicalStartIndex(qty, dir);
        }

        std::array<std::uint32_t, dim> lc = ps;
        while (true)
        {
            double sum                    = 0;
            std::size_t nbr               = 0;
            std::size_t const nTangential = 1u << (c < dim ? dim - 1 : dim);
            for (std::size_t sub = 0; sub < nTangential; ++sub)
            {
                std::array<std::uint32_t, dim> lf{};
                std::size_t bit = 0;
                for (std::size_t d = 0; d < dim; ++d)
                {
                    lf[d] = pf[d] + 2 * (lc[d] - ps[d]);
                    if (d != c)
                        lf[d] += (sub >> bit++) & 1u;
                }
                if constexpr (dim == 2)
                    sum += Bf(lf[0], lf[1]);
                else
                    sum += Bf(lf[0], lf[1], lf[2]);
                ++nbr;
            }
            double const coarseValue = [&] {
                if constexpr (dim == 2)
                    return Bc(lc[0], lc[1]);
                else
                    return Bc(lc[0], lc[1], lc[2]);
            }();
            EXPECT_NEAR(coarseValue, sum / static_cast<double>(nbr), 1e-12 * bmax)
                << "B" << c << " at coarse local (" << lc[0] << "," << lc[1]
                << (dim == 3 ? "," + std::to_string(lc[dim - 1]) : std::string{}) << ")";
            ++checked;

            std::size_t d = 0;
            while (d < dim && ++lc[d] > pe[d])
            {
                lc[d] = ps[d];
                ++d;
            }
            if (d == dim)
                break;
        }
    }
    EXPECT_GT(checked, 0u);
}

TYPED_TEST(SubEdgeMeanTest, subEdgeMeansKeepDivergenceFree)
{
    auto const coarse = TestFixture::init(0, 1);
    auto const fine   = TestFixture::init(1, 1);
    EXPECT_LE(TestFixture::max_divB(*coarse), TestFixture::divB_tolerance(*coarse));
    EXPECT_LE(TestFixture::max_divB(*fine), TestFixture::divB_tolerance(*fine));
}

TYPED_TEST(SubEdgeMeanTest, finestLevelSamplesAtMidpoints)
{
    constexpr auto dim = TestFixture::dim;
    using Level        = TestFixture::Level;
    using Scalar       = TestFixture::Scalar;

    auto const data = TestFixture::init(0, 0);

    Level reference{TestFixture::make_layout(0)};
    using Grid_t = Level::Grid_t;
    std::array<Grid_t, 3> a{Grid_t{"Ax", data->layout, Scalar::Ex, 0.},
                            Grid_t{"Ay", data->layout, Scalar::Ey, 0.},
                            Grid_t{"Az", data->layout, Scalar::Ez, 0.}};
    FieldUserFunctionInitializer::initialize(a[0], data->layout, make_fn<dim>(cax_fn));
    FieldUserFunctionInitializer::initialize(a[1], data->layout, make_fn<dim>(cay_fn));
    FieldUserFunctionInitializer::initialize(a[2], data->layout, make_fn<dim>(caz_fn));

    using VecField_t = Level::VecField_t;
    using Quantity   = TypeParam::Quantity;
    VecField_t A{"A", Quantity::Vector::E};
    for (std::size_t i = 0; i < 3; ++i)
        A[i].setBuffer(&a[i]);
    curlOnGhostBox(data->layout, A, reference.B);

    for (std::size_t c = 0; c < 3; ++c)
        for (std::size_t i = 0; i < reference.grids[c].size(); ++i)
            EXPECT_EQ(data->grids[c].data()[i], reference.grids[c].data()[i])
                << "B" << c << " flat index " << i;
}

TYPED_TEST(SubEdgeMeanTest, componentsNotGivenAreSampledAtMidpoints)
{
    auto const sampled  = TestFixture::init(0, 0);
    auto const notGiven = TestFixture::init(0, 2, false);
    auto const given    = TestFixture::init(0, 2, true);

    bool differs = false;
    for (std::size_t c = 0; c < 3; ++c)
        for (std::size_t i = 0; i < sampled->grids[c].size(); ++i)
        {
            EXPECT_EQ(notGiven->grids[c].data()[i], sampled->grids[c].data()[i])
                << "B" << c << " flat index " << i;
            differs = differs || given->grids[c].data()[i] != sampled->grids[c].data()[i];
        }
    EXPECT_TRUE(differs);
}

TYPED_TEST(SubEdgeMeanTest, lonelyLevelZeroWithDeepHierarchy)
{
    auto const data = TestFixture::init(0, 2);
    EXPECT_LE(TestFixture::max_divB(*data), TestFixture::divB_tolerance(*data));
}

TYPED_TEST(SubEdgeMeanTest, levelAboveFinestThrows)
{
    constexpr auto dim = TestFixture::dim;
    typename TestFixture::Level data{TestFixture::make_layout(1)};
    MagneticFieldInitializer<dim> initializer{TestFixture::dict(0)};
    EXPECT_THROW(initializer.initialize(data.B, data.layout), std::runtime_error);
}


using Cases = ::testing::Types<HybridCase<2>, HybridCase<3>, MHDCase<2>, MHDCase<3>>;
TYPED_TEST_SUITE(MagneticFieldInitializerTest, Cases);


TYPED_TEST(MagneticFieldInitializerTest, curlOfEdgeFieldMatchesStencilOverGhostBox)
{
    this->sample_A();
    curlOnGhostBox(this->layout, this->A, this->B);

    for (std::size_t c = 0; c < 3; ++c)
    {
        EXPECT_GT(this->expect_B_is_curl(c), 0u);
    }
}

TYPED_TEST(MagneticFieldInitializerTest, curlOfEdgeFieldIsDivergenceFreeOverGhostBox)
{
    this->sample_A();
    curlOnGhostBox(this->layout, this->A, this->B);

    EXPECT_GT(this->A_scale(), 1.); // non-trivial A, so the bound is meaningful
    EXPECT_LE(this->max_divB(), this->divB_tolerance());
}

TYPED_TEST(MagneticFieldInitializerTest, vectorPotentialModeSetsBToCurlA)
{
    MagneticFieldInitializer<TestFixture::dim> init{this->vecpot_dict()};
    init.initialize(this->B, this->layout);

    this->sample_A();
    for (std::size_t c = 0; c < 3; ++c)
    {
        EXPECT_GT(this->expect_B_is_curl(c), 0u);
    }
    EXPECT_LE(this->max_divB(), this->divB_tolerance());
}

TYPED_TEST(MagneticFieldInitializerTest, directComponentOverridesCurlInVectorPotentialMode)
{
    constexpr auto dim = TestFixture::dim;
    if constexpr (dim == 2)
    {
        auto dict           = this->vecpot_dict(/*with_in_plane=*/false);
        dict["z_component"] = make_fn<dim>(bz_fn);

        MagneticFieldInitializer<dim> init{dict};
        init.initialize(this->B, this->layout);

        this->sample_A(/*with_in_plane=*/false);
        EXPECT_GT(this->expect_B_is_curl(0), 0u);
        EXPECT_GT(this->expect_B_is_curl(1), 0u);
        this->expect_B_is_sampled(2, make_fn<dim>(bz_fn));

        // Bz does not enter the 2D divergence
        EXPECT_LE(this->max_divB(), this->divB_tolerance());
    }
    else
    {
        GTEST_SKIP() << "out-of-plane override only exists in 2D";
    }
}

TYPED_TEST(MagneticFieldInitializerTest, directComponentAlongSimulatedDirectionThrows)
{
    constexpr auto dim = TestFixture::dim;

    std::vector<std::string> keys{"x_component", "y_component"};
    if constexpr (dim == 3)
        keys.push_back("z_component");

    for (auto const& key : keys)
    {
        auto dict = this->vecpot_dict();
        dict[key] = make_fn<dim>(bx_fn);
        EXPECT_THROW(MagneticFieldInitializer<dim>{dict}, std::runtime_error) << key;
    }
}

TYPED_TEST(MagneticFieldInitializerTest, componentModeStillSamplesUserFunctions)
{
    constexpr auto dim = TestFixture::dim;
    PHAREDict dict;
    dict["x_component"] = make_fn<dim>(bx_fn);
    dict["y_component"] = make_fn<dim>(by_fn);
    dict["z_component"] = make_fn<dim>(bz_fn);

    MagneticFieldInitializer<dim> init{dict};
    init.initialize(this->B, this->layout);

    this->expect_B_is_sampled(0, make_fn<dim>(bx_fn));
    this->expect_B_is_sampled(1, make_fn<dim>(by_fn));
    this->expect_B_is_sampled(2, make_fn<dim>(bz_fn));
}

TYPED_TEST(MagneticFieldInitializerTest, componentModeRequiresAllComponents)
{
    constexpr auto dim = TestFixture::dim;
    PHAREDict dict;
    dict["x_component"] = make_fn<dim>(bx_fn);
    dict["y_component"] = make_fn<dim>(by_fn);

    EXPECT_THROW(MagneticFieldInitializer<dim>{dict}, std::runtime_error);
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
