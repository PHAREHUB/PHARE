#include "phare_core.hpp"
#include "simulator/simulator_def.hpp"
#include "core/utilities/box/box.hpp"
#include "core/utilities/meta/for_N.hpp"
#include "core/numerics/ampere/ampere.hpp"
#include "core/numerics/differential_operators.hpp"
#include "core/numerics/constrained_transport/non_ideal_electric_field.hpp"

#include "gtest/gtest.h"

#include <array>
#include <cmath>
#include <limits>
#include <cstddef>
#include <cstdint>
#include <algorithm>
#include <vector>

namespace PHARE::core
{

template<std::size_t dim>
struct MHDParam
{
    static constexpr SimOpts opts{dim,
                                  0,
                                  0,
                                  MHDOpts::ReconstructionType::Constant,
                                  MHDOpts::SlopeLimiterType::None,
                                  MHDOpts::RiemannSolverType::Rusanov};
    using Model = PHARE_Types<opts>::MHD;
};

constexpr std::array<double, 3> meshSizes{0.1, 0.2, 0.3};
constexpr std::array<std::uint32_t, 3> cellCounts{20, 14, 10};

template<std::size_t dim, typename T>
std::array<T, dim> leading(std::array<T, 3> const& values)
{
    std::array<T, dim> out;
    std::copy_n(values.begin(), dim, out.begin());
    return out;
}

template<typename Model>
struct OwnedField
{
    template<typename Layout, typename Qty>
    OwnedField(Layout const& layout, Qty qty)
        : grid{"f", layout, qty, std::numeric_limits<double>::quiet_NaN()}
        , field{"f", qty}
    {
        field.setBuffer(&grid);
    }

    OwnedField(OwnedField const&)            = delete;
    OwnedField& operator=(OwnedField const&) = delete;

    Model::Grid_t grid;
    Model::Field_t field;
};

template<typename Model>
struct OwnedVecField
{
    template<typename Layout, typename Qty>
    OwnedVecField(Layout const& layout, Qty qty)
        : view{"v", qty}
        , grids{makeGrid(layout, 0), makeGrid(layout, 1), makeGrid(layout, 2)}
    {
        view.setBuffer(&grids);
    }

    OwnedVecField(OwnedVecField const&)            = delete;
    OwnedVecField& operator=(OwnedVecField const&) = delete;

    Model::VecField_t view;
    std::array<typename Model::Grid_t, 3> grids;

private:
    template<typename Layout>
    auto makeGrid(Layout const& layout, std::size_t i) const
    {
        return typename Model::Grid_t{view[i].name(), layout, view[i].physicalQuantity(),
                                      std::numeric_limits<double>::quiet_NaN()};
    }
};

template<typename Layout>
using Centering_t = std::array<QtyCentering, Layout::dimension>;

template<typename Layout>
using Box_t = Box<std::size_t, Layout::dimension>;

template<typename Layout>
Box_t<Layout> ghostBox(Layout const& layout, Centering_t<Layout> const& centering)
{
    Box_t<Layout> box;
    for (std::size_t d = 0; d < Layout::dimension; ++d)
    {
        box.lower[d] = layout.ghostStartIndex(centering[d], static_cast<Direction>(d));
        box.upper[d] = layout.ghostEndIndex(centering[d], static_cast<Direction>(d));
    }
    return box;
}

template<typename Layout>
Box_t<Layout> physicalBox(Layout const& layout, Centering_t<Layout> const& centering)
{
    Box_t<Layout> box;
    for (std::size_t d = 0; d < Layout::dimension; ++d)
    {
        box.lower[d] = layout.physicalStartIndex(centering[d], static_cast<Direction>(d));
        box.upper[d] = layout.physicalEndIndex(centering[d], static_cast<Direction>(d));
    }
    return box;
}

template<typename Layout>
Box_t<Layout> periodicBox(Layout const& layout, Centering_t<Layout> const& centering)
{
    auto box = physicalBox(layout, centering);
    for (std::size_t d = 0; d < Layout::dimension; ++d)
        if (centering[d] == QtyCentering::primal)
            --box.upper[d];
    return box;
}

template<typename Layout>
std::array<double, 3> coordinates(Layout const& layout, Centering_t<Layout> const& centering,
                                  MeshIndex<Layout::dimension> const& idx)
{
    auto const& dl = layout.meshSize();
    std::array<double, 3> x{0., 0., 0.};
    for (std::size_t d = 0; d < Layout::dimension; ++d)
    {
        auto const start = layout.physicalStartIndex(centering[d], static_cast<Direction>(d));
        auto const shift = centering[d] == QtyCentering::dual ? dl[d] / 2 : 0.;
        x[d] = (static_cast<double>(idx[d]) - static_cast<double>(start)) * dl[d] + shift;
    }
    return x;
}

template<typename Layout, typename Field, typename Fn>
void fill(Layout const& layout, Field& field, Fn const& fn)
{
    auto const centering = layout.centering(field);
    for_each_point(ghostBox(layout, centering),
                   [&](auto const& idx) { field(idx) = fn(coordinates(layout, centering, idx)); });
}

template<typename VecField>
struct NonIdealState
{
    VecField& e;
    auto& E() { return e; }
    auto const& E() const { return e; }
};

template<typename VecField, typename Field>
struct MHDView
{
    VecField& J;
    VecField& B;
    Field& rho;
};


template<typename Param>
struct NonIdealElectricFieldTest : public ::testing::Test
{
    using Model                      = Param::Model;
    using Layout                     = Model::GridLayout_t;
    static constexpr std::size_t dim = Layout::dimension;

    explicit NonIdealElectricFieldTest(std::array<std::uint32_t, 3> const& cells = cellCounts)
        : layout{leading<dim>(meshSizes), leading<dim>(cells), Point<double, dim>{}}
    {
    }

    Layout layout;

    OwnedVecField<Model> J{layout, MHDQuantity::Vector::J};
    OwnedVecField<Model> B{layout, MHDQuantity::Vector::B};
    OwnedVecField<Model> E{layout, MHDQuantity::Vector::E};
    OwnedField<Model> rho{layout, MHDQuantity::Scalar::rho};

    void compute(NonIdealInfo const& info)
    {
        NonIdealState<typename Model::VecField_t> state{E.view};
        MHDView<typename Model::VecField_t, typename Model::Field_t> mhd{J.view, B.view, rho.field};
        NonIdealElectricField<Layout>{info, layout}(state, mhd);
    }

    void fillNonUniform()
    {
        for (std::size_t c = 0; c < 3; ++c)
        {
            fill(layout, J.view[c], [&](auto const& x) {
                return std::sin(1.3 * x[0] + 0.7 * c + 0.4 * x[1] - 0.2 * x[2]);
            });
            fill(layout, B.view[c], [&](auto const& x) {
                return 0.5 + 0.3 * c + 0.2 * std::sin(0.9 * x[0] - 0.5 * x[1] + 0.8 * x[2] + c);
            });
        }
        fill(layout, rho.field, [](auto const& x) {
            return 1.5 + 0.5 * std::sin(0.6 * x[0] + 1.1 * x[1] - 0.7 * x[2]);
        });
    }

    void fillE(double const value)
    {
        for (std::size_t c = 0; c < 3; ++c)
            fill(layout, E.view[c], [&](auto const&) { return value; });
    }
};

using NonIdealParams = ::testing::Types<MHDParam<1>, MHDParam<2>, MHDParam<3>>;

TYPED_TEST_SUITE(NonIdealElectricFieldTest, NonIdealParams);


double affine(std::array<double, 3> const& x, double a, double bx, double by, double bz)
{
    return a + bx * x[0] + by * x[1] + bz * x[2];
}


TYPED_TEST(NonIdealElectricFieldTest, resistiveOnlyIsEtaJ)
{
    auto const& layout = this->layout;
    double const eta   = 0.3;

    for (std::size_t c = 0; c < 3; ++c)
    {
        fill(layout, this->J.view[c],
             [&](auto const& x) { return affine(x, 0.4 + c, 0.7, -0.2 * c, 0.3); });
        fill(layout, this->B.view[c],
             [&](auto const& x) { return affine(x, 1. + c, 0.1, 0., 0.); });
    }
    fill(layout, this->rho.field, [&](auto const& x) { return affine(x, 2., 0.1, 0.2, -0.1); });

    this->compute(NonIdealInfo{{eta, 0.0, HyperMode::constant}, false});

    for (std::size_t c = 0; c < 3; ++c)
    {
        auto const& Ec = this->E.view[c];
        auto const& Jc = this->J.view[c];
        for_each_point(physicalBox(layout, layout.centering(Ec)),
                       [&](auto const& idx) { EXPECT_DOUBLE_EQ(Ec(idx), eta * Jc(idx)); });
    }
}


TYPED_TEST(NonIdealElectricFieldTest, hallIsJcrossBoverRhoAtEdges)
{
    auto const& layout = this->layout;

    auto j = [](std::size_t c, auto const& x) { return affine(x, 0.4 + c, 0.7, -0.2 * c, 0.3); };
    auto b = [](std::size_t c, auto const&) { return 0.3 + 0.5 * c; };
    auto r = [](auto const&) { return 2.; };

    for (std::size_t c = 0; c < 3; ++c)
    {
        fill(layout, this->J.view[c], [&](auto const& x) { return j(c, x); });
        fill(layout, this->B.view[c], [&](auto const& x) { return b(c, x); });
    }
    fill(layout, this->rho.field, r);

    this->compute(NonIdealInfo{{0.0, 0.0, HyperMode::constant}, true});

    for (std::size_t c = 0; c < 3; ++c)
    {
        auto const a          = (c + 1) % 3;
        auto const bb         = (c + 2) % 3;
        auto const& Ec        = this->E.view[c];
        auto const ecentering = layout.centering(Ec);
        for_each_point(physicalBox(layout, ecentering), [&](auto const& idx) {
            auto const x        = coordinates(layout, ecentering, idx);
            auto const expected = (j(a, x) * b(bb, x) - j(bb, x) * b(a, x)) / r(x);
            EXPECT_NEAR(Ec(idx), expected, 1e-12);
        });
    }
}


// thick enough in 3D for the Hall kernel to cut it into several slabs
template<typename Param>
struct HallOnABigPatchTest : public NonIdealElectricFieldTest<Param>
{
    HallOnABigPatchTest()
        : NonIdealElectricFieldTest<Param>{{36, 40, 40}}
    {
    }
};

TYPED_TEST_SUITE(HallOnABigPatchTest, NonIdealParams);

TYPED_TEST(HallOnABigPatchTest, averagesToEachEdgeTheTermsFormedOnTheFaces)
{
    using Layout = TestFixture::Layout;
    this->fillNonUniform();
    this->compute(NonIdealInfo{{0.0, 0.0, HyperMode::constant}, true});

    for_N<3>([&](auto i) {
        constexpr std::size_t c = i(), a = (c + 1) % 3, b = (c + 2) % 3;
        constexpr auto Rho = MHDQuantity::Scalar::rho;

        // J_p B_q / rho on the faces of B_q, averaged to the edge
        auto const term
            = [&]<std::size_t p, std::size_t q>(MeshIndex<TestFixture::dim> const& edge) {
                  constexpr auto Jp = MHDQuantity::J()[p], Bq = MHDQuantity::B()[q];
                  return Layout::template project<Bq, MHDQuantity::E()[c]>(
                      [&](MeshIndex<TestFixture::dim> const& face) {
                          return Layout::template project<Jp, Bq>(this->J.view[p], face)
                                 * this->B.view[q](face)
                                 / Layout::template project<Rho, Bq>(this->rho.field, face);
                      },
                      edge);
              };

        auto const& Ec = this->E.view[c];
        this->layout.evalOnBox(Ec, [&](auto const&... args) {
            MeshIndex<TestFixture::dim> const edge{args...};
            EXPECT_NEAR(
                Ec(edge),
                (term.template operator()<a, b>(edge) - term.template operator()<b, a>(edge)),
                1e-14);
        });
    });
}


TYPED_TEST(NonIdealElectricFieldTest, hallDoesNoWork)
{
    static constexpr auto dim = TestFixture::dim;
    auto const& layout        = this->layout;
    auto const& dl            = layout.meshSize();

    auto bump = [&](auto const& x) {
        double w = 1.;
        for (std::size_t d = 0; d < dim; ++d)
        {
            double const margin = 3. * dl[d];
            double const length = cellCounts[d] * dl[d] - 2. * margin;
            double const u      = (x[d] - margin) / length;
            w *= (u <= 0. or u >= 1.) ? 0. : std::pow(std::sin(M_PI * u), 2);
        }
        return w;
    };

    for (std::size_t c = 0; c < 3; ++c)
    {
        fill(layout, this->J.view[c], [&](auto const& x) {
            return bump(x) * std::sin(1.3 * x[0] + 0.7 * c + 0.4 * x[1] - 0.2 * x[2]);
        });
        fill(layout, this->B.view[c], [&](auto const& x) {
            return 0.5 + 0.3 * c + 0.2 * std::sin(0.9 * x[0] - 0.5 * x[1] + 0.8 * x[2] + c);
        });
    }
    fill(layout, this->rho.field,
         [](auto const& x) { return 1.5 + 0.5 * std::sin(0.6 * x[0] + 1.1 * x[1] - 0.7 * x[2]); });

    this->compute(NonIdealInfo{{0.0, 0.0, HyperMode::constant}, true});

    double work = 0., absWork = 0.;
    for (std::size_t c = 0; c < 3; ++c)
    {
        auto const& Ec = this->E.view[c];
        auto const& Jc = this->J.view[c];
        for_each_point(physicalBox(layout, layout.centering(Ec)), [&](auto const& idx) {
            work += Jc(idx) * Ec(idx);
            absWork += std::abs(Jc(idx) * Ec(idx));
        });
    }
    EXPECT_GT(absWork, 1e-3);
    EXPECT_LT(std::abs(work) / absWork, 1e-13);
}


TYPED_TEST(NonIdealElectricFieldTest, hallDoesNoWorkOnAPeriodicDomain)
{
    auto const& layout = this->layout;
    auto const& dl     = layout.meshSize();

    std::array<double, 3> k{};
    for (std::size_t d = 0; d < TestFixture::dim; ++d)
        k[d] = 2. * M_PI / (cellCounts[d] * dl[d]);
    auto wave = [&](auto const& x, int m0, int m1, int m2, double phase) {
        return std::sin(m0 * k[0] * x[0] + m1 * k[1] * x[1] + m2 * k[2] * x[2] + phase);
    };

    for (std::size_t c = 0; c < 3; ++c)
    {
        int const ic = static_cast<int>(c);
        fill(layout, this->J.view[c],
             [&](auto const& x) { return wave(x, 1 + ic, 2, 1 + ic % 2, 0.7 * ic); });
        fill(layout, this->B.view[c],
             [&](auto const& x) { return 0.5 + 0.3 * ic + 0.2 * wave(x, 2, 1 + ic, 1, 1. * ic); });
    }
    fill(layout, this->rho.field, [&](auto const& x) { return 1.5 + 0.5 * wave(x, 1, 1, 2, 0.); });

    this->compute(NonIdealInfo{{0.0, 0.0, HyperMode::constant}, true});

    double work = 0., absWork = 0.;
    for (std::size_t c = 0; c < 3; ++c)
    {
        auto const& Ec = this->E.view[c];
        auto const& Jc = this->J.view[c];
        for_each_point(periodicBox(layout, layout.centering(Ec)), [&](auto const& idx) {
            work += Jc(idx) * Ec(idx);
            absWork += std::abs(Jc(idx) * Ec(idx));
        });
    }
    EXPECT_GT(absWork, 1e-3);
    EXPECT_LT(std::abs(work) / absWork, 1e-13);
}


template<typename Layout, typename Field>
double maxAbsOn(Layout const& layout, Field const& f)
{
    double m = 0.;
    for_each_point(physicalBox(layout, layout.centering(f)), [&](auto const& idx) {
        EXPECT_TRUE(std::isfinite(f(idx)));
        m = std::max(m, std::abs(f(idx)));
    });
    return m;
}


TYPED_TEST(NonIdealElectricFieldTest, hallCurlVanishesForB0PerpK)
{
    static constexpr auto dim = TestFixture::dim;
    if constexpr (dim >= 2)
    {
        auto const& layout = this->layout;
        auto const& dl     = layout.meshSize();
        double const ky    = 2. * M_PI * 3. / (cellCounts[1] * dl[1]);
        double const amp   = 1e-3;

        std::size_t const along = dim == 2 ? 2 : 0;
        for (std::size_t c = 0; c < 3; ++c)
            fill(layout, this->B.view[c], [&](auto const& x) {
                if (c != along)
                    return 0.;
                if constexpr (dim == 2)
                {
                    double const kx = 2. * M_PI * 2. / (cellCounts[0] * dl[0]);
                    return 1. + amp * std::cos(kx * x[0] + ky * x[1]);
                }
                else
                {
                    double const kz = 2. * M_PI * 2. / (cellCounts[2] * dl[2]);
                    return 1. + amp * std::cos(ky * x[1] + kz * x[2]);
                }
            });
        fill(layout, this->rho.field, [](auto const&) { return 1.; });
        for (std::size_t c = 0; c < 3; ++c)
            fill(layout, this->J.view[c], [](auto const&) { return 0.; });

        Ampere<typename TestFixture::Layout>{layout}(this->B.view, this->J.view);
        for (std::size_t c = 0; c < 3; ++c)
            fill(layout, this->B.view[c], [&](auto const&) { return c == along ? 1. : 0.; });
        this->compute(NonIdealInfo{{0.0, 0.0, HyperMode::constant}, true});

        double maxE = 0.;
        for (std::size_t c = 0; c < 3; ++c)
            maxE = std::max(maxE, maxAbsOn(layout, this->E.view[c]));
        EXPECT_GT(maxE, 1e-5);

        auto const curlE = curl(layout, this->E.view);
        double maxCurl   = 0.;
        auto check       = [&](auto const& component, auto const& Bc) {
            for_each_point(physicalBox(layout, layout.centering(Bc)), [&](auto const& idx) {
                EXPECT_TRUE(std::isfinite(component(idx)));
                maxCurl = std::max(maxCurl, std::abs(component(idx)));
            });
        };
        if constexpr (dim == 2)
            check(curlE.z, this->B.view[2]);
        else
            check(curlE.x, this->B.view[0]);
        EXPECT_LT(maxCurl, 1e-12);
    }
}


TYPED_TEST(NonIdealElectricFieldTest, hallFlagOffGivesNoHallTerm)
{
    auto const& layout = this->layout;
    this->fillNonUniform();
    this->fillE(7.);

    this->compute(NonIdealInfo{{0.0, 0.0, HyperMode::constant}, false});

    for (std::size_t c = 0; c < 3; ++c)
    {
        auto& Ec = this->E.view[c];
        layout.evalOnBox(Ec, [&](auto&... args) { EXPECT_EQ(Ec(args...), 0.); });
    }
}


TYPED_TEST(NonIdealElectricFieldTest, activeTermsOverwriteEAndAddUp)
{
    auto const& layout = this->layout;
    this->fillNonUniform();

    double const eta = 0.3, nu = 0.02;
    auto edgeValues = [&](NonIdealInfo const& info) {
        this->fillE(7.);
        this->compute(info);
        std::array<std::vector<double>, 3> values;
        for (std::size_t c = 0; c < 3; ++c)
        {
            auto& Ec = this->E.view[c];
            layout.evalOnBox(Ec, [&](auto&... args) { values[c].push_back(Ec(args...)); });
        }
        return values;
    };

    auto const resistive = edgeValues(NonIdealInfo{{eta, 0.0, HyperMode::constant}, false});
    auto const hall      = edgeValues(NonIdealInfo{{0.0, 0.0, HyperMode::constant}, true});
    auto const hyperHall = edgeValues(NonIdealInfo{{0.0, nu, HyperMode::constant}, true});

    for (std::size_t flags = 0; flags < 8; ++flags)
    {
        bool const withEta = flags & 1, withNu = flags & 2, withHall = flags & 4;
        if (withNu and !withHall)
            continue;
        auto const combined = edgeValues(
            NonIdealInfo{{withEta ? eta : 0.0, withNu ? nu : 0.0, HyperMode::constant}, withHall});
        for (std::size_t c = 0; c < 3; ++c)
            for (std::size_t i = 0; i < combined[c].size(); ++i)
            {
                double const expected = (withEta ? resistive[c][i] : 0.)
                                        + (withNu ? hyperHall[c][i] - hall[c][i] : 0.)
                                        + (withHall ? hall[c][i] : 0.);
                EXPECT_NEAR(combined[c][i], expected, 1e-12 * (1. + std::abs(expected)))
                    << "flags " << flags << " component " << c << " point " << i;
            }
    }
}


TYPED_TEST(NonIdealElectricFieldTest, nonIdealLeavesPointsOutsideTheBoxUntouched)
{
    auto const& layout = this->layout;
    this->fillNonUniform();
    this->fillE(7.);

    this->compute(NonIdealInfo{{0.01, 0.02, HyperMode::spatial}, true});

    std::size_t untouched = 0;
    for (std::size_t c = 0; c < 3; ++c)
    {
        auto& Ec         = this->E.view[c];
        auto const& grid = this->E.grids[c];
        std::vector<bool> visited(grid.size(), false);
        layout.evalOnBox(Ec, [&](auto&... args) {
            visited[static_cast<std::size_t>(&Ec(args...) - grid.data())] = true;
        });
        for (std::size_t i = 0; i < grid.size(); ++i)
            if (!visited[i])
            {
                EXPECT_EQ(grid.data()[i], 7.);
                ++untouched;
            }
    }
    EXPECT_GT(untouched, 0u);
}

} // namespace PHARE::core


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
