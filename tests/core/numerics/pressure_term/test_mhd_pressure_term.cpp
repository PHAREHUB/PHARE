#include "phare_core.hpp"
#include "simulator/simulator_def.hpp"
#include "core/utilities/box/box.hpp"
#include "core/numerics/differential_operators.hpp"
#include "core/numerics/pressure_term/pressure_term_mhd.hpp"
#include "core/numerics/constrained_transport/non_ideal_electric_field.hpp"
#include "core/numerics/constrained_transport/upwind_constrained_transport.hpp"
#include "core/numerics/constrained_transport/upwind_constrained_transport_utils.hpp"
#include "core/numerics/godunov_fluxes/godunov_fluxes.hpp"
#include "core/numerics/reconstructions/constant.hpp"
#include "core/numerics/riemann_solvers/rusanov.hpp"
#include "core/numerics/MHD_equations/MHD_equations.hpp"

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

// Point has no ordering operators: test containment coordinate by coordinate
template<std::size_t dim, typename T>
bool inBox(Point<T, dim> const& idx, Box<T, dim> const& box)
{
    for (std::size_t d = 0; d < dim; ++d)
        if (idx[d] < box.lower[d] or idx[d] > box.upper[d])
            return false;
    return true;
}

template<typename Layout, typename Field, typename Fn>
void fill(Layout const& layout, Field& field, Fn const& fn)
{
    auto const centering = layout.centering(field);
    for_each_point(ghostBox(layout, centering),
                   [&](auto const& idx) { field(idx) = fn(coordinates(layout, centering, idx)); });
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

// the 2^d cell-mean offsets of the dual -> primal projection
template<std::size_t dim>
std::vector<std::array<int, dim>> rhoNodeOffsets()
{
    std::vector<std::array<int, dim>> out;
    for (int bits = 0; bits < (1 << dim); ++bits)
    {
        std::array<int, dim> o{};
        for (std::size_t d = 0; d < dim; ++d)
            o[d] = (bits >> d) & 1 ? -1 : 0;
        out.push_back(o);
    }
    return out;
}

template<typename Param>
struct MHDPressureTermTest : public ::testing::Test
{
    using Model                      = Param::Model;
    using Layout                     = Model::GridLayout_t;
    static constexpr std::size_t dim = Layout::dimension;

    Layout layout{leading<dim>(meshSizes), leading<dim>(cellCounts), Point<double, dim>{}};

    OwnedField<Model> rho{layout, MHDQuantity::Scalar::rho};
    OwnedVecField<Model> E{layout, MHDQuantity::Vector::E};

    // particle-noise-like density, uncorrelated from cell to cell, in [1, 1.5)
    void fillNoisyRho()
    {
        int k = 0;
        fill(layout, this->rho.field, [&](auto const&) {
            auto const hash = std::sin(12.9898 * (++k)) * 43758.5453;
            return 1.0 + 0.5 * (hash - std::floor(hash));
        });
    }
};

using MHDPressureParams = ::testing::Types<MHDParam<1>, MHDParam<2>, MHDParam<3>>;

TYPED_TEST_SUITE(MHDPressureTermTest, MHDPressureParams);


TYPED_TEST(MHDPressureTermTest, closedFormIsMinusTeLogRhoNodeOverDx)
{
    static constexpr auto dim = TestFixture::dim;
    auto const& layout        = this->layout;
    auto const& dl            = layout.meshSize();
    double const te           = 0.25;

    this->fillNoisyRho();

    IsothermalMHDPressureTerm<typename TestFixture::Layout>{te}(layout, this->rho.field,
                                                                this->E.view);

    auto const offsets = rhoNodeOffsets<dim>();
    auto const rhoNode = [&](auto const& node) {
        double sum = 0.;
        for (auto const& o : offsets)
        {
            auto n = node;
            for (std::size_t d = 0; d < dim; ++d)
                n[d] += o[d];
            sum += this->rho.field(n);
        }
        return sum / (1 << dim);
    };

    for (std::size_t c = 0; c < 3; ++c)
    {
        auto const& Ec        = this->E.view[c];
        auto const ecentering = layout.centering(Ec);
        for_each_point(physicalBox(layout, ecentering), [&](auto const& idx) {
            double expected = 0.;
            if (c < dim)
            {
                auto const node = MeshIndex<dim>{idx};
                auto nodeUp     = node;
                nodeUp[c] += 1;
                expected = -te * (std::log(rhoNode(nodeUp)) - std::log(rhoNode(node))) / dl[c];
            }

            EXPECT_NEAR(Ec(idx), expected, 5e-15 * std::max(1., std::abs(expected)));
        });
    }
}


TYPED_TEST(MHDPressureTermTest, discreteCurlVanishesOnNoisyRho)
{
    static constexpr auto dim = TestFixture::dim;
    if constexpr (dim >= 2)
    {
        auto const& layout = this->layout;
        double const te    = 0.25;

        this->fillNoisyRho();
        IsothermalMHDPressureTerm<typename TestFixture::Layout>{te}(layout, this->rho.field,
                                                                    this->E.view);

        double maxE = 0.;
        for (std::size_t c = 0; c < dim; ++c)
            for_each_point(
                physicalBox(layout, layout.centering(this->E.view[c])),
                [&](auto const& idx) { maxE = std::max(maxE, std::abs(this->E.view[c](idx))); });
        EXPECT_GT(maxE, 1e-3);

        auto const curlE = curl(layout, this->E.view);
        double maxCurl   = 0.;
        auto check       = [&](auto const& component) {
            for_each_point(physicalBox(layout, component.centering()), [&](auto const& idx) {
                maxCurl = std::max(maxCurl, std::abs(component(idx)));
            });
        };
        if constexpr (dim == 2)
            check(curlE.z);
        else
            check(curlE.x);
        EXPECT_LT(maxCurl, 1e-12);
    }
}


TYPED_TEST(MHDPressureTermTest, readsOnlyOneRhoGhostLayer)
{
    static constexpr auto dim = TestFixture::dim;
    auto const& layout        = this->layout;
    double const te           = 0.25;
    auto const nan            = std::numeric_limits<double>::quiet_NaN();

    auto const centering = layout.centering(this->rho.field);
    auto const pbox      = physicalBox(layout, centering);
    auto const fillRho   = [&](auto const& ghostValue) {
        int k = 0;
        for_each_point(ghostBox(layout, centering), [&](auto const& idx) {
            // the term reads rho on the domain plus the first ghost layer in every direction
            auto const inReadRange = [&]() {
                for (std::size_t d = 0; d < dim; ++d)
                    if (idx[d] < pbox.lower[d] - 1 or idx[d] > pbox.upper[d] + 1)
                        return false;
                return true;
            };
            if (inBox<dim>(idx, pbox))
            {
                auto const hash      = std::sin(12.9898 * (++k)) * 43758.5453;
                this->rho.field(idx) = 1.0 + 0.5 * (hash - std::floor(hash));
            }
            else
                this->rho.field(idx) = inReadRange() ? ghostValue : nan;
        });
    };

    fillRho(1.0);
    IsothermalMHDPressureTerm<typename TestFixture::Layout>{te}(layout, this->rho.field,
                                                                this->E.view);

    for (std::size_t c = 0; c < dim; ++c)
        for_each_point(physicalBox(layout, layout.centering(this->E.view[c])),
                       [&](auto const& idx) { EXPECT_TRUE(std::isfinite(this->E.view[c](idx))); });

    // the first ghost layer is read: changing one ghost cell moves the boundary edge value
    auto snapshot = [&]() {
        std::vector<double> s;
        for_each_point(physicalBox(layout, layout.centering(this->E.view[0])),
                       [&](auto const& idx) { s.push_back(this->E.view[0](idx)); });
        return s;
    };
    auto const ref = snapshot();

    fillRho(2.0);
    IsothermalMHDPressureTerm<typename TestFixture::Layout>{te}(layout, this->rho.field,
                                                                this->E.view);
    auto const changed = snapshot();
    EXPECT_NE(ref, changed);
}


// the pressure field goes to the edge E of the constrained transport, and nowhere else: the
// godunov fluxes with it equal, bitwise, the fluxes without it (same E_nonideal, B, states)
TYPED_TEST(MHDPressureTermTest, pressureFieldEntersEdgeEButNotTheGodunovFluxes)
{
    static constexpr auto dim = TestFixture::dim;
    auto const& layout        = this->layout;
    using Model               = TestFixture::Model;
    using Field               = Model::Field_t;
    using VecField            = Model::VecField_t;
    using Grid                = Model::Grid_t;
    double const nan          = std::numeric_limits<double>::quiet_NaN();

    OwnedField<Model> rhoF{layout, MHDQuantity::Scalar::rho};
    OwnedField<Model> pF{layout, MHDQuantity::Scalar::P};
    OwnedVecField<Model> vF{layout, MHDQuantity::Vector::V};
    OwnedVecField<Model> bF{layout, MHDQuantity::Vector::B};
    OwnedVecField<Model> hotE{layout, MHDQuantity::Vector::E};
    OwnedVecField<Model> coldE{layout, MHDQuantity::Vector::E};

    fill(layout, rhoF.field, [](auto const&) { return 1.0; });
    fill(layout, pF.field, [](auto const&) { return 1.0; });
    fill(layout, vF.view[0], [](auto const&) { return 0.2; });
    for (std::size_t c = 1; c < 3; ++c)
        fill(layout, vF.view[c], [](auto const&) { return 0.0; });
    fill(layout, bF.view[0], [](auto const&) { return 1.0; });
    for (std::size_t c = 1; c < 3; ++c)
        fill(layout, bF.view[c], [](auto const&) { return 0.0; });

    struct StateView
    {
        Field& rho;
        VecField& V;
        VecField& B;
        Field& P;
    };
    StateView state{rhoF.field, vF.view, bF.view, pF.field};

    GodunovInfo const info{5.0 / 3.0, 0.25};
    Godunov<typename TestFixture::Layout, ConstantReconstruction, Rusanov, MHDEquations> godunov{
        info, layout};

    UpwindConstrainedTransportState<VecField> ct;

    AllFluxes<Field, VecField> fluxes{
        {"rho_fx", MHDQuantity::Scalar::ScalarFlux_x},
        {"rhoV_fx", MHDQuantity::Vector::VecFlux_x},
        {"B_fx", MHDQuantity::Vector::VecFlux_x},
        {"Etot_fx", MHDQuantity::Scalar::ScalarFlux_x},
        {"rho_fy", MHDQuantity::Scalar::ScalarFlux_y},
        {"rhoV_fy", MHDQuantity::Vector::VecFlux_y},
        {"B_fy", MHDQuantity::Vector::VecFlux_y},
        {"Etot_fy", MHDQuantity::Scalar::ScalarFlux_y},
        {"rho_fz", MHDQuantity::Scalar::ScalarFlux_z},
        {"rhoV_fz", MHDQuantity::Vector::VecFlux_z},
        {"B_fz", MHDQuantity::Vector::VecFlux_z},
        {"Etot_fz", MHDQuantity::Scalar::ScalarFlux_z},
    };
    NonIdealElectricFieldState<VecField> hotState{true, 0.25};
    NonIdealElectricFieldState<VecField> coldState{true, 0.0};

    // setBuffer stores pointers, so the grid buffers must outlive the calls below: one
    // persistent array of three grids per vec field, one grid per scalar field
    std::vector<std::array<Grid, 3>> vecGrids;
    std::vector<Grid> scalarGrids;
    vecGrids.reserve(16);
    scalarGrids.reserve(24);
    auto const addVec = [&](VecField& vf) {
        vecGrids.push_back({Grid{vf[0].name(), layout, vf[0].physicalQuantity(), nan},
                            Grid{vf[1].name(), layout, vf[1].physicalQuantity(), nan},
                            Grid{vf[2].name(), layout, vf[2].physicalQuantity(), nan}});
        vf.setBuffer(&vecGrids.back());
    };
    auto const addScalar = [&](Field& f) {
        scalarGrids.emplace_back(f.name(), layout, f.physicalQuantity(), nan);
        f.setBuffer(&scalarGrids.back());
    };
    for (auto* vf : std::array{&ct.vt_x, &ct.vt_y, &ct.vt_z, &fluxes.rhoV_fx, &fluxes.B_fx,
                               &fluxes.rhoV_fy, &fluxes.B_fy, &fluxes.rhoV_fz, &fluxes.B_fz,
                               &hotState.E(), &coldState.E(), &hotState.E_pressure()})
        addVec(*vf);
    for (auto* f :
         std::array{&ct.aL_x, &ct.aR_x, &ct.dL_x, &ct.dR_x, &ct.aL_y, &ct.aR_y, &ct.dL_y, &ct.dR_y,
                    &ct.aL_z, &ct.aR_z, &ct.dL_z, &ct.dR_z, &fluxes.rho_fx, &fluxes.Etot_fx,
                    &fluxes.rho_fy, &fluxes.Etot_fy, &fluxes.rho_fz, &fluxes.Etot_fz})
        addScalar(*f);

    // same E_nonideal in both states; the pressure field is extra, and different from it
    fill(layout, hotState.E()[0], [](auto const&) { return 0.5; });
    for (std::size_t c = 1; c < 3; ++c)
        fill(layout, hotState.E()[c], [](auto const&) { return 0.5; });
    for (std::size_t c = 0; c < 3; ++c)
        fill(layout, coldState.E()[c], [](auto const&) { return 0.5; });
    // different on every component and edge, so a swapped component or a shifted index shows
    auto const pressureValue = [](std::size_t c, auto const& x) {
        return -0.37 * (c + 1.) + 0.11 * x[0] - 0.07 * x[1] + 0.05 * x[2];
    };
    for (std::size_t c = 0; c < 3; ++c)
        fill(layout, hotState.E_pressure()[c], [&](auto const& x) { return pressureValue(c, x); });

    auto snapshotFluxes = [&]() {
        std::vector<double> s;
        auto const addField = [&](auto& f) {
            for_each_point(physicalBox(layout, layout.centering(f)),
                           [&](auto const& idx) { s.push_back(f(idx)); });
        };
        // flux fields of directions that do not exist in this dimension are never written
        for (auto& f : {fluxes.rho_fx, fluxes.Etot_fx})
            addField(f);
        for (auto& vf : {fluxes.rhoV_fx, fluxes.B_fx})
            for (std::size_t c = 0; c < 3; ++c)
                addField(vf[c]);
        if constexpr (dim > 1)
        {
            for (auto& f : {fluxes.rho_fy, fluxes.Etot_fy})
                addField(f);
            for (auto& vf : {fluxes.rhoV_fy, fluxes.B_fy})
                for (std::size_t c = 0; c < 3; ++c)
                    addField(vf[c]);
        }
        if constexpr (dim > 2)
        {
            for (auto& f : {fluxes.rho_fz, fluxes.Etot_fz})
                addField(f);
            for (auto& vf : {fluxes.rhoV_fz, fluxes.B_fz})
                for (std::size_t c = 0; c < 3; ++c)
                    addField(vf[c]);
        }
        return s;
    };

    godunov(ct, hotState, state, fluxes);
    auto const withPressure = snapshotFluxes();

    godunov(ct, coldState, state, fluxes);
    auto const cold = snapshotFluxes();

    ASSERT_EQ(withPressure.size(), cold.size());
    for (std::size_t i = 0; i < withPressure.size(); ++i)
        EXPECT_EQ(withPressure[i], cold[i]);

    struct CTStateView
    {
        VecField& E;
        VecField& B;
    };
    CTStateView hotCT{hotE.view, bF.view};
    CTStateView coldCT{coldE.view, bF.view};
    UpwindConstrainedTransport<typename TestFixture::Layout, ConstantReconstruction> const
        constrainedTransport{{0.0, 0.0, HyperMode::constant}, layout};
    constrainedTransport(ct, hotState, hotCT);
    constrainedTransport(ct, coldState, coldCT);

    for (std::size_t c = 0; c < 3; ++c)
    {
        auto const centering = layout.centering(hotE.view[c]);
        for_each_point(physicalBox(layout, centering), [&](auto const& idx) {
            EXPECT_NEAR(hotE.view[c](idx) - coldE.view[c](idx),
                        pressureValue(c, coordinates(layout, centering, idx)), 1e-14);
        });
    }
}


TYPED_TEST(MHDPressureTermTest, pressureFieldOnlyWhenTePositive)
{
    using VecField = typename TestFixture::Model::VecField_t;

    NonIdealElectricFieldState<VecField> cold{true, 0.0};
    EXPECT_TRUE(cold.active());
    EXPECT_FALSE(cold.hasPressureTerm());

    NonIdealElectricFieldState<VecField> hot{true, 0.25};
    EXPECT_TRUE(hot.active());
    EXPECT_TRUE(hot.hasPressureTerm());

    NonIdealElectricFieldState<VecField> ideal{false, 0.25};
    EXPECT_FALSE(ideal.active());
    EXPECT_FALSE(ideal.hasPressureTerm());
}

} // namespace PHARE::core


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
