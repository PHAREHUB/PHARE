// Along an invariant direction, the edge electric field of the upwind constrained transport is the
// Rusanov or HLL flux of the transverse magnetic field, jumps included: Ex = -Fy(Bz) and
// Ey = Fx(Bz) in 2D, Ey = Fx(Bz) and Ez = -Fx(By) in 1D.

#include "phare_core.hpp"
#include "simulator/simulator_def.hpp"
#include "core/numerics/MHD_equations/MHD_equations.hpp"
#include "core/numerics/riemann_solvers/hll.hpp"
#include "core/numerics/riemann_solvers/rusanov.hpp"
#include "core/numerics/reconstructions/linear.hpp"
#include "core/numerics/reconstructions/wenoz.hpp"
#include "core/numerics/slope_limiters/van_leer.hpp"
#include "core/numerics/godunov_fluxes/godunov_utils.hpp"
#include "core/numerics/godunov_fluxes/godunov_fluxes.hpp"
#include "core/numerics/constrained_transport/upwind_constrained_transport.hpp"
#include "core/numerics/constrained_transport/upwind_constrained_transport_utils.hpp"
#include "tests/core/data/field/test_usable_field_fixtures_mhd.hpp"
#include "tests/core/data/vecfield/test_vecfield_fixtures_mhd.hpp"

#include "gtest/gtest.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <random>
#include <tuple>
#include <type_traits>

namespace PHARE::core
{
namespace
{
    template<std::size_t dim_, typename RiemannSolver_>
    struct LinearVanLeer
    {
        static constexpr std::size_t dim = dim_;
        using RiemannSolver              = RiemannSolver_;
        static constexpr SimOpts opts{dim,
                                      0,
                                      0,
                                      MHDOpts::ReconstructionType::Linear,
                                      MHDOpts::SlopeLimiterType::VanLeer,
                                      MHDOpts::RiemannSolverType::Rusanov};
        template<typename GridLayout>
        using Reconstruction = LinearReconstruction<GridLayout, VanLeerLimiter>;
    };

    template<std::size_t dim_, typename RiemannSolver_>
    struct Wenoz
    {
        static constexpr std::size_t dim = dim_;
        using RiemannSolver              = RiemannSolver_;
        static constexpr SimOpts opts{dim,
                                      0,
                                      0,
                                      MHDOpts::ReconstructionType::WENOZ,
                                      MHDOpts::SlopeLimiterType::None,
                                      MHDOpts::RiemannSolverType::Rusanov};
        template<typename GridLayout>
        using Reconstruction = WENOZReconstruction<GridLayout>;
    };


    template<std::size_t dim>
    struct State
    {
        template<typename Layout>
        explicit State(Layout const& layout)
            : rho{"rho", layout, MHDQuantity::Scalar::rho}
            , P{"P", layout, MHDQuantity::Scalar::P}
            , V{"V", layout, MHDQuantity::Vector::V}
            , B{"B", layout, MHDQuantity::Vector::B}
            , E{"E", layout, MHDQuantity::Vector::E}
        {
        }

        UsableFieldMHD<dim> rho, P;
        UsableVecFieldMHD<dim> V, B, E;
    };


    template<std::size_t dim>
    struct Fluxes
    {
        using Scalar = MHDQuantity::Scalar;
        using Vector = MHDQuantity::Vector;

        template<typename Layout>
        explicit Fluxes(Layout const& layout)
            : rho{{{"rho_fx", layout, Scalar::ScalarFlux_x},
                   {"rho_fy", layout, Scalar::ScalarFlux_y}}}
            , Etot{{{"Etot_fx", layout, Scalar::ScalarFlux_x},
                    {"Etot_fy", layout, Scalar::ScalarFlux_y}}}
            , rhoV{{{"rhoV_fx", layout, Vector::VecFlux_x}, {"rhoV_fy", layout, Vector::VecFlux_y}}}
            , B{{{"B_fx", layout, Vector::VecFlux_x}, {"B_fy", layout, Vector::VecFlux_y}}}
        {
        }

        template<auto direction>
        auto& expose_centering()
        {
            return rho[static_cast<std::size_t>(direction)].super();
        }

        template<auto direction>
        auto get_dir(MeshIndex<dim> idx)
        {
            auto constexpr d = static_cast<std::size_t>(direction);
            auto vec
                = [&](auto& f) { return PerIndexVector<double&>{f[0](idx), f[1](idx), f[2](idx)}; };
            return PerIndex<double&>{rho[d](idx), vec(rhoV[d]), vec(B[d]), Etot[d](idx)};
        }

        std::array<UsableFieldMHD<dim>, 2> rho, Etot;
        std::array<UsableVecFieldMHD<dim>, 2> rhoV, B;
    };


    template<std::size_t dim>
    struct NoNonIdealElectricField
    {
        bool active() const { return false; }
        auto const& E() const { return e.super(); }

        UsableVecFieldMHD<dim> e;
    };


    // owns the buffers of the solver's UCT coefficients
    template<std::size_t dim>
    struct UctState
    {
        using View = UpwindConstrainedTransportState<typename UsableVecFieldMHD<dim>::Super>;

        template<typename Layout>
        explicit UctState(Layout const& layout)
        {
            auto own = [&](auto& f) {
                if constexpr (std::is_same_v<std::decay_t<decltype(f)>,
                                             typename UsableFieldMHD<dim>::Super>)
                    f.setBuffer(&grids.emplace_back(f.name(), layout, f.physicalQuantity()));
                else
                    for (auto& c : f)
                        c.setBuffer(&grids.emplace_back(c.name(), layout, c.physicalQuantity()));
            };
            std::apply([&](auto&... f) { (own(f), ...); }, view.getCompileTimeResourcesViewList());
        }

        using Grid_t = UsableFieldMHD<dim>::Grid_t;
        View view;
        std::deque<Grid_t> grids;
    };
} // namespace


template<typename Param>
struct UpwindConstrainedTransportTest : public ::testing::Test
{
    static constexpr std::size_t dim = Param::dim;
    using Layout                     = PHARE_Types<Param::opts>::MHD::GridLayout_t;

    static Layout makeLayout()
    {
        std::array<double, dim> dl;
        std::array<std::uint32_t, dim> cells;
        dl.fill(0.1);
        cells.fill(20);
        return {dl, cells, Point<double, dim>{}};
    }

    UpwindConstrainedTransportTest()
    {
        // independent cells: a jump of every variable at every face
        std::mt19937 gen{1234};
        auto fill = [&](auto& field, double const lo, double const hi) {
            std::uniform_real_distribution<double> dist{lo, hi};
            layout.evalOnGhostBox(field, [&](auto const&... idx) { field(idx...) = dist(gen); });
        };
        fill(state.rho.super(), 0.5, 2.);
        fill(state.P.super(), 0.5, 2.);
        for (std::size_t c = 0; c < 3; ++c)
        {
            fill(state.V.super()[c], -1., 1.);
            fill(state.B.super()[c], -1., 1.);
        }

        Godunov<Layout, Param::template Reconstruction, typename Param::RiemannSolver,
                MHDEquations>{GodunovInfo{5. / 3.}, layout}(ct.view, nonIdeal, state, fluxes);
        UpwindConstrainedTransport<Layout, Param::template Reconstruction>{
            UpwindConstrainedTransportInfo{0., 0., HyperMode::constant}, layout}(ct.view, nonIdeal,
                                                                                 state);
    }

    void expectRiemannFlux(Component const e, double const sign, auto const& flux)
    {
        auto const& Ec = state.E.super()(e);
        layout.evalOnBox(
            Ec, [&](auto const&... idx) { EXPECT_NEAR(Ec(idx...), sign * flux(idx...), 1e-13); });
    }

    Layout layout = makeLayout();
    State<dim> state{layout};
    Fluxes<dim> fluxes{layout};
    UctState<dim> ct{layout};
    NoNonIdealElectricField<dim> nonIdeal{{"Enonideal", layout, MHDQuantity::Vector::E}};
};

using Params = ::testing::Types<LinearVanLeer<1, Rusanov>, LinearVanLeer<1, HLL>,
                                LinearVanLeer<2, Rusanov>, LinearVanLeer<2, HLL>, Wenoz<1, Rusanov>,
                                Wenoz<1, HLL>, Wenoz<2, Rusanov>, Wenoz<2, HLL>>;

TYPED_TEST_SUITE(UpwindConstrainedTransportTest, Params);


TYPED_TEST(UpwindConstrainedTransportTest, reducesToRiemannFluxAlongInvariantDirection)
{
    auto const& Bfx = this->fluxes.B[0].super();
    this->expectRiemannFlux(Component::Y, 1., Bfx(Component::Z));

    if constexpr (TestFixture::dim == 1)
        this->expectRiemannFlux(Component::Z, -1., Bfx(Component::Y));
    else
        this->expectRiemannFlux(Component::X, -1., this->fluxes.B[1].super()(Component::Z));
}

} // namespace PHARE::core


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
