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
    struct NoNonIdealElectricField
    {
        bool active() const { return false; }
        auto const& E() const { return e.super(); }

        UsableVecFieldMHD<dim> e;
    };


    // owns the buffers of a view of the solver: its fluxes or its UCT coefficients
    template<std::size_t dim, typename View>
    struct Owner
    {
        template<typename Layout>
        explicit Owner(Layout const& layout, View const& view_ = {})
            : view{view_}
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

    template<std::size_t dim>
    using UctState
        = Owner<dim, UpwindConstrainedTransportState<typename UsableVecFieldMHD<dim>::Super>>;

    template<std::size_t dim>
    using Fluxes = Owner<dim, AllFluxes<typename UsableFieldMHD<dim>::Super,
                                        typename UsableVecFieldMHD<dim>::Super>>;
} // namespace


template<typename Param>
struct UpwindConstrainedTransportTest : public ::testing::Test
{
    static constexpr std::size_t dim = Param::dim;
    using Layout                     = PHARE_Types<Param::opts>::MHD::GridLayout_t;
    using Scalar                     = MHDQuantity::Scalar;
    using Vector                     = MHDQuantity::Vector;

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
                MHDEquations>{GodunovInfo{gamma}, layout}(ct.view, nonIdeal, state, fluxes.view);
        UpwindConstrainedTransport<Layout, Param::template Reconstruction,
                                   Param::RiemannSolver::uct_coefficients>{
            UpwindConstrainedTransportInfo{0., 0., HyperMode::constant}, layout}(ct.view, nonIdeal,
                                                                                 state);
    }

    // flux of B through the face at `face`, from the states reconstructed on its two sides
    template<Direction direction>
    PerIndexVector<double> magneticFlux(MeshIndex<dim> const face)
    {
        using Reconstruction = Param::template Reconstruction<Layout>;
        constexpr int w      = Reconstruction::nghosts - 1;
        constexpr auto d     = static_cast<std::size_t>(direction);

        auto const sides = [&](auto const& atCenter) {
            std::array<double, 2 * w + 1> below, above;
            for (int m = 0; m < 2 * w + 1; ++m)
            {
                auto cell = face;
                cell[d] += m - w - 1;
                below[m] = atCenter(cell);
                cell[d] += 1;
                above[m] = atCenter(cell);
            }
            return std::array{Reconstruction::faces_of(below).second,
                              Reconstruction::faces_of(above).first};
        };
        auto const centered = [&]<auto quantity>(auto const& f) {
            return [&](auto const& cell) {
                return Layout::template project<quantity, Scalar::rho>(f, cell);
            };
        };

        auto const& V = state.V.super();
        auto& B       = state.B.super();
        std::array const v{sides(V[0]), sides(V[1]), sides(V[2])};
        std::array b {
            sides(centered.template operator()<Scalar::Bx>(B[0])),
            sides(centered.template operator()<Scalar::By>(B[1])),
            sides(centered.template operator()<Scalar::Bz>(B[2]))
        };
        b[d] = {B[d](face), B[d](face)}; // the normal component lives on the face

        auto const rho = sides(state.rho.super()), P = sides(state.P.super());
        auto const side = [&](std::size_t const i) {
            return PerIndex<double>{
                rho[i], {v[0][i], v[1][i], v[2][i]}, {b[0][i], b[1][i], b[2][i]}, P[i]};
        };

        auto uL = side(0), uR = side(1);
        MHDEquations const equations{gamma};
        auto const fL = equations.template compute<direction>(uL);
        auto const fR = equations.template compute<direction>(uR);
        typename Param::RiemannSolver riemann{gamma};
        return riemann.template solve<direction>(uL, uR, fL, fR).B;
    }

    template<Direction direction>
    void expectRiemannFlux(Component const e, double const sign, Component const b)
    {
        auto const& Ec = state.E.super()(e);
        layout.evalOnBox(Ec, [&](auto const&... args) {
            MeshIndex<dim> const idx{args...};
            EXPECT_NEAR(Ec(idx), sign * magneticFlux<direction>(idx)(b), 1e-13);
        });
    }

    static constexpr double gamma = 5. / 3.;

    Layout layout = makeLayout();
    State<dim> state{layout};
    Fluxes<dim> fluxes{layout,
                       {{"rho_fx", Scalar::ScalarFlux_x},
                        {"rhoV_fx", Vector::VecFlux_x},
                        {"Etot_fx", Scalar::ScalarFlux_x},
                        {"rho_fy", Scalar::ScalarFlux_y},
                        {"rhoV_fy", Vector::VecFlux_y},
                        {"Etot_fy", Scalar::ScalarFlux_y},
                        {"rho_fz", Scalar::ScalarFlux_z},
                        {"rhoV_fz", Vector::VecFlux_z},
                        {"Etot_fz", Scalar::ScalarFlux_z}}};
    UctState<dim> ct{layout};
    NoNonIdealElectricField<dim> nonIdeal{{"Enonideal", layout, MHDQuantity::Vector::E}};
};

using Params = ::testing::Types<LinearVanLeer<1, Rusanov>, LinearVanLeer<1, HLL>,
                                LinearVanLeer<2, Rusanov>, LinearVanLeer<2, HLL>, Wenoz<1, Rusanov>,
                                Wenoz<1, HLL>, Wenoz<2, Rusanov>, Wenoz<2, HLL>>;

TYPED_TEST_SUITE(UpwindConstrainedTransportTest, Params);


TYPED_TEST(UpwindConstrainedTransportTest, reducesToRiemannFluxAlongInvariantDirection)
{
    this->template expectRiemannFlux<Direction::X>(Component::Y, 1., Component::Z);

    if constexpr (TestFixture::dim == 1)
        this->template expectRiemannFlux<Direction::X>(Component::Z, -1., Component::Y);
    else
        this->template expectRiemannFlux<Direction::Y>(Component::X, -1., Component::Z);
}

} // namespace PHARE::core


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
