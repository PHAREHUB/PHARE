// Two patches compute the electric field and B at the points they share, and must get the same bits
// although these points sit at different positions in their lines (see fixed_fma.hpp). Each kernel
// on the way to B runs here on a line, then on shorter lines cut out of it at every offset.
//
// Only an optimised build with FMA instructions (-O3 -march=native) can fail: otherwise nothing is
// fused. The CI of a pull request has none, so there this test always passes, on a few positions;
// the nightly builds run it for real.

#include "phare_core.hpp"
#include "simulator/simulator_def.hpp"
#include "core/utilities/fixed_fma.hpp"
#include "core/numerics/ampere/ampere.hpp"
#include "core/numerics/faraday/faraday.hpp"
#include "core/numerics/MHD_equations/MHD_equations.hpp"
#include "core/numerics/riemann_solvers/hll.hpp"
#include "core/numerics/riemann_solvers/hlld.hpp"
#include "core/numerics/riemann_solvers/rusanov.hpp"
#include "core/numerics/reconstructions/constant.hpp"
#include "core/numerics/reconstructions/linear.hpp"
#include "core/numerics/reconstructions/mp5.hpp"
#include "core/numerics/reconstructions/weno3.hpp"
#include "core/numerics/reconstructions/wenoz.hpp"
#include "core/numerics/slope_limiters/min_mod.hpp"
#include "core/numerics/slope_limiters/van_leer.hpp"
#include "core/numerics/time_integrator_utils.hpp"
#include "core/numerics/godunov_fluxes/godunov_utils.hpp"
#include "core/numerics/godunov_fluxes/godunov_fluxes.hpp"
#include "core/numerics/constrained_transport/non_ideal_electric_field.hpp"
#include "core/numerics/constrained_transport/upwind_constrained_transport.hpp"
#include "core/numerics/constrained_transport/upwind_constrained_transport_utils.hpp"
#include "core/numerics/primite_conservative_converter/to_primitive_converter.hpp"
#include "tests/core/data/field/test_usable_field_fixtures_mhd.hpp"
#include "tests/core/data/vecfield/test_vecfield_fixtures_mhd.hpp"

#include "gtest/gtest.h"

#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <deque>
#include <limits>
#include <map>
#include <random>
#include <string>
#include <tuple>
#include <vector>

namespace PHARE::core
{
namespace
{
    // twice the 8 doubles of the widest vectors
    constexpr std::uint32_t period = 16;

    // every length and offset where the compiler can fuse, the two extreme ones elsewhere
#ifdef __OPTIMIZE__
    constexpr std::uint32_t step = detail::has_fma ? 1 : period - 1;
#else
    constexpr std::uint32_t step = period - 1;
#endif

    template<std::size_t dim_, MHDOpts::ReconstructionType rec, typename Solver_,
             template<typename> typename Rec>
    struct Scheme
    {
        static constexpr std::size_t dim = dim_;
        using Solver                     = Solver_;
        static constexpr SimOpts opts{dim,
                                      0,
                                      0,
                                      rec,
                                      rec == MHDOpts::ReconstructionType::Linear
                                          ? MHDOpts::SlopeLimiterType::VanLeer
                                          : MHDOpts::SlopeLimiterType::None,
                                      MHDOpts::RiemannSolverType::Rusanov};
        using Layout = PHARE_Types<opts>::MHD::GridLayout_t;
        template<typename L>
        using Reconstruction = Rec<L>;
    };

    template<typename L>
    using VanLeer = LinearReconstruction<L, VanLeerLimiter>;
    template<typename L>
    using WENO3 = WENO3Reconstruction<L>;
    template<typename L>
    using WENOZ = WENOZReconstruction<L>;
    template<typename L>
    using MP5 = MP5Reconstruction<L>;

    template<typename Layout>
    struct Patch
    {
        static constexpr std::size_t dim = Layout::dimension;
        using Field_t                    = UsableFieldMHD<dim>::Super;
        using VecField_t                 = UsableVecFieldMHD<dim>::Super;
        using Fluxes_t                   = AllFluxes<Field_t, VecField_t>;
        using Scalar                     = MHDQuantity::Scalar;
        using Vector                     = MHDQuantity::Vector;

        static Layout makeLayout(std::uint32_t const cellsOnALine)
        {
            std::array<std::uint32_t, dim> cells;
            cells.fill(4);
            cells[dim - 1] = cellsOnALine;
            constexpr std::array<double, 3> dl{0.1, 0.17, 0.23};
            return {for_N_make_array<dim>([&](auto i) { return dl[i]; }), cells,
                    Point<double, dim>{}};
        }

        explicit Patch(std::uint32_t const cellsOnALine)
            : layout{makeLayout(cellsOnALine)}
        {
            for (auto* f : {&rho, &P, &Etot, &rhoRk, &EtotRk})
                own(*f);
            for (auto* fs : {&lower, &upper})
                for (auto& f : *fs)
                    own(f);
            for (auto* v : {&V, &rhoV, &B, &Bnew, &BRk, &rhoVRk, &J, &E, &Enonideal})
                own(*v);
            std::apply([&](auto&... f) { (own(f), ...); }, ct.getCompileTimeResourcesViewList());
            std::apply([&](auto&... f) { (own(f), ...); },
                       fluxes.getCompileTimeResourcesViewList());
        }
        Patch(Patch const&) = delete;

        void own(Field_t& f)
        {
            f.setBuffer(&grids.emplace_back(f.name(), layout, f.physicalQuantity(),
                                            std::numeric_limits<double>::quiet_NaN()));
        }
        void own(VecField_t& v)
        {
            for (auto& c : v)
                own(c);
        }

        struct NonIdeal
        {
            VecField_t& e;
            bool isActive;
            bool active() const { return isActive; }
            auto& E() { return e; }
            auto const& E() const { return e; }
        };

        Layout layout;
        std::deque<typename UsableFieldMHD<dim>::Grid_t> grids;
        Field_t rho{"rho", Scalar::rho}, P{"P", Scalar::P}, Etot{"Etot", Scalar::Etot},
            rhoRk{"rhoRk", Scalar::rho}, EtotRk{"EtotRk", Scalar::Etot};
        // P on the two sides of each cell, along each direction
        std::array<Field_t, 3> lower{
            {{"lower_x", Scalar::P}, {"lower_y", Scalar::P}, {"lower_z", Scalar::P}}};
        std::array<Field_t, 3> upper{
            {{"upper_x", Scalar::P}, {"upper_y", Scalar::P}, {"upper_z", Scalar::P}}};
        VecField_t V{"V", Vector::V}, rhoV{"rhoV", Vector::rhoV}, B{"B", Vector::B},
            Bnew{"Bnew", Vector::B}, BRk{"BRk", Vector::B}, rhoVRk{"rhoVRk", Vector::rhoV},
            J{"J", Vector::J}, E{"E", Vector::E}, Enonideal{"Enonideal", Vector::E};
        UpwindConstrainedTransportState<VecField_t> ct;
        Fluxes_t fluxes{{"rho_fx", Scalar::ScalarFlux_x},  {"rhoV_fx", Vector::VecFlux_x},
                        {"Etot_fx", Scalar::ScalarFlux_x}, {"rho_fy", Scalar::ScalarFlux_y},
                        {"rhoV_fy", Vector::VecFlux_y},    {"Etot_fy", Scalar::ScalarFlux_y},
                        {"rho_fz", Scalar::ScalarFlux_z},  {"rhoV_fz", Vector::VecFlux_z},
                        {"Etot_fz", Scalar::ScalarFlux_z}};
    };
} // namespace


template<typename Param>
struct LinePositionTest : public ::testing::Test
{
    using Layout                            = Param::Layout;
    using Patch_t                           = Patch<Layout>;
    static constexpr std::size_t dim        = Param::dim;
    static constexpr double gamma           = 5. / 3.;
    static constexpr std::uint32_t shortest = 5, longest = shortest + period - 1;

    std::map<std::string, std::size_t> mismatches; // per kernel and output

    static void forFields(auto const& f, auto&& fn)
    {
        if constexpr (requires {
                          f.physicalQuantity();
                          f.data();
                      })
            fn(f);
        else
            for (auto const& c : f)
                fn(c);
    }

    // fn(value in `cut`, value in `whole`) at the points of `cut`, which starts `offset` cells
    // further on the line
    static void forSharedPoints(auto& cut, auto& whole, std::uint32_t const offset, auto&& fn)
    {
        auto const shape = cut.shape();
        auto const line = shape[dim - 1], wholeLine = whole.shape()[dim - 1];
        for (std::size_t i = 0; i < cut.size(); ++i)
        {
            auto const at = (i / line) * wholeLine + i % line + offset;
            fn(cut.data()[i], whole.data()[at]);
        }
    }

    static void copyInto(auto& cut, auto const& whole, std::uint32_t const offset)
    {
        if constexpr (requires {
                          cut.physicalQuantity();
                          cut.shape();
                      })
            forSharedPoints(cut, whole, offset, [](double& c, double const& w) { c = w; });
        else
            for (std::size_t c = 0; c < 3; ++c)
                copyInto(cut[c], whole[c], offset);
    }

    // the points where `cut` was not computed keep a NaN and are skipped; then `cut` takes the
    // values of `whole`, so that the next kernel starts from equal inputs
    void compare(std::string const& kernel, auto& cut, auto const& whole,
                 std::uint32_t const offset)
    {
        if constexpr (requires {
                          cut.physicalQuantity();
                          cut.shape();
                      })
        {
            forSharedPoints(cut, whole, offset, [&](double& c, double const& w) {
                if (!std::isnan(c)
                    && std::bit_cast<std::uint64_t>(c) != std::bit_cast<std::uint64_t>(w))
                    ++mismatches[kernel + ": " + cut.name()];
                c = w;
            });
        }
        else
            for (std::size_t c = 0; c < 3; ++c)
                compare(kernel, cut[c], whole[c], offset);
    }

    enum class State { ordinary, supersonic, quiet };

    static void fillRandom(Patch_t& p, State const state)
    {
        std::mt19937 gen{42};
        auto fill = [&](auto& f, auto&& value) {
            for (std::size_t i = 0; i < f.size(); ++i)
                f.data()[i] = value();
        };
        auto between = [&](double const lo, double const hi) {
            return std::uniform_real_distribution<double>{lo, hi}(gen);
        };
        // around a current sheet or a uniform state, some components are only round-off
        auto anySize
            = [&] { return std::pow(10., between(-20., 0.)) * (between(-1., 1.) < 0 ? -1 : 1); };

        double const v = state == State::supersonic ? 8. : 1.;
        fill(p.rho, [&] { return between(0.5, 2.); });
        fill(p.Etot, [&] { return 3. * v * v / 2. / 0.5 + between(9., 17.); });
        for (std::size_t c = 0; c < 3; ++c)
        {
            fill(p.rhoV[c], [&] { return state == State::quiet ? anySize() : between(-v, v); });
            fill(p.B[c], [&] { return state == State::quiet ? anySize() : between(-1., 1.); });
        }
    }

    // calls check(kernel name, member...) after each kernel
    static void run(Patch_t& p, NonIdealInfo const& info, auto&& check)
    {
        auto const& layout = p.layout;
        typename Patch_t::NonIdeal nonIdeal{p.Enonideal, info.isNonIdeal};

        ToPrimitiveConverter<Layout>{layout}(gamma, p.rho, p.rhoV, p.B, p.Etot, p.V, p.P);
        check("ToPrimitive", &Patch_t::V, &Patch_t::P);

        if (info.isNonIdeal)
        {
            Ampere<Layout>{layout}(p.B, p.J);
            check("Ampere", &Patch_t::J);
            NonIdealElectricField<Layout>{info, layout}(nonIdeal, p);
            check("NonIdealElectricField", &Patch_t::Enonideal);
        }

        // the reconstruction alone, along the line and across it: P on both sides of each cell
        for_N<dim>([&](auto d) {
            auto const shape          = p.P.shape();
            auto const line           = shape[dim - 1];
            constexpr std::uint32_t w = Param::template Reconstruction<Layout>::nghosts - 1;
            std::uint32_t const skip  = d() == dim - 1 ? w : 0;
            auto const stride         = stride_along(shape, d());
            for (std::size_t first = 0; first < p.P.size(); first += line)
                if (auto const i = first / stride % shape[d()];
                    d() == dim - 1 or (i >= w and i + w < shape[d()]))
                    cell_faces_line<typename Param::template Reconstruction<Layout>>(
                        p.P.data() + first + skip, stride, static_cast<int>(line - 2 * skip),
                        p.lower[d()].data() + first + skip, p.upper[d()].data() + first + skip);
        });
        check("reconstruction", &Patch_t::lower, &Patch_t::upper);

        Godunov<Layout, Param::template Reconstruction, typename Param::Solver, MHDEquations>{
            GodunovInfo{gamma}, layout}(p.ct, nonIdeal, p, p.fluxes);
        check("Godunov", &Patch_t::ct);

        UpwindConstrainedTransport<Layout, Param::template Reconstruction,
                                   Param::Solver::uct_coefficients>{
            UpwindConstrainedTransportInfo{info.eta, info.nu, info.hyper_mode},
            layout}(p.ct, nonIdeal, p);
        check("UpwindConstrainedTransport", &Patch_t::E);

        Faraday<Layout>{layout}(p.B, p.E, p.Bnew, 0.013);
        check("Faraday", &Patch_t::Bnew);

        // a Runge-Kutta stage
        struct State_t
        {
            Patch_t::Field_t& rho;
            Patch_t::VecField_t& rhoV;
            Patch_t::VecField_t& B;
            Patch_t::Field_t& Etot;
        };
        State_t before{p.rho, p.rhoV, p.B, p.Etot}, after{p.rho, p.rhoV, p.Bnew, p.Etot};
        State_t stage{p.rhoRk, p.rhoVRk, p.BRk, p.EtotRk};
        RKUtils<Layout>{layout}(stage, RKPair<double, State_t>{0.44437049406734, before},
                                RKPair<double, State_t>{0.55562950593266, after});
        check("RKUtils", &Patch_t::BRk);
    }

    void compareAll(NonIdealInfo const& info)
    {
        for (auto const state : {State::ordinary, State::supersonic, State::quiet})
            compareAll(info, state);
    }

    void compareAll(NonIdealInfo const& info, State const state)
    {
        Patch_t whole{longest + period};
        fillRandom(whole, state);
        run(whole, info, [](auto&&...) {});

        for (std::uint32_t cells = shortest; cells <= longest; cells += step)
            for (std::uint32_t offset = 0; offset < period; offset += step)
            {
                Patch_t cut{cells};
                copyInto(cut.rho, whole.rho, offset);
                copyInto(cut.Etot, whole.Etot, offset);
                copyInto(cut.rhoV, whole.rhoV, offset);
                copyInto(cut.B, whole.B, offset);
                run(cut, info, [&](std::string const& kernel, auto... outputs) {
                    auto const one = [&](auto output) {
                        if constexpr (std::is_same_v<decltype(output), decltype(&Patch_t::ct)>)
                        {
                            auto a = cut.ct.getCompileTimeResourcesViewList();
                            auto b = whole.ct.getCompileTimeResourcesViewList();
                            for_N<std::tuple_size_v<decltype(a)>>([&](auto i) {
                                compare(kernel, std::get<i()>(a), std::get<i()>(b), offset);
                            });
                        }
                        else
                            compare(kernel, cut.*output, whole.*output, offset);
                    };
                    (one(outputs), ...);
                });
            }
    }

    void TearDown() override
    {
        for (auto const& [what, n] : mismatches)
            ADD_FAILURE() << what << " depends on the position in the line at " << n << " points";
    }
};

template<std::size_t dim>
using LinearHLL = Scheme<dim, MHDOpts::ReconstructionType::Linear, HLL, VanLeer>;
template<std::size_t dim>
using WenozRusanov = Scheme<dim, MHDOpts::ReconstructionType::WENOZ, Rusanov, WENOZ>;
template<std::size_t dim>
using WenozHLLD = Scheme<dim, MHDOpts::ReconstructionType::WENOZ, HLLD, WENOZ>;
template<std::size_t dim>
using Weno3HLL = Scheme<dim, MHDOpts::ReconstructionType::WENO3, HLL, WENO3>;
template<std::size_t dim>
using Mp5Rusanov = Scheme<dim, MHDOpts::ReconstructionType::MP5, Rusanov, MP5>;

using Params = ::testing::Types<LinearHLL<1>, LinearHLL<2>, LinearHLL<3>, WenozRusanov<1>,
                                WenozRusanov<2>, WenozRusanov<3>, WenozHLLD<1>, WenozHLLD<2>,
                                WenozHLLD<3>, Weno3HLL<2>, Mp5Rusanov<2>>;

TYPED_TEST_SUITE(LinePositionTest, Params);

TYPED_TEST(LinePositionTest, idealStepDoesNotDependOnIt)
{
    this->compareAll(NonIdealInfo{{0., 0., HyperMode::constant}, false});
}

TYPED_TEST(LinePositionTest, hallStepWithSpatialHyperResistivityDoesNotDependOnIt)
{
    this->compareAll(NonIdealInfo{{0.01, 0.02, HyperMode::spatial}, true});
}

} // namespace PHARE::core


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
