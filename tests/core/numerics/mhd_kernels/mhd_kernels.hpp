#ifndef PHARE_TESTS_CORE_NUMERICS_MHD_KERNELS_HPP
#define PHARE_TESTS_CORE_NUMERICS_MHD_KERNELS_HPP

// The only file of this directory that calls the MHD kernels: a change of their signatures is
// absorbed here.

#include "phare_core.hpp"
#include "simulator/simulator_def.hpp"
#include "core/data/grid/grid.hpp"
#include "core/numerics/MHD_equations/MHD_equations.hpp"
#include "core/numerics/constrained_transport/upwind_constrained_transport.hpp"
#include "core/numerics/constrained_transport/upwind_constrained_transport_utils.hpp"
#include "core/numerics/finite_volume_euler/finite_volume_euler.hpp"
#include "core/numerics/godunov_fluxes/godunov_fluxes.hpp"
#include "core/numerics/primite_conservative_converter/to_conservative_converter.hpp"
#include "core/numerics/primite_conservative_converter/to_primitive_converter.hpp"
#include "core/numerics/reconstructions/constant.hpp"
#include "core/numerics/reconstructions/linear.hpp"
#include "core/numerics/reconstructions/mp5.hpp"
#include "core/numerics/reconstructions/weno3.hpp"
#include "core/numerics/reconstructions/wenoz.hpp"
#include "core/numerics/riemann_solvers/hll.hpp"
#include "core/numerics/riemann_solvers/hlld.hpp"
#include "core/numerics/riemann_solvers/mhd_speeds.hpp"
#include "core/numerics/riemann_solvers/rusanov.hpp"
#include "core/numerics/slope_limiters/min_mod.hpp"
#include "core/numerics/slope_limiters/van_leer.hpp"
#include "core/numerics/time_integrator_utils.hpp"

#include <array>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <limits>
#include <random>
#include <tuple>
#include <type_traits>

namespace PHARE::core::mhd_kernels
{
using Scalar = MHDQuantity::Scalar;
using Vector = MHDQuantity::Vector;

using Vec3    = std::array<double, 3>;
using Values8 = std::array<double, 8>; // rho, V, B, P, or their conservative counterparts

constexpr double gamma = 1.4;
// round-off of a few operations on values of order 1 to 10
constexpr double roundOff = 1e-13;
constexpr double nan      = std::numeric_limits<double>::quiet_NaN();


// axes relabelled x -> y -> z -> x
inline Values8 rotated(Values8 const& u)
{
    return {u[0], u[3], u[1], u[2], u[6], u[4], u[5], u[7]};
}


template<MHDOpts::ReconstructionType type_, MHDOpts::SlopeLimiterType limiter_,
         template<typename> typename Kernel_>
struct Scheme
{
    static constexpr auto type    = type_;
    static constexpr auto limiter = limiter_;

    template<typename Layout>
    using Kernel = Kernel_<Layout>;
};

template<typename Layout>
using LinearVanLeerKernel = LinearReconstruction<Layout, VanLeerLimiter>;
template<typename Layout>
using LinearMinModKernel = LinearReconstruction<Layout, MinModLimiter>;
template<typename Layout>
using ConstantKernel = ConstantReconstruction<Layout>;
template<typename Layout>
using WENO3Kernel = WENO3Reconstruction<Layout>;
template<typename Layout>
using WENOZKernel = WENOZReconstruction<Layout>;
template<typename Layout>
using MP5Kernel = MP5Reconstruction<Layout>;

using Recon   = MHDOpts::ReconstructionType;
using Limiter = MHDOpts::SlopeLimiterType;

using Constant      = Scheme<Recon::Constant, Limiter::None, ConstantKernel>;
using LinearVanLeer = Scheme<Recon::Linear, Limiter::VanLeer, LinearVanLeerKernel>;
using LinearMinMod  = Scheme<Recon::Linear, Limiter::MinMod, LinearMinModKernel>;
using WENO3         = Scheme<Recon::WENO3, Limiter::None, WENO3Kernel>;
using WENOZ         = Scheme<Recon::WENOZ, Limiter::None, WENOZKernel>;
using MP5           = Scheme<Recon::MP5, Limiter::None, MP5Kernel>;


template<std::size_t dim, typename Scheme_t>
using Layout_t = PHARE_Types<SimOpts{dim, 0, 0, Scheme_t::type, Scheme_t::limiter,
                                     MHDOpts::RiemannSolverType::Rusanov}>::MHD::GridLayout_t;

template<std::size_t dim, typename Scheme_t>
Layout_t<dim, Scheme_t> makeLayout()
{
    constexpr std::array<double, 3> dl{0.1, 0.25, 0.4};
    constexpr std::array<std::uint32_t, 3> cells{7, 6, 5};
    return {for_N_make_array<dim>([&](auto i) { return dl[i]; }),
            for_N_make_array<dim>([&](auto i) { return cells[i]; }), Point<double, dim>{}};
}


// calls fn with the direction as a compile-time constant
template<std::size_t dim = 3>
void onDirection(std::size_t const direction, auto&& fn)
{
    for_N<dim>([&](auto i) {
        if (i == direction)
            fn(std::integral_constant<Direction, static_cast<Direction>(i())>{});
    });
}

template<std::size_t dim>
MeshIndex<dim> shifted(MeshIndex<dim> index, std::size_t const direction, int const n)
{
    index[direction] += n;
    return index;
}


// Fields and their memory, NaN until written
template<std::size_t dim>
class Buffers
{
public:
    using Field_t    = Field<dim, Scalar>;
    using VecField_t = VecField<Field_t, MHDQuantity>;

    Buffers()               = default;
    Buffers(Buffers const&) = delete;

protected:
    void own(auto const& layout, auto& view)
    {
        if constexpr (std::is_same_v<std::decay_t<decltype(view)>, Field_t>)
            view.setBuffer(&grids_.emplace_back(view.name(), layout, view.physicalQuantity(), nan));
        else
            for (auto& component : view)
                own(layout, component);
    }

    void ownAll(auto const& layout, auto& views)
    {
        std::apply([&](auto&... view) { (own(layout, view), ...); },
                   views.getCompileTimeResourcesViewList());
    }

private:
    std::deque<Grid<NdArrayVector<dim>, Scalar>> grids_;
};

template<std::size_t dim>
struct State : Buffers<dim>
{
    explicit State(auto const& layout)
    {
        for (auto* field : {&rho, &P, &Etot})
            this->own(layout, *field);
        for (auto* vecfield : {&V, &B, &rhoV, &E})
            this->own(layout, *vecfield);
    }

    using Field_t    = Buffers<dim>::Field_t;
    using VecField_t = Buffers<dim>::VecField_t;

    Field_t rho{"rho", Scalar::rho}, P{"P", Scalar::P}, Etot{"Etot", Scalar::Etot};
    VecField_t V{"V", Vector::V}, B{"B", Vector::B}, rhoV{"rhoV", Vector::rhoV}, E{"E", Vector::E};
};

// indexes in Values8 of the fluxes that the kernels store on the grid
constexpr std::array<std::size_t, 8> storedFluxes{0, 1, 2, 3, 4, 5, 6, 7};

template<std::size_t dim>
struct Fluxes : Buffers<dim>
{
    explicit Fluxes(auto const& layout) { this->ownAll(layout, view); }

    // conservative components of the flux through the faces normal to a direction
    auto components(std::size_t const direction)
    {
        std::array<typename Buffers<dim>::Field_t*, 8> fields{};
        auto const set = [&](auto& rho, auto& rhoV, auto& B, auto& Etot) {
            fields = {&rho, &rhoV[0], &rhoV[1], &rhoV[2], &B[0], &B[1], &B[2], &Etot};
        };
        if (direction == 0)
            set(view.rho_fx, view.rhoV_fx, view.B_fx, view.Etot_fx);
        else if (direction == 1)
            set(view.rho_fy, view.rhoV_fy, view.B_fy, view.Etot_fy);
        else
            set(view.rho_fz, view.rhoV_fz, view.B_fz, view.Etot_fz);
        return fields;
    }

    AllFluxes<typename Buffers<dim>::Field_t, typename Buffers<dim>::VecField_t> view{
        {"rho_fx", Scalar::ScalarFlux_x}, {"rhoV_fx", Vector::VecFlux_x},
        {"B_fx", Vector::VecFlux_x},      {"Etot_fx", Scalar::ScalarFlux_x},
        {"rho_fy", Scalar::ScalarFlux_y}, {"rhoV_fy", Vector::VecFlux_y},
        {"B_fy", Vector::VecFlux_y},      {"Etot_fy", Scalar::ScalarFlux_y},
        {"rho_fz", Scalar::ScalarFlux_z}, {"rhoV_fz", Vector::VecFlux_z},
        {"B_fz", Vector::VecFlux_z},      {"Etot_fz", Scalar::ScalarFlux_z}};
};

// Coefficients of the Riemann solvers at the faces, read by the constrained transport
template<std::size_t dim>
struct FaceCoefficients : Buffers<dim>
{
    explicit FaceCoefficients(auto const& layout) { this->ownAll(layout, view); }

    // aL, aR, dL, dR, then the three components of the averaged velocity
    auto components(std::size_t const direction)
    {
        std::array<typename Buffers<dim>::Field_t*, 7> fields{};
        auto const set = [&](auto& aL, auto& aR, auto& dL, auto& dR, auto& v) {
            fields = {&aL, &aR, &dL, &dR, &v[0], &v[1], &v[2]};
        };
        if (direction == 0)
            set(view.aL_x, view.aR_x, view.dL_x, view.dR_x, view.vt_x);
        else if (direction == 1)
            set(view.aL_y, view.aR_y, view.dL_y, view.dR_y, view.vt_y);
        else
            set(view.aL_z, view.aR_z, view.dL_z, view.dR_z, view.vt_z);
        return fields;
    }

    UpwindConstrainedTransportState<typename Buffers<dim>::VecField_t> view;
};

template<std::size_t dim>
struct NonIdealField : Buffers<dim>
{
    explicit NonIdealField(auto const& layout) { this->own(layout, E_); }

    void setActive(bool const active) { active_ = active; }
    bool active() const { return active_; }
    auto& E() { return E_; }
    auto const& E() const { return E_; }

private:
    bool active_ = false;
    Buffers<dim>::VecField_t E_{"E_nonideal", Vector::E};
};


void fillRandom(auto const& layout, auto& field, std::mt19937& gen, double const lo,
                double const hi)
{
    std::uniform_real_distribution<double> dist{lo, hi};
    layout.evalOnGhostBox(field, [&](auto const&... ijk) { field(ijk...) = dist(gen); });
}

// independent values at every point: a jump of every variable at every face
void fillPrimitives(auto const& layout, auto& state, std::mt19937& gen)
{
    fillRandom(layout, state.rho, gen, 0.5, 2.);
    fillRandom(layout, state.P, gen, 0.5, 2.);
    for (std::size_t c = 0; c < 3; ++c)
    {
        fillRandom(layout, state.V[c], gen, -1., 1.);
        fillRandom(layout, state.B[c], gen, -1., 1.);
    }
}


//-------------------------------------------------------------------------
//                               kernels
//-------------------------------------------------------------------------

struct FaceValues
{
    double L, R;
};

auto minmod(auto const... slopes)
{
    return MinModLimiter::limit(slopes...);
}

inline double vanLeer(double const a, double const b)
{
    return VanLeerLimiter::limit(a, b);
}

template<typename Scheme_t>
constexpr std::size_t stencilWidth = Scheme_t::template Kernel<Layout_t<1, Scheme_t>>::nghosts;

template<typename Scheme_t>
constexpr std::size_t declaredStencilWidth = MHDOpts::reconstruction_nghosts_v<Scheme_t::type>;

template<typename Scheme_t, typename Layout>
FaceValues reconstructAt(Layout const&, std::size_t const direction, auto const& field,
                         MeshIndex<Layout::dimension> const index)
{
    FaceValues values{};
    onDirection<Layout::dimension>(direction, [&](auto d) {
        auto const [L, R]
            = Scheme_t::template Kernel<Layout>::template reconstruct<d()>(field, index);
        values = {L, R};
    });
    return values;
}

// same, from a magnetic component to its values at the cell centers
template<typename Scheme_t, typename Layout>
FaceValues reconstructCenteredB(Layout const&, std::size_t const direction,
                                std::size_t const component, auto const& B,
                                MeshIndex<Layout::dimension> const index)
{
    FaceValues values{};
    onDirection<Layout::dimension>(direction, [&](auto d) {
        for_N<3>([&](auto c) {
            constexpr std::array faces{Scalar::Bx, Scalar::By, Scalar::Bz};
            if (c != component)
                return;
            auto const [L, R] = Scheme_t::template Kernel<Layout>::template center_reconstruct<
                d(), faces[c()], Scalar::rho>(B[component], index);
            values = {L, R};
        });
    });
    return values;
}

// at the face between u[2] and u[3]; values beyond the declared stencil are NaN
template<typename Scheme_t>
FaceValues reconstruct(std::array<double, 6> const& u)
{
    auto const layout = makeLayout<1, Scheme_t>();
    Grid<NdArrayVector<1>, Scalar> rho{"rho", layout, Scalar::rho, nan};
    std::uint32_t constexpr face = 4;
    for (std::uint32_t k = 3 - declaredStencilWidth<Scheme_t>;
         k < 3 + declaredStencilWidth<Scheme_t>; ++k)
        (*rho)(face + k - 3) = u[k];
    return reconstructAt<Scheme_t>(layout, 0, *rho, MeshIndex<1>{std::size_t{face}});
}


inline PerIndex<double> toPerIndex(Values8 const& u)
{
    return {u[0], {u[1], u[2], u[3]}, {u[4], u[5], u[6]}, u[7]};
}

inline Values8 toValues(PerIndex<double> const& u)
{
    return {u.rho, u.V.x, u.V.y, u.V.z, u.B.x, u.B.y, u.B.z, u.P};
}

inline Values8 conservative(Values8 const& primitive)
{
    auto u = toPerIndex(primitive);
    u.to_conservative(gamma);
    return toValues(u);
}

inline Vec3 momentum(double const rho, Vec3 const& V)
{
    return vToRhoV(rho, V);
}

inline Values8 idealFlux(Values8 const& primitive, std::size_t const direction)
{
    Values8 flux{};
    onDirection(direction, [&](auto d) {
        flux = toValues(MHDEquations{gamma}.compute<d()>(toPerIndex(primitive)));
    });
    return flux;
}

inline void addNonIdealFlux(Vec3 const& E, Vec3 const& B, std::size_t const direction,
                            Values8& flux)
{
    onDirection(direction, [&](auto d) {
        auto F = toPerIndex(flux);
        MHDEquations{gamma}.non_ideal_contributions<d()>(PerIndexVector<double>{E[0], E[1], E[2]},
                                                         PerIndexVector<double>{B[0], B[1], B[2]},
                                                         F.B, F.Etot());
        flux = toValues(F);
    });
}

inline double fastSpeed(double const rho, double const Bn, double const B2, double const P)
{
    return compute_fast_magnetosonic_(gamma, rho, Bn, B2, P);
}

struct RiemannSolution
{
    Values8 flux;
    std::array<double, 7> coefficients; // aL, aR, dL, dR, averaged velocity
};

template<typename Solver>
RiemannSolution solveRiemann(Values8 const& L, Values8 const& R, std::size_t const direction)
{
    RiemannSolution solution{};
    onDirection(direction, [&](auto d) {
        MHDEquations const equations{gamma};
        Solver solver{gamma};
        auto uL = toPerIndex(L), uR = toPerIndex(R);
        auto const fL = equations.compute<d()>(uL), fR = equations.compute<d()>(uR);
        solution.flux         = toValues(solver.template solve<d()>(uL, uR, fL, fR));
        auto const& c         = solver.uct_coefs;
        solution.coefficients = {c[0], c[1], c[2], c[3], solver.vt.x, solver.vt.y, solver.vt.z};
    });
    return solution;
}


template<typename Layout>
void toConservative(Layout const& layout, auto& state)
{
    ToConservativeConverter<Layout>{layout, gamma}(state.rho, state.V, state.B, state.P, state.rhoV,
                                                   state.Etot);
}

template<typename Layout>
void toPrimitive(Layout const& layout, auto& state)
{
    ToPrimitiveConverter<Layout>{layout}(gamma, state.rho, state.rhoV, state.B, state.Etot, state.V,
                                         state.P);
}

template<typename Scheme_t, typename Solver, typename Layout>
void godunovFluxes(Layout const& layout, auto& state, auto const& nonIdeal, auto& coefficients,
                   auto& fluxes)
{
    Godunov<Layout, Scheme_t::template Kernel, Solver, MHDEquations>{GodunovInfo{gamma}, layout}(
        coefficients.view, nonIdeal, state, fluxes.view);
}

template<typename Scheme_t, typename Layout>
void constrainedTransport(Layout const& layout, auto& coefficients, auto const& nonIdeal,
                          auto& state)
{
    UpwindConstrainedTransport<Layout, Scheme_t::template Kernel>{
        UpwindConstrainedTransportInfo{0., 0., HyperMode::constant}, layout}(coefficients.view,
                                                                             nonIdeal, state);
}

template<typename Layout>
void finiteVolumeUpdate(Layout const& layout, auto const& state, auto& updated, auto const& fluxes,
                        double const dt)
{
    FiniteVolumeEuler<Layout>{layout}(state, updated, fluxes.view, dt);
}

// total += weight * fluxes
template<std::size_t dim>
void accumulateFluxes(Fluxes<dim>& total, Fluxes<dim> const& fluxes, double const weight)
{
    operate<PlusEqualsProduct>(total.view, fluxes.view, weight);
}

template<std::size_t dim>
void resetFluxes(Fluxes<dim>& fluxes)
{
    fluxes.view.zero();
}

// result = sum of weight * state
template<typename Layout, typename State_t>
void combineStates(Layout const& layout, State_t& result,
                   std::same_as<std::tuple<double, State_t&>> auto... terms)
{
    RKUtils<Layout>{layout}(result,
                            RKPair<double, State_t>{std::get<0>(terms), std::get<1>(terms)}...);
}

} // namespace PHARE::core::mhd_kernels

#endif
