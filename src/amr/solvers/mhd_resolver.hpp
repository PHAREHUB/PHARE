#ifndef PHARE_AMR_SOLVERS_MHD_RESOLVER_HPP
#define PHARE_AMR_SOLVERS_MHD_RESOLVER_HPP

#include "amr/solvers/time_integrator/time_integrator.hpp"

#include "core/models/options/mhd_options_def.hpp"

#include "core/numerics/MHD_equations/MHD_equations.hpp"
#include "core/numerics/godunov_fluxes/godunov_fluxes.hpp"

#include "amr/solvers/time_integrator/point_value_approximation.hpp"

#include <type_traits>
#include "core/numerics/reconstructions/constant.hpp"
#include "core/numerics/reconstructions/linear.hpp"
#include "core/numerics/reconstructions/mp5.hpp"
#include "core/numerics/reconstructions/weno3.hpp"
#include "core/numerics/reconstructions/wenoz.hpp"
#include "core/numerics/riemann_solvers/hll.hpp"
#include "core/numerics/riemann_solvers/hlld.hpp"
#include "core/numerics/riemann_solvers/rusanov.hpp"
#include "core/numerics/slope_limiters/min_mod.hpp"
#include "core/numerics/slope_limiters/van_leer.hpp"


namespace PHARE::solver
{

// Selectors
template<MHDOpts::ReconstructionType T, MHDOpts::MHDOrder Order>
struct ReconstructionSelector;

template<MHDOpts::ReconstructionType R, MHDOpts::SlopeLimiterType S>
struct SlopeLimiterSelector;

template<MHDOpts::RiemannSolverType T>
struct RiemannSolverSelector;

template<MHDOpts::MHDOrder Order>
struct ReconstructionSelector<MHDOpts::ReconstructionType::Constant, Order>
{
    template<typename GridLayout, typename SlopeLimiter>
    using type = core::ConstantReconstruction<GridLayout, SlopeLimiter>;
};

template<MHDOpts::MHDOrder Order>
struct ReconstructionSelector<MHDOpts::ReconstructionType::Linear, Order>
{
    template<typename GridLayout, typename SlopeLimiter>
    using type = core::LinearReconstruction<GridLayout, SlopeLimiter>;
};

template<MHDOpts::MHDOrder Order>
struct ReconstructionSelector<MHDOpts::ReconstructionType::WENO3, Order>
{
    template<typename GridLayout, typename SlopeLimiter>
    using type = core::WENO3Reconstruction<GridLayout, SlopeLimiter>;
};

template<MHDOpts::MHDOrder Order>
struct ReconstructionSelector<MHDOpts::ReconstructionType::WENOZ, Order>
{
    template<typename GridLayout, typename SlopeLimiter>
    using type
        = core::WENOZReconstruction<GridLayout, SlopeLimiter, Order == MHDOpts::MHDOrder::O4>;
};

template<MHDOpts::MHDOrder Order>
struct ReconstructionSelector<MHDOpts::ReconstructionType::MP5, Order>
{
    template<typename GridLayout, typename SlopeLimiter>
    using type = core::MP5Reconstruction<GridLayout, SlopeLimiter, Order == MHDOpts::MHDOrder::O4>;
};

// SlopeLimiterSelector is only declared above, never defined: every (reconstruction, limiter) pair
// we support must be listed explicitly below, and any pair that is not listed fails to compile
// rather than silently resolving to something. That is how a half-configured MHD build is caught --
// e.g. reconstruction set but limiter left at MHDOff has no specialization, so it does not build.
// Only Linear actually consults a limiter; the others still need an entry for None, resolving to
// void, to say "this combination is valid, the limiter is simply unused".
template<>
struct SlopeLimiterSelector<MHDOpts::ReconstructionType::Constant, MHDOpts::SlopeLimiterType::None>
{
    using type = void;
};

template<>
struct SlopeLimiterSelector<MHDOpts::ReconstructionType::WENO3, MHDOpts::SlopeLimiterType::None>
{
    using type = void;
};

template<>
struct SlopeLimiterSelector<MHDOpts::ReconstructionType::WENOZ, MHDOpts::SlopeLimiterType::None>
{
    using type = void;
};

template<>
struct SlopeLimiterSelector<MHDOpts::ReconstructionType::MP5, MHDOpts::SlopeLimiterType::None>
{
    using type = void;
};

template<>
struct SlopeLimiterSelector<MHDOpts::ReconstructionType::Linear, MHDOpts::SlopeLimiterType::VanLeer>
{
    using type = core::VanLeerLimiter;
};

template<>
struct SlopeLimiterSelector<MHDOpts::ReconstructionType::Linear, MHDOpts::SlopeLimiterType::MinMod>
{
    using type = core::MinModLimiter;
};

template<>
struct RiemannSolverSelector<MHDOpts::RiemannSolverType::Rusanov>
{
    using type = core::Rusanov;
};

template<>
struct RiemannSolverSelector<MHDOpts::RiemannSolverType::HLL>
{
    using type = core::HLL;
};

template<>
struct RiemannSolverSelector<MHDOpts::RiemannSolverType::HLLD>
{
    using type = core::HLLD;
};


template<auto opts, typename MHDModel, typename MessengerT = amr::MHDMessenger<MHDModel>>
struct MHDResolver
{
    // Get the types from opts

    using PointValueApproximation
        = std::conditional_t<opts.mhd_order == MHDOpts::MHDOrder::O4,
                             FourthOrderPointValueApproximation<MHDModel>,
                             SecondOrderPointValueApproximation<MHDModel>>;

    using SlopeLimiter
        = SlopeLimiterSelector<opts.reconstruction_type, opts.slope_limiter_type>::type;

    using RiemannSolver = RiemannSolverSelector<opts.riemann_solver_type>::type;

    template<typename Layout, typename Limiter>
    using Reconstruction = ReconstructionSelector<opts.reconstruction_type,
                                                  opts.mhd_order>::template type<Layout, Limiter>;

    // Resolution

    using GridLayout = MHDModel::gridlayout_type;

    using Equations_t = core::MHDEquations;

    using RiemannSolver_t = RiemannSolver;

    template<typename Layout>
    using Reconstruction_t = Reconstruction<Layout, SlopeLimiter>;

    using FVMethodStrategy
        = core::Godunov<GridLayout, Reconstruction_t, RiemannSolver_t, Equations_t>;

    static constexpr bool is_mhd
        = (opts.reconstruction_type != MHDOpts::ReconstructionType::MHDOff);

    using MHDTimeStepper_t
        = solver::TimeIntegrator<FVMethodStrategy, MHDModel, PointValueApproximation, MessengerT>;
};

} // namespace PHARE::solver

#endif // PHARE_AMR_SOLVERS_MHD_RESOLVER_HPP
