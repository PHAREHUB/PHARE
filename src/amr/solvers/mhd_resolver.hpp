#ifndef PHARE_AMR_SOLVERS_MHD_RESOLVER_HPP
#define PHARE_AMR_SOLVERS_MHD_RESOLVER_HPP

#include "amr/solvers/time_integrator/time_integrator.hpp"

#include "core/models/options/mhd_options_def.hpp"

#include "core/numerics/MHD_equations/MHD_equations.hpp"
#include "core/numerics/godunov_fluxes/godunov_fluxes.hpp"
#include "core/numerics/reconstructions/reconstruction_scheme.hpp"
#include "core/numerics/riemann_solvers/hll.hpp"
#include "core/numerics/riemann_solvers/hlld.hpp"
#include "core/numerics/riemann_solvers/rusanov.hpp"


namespace PHARE::solver
{

template<MHDOpts::RiemannSolverType T>
struct RiemannSolverSelector;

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


template<typename GridLayout, typename Equations>
struct GodunovStrategies
{
    static constexpr std::size_t ghosts = GridLayout::options.field_ghost_width;

    using Scheme_t = core::ReconstructionSchemeFor<ghosts>;

    template<MHDOpts::ReconstructionScheme scheme, MHDOpts::RiemannSolverType riemann>
    using strategy = core::Godunov<GridLayout, core::ReconstructionOf<scheme>::template type,
                                   typename RiemannSolverSelector<riemann>::type, Equations>;
};


template<auto opts, typename MHDModel>
struct MHDResolver
{
    using GridLayout = MHDModel::gridlayout_type;

    using Equations_t = core::MHDEquations;

    using FVMethodStrategies = GodunovStrategies<GridLayout, Equations_t>;

    using MHDTimeStepper_t = solver::TimeIntegrator<FVMethodStrategies, MHDModel>;
};

} // namespace PHARE::solver

#endif // PHARE_AMR_SOLVERS_MHD_RESOLVER_HPP
