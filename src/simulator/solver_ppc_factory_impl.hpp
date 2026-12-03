#ifndef PHARE_SIMULATOR_SOLVER_PPC_FACTORY_IMPL_HPP
#define PHARE_SIMULATOR_SOLVER_PPC_FACTORY_IMPL_HPP

#include "phare_solver.hpp"

#include "amr/solvers/solver_ppc.hpp"

#include "simulator/solver_ppc_factory.hpp"

#include <memory>

namespace PHARE::solver
{

template<auto opts>
    requires(opts.hybrid_enabled)
std::unique_ptr<ISolver<amr::SAMRAI_Types>> make_ppc_solver(initializer::PHAREDict const& dict)
{
    using Model_t  = PHARE_Types<opts>::Hybrid::Model_t;
    using Solver_t = SolverPPC<Model_t, amr::SAMRAI_Types>;

    return std::make_unique<Solver_t>(dict);
}

} // namespace PHARE::solver

#endif // PHARE_SIMULATOR_SOLVER_PPC_FACTORY_IMPL_HPP
