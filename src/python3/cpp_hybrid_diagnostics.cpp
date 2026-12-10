#if !defined(PHARE_SIM_STR) || !defined(PHARE_SIM_ID)
#error // needs PHARE_SIM_STR! like "1, 1, 1"
#endif // PHARE_SIM_STR

#include "python3/cpp_simulator_options.hpp"

#include "phare_solver.hpp"

#include "amr/wrappers/hierarchy.hpp"

#include "diagnostic/diagnostics_impl.hpp"
#include "restarts/restarts_impl.hpp"


#if PHARE_HAS_HIGHFIVE

namespace
{
using Types_t       = PHARE::solver::PHARE_Types<PHARE::pydata::resolve_simulator_options()>;
using HybridModel_t = Types_t::Hybrid::Model_t;
} // namespace

template std::unique_ptr<PHARE::diagnostic::IDiagnosticsManager>
PHARE::diagnostic::make_phareh5_diagnostics_manager<PHARE::amr::Hierarchy, HybridModel_t>(
    PHARE::amr::Hierarchy&, HybridModel_t&, PHARE::initializer::PHAREDict const&);

template std::unique_ptr<PHARE::diagnostic::IDiagnosticsManager>
PHARE::diagnostic::make_pharevtkhdf_diagnostics_manager<PHARE::amr::Hierarchy, HybridModel_t>(
    PHARE::amr::Hierarchy&, HybridModel_t&, PHARE::initializer::PHAREDict const&);

template std::unique_ptr<PHARE::restarts::IRestartsManager>
PHARE::restarts::make_h5_restarts_manager<PHARE::amr::Hierarchy,
                                          HybridModel_t::resources_manager_type>(
    PHARE::amr::Hierarchy&, HybridModel_t::resources_manager_type&,
    PHARE::initializer::PHAREDict const&);

#endif // PHARE_HAS_HIGHFIVE
