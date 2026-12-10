#if !defined(PHARE_SIM_STR) || !defined(PHARE_SIM_ID)
#error // needs PHARE_SIM_STR! like "1, 1, 1"
#endif // PHARE_SIM_STR

#include "python3/cpp_simulator_options.hpp"

#include "phare_solver.hpp"

#include "amr/level_initializer/hybrid_level_initializer.hpp"
#include "amr/level_initializer/level_initializer_maker_impl.hpp"
#include "amr/tagging/tagger_factory_impl.hpp"


namespace
{
using Types_t       = PHARE::solver::PHARE_Types<PHARE::pydata::resolve_simulator_options()>;
using HybridModel_t = Types_t::Hybrid::Model_t;
} // namespace

template std::unique_ptr<PHARE::solver::LevelInitializer<PHARE::amr::SAMRAI_Types>>
PHARE::solver::try_make_level_initializer<PHARE::solver::HybridLevelInitializer<HybridModel_t>,
                                          PHARE::amr::SAMRAI_Types>(
    std::string const&, PHARE::initializer::PHAREDict const&);

template class PHARE::amr::TaggerFactory<HybridModel_t>;
