#if !defined(PHARE_SIM_STR) || !defined(PHARE_SIM_ID)
#error // needs PHARE_SIM_STR! like "1, 1, 1"
#endif // PHARE_SIM_STR

#include "python3/cpp_simulator_options.hpp"

#include "phare_solver.hpp"

#include "amr/messengers/messenger_maker_impl.hpp"


namespace
{
using Types_t = PHARE::solver::PHARE_Types<PHARE::pydata::resolve_simulator_options()>;
using Model_t = Types_t::Hybrid::Model_t;
using Strategy_t
    = PHARE::amr::HybridHybridMessengerStrategy<Model_t, Types_t::Hybrid::RefinementParams_t>;
} // namespace

template std::unique_ptr<PHARE::amr::IMessenger<Model_t::Interface>>
PHARE::amr::try_make_messenger<Strategy_t, Model_t::Interface>(std::string const&,
                                                               Model_t::Interface const&,
                                                               Model_t::Interface const&, int,
                                                               PHARE::amr::RefinementConfig const&);
