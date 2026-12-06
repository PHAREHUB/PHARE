#if !defined(PHARE_SIM_STR) || !defined(PHARE_SIM_ID)
#error // needs PHARE_SIM_STR! like "1, 1, 1"
#endif // PHARE_SIM_STR

#include "python3/cpp_simulator_options.hpp"

#include "phare_solver.hpp"

#include "amr/messengers/mhd_hybrid_messenger_maker_impl.hpp"


namespace
{
using Types_t       = PHARE::solver::PHARE_Types<PHARE::pydata::resolve_simulator_options()>;
using HybridModel_t = Types_t::Hybrid::Model_t;
using MHDHybridStrategy_t
    = PHARE::amr::MHDHybridMessengerStrategy<Types_t::MHD::Model_t, HybridModel_t>;
} // namespace

template std::unique_ptr<PHARE::amr::IMessenger<HybridModel_t::Interface>>
PHARE::amr::try_make_messenger<MHDHybridStrategy_t, HybridModel_t::Interface>(
    std::string const&, HybridModel_t::Interface const&, HybridModel_t::Interface const&, int,
    PHARE::amr::RefinementConfig const&);
