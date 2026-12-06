#if !defined(PHARE_SIM_STR) || !defined(PHARE_SIM_ID)
#error // needs PHARE_SIM_STR! like "1, 1, 1"
#endif // PHARE_SIM_STR

#include "python3/cpp_simulator_options.hpp"

#include "phare_solver.hpp"

#include "amr/messengers/mhd_messenger_maker_impl.hpp"


namespace
{
using Types_t       = PHARE::solver::PHARE_Types<PHARE::pydata::resolve_simulator_options()>;
using MHDModel_t    = Types_t::MHD::Model_t;
using MHDStrategy_t = PHARE::amr::MHDMessenger<MHDModel_t>;
} // namespace

template std::unique_ptr<PHARE::amr::IMessenger<MHDModel_t::Interface>>
PHARE::amr::try_make_messenger<MHDStrategy_t, MHDModel_t::Interface>(
    std::string const&, MHDModel_t::Interface const&, MHDModel_t::Interface const&, int,
    PHARE::amr::RefinementConfig const&);
