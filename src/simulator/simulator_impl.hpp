#ifndef PHARE_SIMULATOR_SIMULATOR_IMPL_HPP
#define PHARE_SIMULATOR_SIMULATOR_IMPL_HPP

#include "simulator/simulator.hpp"

#include "amr/level_initializer/hybrid_level_initializer.hpp"
#include "amr/level_initializer/level_initializer_maker_impl.hpp"
#include "amr/level_initializer/mhd_level_initializer.hpp"
#include "amr/messengers/hybrid_hybrid_messenger_maker_impl.hpp"
#include "amr/messengers/mhd_hybrid_messenger_maker_impl.hpp"
#include "amr/messengers/mhd_messenger_maker_impl.hpp"
#include "amr/tagging/tagger_factory_impl.hpp"

#include "diagnostic/diagnostics_impl.hpp"
#include "restarts/restarts_impl.hpp"

#include "simulator/solver_mhd_factory_impl.hpp"
#include "simulator/solver_ppc_factory_impl.hpp"

#endif // PHARE_SIMULATOR_SIMULATOR_IMPL_HPP
