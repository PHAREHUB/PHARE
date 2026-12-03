#ifndef PHARE_AMR_MESSENGERS_MESSENGER_MAKER_HPP
#define PHARE_AMR_MESSENGERS_MESSENGER_MAKER_HPP

#include "amr/messengers/messenger.hpp"
#include "amr/messengers/refinement_config.hpp"

#include <cstddef>
#include <memory>
#include <string>

namespace PHARE::amr
{

template<typename ParticleArray, std::size_t interp>
struct RefinementParams;

template<typename HybridModel, typename RefinementParams>
class HybridHybridMessengerStrategy;

template<typename MHDModel, typename HybridModel>
class MHDHybridMessengerStrategy;

template<typename MHDModel>
class MHDMessenger;

template<typename Strategy, typename IPhysicalModel>
std::unique_ptr<IMessenger<IPhysicalModel>>
try_make_messenger(std::string const& messengerName, IPhysicalModel const& coarseModel,
                   IPhysicalModel const& fineModel, int firstLevel,
                   RefinementConfig const& refinementConfig);

} // namespace PHARE::amr

#endif // PHARE_AMR_MESSENGERS_MESSENGER_MAKER_HPP
