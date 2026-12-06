#ifndef PHARE_AMR_MESSENGERS_HYBRID_HYBRID_MESSENGER_MAKER_IMPL_HPP
#define PHARE_AMR_MESSENGERS_HYBRID_HYBRID_MESSENGER_MAKER_IMPL_HPP

#include "amr/messengers/hybrid_hybrid_messenger_strategy.hpp"
#include "amr/messengers/hybrid_messenger.hpp"
#include "amr/messengers/messenger_maker_impl.hpp"

#include <memory>
#include <type_traits>
#include <utility>

namespace PHARE::amr
{

template<typename HybridModel, typename RefinementParams, typename IPhysicalModel>
std::unique_ptr<IMessenger<IPhysicalModel>>
make_messenger(std::type_identity<HybridHybridMessengerStrategy<HybridModel, RefinementParams>>,
               IPhysicalModel const& coarseModel, IPhysicalModel const& /*fineModel*/,
               int const firstLevel, RefinementConfig const& refinementConfig)
{
    using Strategy = HybridHybridMessengerStrategy<HybridModel, RefinementParams>;

    auto& hybridCoarseModel = dynamic_cast<HybridModel const&>(coarseModel);
    auto& resourcesManager  = hybridCoarseModel.resourcesManager;
    auto& boundaryManager   = hybridCoarseModel.boundaryManager;
    auto messengerStrategy  = std::make_unique<Strategy>(resourcesManager, boundaryManager,
                                                         firstLevel, refinementConfig);
    return std::make_unique<HybridMessenger<HybridModel>>(std::move(messengerStrategy));
}

} // namespace PHARE::amr

#endif // PHARE_AMR_MESSENGERS_HYBRID_HYBRID_MESSENGER_MAKER_IMPL_HPP
