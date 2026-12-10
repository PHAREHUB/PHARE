#ifndef PHARE_AMR_MESSENGERS_MHD_HYBRID_MESSENGER_MAKER_IMPL_HPP
#define PHARE_AMR_MESSENGERS_MHD_HYBRID_MESSENGER_MAKER_IMPL_HPP

#include "amr/messengers/hybrid_messenger.hpp"
#include "amr/messengers/messenger_maker_impl.hpp"
#include "amr/messengers/mhd_hybrid_messenger_strategy.hpp"

#include <memory>
#include <type_traits>
#include <utility>

namespace PHARE::amr
{

// No refinementConfig here, unlike the two others: MHDHybridMessengerStrategy is a coupling-only
// strategy — it builds no refine kernels/operators of its own, so there is nothing for the order
// config to reach. Deliberate, not a wiring gap.
template<typename MHDModel, typename HybridModel, typename IPhysicalModel>
std::unique_ptr<IMessenger<IPhysicalModel>>
make_messenger(std::type_identity<MHDHybridMessengerStrategy<MHDModel, HybridModel>>,
               IPhysicalModel const& /*coarseModel*/, IPhysicalModel const& fineModel,
               int const firstLevel, RefinementConfig const& /*refinementConfig*/)
{
    using Strategy = MHDHybridMessengerStrategy<MHDModel, HybridModel>;

    auto& resourcesManager = dynamic_cast<HybridModel const&>(fineModel).resourcesManager;
    auto messengerStrategy = std::make_unique<Strategy>(resourcesManager, firstLevel);
    return std::make_unique<HybridMessenger<HybridModel>>(std::move(messengerStrategy));
}

} // namespace PHARE::amr

#endif // PHARE_AMR_MESSENGERS_MHD_HYBRID_MESSENGER_MAKER_IMPL_HPP
