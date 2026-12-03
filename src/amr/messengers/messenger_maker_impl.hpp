#ifndef PHARE_AMR_MESSENGERS_MESSENGER_MAKER_IMPL_HPP
#define PHARE_AMR_MESSENGERS_MESSENGER_MAKER_IMPL_HPP

#include "amr/messengers/hybrid_hybrid_messenger_strategy.hpp"
#include "amr/messengers/hybrid_messenger.hpp"
#include "amr/messengers/messenger_maker.hpp"
#include "amr/messengers/mhd_hybrid_messenger_strategy.hpp"
#include "amr/messengers/mhd_messenger.hpp"

#include <memory>
#include <string>
#include <type_traits>

namespace PHARE::amr::detail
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

template<typename MHDModel, typename IPhysicalModel>
std::unique_ptr<IMessenger<IPhysicalModel>>
make_messenger(std::type_identity<MHDMessenger<MHDModel>>, IPhysicalModel const& coarseModel,
               IPhysicalModel const& /*fineModel*/, int const firstLevel,
               RefinementConfig const& refinementConfig)
{
    auto& mhdCoarseModel      = dynamic_cast<MHDModel const&>(coarseModel);
    auto& mhdResourcesManager = mhdCoarseModel.resourcesManager;
    auto& mhdBoundaryManager  = mhdCoarseModel.boundaryManager;
    return std::make_unique<MHDMessenger<MHDModel>>(mhdResourcesManager, mhdBoundaryManager,
                                                    firstLevel, refinementConfig);
}

} // namespace PHARE::amr::detail

namespace PHARE::amr
{

template<typename Strategy, typename IPhysicalModel>
std::unique_ptr<IMessenger<IPhysicalModel>>
try_make_messenger(std::string const& messengerName, IPhysicalModel const& coarseModel,
                   IPhysicalModel const& fineModel, int const firstLevel,
                   RefinementConfig const& refinementConfig)
{
    if (messengerName != Strategy::stratName)
        return {};

    return detail::make_messenger(std::type_identity<Strategy>{}, coarseModel, fineModel,
                                  firstLevel, refinementConfig);
}

} // namespace PHARE::amr

#endif // PHARE_AMR_MESSENGERS_MESSENGER_MAKER_IMPL_HPP
