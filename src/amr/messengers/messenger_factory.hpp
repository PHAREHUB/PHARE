#ifndef PHARE_MESSENGER_MANAGER_HPP
#define PHARE_MESSENGER_MANAGER_HPP



#include "amr/messengers/hybrid_hybrid_messenger_strategy.hpp"
#include "amr/messengers/hybrid_messenger.hpp"
#include "amr/messengers/messenger.hpp"
#include "amr/messengers/mhd_hybrid_messenger_strategy.hpp"
#include "amr/messengers/mhd_messenger.hpp"
#include "amr/messengers/refinement_config.hpp"
#include "core/def.hpp"

#include <algorithm>
#include <memory>
#include <optional>
#include <string>
#include <type_traits>
#include <vector>

namespace PHARE::amr
{
struct MessengerDescriptor
{
    std::string coarseModel;
    std::string fineModel;
};




NO_DISCARD std::vector<MessengerDescriptor> makeDescriptors(std::vector<std::string> modelNames);




// Variadic MessengerFactory — only instantiates messenger code for the provided strategies.
// This is what achieves model decoupling: an MHD-only build's Strategies pack never names a
// hybrid type, so no hybrid messenger code is ever instantiated (and symmetrically for
// hybrid-only).
template<typename MHDModel, typename HybridModel, typename... Strategies>
class MessengerFactory
{
    using IPhysicalModel = HybridModel::Interface;
    static_assert(std::is_same_v<typename HybridModel::Interface, typename MHDModel::Interface>,
                  "MHD and Hybrid model need to have the same interface");

public:
    static constexpr auto dimension = HybridModel::dimension;
    static_assert(dimension == MHDModel::dimension,
                  "MHDModel::dimension != HybridModel::dimension");


    MessengerFactory(std::vector<MessengerDescriptor> messengerDescriptors,
                     RefinementConfig const& refinementConfig = {},
                     MHDHybridConfig const& mhdHybridConfig   = {})
        : descriptors_{messengerDescriptors}
        , refinementConfig_{refinementConfig}
        , mhdHybridConfig_{mhdHybridConfig}
    {
    }




    NO_DISCARD std::optional<std::string> name(IPhysicalModel const& coarseModel,
                                               IPhysicalModel const& fineModel) const
    {
        auto finder = [&coarseModel, &fineModel](MessengerDescriptor const& desc) {
            return desc.coarseModel == coarseModel.name() && desc.fineModel == fineModel.name();
        };

        auto messenger = std::find_if(std::begin(descriptors_), std::end(descriptors_), finder);

        if (messenger != std::end(descriptors_))
        {
            return coarseModel.name() + "-" + fineModel.name();
        }
        else
        {
            return {};
        }
    }




    NO_DISCARD std::unique_ptr<IMessenger<IPhysicalModel>> create(std::string messengerName,
                                                                  IPhysicalModel const& coarseModel,
                                                                  IPhysicalModel const& fineModel,
                                                                  int const firstLevel) const
    {
        std::unique_ptr<IMessenger<IPhysicalModel>> result;

        // fold over the strategy pack; `||` short-circuits once a strategy has set result
        ((result = tryCreate<Strategies>(messengerName, coarseModel, fineModel, firstLevel))
         || ...);

        return result;
    }


private:
    // Type-directed creation: if constexpr picks the construction branch by Strategy's shape,
    // so a Strategy naming a disabled model is simply never instantiated for that build.
    template<typename Strategy>
    std::unique_ptr<IMessenger<IPhysicalModel>>
    tryCreate(std::string const& messengerName, IPhysicalModel const& coarseModel,
              IPhysicalModel const& fineModel, int firstLevel) const
    {
        if (messengerName != Strategy::stratName)
            return {};

        if constexpr (std::is_same_v<Strategy, MHDHybridMessengerStrategy<MHDModel, HybridModel>>)
        {
            auto& mhdCoarseModel   = dynamic_cast<MHDModel const&>(coarseModel);
            auto& hybridFineModel  = dynamic_cast<HybridModel const&>(fineModel);
            auto messengerStrategy = std::make_unique<Strategy>(
                mhdCoarseModel, hybridFineModel, firstLevel, refinementConfig_, mhdHybridConfig_);
            particleSource_ = messengerStrategy->levelGhostParticleSource();
            if (!mhdMessenger_)
                throw std::runtime_error("MHD-hybrid messenger made before the MHD one");
            messengerStrategy->setMHDMessenger(*mhdMessenger_);
            return std::make_unique<HybridMessenger<HybridModel>>(std::move(messengerStrategy));
        }
        else if constexpr (std::is_base_of_v<HybridMessengerStrategy<HybridModel>, Strategy>)
        {
            auto& hybridCoarseModel = dynamic_cast<HybridModel const&>(coarseModel);
            auto& resourcesManager  = hybridCoarseModel.resourcesManager;
            auto& boundaryManager   = hybridCoarseModel.boundaryManager;
            auto source             = particleSource_;
            if (source and source->levelNumber() != firstLevel)
                source = nullptr;
            auto messengerStrategy = std::make_unique<Strategy>(
                resourcesManager, boundaryManager, firstLevel, refinementConfig_, source);
            return std::make_unique<HybridMessenger<HybridModel>>(std::move(messengerStrategy));
        }
        else if constexpr (std::is_same_v<Strategy, MHDMessenger<MHDModel>>)
        {
            auto& mhdCoarseModel      = dynamic_cast<MHDModel const&>(coarseModel);
            auto& mhdResourcesManager = mhdCoarseModel.resourcesManager;
            auto& mhdBoundaryManager  = mhdCoarseModel.boundaryManager;
            auto messenger = std::make_unique<Strategy>(mhdResourcesManager, mhdBoundaryManager,
                                                        firstLevel, refinementConfig_);
            mhdMessenger_  = messenger.get();
            return messenger;
        }

        return {};
    }

    std::vector<MessengerDescriptor> descriptors_;
    RefinementConfig refinementConfig_;
    MHDHybridConfig mhdHybridConfig_;

    // the level ghost particle source of the MHD-hybrid messenger, given to the hybrid messenger
    // of the level it serves. Messengers are made level by level from the coarsest, so it is
    // set before it is read.
    mutable std::shared_ptr<LevelGhostParticleSource> particleSource_;

    // the messenger of the MHD levels, which fills the ghosts of the last MHD level after the
    // first hybrid level hands its state back to it, given to the MHD-hybrid messenger. The
    // integrator owns both.
    mutable MHDMessenger<MHDModel>* mhdMessenger_ = nullptr;
};

} // namespace PHARE::amr



#endif
