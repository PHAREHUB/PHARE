#ifndef PHARE_MESSENGER_MANAGER_HPP
#define PHARE_MESSENGER_MANAGER_HPP



#include "amr/messengers/messenger.hpp"
#include "amr/messengers/messenger_maker.hpp"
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
                     RefinementConfig const& refinementConfig = {})
        : descriptors_{messengerDescriptors}
        , refinementConfig_{refinementConfig}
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
    template<typename Strategy>
    std::unique_ptr<IMessenger<IPhysicalModel>>
    tryCreate(std::string const& messengerName, IPhysicalModel const& coarseModel,
              IPhysicalModel const& fineModel, int firstLevel) const
    {
        return try_make_messenger<Strategy, IPhysicalModel>(messengerName, coarseModel, fineModel,
                                                            firstLevel, refinementConfig_);
    }

    std::vector<MessengerDescriptor> descriptors_;
    RefinementConfig refinementConfig_;
};

} // namespace PHARE::amr



#endif
