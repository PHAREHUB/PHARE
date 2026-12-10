#ifndef PHARE_AMR_MESSENGERS_MHD_MESSENGER_MAKER_IMPL_HPP
#define PHARE_AMR_MESSENGERS_MHD_MESSENGER_MAKER_IMPL_HPP

#include "amr/messengers/messenger_maker_impl.hpp"
#include "amr/messengers/mhd_messenger.hpp"

#include <memory>
#include <type_traits>

namespace PHARE::amr
{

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

} // namespace PHARE::amr

#endif // PHARE_AMR_MESSENGERS_MHD_MESSENGER_MAKER_IMPL_HPP
