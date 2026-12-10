#ifndef PHARE_AMR_MESSENGERS_MESSENGER_MAKER_IMPL_HPP
#define PHARE_AMR_MESSENGERS_MESSENGER_MAKER_IMPL_HPP

#include "amr/messengers/messenger_maker.hpp"

#include <memory>
#include <string>
#include <type_traits>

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

    return make_messenger(std::type_identity<Strategy>{}, coarseModel, fineModel, firstLevel,
                          refinementConfig);
}

} // namespace PHARE::amr

#endif // PHARE_AMR_MESSENGERS_MESSENGER_MAKER_IMPL_HPP
