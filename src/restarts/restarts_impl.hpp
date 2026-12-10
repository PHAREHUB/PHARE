#ifndef RESTART_RESTARTS_IMPL_HPP
#define RESTART_RESTARTS_IMPL_HPP

#include "restarts/restarts.hpp"

#if PHARE_HAS_HIGHFIVE

#include "restarts/detail/h5writer.hpp"

namespace PHARE::restarts
{

template<typename Hierarchy, typename ResourceManager_t>
std::unique_ptr<IRestartsManager> make_h5_restarts_manager(Hierarchy& hier,
                                                           ResourceManager_t& resman,
                                                           initializer::PHAREDict const& dict)
{
    using Writer_t = h5::Writer<Hierarchy, ResourceManager_t>;
    return RestartsManager<Writer_t>::make_unique(hier, resman, dict);
}

} // namespace PHARE::restarts

#endif // PHARE_HAS_HIGHFIVE

#endif // RESTART_RESTARTS_IMPL_HPP
