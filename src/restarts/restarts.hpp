#ifndef RESTART_RESTARTS_HPP
#define RESTART_RESTARTS_HPP

#include "core/def.hpp"

#if !defined(PHARE_HAS_HIGHFIVE)
#error // PHARE_HAS_HIGHFIVE expected to be defined as bool
#endif

#include "restarts_manager.hpp"

#include "initializer/data_provider.hpp"

#include <memory>

namespace PHARE::restarts
{
struct NullOpRestartsManager : public IRestartsManager
{
    bool dump(double /*timeStamp*/, double /*timeStep*/) override
    {
        throw std::runtime_error("NOOP");
    }
};

template<typename Hierarchy, typename ResourceManager_t>
std::unique_ptr<IRestartsManager> make_h5_restarts_manager(Hierarchy& hier,
                                                           ResourceManager_t& resman,
                                                           initializer::PHAREDict const& dict);

struct RestartsManagerResolver
{
    template<typename Hierarchy, typename ResourceManager_t>
    NO_DISCARD static std::unique_ptr<IRestartsManager>
    make_unique(Hierarchy& hier, ResourceManager_t& resman, initializer::PHAREDict const& dict)
    {
#if PHARE_HAS_HIGHFIVE
        return make_h5_restarts_manager(hier, resman, dict);
#else
        return std::make_unique<NullOpRestartsManager>();
#endif
    }
};

} // namespace PHARE::restarts

#endif // RESTART_RESTARTS_HPP
