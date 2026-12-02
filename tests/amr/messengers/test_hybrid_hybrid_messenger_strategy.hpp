#ifndef PHARE_TEST_AMR_TEST_HYBRID_HYBRID_MESSENGER_STRATEGY_HPP
#define PHARE_TEST_AMR_TEST_HYBRID_HYBRID_MESSENGER_STRATEGY_HPP

#include "amr/messengers/hybrid_hybrid_messenger_strategy.hpp"

#include <string>
#include <type_traits>
#include <vector>

namespace PHARE::amr::test
{

// Read the protected storage of the messengers' communicators. A pointer to a protected member,
// formed in a class derived from its owner, can be applied to any object of the owner's type.
template<typename Pool>
struct PoolAccess : Pool
{
    static auto const& refiners(Pool const& pool) { return pool.*(&PoolAccess::refiners_); }
    static auto const& synchronizers(Pool const& pool)
    {
        return pool.*(&PoolAccess::synchronizers_);
    }
};

template<typename Communicating>
struct CommunicatorAccess : Communicating
{
    static auto const& schedules(Communicating const& c)
    {
        return c.*(&CommunicatorAccess::schedules_);
    }
};

template<typename BorderSum>
struct BorderSumAccess : BorderSum
{
    static auto const& levels(BorderSum const& b) { return b.*(&BorderSumAccess::levels_); }
};

template<typename T>
bool constexpr is_border_sum_v = false;

template<typename ResourcesManager, RefinerType Type>
bool constexpr is_border_sum_v<BorderSumRefiner<ResourcesManager, Type>> = true;

// whether any refiner of the pool holds levelNumber
template<typename ResourcesManager, RefinerType Type>
bool holdsLevel(RefinerPool<ResourcesManager, Type> const& pool, int const levelNumber)
{
    using Pool = RefinerPool<ResourcesManager, Type>;
    for (auto const& [_, refiner] : PoolAccess<Pool>::refiners(pool))
    {
        using Refiner_t = std::decay_t<decltype(refiner)>;
        if constexpr (is_border_sum_v<Refiner_t>)
        {
            if (BorderSumAccess<Refiner_t>::levels(refiner).contains(levelNumber))
                return true;
        }
        else if (CommunicatorAccess<Refiner_t>::schedules(refiner).contains(levelNumber))
            return true;
    }
    return false;
}

// whether any synchronizer of the pool holds levelNumber
template<typename ResourcesManager>
bool holdsLevel(SynchronizerPool<ResourcesManager> const& pool, int const levelNumber)
{
    using Pool = SynchronizerPool<ResourcesManager>;
    for (auto const& [_, synchronizer] : PoolAccess<Pool>::synchronizers(pool))
        if (CommunicatorAccess<Synchronizer<ResourcesManager>>::schedules(synchronizer)
                .contains(levelNumber))
            return true;
    return false;
}


// exposes what HybridHybridMessengerStrategy keeps per level number
template<typename HybridModel, typename RefinementParams>
class TestHybridHybridMessengerStrategy
    : public HybridHybridMessengerStrategy<HybridModel, RefinementParams>
{
    using Super = HybridHybridMessengerStrategy<HybridModel, RefinementParams>;

public:
    using Super::Super;

    // the names of the caches holding something for levelNumber
    std::vector<std::string> cachesHolding(int const levelNumber) const
    {
        std::vector<std::string> names;
        auto const check = [&](std::string const& name, bool const holds) {
            if (holds)
                names.push_back(name);
        };
        auto const inMap   = [&](auto const& map) { return map.contains(levelNumber); };
        auto const inPools = [&](auto const& pools) {
            for (auto const& pool : pools)
                if (holdsLevel(pool, levelNumber))
                    return true;
            return false;
        };

        check("sameLevelBuiltOn_", inMap(this->sameLevelBuiltOn_));
        check("interLevelBuiltOn_", inMap(this->interLevelBuiltOn_));
        check("magPatchGhostsRefineSchedules", inMap(this->magPatchGhostsRefineSchedules));
        check("elecPatchGhostsRefineSchedules", inMap(this->elecPatchGhostsRefineSchedules));
        check("patchGhostRefluxedSchedules", inMap(this->patchGhostRefluxedSchedules));
        check("refluxSchedules", inMap(this->refluxSchedules));
        check("levelGhostOwnership_", inMap(this->levelGhostOwnership_));

        check("elecGhostsRefiners_", holdsLevel(this->elecGhostsRefiners_, levelNumber));
        check("magGhostsRefiners_", holdsLevel(this->magGhostsRefiners_, levelNumber));
        check("magMaxRootRefiners_", holdsLevel(this->magMaxRootRefiners_, levelNumber));
        check("chargeDensityPatchGhostsRefiners_",
              holdsLevel(this->chargeDensityPatchGhostsRefiners_, levelNumber));
        check("domainGhostPartRefiners_", holdsLevel(this->domainGhostPartRefiners_, levelNumber));
        check("lvlGhostPartNewRefiners_", holdsLevel(this->lvlGhostPartNewRefiners_, levelNumber));
        check("popFluxBorderSumRefiners_", inPools(this->popFluxBorderSumRefiners_));
        check("popDensityBorderSumRefiners_", inPools(this->popDensityBorderSumRefiners_));

        check("electroSynchronizers_", holdsLevel(this->electroSynchronizers_, levelNumber));
        check("chargeDensitySynchronizers_",
              holdsLevel(this->chargeDensitySynchronizers_, levelNumber));
        check("ionChargeFluxSynchronizers_",
              holdsLevel(this->ionChargeFluxSynchronizers_, levelNumber));

        return names;
    }
};

} // namespace PHARE::amr::test

#endif /* PHARE_TEST_AMR_TEST_HYBRID_HYBRID_MESSENGER_STRATEGY_HPP */
