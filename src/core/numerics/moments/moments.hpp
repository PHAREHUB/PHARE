#ifndef MOMENTS_HPP
#define MOMENTS_HPP


#include "core/numerics/interpolator/interpolator.hpp"

#include <algorithm>
#include <limits>
#include <ranges>


namespace PHARE
{
namespace core
{
    // the moments computed only when an output asks for them (HybridLazyMoments): the
    // moment-node fluxes, the bulk velocity and the momentum tensors. Debug builds set them to
    // NaN at each step, so code reading them between two outputs gets NaN, not the last
    // output's values
    template<typename Ions>
    void invalidateOutputMoments(Ions& ions)
    {
        auto const setNaN = [](auto& vecOrTensor) {
            for (auto& component : vecOrTensor)
                std::ranges::fill(component, std::numeric_limits<double>::quiet_NaN());
        };
        for (auto& pop : ions)
        {
            setNaN(pop.flux());
            setNaN(pop.momentumTensor());
        }
        setNaN(ions.chargeFlux());
        setNaN(ions.velocity());
        setNaN(ions.momentumTensor());
    }


    // zeroes the moments the time loop deposits: population densities and E-node fluxes (the
    // moment-node flux is deposited for outputs only, see HybridLazyMoments)
    template<typename Ions>
    void resetMoments(Ions& ions)
    {
        for (auto& pop : ions)
        {
            pop.particleDensity().zero();
            pop.fluxE().zero();
        }
        PHARE_DEBUG_DO(invalidateOutputMoments(ions);)
    }


    // those of `particles` that are in cells owned by `ownership`
    // (a LevelGhostOwnership, see level_ghost_ownership.hpp)
    auto owned(auto& particles, auto const& ownership)
    {
        return particles | std::views::filter([o = &ownership](auto const& particle) {
                   return o->owns(particle.iCell);
               });
    }

    // the time loop's deposit of those of `particles` owned by `ownership`
    void depositOwned(auto& interpolate, auto& particles, auto& density, auto& fluxE,
                      auto const& layout, auto const& ownership, double const coef = 1.)
    {
        interpolate.depositDensityAndFluxE(owned(particles, ownership), density, fluxE, layout,
                                           coef);
    }


    struct DomainDeposit
    {
    };

    template<typename Ownership>
    struct LevelGhostDeposit
    {
        Ownership const& ownership;
    };


    template<typename DepositTag>
    void depositParticles(auto& ions, auto& layout, auto interpolate, DepositTag const& tag)
    {
        for (auto& pop : ions)
        {
            auto& particleDensity = pop.particleDensity();
            auto& fluxE           = pop.fluxE();

            if constexpr (std::is_same_v<DepositTag, DomainDeposit>)
                interpolate.depositDensityAndFluxE(pop.domainParticles(), particleDensity, fluxE,
                                                   layout);
            else // LevelGhostDeposit
                depositOwned(interpolate, pop.levelGhostParticlesOld(), particleDensity, fluxE,
                             layout, tag.ownership);
        }
    }

} // namespace core
} // namespace PHARE



#endif // MOMENTS_HPP
