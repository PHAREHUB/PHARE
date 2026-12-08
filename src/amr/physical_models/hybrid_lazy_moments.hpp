#ifndef PHARE_AMR_PHYSICAL_MODELS_HYBRID_LAZY_MOMENTS_HPP
#define PHARE_AMR_PHYSICAL_MODELS_HYBRID_LAZY_MOMENTS_HPP

#include "core/models/quantities/hybrid_quantities.hpp"
#include "core/numerics/interpolator/interpolator.hpp"
#include "core/numerics/moments/moments.hpp"
#include "core/numerics/moments/level_ghost_ownership.hpp"
#include "core/utilities/logic.hpp"

#include "amr/resources_manager/amr_utils.hpp"
#include "mpi/mpi_utils.hpp"
#include "amr/messengers/refiner.hpp"
#include "amr/data/field/field_variable_fill_pattern.hpp"

#include <SAMRAI/hier/GlobalId.h>
#include <SAMRAI/hier/PatchHierarchy.h>

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <map>
#include <limits>
#include <memory>
#include <ranges>
#include <string>
#include <vector>
#include <stdexcept>

namespace PHARE::amr
{
/**
 * @brief Ion moments the time loop does not need, computed when an output asks for them.
 *
 * Per population: the flux on the moment nodes F_s and the momentum tensor M_s; then the totals:
 * the charge flux on the moment nodes, the bulk velocity and the momentum tensor. F_s and M_s go
 * through the steps the time loop uses for the density and the flux: each patch deposits its
 * domain particles and the level ghost particles it owns (core::LevelGhostOwnership), then the
 * border sums add up the deposits of the patches sharing a node, in place and in the same order on
 * all of them (field_border_sum.hpp). This is valid only when every level is at the same time: the
 * level ghost particles are then levelGhostParticlesOld, which the last fine substep set to the
 * particles at that time. The bulk velocity divides by the mass density the time loop deposited at
 * that time, from the same particles.
 *
 * Results are kept per level and time: a second request at the same time on the same level object
 * does nothing. Filling a level is collective over the MPI ranks (the sum over patch overlaps).
 */
template<typename ResourcesManager, typename Ions, typename GridLayout>
class HybridLazyMoments
{
    static constexpr auto dimension    = GridLayout::dimension;
    static constexpr auto interp_order = GridLayout::options.interp_order;

    using Field = Ions::field_type;

    using FluxSum   = BorderSumRefiner<ResourcesManager, RefinerType::PatchVecFieldBorderSum>;
    using TensorSum = BorderSumRefiner<ResourcesManager, RefinerType::PatchTensorFieldBorderSum>;
    using Ownership = core::LevelGhostOwnership<dimension>;

public:
    struct What
    {
        bool flux           = false;
        bool momentumTensor = false;

        NO_DISCARD bool nothing() const { return !flux and !momentumTensor; }

        // what this asks for that `done` does not hold yet
        NO_DISCARD What notYetIn(What const& done) const
        {
            return {flux and !done.flux, momentumTensor and !done.momentumTensor};
        }

        void add(What const& more)
        {
            flux           = flux or more.flux;
            momentumTensor = momentumTensor or more.momentumTensor;
        }
    };


    // keyed on the ions' own time stamp: callers may not know the state time (the diagnostics
    // compute before the writer records the dump time)
    void fill(auto& hierarchy, std::shared_ptr<ResourcesManager> const& rmPtr, Ions& ions,
              int const levelNumber, What const what)
    {
        auto& rm         = *rmPtr;
        auto const time  = synchronisedTime_(hierarchy, rm, ions);
        auto const level = hierarchy.getPatchLevel(levelNumber);
        auto& done       = doneOn_(levelNumber, level, time);

        auto const todo = what.notYetIn(done.what);
        if (todo.nothing())
            return;

        declareSums_(rmPtr, ions);
        depositPopulations_(rm, *level, ions, ownershipOf_(hierarchy, levelNumber), todo);
        sumBorders_(level, ions, time, todo);
        computeTotals_(rm, *level, ions, todo);

        done.what.add(todo);
    }


private:
    // true while `kept` still points to `level`: SAMRAI replaces the level object at a regrid
    static bool isStill_(std::weak_ptr<SAMRAI::hier::PatchLevel> const& kept, auto const& level)
    {
        return level != nullptr and kept.lock() == level;
    }

    // the time is a cache key: same value means same instant, so compare the bits rather than
    // the doubles (CodeQL cpp/equality-on-floats)
    static bool sameInstant_(double const a, double const b)
    {
        return std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b);
    }

    // what is already computed on level `levelNumber`: nothing, unless it is the same level
    // object at the same time
    auto& doneOn_(int const levelNumber, auto const& level, double const time)
    {
        auto& done = done_[levelNumber];
        if (not(isStill_(done.level, level) and sameInstant_(done.time, time)))
            done = Done{level, time, What{}};
        return done;
    }

    // each patch deposits, per population, its domain particles and the level ghost particles it
    // owns
    void depositPopulations_(ResourcesManager& rm, auto& level, Ions& ions, auto const& ownership,
                             What const todo)
    {
        for (auto& patch : rm.enumerate(level, ions, density_))
        {
            auto const layout          = layoutFromPatch<GridLayout>(*patch);
            auto const* ghostOwnership = levelGhostOwnershipOf_(level, *patch, ownership);
            for (auto& pop : ions)
            {
                if (todo.flux)
                    depositFlux_(pop, layout, ghostOwnership);
                if (todo.momentumTensor)
                    depositMomentumTensor_(pop, layout, ghostOwnership);
            }
        }
    }

    // none on the root level, which has no level ghost particles
    static Ownership const* levelGhostOwnershipOf_(auto const& level, auto const& patch,
                                                   auto const& ownership)
    {
        bool const hasLevelGhostParticles = level.getLevelNumber() > 0;
        return hasLevelGhostParticles ? &ownership.at(patch.getGlobalId()) : nullptr;
    }

    // `deposit` on the domain particles, then on the level ghost particles the patch owns
    static void forEachDepositedRange_(auto& pop, Ownership const* ghostOwnership, auto&& deposit)
    {
        deposit(pop.domainParticles());
        if (ghostOwnership)
            deposit(core::owned(pop.levelGhostParticlesOld(), *ghostOwnership));
    }

    // the density goes to a scratch field: the time loop owns the populations' densities
    void depositFlux_(auto& pop, GridLayout const& layout, Ownership const* ghostOwnership)
    {
        pop.flux().zero();
        density_.zero();
        forEachDepositedRange_(pop, ghostOwnership, [&](auto&& particles) {
            interpolate_(particles, density_, pop.flux(), layout);
        });
    }

    void depositMomentumTensor_(auto& pop, GridLayout const& layout,
                                Ownership const* ghostOwnership)
    {
        pop.momentumTensor().zero();
        forEachDepositedRange_(pop, ghostOwnership, [&](auto&& particles) {
            interpolateMomentumTensor_(particles, pop.momentumTensor(), layout, pop.mass());
        });
    }

    // adds up the deposits of the patches sharing a node (collective)
    void sumBorders_(auto const& level, Ions const& ions, double const time, What const todo)
    {
        for (std::size_t i = 0; i < ions.size(); ++i)
        {
            if (todo.flux)
                fluxSums_[i].fillTransient(nullptr, level, time);
            if (todo.momentumTensor)
                tensorSums_[i].fillTransient(nullptr, level, time);
        }
    }

    // the totals over the populations
    void computeTotals_(ResourcesManager& rm, auto& level, Ions& ions, What const todo)
    {
        for ([[maybe_unused]] auto& patch : rm.enumerate(level, ions))
        {
            if (todo.flux)
            {
                ions.computeChargeFluxOnMomentNodes();
                ions.computeBulkVelocity();
            }
            if (todo.momentumTensor)
                ions.computeFullMomentumTensor();
        }
    }

    // the time stamp of the ions, which must be the same on every level and every rank.
    // The time range is reduced over all ranks before any decision, so every rank returns the
    // same time, or throws: a rank throwing alone would leave the others waiting in the next
    // collective call
    double synchronisedTime_(auto& hierarchy, ResourcesManager& rm, Ions& ions) const
    {
        auto const times = overAllRanks_(localTimeRange_(hierarchy, rm, ions));
        if (not allAtSameTime_(times))
            throw std::runtime_error(
                "ion fluxes and momentum tensor are computed only when all levels are at the "
                "same time: the ions are at times from "
                + std::to_string(times.earliest) + " to " + std::to_string(times.latest));
        return times.latest;
    }

    struct TimeRange
    {
        double earliest = std::numeric_limits<double>::max();
        double latest   = std::numeric_limits<double>::lowest();

        NO_DISCARD bool empty() const { return earliest > latest; }

        void include(std::vector<double> const& times)
        {
            for (auto const time : times)
            {
                earliest = std::min(earliest, time);
                latest   = std::max(latest, time);
            }
        }
    };

    static TimeRange localTimeRange_(auto& hierarchy, ResourcesManager& rm, Ions& ions)
    {
        TimeRange times;
        for (int ilvl = 0; ilvl < hierarchy.getNumberOfLevels(); ++ilvl)
            for (auto& patch : *hierarchy.getPatchLevel(ilvl))
                if (holdsIons_(*patch, rm, ions))
                    times.include(rm.getTimes(ions.chargeDensity(), *patch));
        return times;
    }

    // only the hybrid levels hold the ions: the MHD levels of a mixed hierarchy are skipped
    static bool holdsIons_(SAMRAI::hier::Patch const& patch, ResourcesManager& rm, Ions& ions)
    {
        return core::all(rm.getIDs(ions.chargeDensity()),
                         [&](int const id) { return patch.checkAllocated(id); });
    }

    // collective. mpi has no max for doubles: the max is minus the min of the opposites
    static TimeRange overAllRanks_(TimeRange const& local)
    {
        return {mpi::min(local.earliest), -mpi::min(-local.latest)};
    }

    static bool allAtSameTime_(TimeRange const& times)
    {
        return times.empty()
               or times.latest - times.earliest <= 1e-10 * std::max(1., std::abs(times.latest));
    }


    // the border sums of the population flux and momentum tensor. Their schedules are built for one
    // fill and discarded: a kept schedule holds its level, which would keep a level replaced at a
    // regrid alive, with its particles, until the next output on that level number
    void declareSums_(std::shared_ptr<ResourcesManager> const& rm, Ions& ions)
    {
        if (fluxSums_.size() == ions.size())
            return;

        for (auto const& pop : ions)
        {
            auto const& flux = pop.flux().name();
            fluxSums_.emplace_back(
                flux, flux, rm, nullptr,
                std::make_shared<TensorFieldGhostInterpOverlapFillPattern<GridLayout, 1>>());

            auto const& tensor = pop.momentumTensor().name();
            tensorSums_.emplace_back(
                tensor, tensor, rm, nullptr,
                std::make_shared<TensorFieldGhostInterpOverlapFillPattern<GridLayout, 2>>());
        }
    }


    // which level ghost particles each patch of a refined level deposits
    // (core::LevelGhostOwnership), rebuilt when SAMRAI replaces the level; made of boxes only, it
    // does not hold the level
    auto const& ownershipOf_(auto& hierarchy, int const levelNumber)
    {
        auto const level = hierarchy.getPatchLevel(levelNumber);
        auto& entry      = ownership_[levelNumber];
        if (isStill_(entry.level, level))
            return entry.ownership;

        entry = LevelOwnership{level, {}};
        if (levelNumber > 0)
            entry.ownership = makeLevelGhostOwnershipOfLevel<GridLayout>(hierarchy, levelNumber);
        return entry.ownership;
    }


    struct LevelOwnership
    {
        std::weak_ptr<SAMRAI::hier::PatchLevel> level;
        std::map<SAMRAI::hier::GlobalId, Ownership> ownership;
    };

    struct Done
    {
        std::weak_ptr<SAMRAI::hier::PatchLevel> level;
        double time = 0;
        What what;
    };

    core::Interpolator<dimension, interp_order> interpolate_;
    core::MomentumTensorInterpolator<dimension, interp_order> interpolateMomentumTensor_;
    std::vector<FluxSum> fluxSums_;
    std::vector<TensorSum> tensorSums_;
    std::map<int, LevelOwnership> ownership_;
    std::map<int, Done> done_;

    // scratch field registered and allocated by the hybrid messenger, shared with the VTK
    // writer: valid only inside fill. This relies on DiagnosticsManager::dump running every
    // compute before any write.
    Field density_{"PHARE_sumField", core::HybridQuantity::Scalar::rho};
};

} // namespace PHARE::amr

#endif
