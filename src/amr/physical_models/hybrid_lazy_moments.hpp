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
 * @brief The ion moments that the time loop does not need, or does not need up to date, computed
 * when an output asks for them.
 *
 * - The momentum tensors: per population M_s, then their total.
 * - The density and flux of each population, and the total mass density and bulk velocity, of ions
 *   that were redrawn (IonRedraw) after the time loop deposited them. The solver reads the total
 *   charge density and charge flux only, which come from the finer level there: they are not
 *   touched.
 *
 * All go through the steps of the time loop's density and flux: each patch deposits its domain
 * particles and the level ghost particles it owns (core::LevelGhostOwnership), then the border sums
 * add up the deposits of the patches sharing a node, in place and in the same order on all of them
 * (field_border_sum.hpp). This is valid only when every level is at the same time: the level ghost
 * particles are then levelGhostParticlesOld, which the last fine substep set to the particles at
 * that time.
 *
 * Results are kept per level and time: a second request at the same time on the same level object
 * does nothing. Filling a level is collective over the MPI ranks (the sum over patch overlaps).
 */
template<typename ResourcesManager, typename Ions, typename GridLayout>
class HybridLazyMoments
{
    static constexpr auto dimension    = GridLayout::dimension;
    static constexpr auto interp_order = GridLayout::options.interp_order;

    using DensitySum = BorderSumRefiner<ResourcesManager, RefinerType::PatchFieldBorderSum>;
    using FluxSum    = BorderSumRefiner<ResourcesManager, RefinerType::PatchVecFieldBorderSum>;
    using TensorSum  = BorderSumRefiner<ResourcesManager, RefinerType::PatchTensorFieldBorderSum>;
    using Ownership  = core::LevelGhostOwnership<dimension>;

public:
    // keyed on the ions' own time stamp: callers may not know the state time (the diagnostics
    // compute before the writer records the dump time)
    void fillMomentumTensors(auto& hierarchy, std::shared_ptr<ResourcesManager> const& rmPtr,
                             Ions& ions, int const levelNumber)
    {
        fillOnce_(tensorsDone_, hierarchy, rmPtr, ions, levelNumber,
                  [&](auto const& level, auto const& ownership, double const time) {
                      auto& rm = *rmPtr;
                      depositPopulations_(rm, *level, ions, ownership,
                                          [&](auto&... args) { depositMomentumTensor_(args...); });
                      sumBorders_(tensorSums_, level, time);
                      for ([[maybe_unused]] auto& patch : rm.enumerate(*level, ions))
                          ions.computeFullMomentumTensor();
                  });
    }


    void fillDensitiesAndFluxes(auto& hierarchy, std::shared_ptr<ResourcesManager> const& rmPtr,
                                Ions& ions, int const levelNumber)
    {
        // no finer level to redraw its ions from: those the time loop deposited
        if (levelNumber == hierarchy.getFinestLevelNumber())
            return;

        fillOnce_(densitiesAndFluxesDone_, hierarchy, rmPtr, ions, levelNumber,
                  [&](auto const& level, auto const& ownership, double const time) {
                      auto& rm = *rmPtr;
                      depositPopulations_(rm, *level, ions, ownership,
                                          [&](auto&... args) { depositDensityAndFlux_(args...); });
                      sumBorders_(densitySums_, level, time);
                      sumBorders_(fluxSums_, level, time);
                      for ([[maybe_unused]] auto& patch : rm.enumerate(*level, ions))
                          ions.computeMomentsNotCoarsened();
                  });
    }


private:
    struct Done
    {
        std::weak_ptr<SAMRAI::hier::PatchLevel> level;
        double time = 0;
    };
    using DoneByLevel = std::map<int, Done>;

    // compute(level, ownership of its level ghost particles, time), unless `done` says that it was
    // called for this level at this time
    void fillOnce_(DoneByLevel& done, auto& hierarchy,
                   std::shared_ptr<ResourcesManager> const& rmPtr, Ions& ions,
                   int const levelNumber, auto&& compute)
    {
        auto const time  = synchronisedTime_(hierarchy, *rmPtr, ions);
        auto const level = hierarchy.getPatchLevel(levelNumber);
        if (contains_(done, levelNumber, level, time))
            return;

        declareSums_(rmPtr, ions);
        compute(level, ownershipOf_(hierarchy, levelNumber), time);

        done[levelNumber] = Done{level, time};
    }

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

    // computed already on this level object at this time
    static bool contains_(DoneByLevel const& doneByLevel, int const levelNumber, auto const& level,
                          double const time)
    {
        auto const done = doneByLevel.find(levelNumber);
        return done != doneByLevel.end() and isStill_(done->second.level, level)
               and sameInstant_(done->second.time, time);
    }

    // each patch deposits, per population, its domain particles and the level ghost particles it
    // owns
    void depositPopulations_(ResourcesManager& rm, auto& level, Ions& ions, auto const& ownership,
                             auto&& deposit)
    {
        for (auto& patch : rm.enumerate(level, ions))
        {
            auto const layout          = layoutFromPatch<GridLayout>(*patch);
            auto const* ghostOwnership = levelGhostOwnershipOf_(level, *patch, ownership);
            for (auto& pop : ions)
                deposit(pop, layout, ghostOwnership);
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

    void depositMomentumTensor_(auto& pop, GridLayout const& layout,
                                Ownership const* ghostOwnership)
    {
        pop.momentumTensor().zero();
        forEachDepositedRange_(pop, ghostOwnership, [&](auto&& particles) {
            interpolateMomentumTensor_(particles, pop.momentumTensor(), layout, pop.mass());
        });
    }

    void depositDensityAndFlux_(auto& pop, GridLayout const& layout,
                                Ownership const* ghostOwnership)
    {
        pop.particleDensity().zero();
        pop.flux().zero();
        forEachDepositedRange_(pop, ghostOwnership, [&](auto&& particles) {
            interpolateDensityAndFlux_(particles, pop.particleDensity(), pop.flux(), layout);
        });
    }

    // adds up the deposits of the patches sharing a node, for each population (collective)
    static void sumBorders_(auto const& sumOfPopulations, auto const& level, double const time)
    {
        for (auto const& sum : sumOfPopulations)
            sum.fillTransient(nullptr, level, time);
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
                "the ion moments of an output are computed only when all levels are at the same "
                "time: the ions are at times from "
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


    // the border sums of the population moments. Their schedules are built for one fill
    // and discarded: a kept schedule holds its level, which would keep a level replaced at a regrid
    // alive, with its particles, until the next output on that level number
    void declareSums_(std::shared_ptr<ResourcesManager> const& rm, Ions& ions)
    {
        if (tensorSums_.size() == ions.size())
            return;

        for (auto const& pop : ions)
        {
            auto const& density = pop.particleDensity().name();
            densitySums_.emplace_back(
                density, density, rm, nullptr,
                std::make_shared<FieldGhostInterpOverlapFillPattern<GridLayout>>());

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

    core::Interpolator<dimension, interp_order> interpolateDensityAndFlux_;
    core::MomentumTensorInterpolator<dimension, interp_order> interpolateMomentumTensor_;
    std::vector<DensitySum> densitySums_;
    std::vector<FluxSum> fluxSums_;
    std::vector<TensorSum> tensorSums_;
    std::map<int, LevelOwnership> ownership_;
    DoneByLevel densitiesAndFluxesDone_;
    DoneByLevel tensorsDone_;
};

} // namespace PHARE::amr

#endif
