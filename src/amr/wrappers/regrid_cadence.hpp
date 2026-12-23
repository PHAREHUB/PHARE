#ifndef PHARE_AMR_REGRID_CADENCE_HPP
#define PHARE_AMR_REGRID_CADENCE_HPP

// Wraps SAMRAI's GriddingAlgorithm to decide, at each regrid offer of the
// TimeRefinementIntegrator, whether to regrid and from which level, or to skip (issue #1439).
// SAMRAI offers each level a regrid every 2 of its own steps; a skipped offer leaves the
// hierarchy as after a normal step. Level ilvl+1 is rebuilt (regrid rooted at ilvl) when:
//   - edge: a tag of level ilvl lies outside level ilvl+1,
//   - ratchet: a tag of level ilvl+1 is too close to level ilvl+1's own edge for
//     level ilvl+2 to cover it, so level ilvl+1 must grow first,
//   - level ilvl has no tag left (level ilvl+1 is removed), or the finest level has tags
//     (a new level is created),
//   - cost: the time spent on level ilvl+1's cells beyond what a fresh regrid would give,
//     summed since its last rebuild, exceeds the time one regrid rooted at ilvl takes.
// The tags are those SAMRAI will refine: PHARE's tagger, isolated tags removed (denoise).

#include "phare_mpi.hpp" // IWYU pragma: keep

#include "core/def.hpp"

#include "amr/tagging/tag_cells.hpp"
#include "amr/utilities/scoped_cell_variable.hpp"

#include <SAMRAI/algs/TimeRefinementLevelStrategy.h>
#include <SAMRAI/hier/BoxContainer.h>
#include <SAMRAI/hier/PatchHierarchy.h>
#include <SAMRAI/hier/PatchLevel.h>
#include <SAMRAI/mesh/GriddingAlgorithm.h>
#include <SAMRAI/mesh/GriddingAlgorithmStrategy.h>
#include <SAMRAI/mesh/StandardTagAndInitStrategy.h>
#include <SAMRAI/pdat/CellData.h>
#include <SAMRAI/tbox/SAMRAI_MPI.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <memory>
#include <optional>
#include <vector>

namespace PHARE::amr
{
// SAMRAI's TimeRefinementIntegrator never builds levels itself: it calls a
// mesh::GriddingAlgorithmStrategy, and SAMRAI's own GriddingAlgorithm takes every regrid offer.
// This class implements that interface around a GriddingAlgorithm (a decorator):
//   - makeCoarsestLevel, getTagAndInitializeStrategy, getPatchHierarchy: forwarded,
//   - makeFinerLevel: forwarded, and its duration is the first guess of a regrid's cost,
//   - regridAllFinerLevels: probes the tags, applies the rules above, then forwards from the
//     first level that needs a rebuild, or returns and leaves the hierarchy as it is.
// Used with tagging and regrid="auto" (wrappers/integrator.hpp). Developer guide:
// dev/tagging_regridding, "Why PHARE wraps SAMRAI's gridding algorithm".
class RegridCadenceGridding : public SAMRAI::mesh::GriddingAlgorithmStrategy
{
    using Clock = std::chrono::steady_clock;

    struct LevelProbe
    {
        long taggedCells         = 0; // tagged cells of level ilvl that can be refined
        long taggedOutsideFiner  = 0; // those outside level ilvl+1
        long cellsInTagBuffer    = 0; // within tag_buffer of a tag: what a fresh regrid covers
        long taggedNearLevelEdge = 0; // too close to level ilvl's edge to be refined
        long finerSize           = 0; // level ilvl+1's size in level-ilvl cells
        long finerCellsPerCell   = 1; // r^dim
    };

    // the LevelProbe fields each rank counts on its patches, then summed over the ranks
    static constexpr std::array summedOverRanks{
        &LevelProbe::taggedCells, &LevelProbe::taggedOutsideFiner, &LevelProbe::cellsInTagBuffer,
        &LevelProbe::taggedNearLevelEdge};

    // what a probe of level ilvl compares its tags with, in level ilvl's index space
    struct LevelRegions
    {
        bool hasFiner   = false;
        bool hasCoarser = false;            // level ilvl's edge then has a nesting margin
        SAMRAI::hier::BoxContainer finer{}; // level ilvl+1, coarsened, with its periodic images
        SAMRAI::hier::BoxContainer levelBoxes{}; // level ilvl
        SAMRAI::hier::BoxContainer domain{}; // a level edge on the domain boundary does not count
        SAMRAI::hier::IntVector nestingBuffer;
    };

    struct FinerLevelSize
    {
        long inCoarserCells     = 0; // level ilvl+1's size in level-ilvl cells
        long cellsPerCoarseCell = 1; // r^dim
    };

    // where a cell of level ilvl stands for the probe
    enum class Where : char { insideFiner, outsideFiner, nearLevelEdge };

    // a regrid also costs outside SAMRAI's call (the new level's first substeps, its
    // schedules): 17-30 % on Harris runs
    static constexpr double costOutsideRegridCall = 1.25;
    // weights of a new sample in the smoothed regrid cost and time per cell
    static constexpr double regridCostSmoothing = 0.2;
    static constexpr double cellTimeSmoothing   = 0.1;

public:
    RegridCadenceGridding(std::shared_ptr<SAMRAI::mesh::GriddingAlgorithm> gridding,
                          std::shared_ptr<SAMRAI::hier::PatchHierarchy> hierarchy,
                          SAMRAI::mesh::StandardTagAndInitStrategy* tagger,
                          SAMRAI::algs::TimeRefinementLevelStrategy* levelStrategy, int tagBuffer)
        : gridding_{gridding}
        , hierarchy_{hierarchy}
        , tagger_{tagger}
        , levelStrategy_{levelStrategy}
        , tagBuffer_{tagBuffer}
        , freshRatio_(hierarchy->getMaxNumberOfLevels())
        , finerRebuiltSinceProbe_(hierarchy->getMaxNumberOfLevels(), 1)
        , secondsLostToExcessCells_(hierarchy->getMaxNumberOfLevels(), 0.)
        , lastProbe_(hierarchy->getMaxNumberOfLevels())
        , regridCost_(hierarchy->getMaxNumberOfLevels(), 0.)
        , tags_{"RegridCadenceTags", hierarchy->getDim(), 0}
    {
    }

    void makeCoarsestLevel(double const level_time) override
    {
        gridding_->makeCoarsestLevel(level_time);
    }

    void makeFinerLevel(int const tag_buffer, bool const initial_cycle, int const cycle,
                        double const level_time, double const regrid_start_time) override
    {
        auto const t0           = Clock::now();
        auto const finestBefore = hierarchy_->getFinestLevelNumber();
        gridding_->makeFinerLevel(tag_buffer, initial_cycle, cycle, level_time, regrid_start_time);
        bool const levelAdded = hierarchy_->getFinestLevelNumber() > finestBefore;
        // first guess of a regrid's cost at that level, until one is measured: building the
        // level from scratch also loads particles, so it errs on the safe side (fewer regrids)
        if (levelAdded and not regridCostKnown_(finestBefore))
            regridCost_[finestBefore] = secondsBetween_(t0, Clock::now());
    }

    void regridAllFinerLevels(int const level_number, std::vector<int> const& tag_buffer,
                              int const cycle, double const level_time,
                              std::vector<double> const& regrid_start_time,
                              bool const level_is_coarsest_to_sync) override
    {
        auto const t0 = Clock::now();
        measureCosts_(level_number, level_time, t0);
        auto const probes    = probeLevels_(level_number, level_time);
        double const probe_s = secondsBetween_(t0, Clock::now());

        updateFreshRatios_(probes, level_number);
        accumulateLostTime_(probes, level_number, level_time);

        double regrid_s = 0;
        if (auto const root = firstLevelToRebuild_(probes, level_number))
        {
            auto const t1 = Clock::now();
            gridding_->regridAllFinerLevels(*root, tag_buffer, cycle, level_time, regrid_start_time,
                                            level_is_coarsest_to_sync);
            regrid_s = secondsBetween_(t1, Clock::now());
            rememberRegridCost_(*root, regrid_s);
            restartAccountingFrom_(*root, level_time);
            measureFreshRatioOfKeptRoot_(*root, probes);
        }
        secondsInProbesAndRegrids_ += probe_s + regrid_s;
    }

    NO_DISCARD std::shared_ptr<SAMRAI::mesh::TagAndInitializeStrategy>
    getTagAndInitializeStrategy() const override
    {
        return gridding_->getTagAndInitializeStrategy();
    }

    NO_DISCARD std::shared_ptr<SAMRAI::hier::PatchHierarchy> getPatchHierarchy() const override
    {
        return gridding_->getPatchHierarchy();
    }

private:
    static int rank_() { return SAMRAI::tbox::SAMRAI_MPI::getSAMRAIWorld().getRank(); }

    NO_DISCARD bool hasFinerLevel_(int const ilvl) const
    {
        return ilvl < hierarchy_->getFinestLevelNumber();
    }

    // the levels probed at an offer: those that have, or may get, a finer level
    NO_DISCARD int lastProbed_() const
    {
        return std::min(hierarchy_->getFinestLevelNumber(), hierarchy_->getMaxNumberOfLevels() - 2);
    }

    std::vector<LevelProbe> probeLevels_(int const level_number, double const time)
    {
        std::vector<LevelProbe> probes(hierarchy_->getMaxNumberOfLevels());
        for (int ilvl = level_number; ilvl <= lastProbed_(); ++ilvl)
            probes[ilvl] = probe_(ilvl, time);
        return probes;
    }

    // level ilvl+1's size relative to the cells its tags need, right after its rebuild: the size
    // a fresh regrid gives
    // without tags there is no ratio: it is measured at a later probe
    void setFreshRatio_(int const ilvl, long const finerSize, long const cellsInTagBuffer)
    {
        if (cellsInTagBuffer == 0)
            return;
        freshRatio_[ilvl]             = static_cast<double>(finerSize) / cellsInTagBuffer;
        finerRebuiltSinceProbe_[ilvl] = 0;
    }

    void updateFreshRatios_(std::vector<LevelProbe> const& probes, int const level_number)
    {
        for (int ilvl = level_number; hasFinerLevel_(ilvl); ++ilvl)
            if (finerRebuiltSinceProbe_[ilvl])
                setFreshRatio_(ilvl, probes[ilvl].finerSize, probes[ilvl].cellsInTagBuffer);
    }

    // time lost to level ilvl+1's cells beyond what a fresh regrid would give, since its last
    // rebuild: signed so that probe noise cancels, floored at 0 so that credit can't pile up
    void accumulateLostTime_(std::vector<LevelProbe> const& probes, int const level_number,
                             double const time)
    {
        for (int ilvl = level_number; hasFinerLevel_(ilvl); ++ilvl)
        {
            auto const& probe = probes[ilvl];
            if (freshRatio_[ilvl] and lastProbe_[ilvl])
            {
                double const excessCells
                    = (probe.finerSize - *freshRatio_[ilvl] * probe.cellsInTagBuffer)
                      * probe.finerCellsPerCell;
                double const weight = substeps_(ilvl + 1) * (time - *lastProbe_[ilvl]);
                secondsLostToExcessCells_[ilvl]
                    = std::max(0., secondsLostToExcessCells_[ilvl]
                                       + excessCells * weight * secondsPerCellTime_);
            }
            lastProbe_[ilvl] = time;
        }
    }

    // the coarsest level ilvl whose finer level must be rebuilt: the regrid is rooted there
    NO_DISCARD std::optional<int> firstLevelToRebuild_(std::vector<LevelProbe> const& probes,
                                                       int const level_number) const
    {
        for (int ilvl = level_number; ilvl <= lastProbed_(); ++ilvl)
            if (needsRebuild_(ilvl, probes))
                return ilvl;
        return std::nullopt;
    }

    NO_DISCARD bool needsRebuild_(int const ilvl, std::vector<LevelProbe> const& probes) const
    {
        auto const& probe = probes[ilvl];
        if (ilvl == hierarchy_->getFinestLevelNumber())
            return probe.taggedCells > 0;               // new level
        return probe.taggedOutsideFiner > 0             // edge
               or finerTagsNearTheirEdge_(ilvl, probes) // ratchet
               or probe.taggedCells == 0                // level ilvl+1 removed
               or lostMoreThanARegrid_(ilvl);           // cost
    }

    // tags of level ilvl+1 too close to its own edge for level ilvl+2 to cover them: level ilvl+1
    // must grow first
    NO_DISCARD bool finerTagsNearTheirEdge_(int const ilvl,
                                            std::vector<LevelProbe> const& probes) const
    {
        return ilvl + 1 <= lastProbed_() and probes[ilvl + 1].taggedNearLevelEdge > 0;
    }

    NO_DISCARD bool lostMoreThanARegrid_(int const ilvl) const
    {
        return regridCostKnown_(ilvl) and secondsLostToExcessCells_[ilvl] >= regridCost_[ilvl];
    }

    // 0 until the level is first built: the cost is broadcast as a plain double
    NO_DISCARD bool regridCostKnown_(int const ilvl) const { return regridCost_[ilvl] > 0; }

    // rank 0's value is broadcast at the next offer
    void rememberRegridCost_(int const root, double const regrid_s)
    {
        if (rank_() == 0)
            regridCost_[root] = smoothed_(regridCost_[root], costOutsideRegridCall * regrid_s,
                                          regridCostSmoothing);
    }

    // levels root+1 and finer were rebuilt: their lost time restarts at 0 from now, and their
    // fresh ratio is measured at their next probe
    void restartAccountingFrom_(int const root, double const time)
    {
        for (int ilvl = root; ilvl < hierarchy_->getMaxNumberOfLevels(); ++ilvl)
        {
            finerRebuiltSinceProbe_[ilvl]   = 1;
            secondsLostToExcessCells_[ilvl] = 0;
            lastProbe_[ilvl]                = time;
        }
    }

    // level root is kept, and its tags just probed are those the rebuild used: its ratio is known
    // now; finer rebuilt levels get theirs at their next offer
    void measureFreshRatioOfKeptRoot_(int const root, std::vector<LevelProbe> const& probes)
    {
        if (hasFinerLevel_(root))
            setFreshRatio_(root, finerLevelSize_(root).inCoarserCells,
                           probes[root].cellsInTagBuffer);
    }

    // r^dim
    static long cellsPerCoarserCell_(SAMRAI::hier::PatchLevel const& level)
    {
        auto const ratio = level.getRatioToCoarserLevel();
        long cells       = 1;
        for (int d = 0; d < level.getDim().getValue(); ++d)
            cells *= ratio[d];
        return cells;
    }

    // substeps of level ilvl per level-0 step, from the integrator's getMaxFinerLevelDt. Exact in
    // constant time stepping; in adaptive time stepping SAMRAI applies that ratio only when it
    // creates a level, then each level takes its own stable dt, so this is an estimate
    NO_DISCARD double substeps_(int const ilvl) const
    {
        double s = 1;
        for (int i = 1; i <= ilvl; ++i)
            s /= levelStrategy_->getMaxFinerLevelDt(i, 1., hierarchy_->getRatioToCoarserLevel(i));
        return s;
    }

    static double secondsBetween_(Clock::time_point const a, Clock::time_point const b)
    {
        return std::chrono::duration<double>(b - a).count();
    }

    // exponential smoothing; the first sample is taken as is
    static double smoothed_(double const old, double const sample, double const sampleWeight)
    {
        return old > 0 ? (1 - sampleWeight) * old + sampleWeight * sample : sample;
    }

    // cells of all levels, a level-ilvl cell weighing substeps_(ilvl)
    NO_DISCARD double weightedCells_() const
    {
        double cells = 0;
        for (int ilvl = 0; ilvl <= hierarchy_->getFinestLevelNumber(); ++ilvl)
            cells += hierarchy_->getPatchLevel(ilvl)->getGlobalNumberOfCells() * substeps_(ilvl);
        return cells;
    }

    // At each level-0 offer, rank 0 measures the wall time per weighted cell and per unit of
    // simulated time since the previous one (regrids and probes excluded), then broadcasts it
    // with its regrid costs, so that every rank takes the same decisions
    void measureCosts_(int const level_number, double const time, Clock::time_point const now)
    {
        if (level_number == 0)
        {
            auto const cells = weightedCells_(); // on every rank: the global count is collective
            if (rank_() == 0 and simulatedTimeSinceL0Offer_(time) > 0)
                secondsPerCellTime_
                    = smoothed_(secondsPerCellTime_, secondsPerCellTimeSince_(cells, time, now),
                                cellTimeSmoothing);
            rememberL0Offer_(time, now);
        }
        shareRankZeroCosts_();
    }

    // probes and regrids excluded
    NO_DISCARD double secondsPerCellTimeSince_(double const cells, double const time,
                                               Clock::time_point const now) const
    {
        double const wall = secondsBetween_(lastL0Wall_, now) - secondsInProbesAndRegrids_;
        return wall / (cells * simulatedTimeSinceL0Offer_(time));
    }

    void rememberL0Offer_(double const time, Clock::time_point const now)
    {
        lastL0Wall_                = now;
        lastL0Time_                = time;
        secondsInProbesAndRegrids_ = 0;
    }

    // 0 at the first level-0 offer
    NO_DISCARD double simulatedTimeSinceL0Offer_(double const time) const
    {
        return lastL0Time_ ? time - *lastL0Time_ : 0;
    }

    void shareRankZeroCosts_()
    {
        std::vector<double> buf{secondsPerCellTime_};
        buf.insert(buf.end(), regridCost_.begin(), regridCost_.end());
        SAMRAI::tbox::SAMRAI_MPI::getSAMRAIWorld().Bcast(buf.data(), static_cast<int>(buf.size()),
                                                         MPI_DOUBLE, 0);
        secondsPerCellTime_ = buf[0];
        std::copy(buf.begin() + 1, buf.end(), regridCost_.begin());
    }

    // Tags level ilvl with PHARE's tagger into a scratch variable, then counts, over all ranks, the
    // fields of LevelProbe
    LevelProbe probe_(int const ilvl, double const time)
    {
        auto const level   = hierarchy_->getPatchLevel(ilvl);
        auto const regions = regionsSeenFrom_(ilvl);
        auto const finer   = finerLevelSize_(ilvl);
        LevelProbe probe{.finerSize         = finer.inCoarserCells,
                         .finerCellsPerCell = finer.cellsPerCoarseCell};

        tagWithPhareTagger_(*level, ilvl, time);
        for (auto& patch : *level)
            countTags_(*patch, regions, probe);
        level->deallocatePatchData(tags_.index());

        sumOverRanks_(probe);
        return probe;
    }

    NO_DISCARD LevelRegions regionsSeenFrom_(int const ilvl) const
    {
        using namespace SAMRAI;
        auto const level      = hierarchy_->getPatchLevel(ilvl);
        bool const hasCoarser = ilvl > 0;
        LevelRegions regions{
            .hasFiner      = hasFinerLevel_(ilvl),
            .hasCoarser    = hasCoarser,
            .levelBoxes    = editableCopy_(level->getBoxes()),
            .domain        = editableCopy_(level->getPhysicalDomain(hier::BlockId(0))),
            .nestingBuffer = hier::IntVector{
                hierarchy_->getDim(), hasCoarser ? hierarchy_->getProperNestingBuffer(ilvl) : 0}};
        if (regions.hasFiner)
        {
            auto const finer = hierarchy_->getPatchLevel(ilvl + 1);
            regions.finer    = editableCopy_(finer->getBoxes());
            regions.finer.coarsen(finer->getRatioToCoarserLevel());
            addPeriodicImages_(regions.finer, *level);
        }
        return regions;
    }

    // the level's own containers are ordered, and SAMRAI refuses to edit an ordered one
    template<typename Boxes>
    static SAMRAI::hier::BoxContainer editableCopy_(Boxes const& boxes)
    {
        SAMRAI::hier::BoxContainer copy;
        for (auto const& box : boxes)
            copy.pushBack(box);
        return copy;
    }

    // on every rank: the global cell count is collective
    NO_DISCARD FinerLevelSize finerLevelSize_(int const ilvl) const
    {
        FinerLevelSize size;
        if (hasFinerLevel_(ilvl))
        {
            auto const finer        = hierarchy_->getPatchLevel(ilvl + 1);
            size.cellsPerCoarseCell = cellsPerCoarserCell_(*finer);
            size.inCoarserCells
                = static_cast<long>(finer->getGlobalNumberOfCells()) / size.cellsPerCoarseCell;
        }
        return size;
    }

    void tagWithPhareTagger_(SAMRAI::hier::PatchLevel& level, int const ilvl, double const time)
    {
        level.allocatePatchData(tags_.index(), time);
        for (auto& patch : level)
            tags_.data(*patch)->fill(0);
        tagger_->applyGradientDetector(hierarchy_, ilvl, time, tags_.index(), false, false);
    }

    void countTags_(SAMRAI::hier::Patch const& patch, LevelRegions const& regions,
                    LevelProbe& probe) const
    {
        auto const& box       = patch.getBox();
        auto const* tagValues = tags_.data(patch)->getPointer();
        auto const where      = whereIsEachCell_(box, regions);
        std::vector<char> inTagBuffer(box.size(), 0);
        for (auto const& cell : box)
        {
            auto const offset = box.offset(cell);
            if (not isTagged(tagValues[offset]))
                continue;
            if (where[offset] == Where::nearLevelEdge)
            {
                ++probe.taggedNearLevelEdge;
                continue;
            }
            ++probe.taggedCells;
            if (where[offset] == Where::outsideFiner)
                ++probe.taggedOutsideFiner;
            markTagBuffer_(cell, box, inTagBuffer);
        }
        probe.cellsInTagBuffer += std::count(inTagBuffer.begin(), inTagBuffer.end(), 1);
    }

    NO_DISCARD std::vector<Where> whereIsEachCell_(SAMRAI::hier::Box const& box,
                                                   LevelRegions const& regions) const
    {
        std::vector<Where> where(box.size(), Where::insideFiner);
        if (regions.hasFiner)
            markCells_(outsideFiner_(box, regions), box, where, Where::outsideFiner);
        // marked last: a cell near level ilvl's edge is unrefinable, inside level ilvl+1 or not
        if (regions.hasCoarser)
            markCells_(nearLevelEdge_(box, regions), box, where, Where::nearLevelEdge);
        return where;
    }

    static SAMRAI::hier::BoxContainer outsideFiner_(SAMRAI::hier::Box const& box,
                                                    LevelRegions const& regions)
    {
        SAMRAI::hier::BoxContainer outside{box};
        outside.removeIntersections(regions.finer);
        return outside;
    }

    // cells of box within the nesting buffer of level ilvl's edge (not the domain's): SAMRAI does
    // not refine them
    static SAMRAI::hier::BoxContainer nearLevelEdge_(SAMRAI::hier::Box const& box,
                                                     LevelRegions const& regions)
    {
        // the cells just beyond the level's edge, then grown back into the level by the buffer
        SAMRAI::hier::BoxContainer near{SAMRAI::hier::Box::grow(box, regions.nestingBuffer)};
        near.intersectBoxes(regions.domain);
        near.removeIntersections(regions.levelBoxes);
        near.grow(regions.nestingBuffer);
        return near;
    }

    static void markCells_(SAMRAI::hier::BoxContainer const& region, SAMRAI::hier::Box const& box,
                           std::vector<Where>& where, Where const place)
    {
        for (auto const& part : region)
            for (auto const& cell : part* box)
                where[box.offset(cell)] = place;
    }

    // the cells within tag_buffer of a tagged cell: what a fresh regrid would cover
    void markTagBuffer_(SAMRAI::hier::Index const& cell, SAMRAI::hier::Box const& box,
                        std::vector<char>& inTagBuffer) const
    {
        for (auto const& c : cellsAround(cell, box.getBlockId(), tagBuffer_) * box)
            inTagBuffer[box.offset(c)] = 1;
    }

    static void sumOverRanks_(LevelProbe& probe)
    {
        std::array<double, summedOverRanks.size()> sums{};
        for (std::size_t i = 0; i < sums.size(); ++i)
            sums[i] = static_cast<double>(probe.*summedOverRanks[i]);
        SAMRAI::tbox::SAMRAI_MPI::getSAMRAIWorld().AllReduce(
            sums.data(), static_cast<int>(sums.size()), MPI_SUM);
        for (std::size_t i = 0; i < sums.size(); ++i)
            probe.*summedOverRanks[i] = static_cast<long>(sums[i]);
    }

    // adds the periodic images of boxes given in level's index space, so that a tag next to a
    // periodic edge sees level ilvl+1 across it
    void addPeriodicImages_(SAMRAI::hier::BoxContainer& boxes,
                            SAMRAI::hier::PatchLevel const& level) const
    {
        SAMRAI::hier::BoxContainer images;
        for (auto const& shift : periodicShifts_(level))
            for (auto box : boxes)
            {
                box.shift(shift);
                images.pushBack(box);
            }
        for (auto const& image : images)
            boxes.pushBack(image);
    }

    // every combination of -1, 0 or +1 period along each periodic direction, except no shift
    NO_DISCARD std::vector<SAMRAI::hier::IntVector>
    periodicShifts_(SAMRAI::hier::PatchLevel const& level) const
    {
        using namespace SAMRAI;
        auto const dim = hierarchy_->getDim();
        // 0 along a non-periodic direction
        auto const period
            = hierarchy_->getGridGeometry()->getPeriodicShift(level.getRatioToLevelZero());
        std::vector<hier::IntVector> shifts{hier::IntVector::getZero(dim)};
        for (int d = 0; d < dim.getValue(); ++d)
            if (period[d] != 0)
                for (auto const& shift : std::vector{shifts}) // a copy: shifts grows here
                    for (int const sign : {-1, 1})
                    {
                        auto shifted = shift;
                        shifted[d]   = sign * period[d];
                        shifts.push_back(shifted);
                    }
        shifts.erase(shifts.begin()); // no shift: the boxes themselves
        return shifts;
    }

    std::shared_ptr<SAMRAI::mesh::GriddingAlgorithm> gridding_;
    std::shared_ptr<SAMRAI::hier::PatchHierarchy> hierarchy_;
    SAMRAI::mesh::StandardTagAndInitStrategy* tagger_;
    SAMRAI::algs::TimeRefinementLevelStrategy* levelStrategy_; // gives the dt ratio between levels
    int const tagBuffer_;
    std::vector<std::optional<double>> freshRatio_; // see setFreshRatio_
    std::vector<char> finerRebuiltSinceProbe_;      // level ilvl+1 rebuilt since ilvl's last probe
    std::vector<double>
        secondsLostToExcessCells_; // seconds lost to level ilvl+1's excess cells since its rebuild
    std::vector<std::optional<double>> lastProbe_; // simulation time of level ilvl's last probe
    std::vector<double> regridCost_;               // seconds per regrid rooted at ilvl, smoothed
    double secondsPerCellTime_ = 0; // wall seconds per weighted cell per unit time, smoothed
    Clock::time_point lastL0Wall_;
    std::optional<double> lastL0Time_;
    double secondsInProbesAndRegrids_ = 0; // since the last level-0 offer
    ScopedCellVariable<int> tags_;         // level ilvl's tags, for the probes
};
} // namespace PHARE::amr

#endif
