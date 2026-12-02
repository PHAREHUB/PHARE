#ifndef PHARE_AMR_REGRID_CADENCE_HPP
#define PHARE_AMR_REGRID_CADENCE_HPP

// Wraps SAMRAI's GriddingAlgorithm to decide, at each regrid offer of the
// TimeRefinementIntegrator, whether to regrid and from which level, or to skip (issue #1439).
// SAMRAI offers each level a regrid every 2 of its own steps; a skipped offer leaves the
// hierarchy as after a normal step. Level j+1 is rebuilt (regrid rooted at j) when:
//   - edge: a tag of level j lies outside level j+1,
//   - ratchet: a tag of level j+1 is too close to level j+1's own edge for level j+2 to cover
//     it, so level j+1 must grow first,
//   - level j has no tag left (level j+1 is removed), or the finest level has tags (a new level
//     is created),
//   - cost: the time spent on level j+1's cells beyond what a fresh regrid would give, summed
//     since its last rebuild, exceeds the time one regrid rooted at j takes.
// The tags are those SAMRAI will refine: PHARE's tagger, isolated tags removed (denoise).

#include "phare_mpi.hpp" // IWYU pragma: keep

#include <SAMRAI/hier/BoxContainer.h>
#include <SAMRAI/hier/PatchHierarchy.h>
#include <SAMRAI/hier/PatchLevel.h>
#include <SAMRAI/hier/VariableDatabase.h>
#include <SAMRAI/mesh/GriddingAlgorithm.h>
#include <SAMRAI/mesh/GriddingAlgorithmStrategy.h>
#include <SAMRAI/mesh/StandardTagAndInitStrategy.h>
#include <SAMRAI/pdat/CellData.h>
#include <SAMRAI/pdat/CellVariable.h>
#include <SAMRAI/tbox/SAMRAI_MPI.h>

#include <algorithm>
#include <chrono>
#include <memory>
#include <vector>

namespace PHARE::amr
{
class RegridCadenceGridding : public SAMRAI::mesh::GriddingAlgorithmStrategy
{
    using Clock = std::chrono::steady_clock;

    struct LevelProbe
    {
        long tags    = 0; // tagged cells of level j that can be refined
        long outside = 0; // those outside level j+1
        long need    = 0; // cells within tag_buffer of a tag: what a fresh regrid would cover
        long unnest  = 0; // tagged cells too close to level j's edge to be refined
        long fine    = 0; // level j+1 cells / r^dim
        long rdim    = 1; // r^dim, level j+1 cells per level-j cell
    };

public:
    RegridCadenceGridding(std::shared_ptr<SAMRAI::mesh::GriddingAlgorithm> gridding,
                          std::shared_ptr<SAMRAI::hier::PatchHierarchy> hierarchy,
                          SAMRAI::mesh::StandardTagAndInitStrategy* tagger, int tagBuffer)
        : gridding_{gridding}
        , hierarchy_{hierarchy}
        , tagger_{tagger}
        , tagBuffer_{tagBuffer}
        , freshRatio_(hierarchy->getMaxNumberOfLevels(), 0.)
        , fresh_(hierarchy->getMaxNumberOfLevels(), 1)
        , lost_(hierarchy->getMaxNumberOfLevels(), 0.)
        , lastProbe_(hierarchy->getMaxNumberOfLevels(), -1.)
        , regridCost_(hierarchy->getMaxNumberOfLevels(), 0.)
    {
        auto const dim = hierarchy->getDim();
        auto* vardb    = SAMRAI::hier::VariableDatabase::getDatabase();
        auto var = std::make_shared<SAMRAI::pdat::CellVariable<int>>(dim, "RegridCadenceTags", 1);
        tagIdx_  = vardb->registerVariableAndContext(var, vardb->getContext("RegridCadence"),
                                                     SAMRAI::hier::IntVector::getZero(dim));
    }

    // the name can only be registered once at a time: the next simulation of the process
    // registers it again
    ~RegridCadenceGridding() override
    {
        SAMRAI::hier::VariableDatabase::getDatabase()->removeVariable("RegridCadenceTags");
    }

    void makeCoarsestLevel(double const level_time) override
    {
        gridding_->makeCoarsestLevel(level_time);
    }

    void makeFinerLevel(int const tag_buffer, bool const initial_cycle, int const cycle,
                        double const level_time, double const regrid_start_time) override
    {
        auto const t0 = Clock::now();
        auto const ln = hierarchy_->getFinestLevelNumber();
        gridding_->makeFinerLevel(tag_buffer, initial_cycle, cycle, level_time, regrid_start_time);
        // first guess of a regrid's cost at that level, until one is measured: building the
        // level from scratch also loads particles, so it errs on the safe side (fewer regrids)
        if (hierarchy_->getFinestLevelNumber() > ln and regridCost_[ln] == 0)
            regridCost_[ln] = std::chrono::duration<double>(Clock::now() - t0).count();
    }

    void regridAllFinerLevels(int const level_number, std::vector<int> const& tag_buffer,
                              int const cycle, double const level_time,
                              std::vector<double> const& regrid_start_time,
                              bool const level_is_coarsest_to_sync) override
    {
        auto const finest = hierarchy_->getFinestLevelNumber();
        auto const maxLvl = hierarchy_->getMaxNumberOfLevels();

        std::vector<LevelProbe> probes(maxLvl);
        auto const t0 = Clock::now();
        measureCosts_(level_number, level_time, t0);
        for (int j = level_number; j <= finest and j < maxLvl - 1; ++j)
            probes[j] = probe_(j, level_time);
        double const probe_s = std::chrono::duration<double>(Clock::now() - t0).count();

        // fine/need right after a rebuild: the size a fresh regrid gives, relative to the tags
        for (int j = level_number; j < finest and j < maxLvl - 1; ++j)
            if (fresh_[j] and probes[j].need > 0)
            {
                freshRatio_[j] = static_cast<double>(probes[j].fine) / probes[j].need;
                fresh_[j]      = 0;
            }

        // time lost to level j+1's cells beyond what a fresh regrid would give, since its last
        // rebuild: signed so that probe noise cancels, floored at 0 so that credit can't pile up
        for (int j = level_number; j < finest and j < maxLvl - 1; ++j)
        {
            auto const& p = probes[j];
            if (freshRatio_[j] > 0 and lastProbe_[j] >= 0)
            {
                double const excess = (p.fine - freshRatio_[j] * p.need) * p.rdim; // cells
                double const weight = substeps_(j + 1) * (level_time - lastProbe_[j]);
                lost_[j] = std::max(0., lost_[j] + excess * weight * secondsPerCellTime_);
            }
            lastProbe_[j] = level_time;
        }

        int root = -1;
        for (int j = level_number; j <= finest and j < maxLvl - 1 and root < 0; ++j)
        {
            auto const& p = probes[j];
            bool const ratchet
                = j + 1 <= finest and j + 1 < maxLvl - 1 and probes[j + 1].unnest > 0;
            bool const costly = regridCost_[j] > 0 and lost_[j] >= regridCost_[j];
            bool const need
                = j < finest ? (p.outside > 0 or ratchet or p.tags == 0 or costly) : p.tags > 0;
            if (need)
                root = j;
        }

        auto const t1 = Clock::now();
        if (root >= 0)
            gridding_->regridAllFinerLevels(root, tag_buffer, cycle, level_time, regrid_start_time,
                                            level_is_coarsest_to_sync);
        double const regrid_s = std::chrono::duration<double>(Clock::now() - t1).count();
        if (root >= 0)
        {
            // rank 0's value is broadcast at the next offer; x 1.25 for the cost outside the
            // call (new level's first substeps, schedules): 17-30 % on Harris runs
            if (rank_() == 0)
            {
                auto& C        = regridCost_[root];
                double const c = 1.25 * regrid_s;
                C              = C > 0 ? 0.8 * C + 0.2 * c : c;
            }
            for (int j = root; j < maxLvl; ++j)
            {
                fresh_[j]     = 1;
                lost_[j]      = 0;
                lastProbe_[j] = level_time;
            }
            // level root is kept, and its tags just probed are those the rebuild used: its ratio
            // is known now; finer rebuilt levels get theirs at their next offer
            if (root < hierarchy_->getFinestLevelNumber() and probes[root].need > 0)
            {
                auto const finer = hierarchy_->getPatchLevel(root + 1);
                freshRatio_[root]
                    = static_cast<double>(finer->getGlobalNumberOfCells() / rdim_(*finer))
                      / probes[root].need;
                fresh_[root] = 0;
            }
        }
        spentSince_ += probe_s + regrid_s;
    }

    std::shared_ptr<SAMRAI::mesh::TagAndInitializeStrategy>
    getTagAndInitializeStrategy() const override
    {
        return gridding_->getTagAndInitializeStrategy();
    }

    std::shared_ptr<SAMRAI::hier::PatchHierarchy> getPatchHierarchy() const override
    {
        return gridding_->getPatchHierarchy();
    }

private:
    static int rank_() { return SAMRAI::tbox::SAMRAI_MPI::getSAMRAIWorld().getRank(); }

    // r^dim: cells of level per cell of its coarser level
    static long rdim_(SAMRAI::hier::PatchLevel const& level)
    {
        auto const ratio = level.getRatioToCoarserLevel();
        long r           = 1;
        for (int d = 0; d < level.getDim().getValue(); ++d)
            r *= ratio[d];
        return r;
    }

    // substeps of level k per level-0 step: a finer level's dt is its coarser level's / r^2
    double substeps_(int const k) const
    {
        double s = 1;
        for (int i = 1; i <= k; ++i)
        {
            auto const r = hierarchy_->getRatioToCoarserLevel(i)[0];
            s *= r * r;
        }
        return s;
    }

    // At each level-0 offer, rank 0 measures the wall time per cell and per unit of simulated
    // time since the previous one (regrids and probes excluded; a level-k cell weighs
    // substeps_(k)), then broadcasts it with its regrid costs, so that every rank takes the same
    // decisions
    void measureCosts_(int const level_number, double const time, Clock::time_point const now)
    {
        auto const maxLvl = hierarchy_->getMaxNumberOfLevels();
        if (level_number == 0)
        {
            double cells = 0; // all levels, weighted
            for (int k = 0; k <= hierarchy_->getFinestLevelNumber(); ++k)
                cells += hierarchy_->getPatchLevel(k)->getGlobalNumberOfCells() * substeps_(k);
            if (rank_() == 0 and lastL0Time_ >= 0 and time > lastL0Time_)
            {
                double const wall
                    = std::chrono::duration<double>(now - lastL0Wall_).count() - spentSince_;
                double const sample = wall / (cells * (time - lastL0Time_));
                secondsPerCellTime_
                    = secondsPerCellTime_ > 0 ? 0.9 * secondsPerCellTime_ + 0.1 * sample : sample;
            }
            lastL0Wall_ = now;
            lastL0Time_ = time;
            spentSince_ = 0;
        }
        std::vector<double> buf(1 + maxLvl);
        buf[0] = secondsPerCellTime_;
        std::copy(regridCost_.begin(), regridCost_.end(), buf.begin() + 1);
        SAMRAI::tbox::SAMRAI_MPI::getSAMRAIWorld().Bcast(buf.data(), static_cast<int>(buf.size()),
                                                         MPI_DOUBLE, 0);
        secondsPerCellTime_ = buf[0];
        std::copy(buf.begin() + 1, buf.end(), regridCost_.begin());
    }

    // Tags level j with PHARE's tagger into a scratch variable, then counts, over all ranks, the
    // fields of LevelProbe
    LevelProbe probe_(int const j, double const time)
    {
        using namespace SAMRAI;
        auto const dim = hierarchy_->getDim();
        auto level     = hierarchy_->getPatchLevel(j);
        bool hasFiner  = j < hierarchy_->getFinestLevelNumber();

        hier::BoxContainer fine; // level j+1 boxes in level-j index space, + periodic images
        LevelProbe p;
        if (hasFiner)
        {
            auto finer = hierarchy_->getPatchLevel(j + 1);
            for (auto const& b : finer->getBoxes())
                fine.pushBack(b);
            fine.coarsen(finer->getRatioToCoarserLevel());
            addPeriodicImages_(fine, *level);
            p.rdim = rdim_(*finer);
            p.fine = static_cast<long>(finer->getGlobalNumberOfCells()) / p.rdim;
        }
        hier::BoxContainer domain;
        for (auto const& b : level->getPhysicalDomain(hier::BlockId(0)))
            domain.pushBack(b);
        hier::BoxContainer levelBoxes;
        for (auto const& b : level->getBoxes())
            levelBoxes.pushBack(b);
        hier::IntVector const nb{dim, j > 0 ? hierarchy_->getProperNestingBuffer(j) : 0};

        level->allocatePatchData(tagIdx_, time);
        for (auto& patch : *level)
            std::dynamic_pointer_cast<pdat::CellData<int>>(patch->getPatchData(tagIdx_))->fill(0);
        tagger_->applyGradientDetector(hierarchy_, j, time, tagIdx_, false, false);

        hier::IntVector const tb{dim, tagBuffer_};
        double counts[4] = {};
        for (auto& patch : *level)
        {
            auto const& box = patch->getBox();
            auto* tag = std::dynamic_pointer_cast<pdat::CellData<int>>(patch->getPatchData(tagIdx_))
                            ->getPointer();

            // 0 inside level j+1, 1 outside it, 2 too close to level j's edge to be refined
            std::vector<char> mask(box.size(), 0);
            std::vector<char> grown(box.size(), 0);
            auto mark = [&](hier::BoxContainer const& boxes, std::vector<char>& v, char val) {
                for (auto const& b : boxes)
                {
                    auto ib = b * box;
                    for (auto it = ib.begin(), end = ib.end(); it != end; ++it)
                        v[box.offset(*it)] = std::max(v[box.offset(*it)], val);
                }
            };
            if (hasFiner)
            {
                hier::BoxContainer outside{box};
                outside.removeIntersections(fine);
                mark(outside, mask, 1);
            }
            if (j > 0)
            {
                hier::BoxContainer outsideJ{hier::Box::grow(box, nb)};
                outsideJ.intersectBoxes(domain);
                outsideJ.removeIntersections(levelBoxes);
                outsideJ.grow(nb);
                mark(outsideJ, mask, 2);
            }
            for (auto it = box.begin(), end = box.end(); it != end; ++it)
            {
                auto const o = box.offset(*it);
                if (tag[o] != 1)
                    continue;
                if (mask[o] == 2)
                {
                    ++counts[3];
                    continue;
                }
                ++counts[0];
                counts[1] += mask[o] == 1;
                auto const g = hier::Box::grow(hier::Box(*it, *it, box.getBlockId()), tb) * box;
                for (auto gi = g.begin(), ge = g.end(); gi != ge; ++gi)
                    grown[box.offset(*gi)] = 1;
            }
            for (auto g : grown)
                counts[2] += g;
        }
        level->deallocatePatchData(tagIdx_);

        tbox::SAMRAI_MPI::getSAMRAIWorld().AllReduce(counts, 4, MPI_SUM);
        p.tags    = static_cast<long>(counts[0]);
        p.outside = static_cast<long>(counts[1]);
        p.need    = static_cast<long>(counts[2]);
        p.unnest  = static_cast<long>(counts[3]);
        return p;
    }

    // adds the periodic images of boxes given in level's index space, so that a tag next to a
    // periodic edge sees level j+1 across it
    void addPeriodicImages_(SAMRAI::hier::BoxContainer& boxes,
                            SAMRAI::hier::PatchLevel const& level) const
    {
        using namespace SAMRAI;
        auto const shift
            = hierarchy_->getGridGeometry()->getPeriodicShift(level.getRatioToLevelZero());
        int const nd = hierarchy_->getDim().getValue();
        int n3       = 1;
        for (int d = 0; d < nd; ++d)
            n3 *= 3;
        hier::BoxContainer images;
        for (int code = 0; code < n3; ++code)
        {
            hier::IntVector sh{hierarchy_->getDim(), 0};
            bool ok = true, zero = true;
            for (int d = 0, c = code; d < nd; ++d, c /= 3)
            {
                int const k = c % 3 - 1;
                ok          = ok and (k == 0 or shift[d] != 0);
                zero        = zero and k == 0;
                sh[d]       = k * shift[d];
            }
            if (ok and !zero)
                for (auto b : boxes)
                {
                    b.shift(sh);
                    images.pushBack(b);
                }
        }
        for (auto const& b : images)
            boxes.pushBack(b);
    }

    std::shared_ptr<SAMRAI::mesh::GriddingAlgorithm> gridding_;
    std::shared_ptr<SAMRAI::hier::PatchHierarchy> hierarchy_;
    SAMRAI::mesh::StandardTagAndInitStrategy* tagger_;
    int const tagBuffer_;
    std::vector<double> freshRatio_; // fine/need of level j right after level j+1's rebuild
    std::vector<char> fresh_;        // level j+1 rebuilt since level j's last probe
    std::vector<double> lost_;       // seconds lost to level j+1's excess cells since its rebuild
    std::vector<double> lastProbe_;  // simulation time of level j's last probe
    std::vector<double> regridCost_; // seconds per regrid rooted at j, smoothed
    double secondsPerCellTime_ = 0;  // wall seconds per weighted cell per unit time, smoothed
    Clock::time_point lastL0Wall_;
    double lastL0Time_ = -1;
    double spentSince_ = 0; // probe and regrid seconds since the last level-0 offer
    int tagIdx_        = -1;
};
} // namespace PHARE::amr

#endif
