#ifndef PHARE_AMR_TAG_FILTER_HPP
#define PHARE_AMR_TAG_FILTER_HPP

// Removes isolated tags before SAMRAI buffers and clusters them (tagging "denoise", #1439).
// A tagged cell stays tagged only if at least minTaggedAround (the tagging "denoise" value) of the
// 3^dim cells around it (itself included) are tagged. Neighbours in other patches of the same level
// are read from a 1-ghost copy of the tags filled by a schedule, so the result does not depend on
// the patch layout.

#include "phare_mpi.hpp" // IWYU pragma: keep

#include "core/def.hpp"

#include "amr/tagging/tag_cells.hpp"
#include "amr/utilities/scoped_cell_variable.hpp"

#include <SAMRAI/hier/PatchHierarchy.h>
#include <SAMRAI/hier/PatchLevel.h>
#include <SAMRAI/pdat/CellData.h>
#include <SAMRAI/xfer/RefineAlgorithm.h>
#include <SAMRAI/xfer/RefineSchedule.h>

#include <memory>
#include <vector>

namespace PHARE::amr
{
class TagFilter
{
public:
    TagFilter(int const maxLevels, SAMRAI::tbox::Dimension const& dim)
        : scratch_{"PhareTagFilter", dim, 1}
        , schedules_(maxLevels)
    {
    }

    void operator()(std::shared_ptr<SAMRAI::hier::PatchHierarchy> const& hierarchy,
                    int const levelNumber, int const tagIndex, double const time,
                    int const minTaggedAround)
    {
        auto level = hierarchy->getPatchLevel(levelNumber);
        level->allocatePatchData(scratch_.index(), time);
        copyTagsToScratch_(*level, tagIndex);
        fillScratchGhosts_(level, levelNumber, time);
        removeIsolatedTags_(*level, tagIndex, minTaggedAround);
        level->deallocatePatchData(scratch_.index());
    }

    // a schedule holds its level: drop those of rebuilt or removed levels, so the old level
    // and its data are freed with the regrid, not at the next filter call on that level number
    void onHierarchyChanged(SAMRAI::hier::PatchHierarchy const& hierarchy)
    {
        for (int ilvl = 0; ilvl < static_cast<int>(schedules_.size()); ++ilvl)
            if (ilvl > hierarchy.getFinestLevelNumber()
                or hierarchy.getPatchLevel(ilvl) != schedules_[ilvl].level)
                schedules_[ilvl] = {};
    }

private:
    // the counts are read from this copy while the tags are cleared, so they do not depend on
    // the order the cells are visited in
    void copyTagsToScratch_(SAMRAI::hier::PatchLevel& level, int const tagIndex) const
    {
        for (auto& patch : level)
        {
            // ghosts no other patch of the level covers are never filled: they read as untagged
            auto scratch = scratch_.data(*patch);
            scratch->fill(0);
            scratch->copy(*patch->getPatchData(tagIndex));
        }
    }

    // neighbours in other patches of the level, through a schedule kept until the level changes
    void fillScratchGhosts_(std::shared_ptr<SAMRAI::hier::PatchLevel> const& level,
                            int const levelNumber, double const time)
    {
        auto& cached = schedules_[levelNumber];
        if (cached.level != level)
            cached = {level, makeGhostFillSchedule_(level)};
        cached.schedule->fillData(time);
    }

    // same-level copies only: no refine operator, as no coarser level is read
    NO_DISCARD std::shared_ptr<SAMRAI::xfer::RefineSchedule>
    makeGhostFillSchedule_(std::shared_ptr<SAMRAI::hier::PatchLevel> const& level) const
    {
        SAMRAI::xfer::RefineAlgorithm algorithm;
        auto const scratch = scratch_.index();
        algorithm.registerRefine(scratch, scratch, scratch, nullptr);
        return algorithm.createSchedule(level);
    }

    void removeIsolatedTags_(SAMRAI::hier::PatchLevel& level, int const tagIndex,
                             int const minTaggedAround) const
    {
        for (auto& patch : level)
        {
            auto tags          = cellData<int>(*patch, tagIndex);
            auto const scratch = scratch_.data(*patch);
            auto const& box    = patch->getBox();
            for (auto const& cell : box)
                if (isTagged_(*tags, cell) and taggedAround_(*scratch, box, cell) < minTaggedAround)
                    untag_(*tags, cell);
        }
    }

    // tagged cells in the 3^dim block centred on `cell`, itself included
    static int taggedAround_(SAMRAI::pdat::CellData<int> const& tags,
                             SAMRAI::hier::Box const& patchBox, SAMRAI::hier::Index const& cell)
    {
        int taggedCount = 0;
        for (auto const& c : cellsAround(cell, patchBox.getBlockId(), 1))
            taggedCount += isTagged_(tags, c);
        return taggedCount;
    }

    static bool isTagged_(SAMRAI::pdat::CellData<int> const& tags, SAMRAI::hier::Index const& cell)
    {
        return isTagged(tags(SAMRAI::pdat::CellIndex{cell}));
    }

    static void untag_(SAMRAI::pdat::CellData<int>& tags, SAMRAI::hier::Index const& cell)
    {
        tags(SAMRAI::pdat::CellIndex{cell}) = 0;
    }

    // a schedule and the level it was built on
    struct CachedSchedule
    {
        std::shared_ptr<SAMRAI::hier::PatchLevel> level;
        std::shared_ptr<SAMRAI::xfer::RefineSchedule> schedule;
    };

    ScopedCellVariable<int> scratch_;       // the tags with 1 ghost, see copyTagsToScratch_
    std::vector<CachedSchedule> schedules_; // per level number
};

} // namespace PHARE::amr

#endif
