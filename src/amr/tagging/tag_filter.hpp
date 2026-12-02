#ifndef PHARE_AMR_TAG_FILTER_HPP
#define PHARE_AMR_TAG_FILTER_HPP

// Removes isolated tags before SAMRAI buffers and clusters them (tagging "denoise", #1439).
// A tagged cell stays tagged only if at least K of the 3^dim cells around it (itself included)
// are tagged. Neighbours in other patches of the same level are read from a 1-ghost copy of the
// tags filled by a schedule, so the result does not depend on the patch layout.

#include "phare_mpi.hpp" // IWYU pragma: keep

#include <SAMRAI/hier/PatchHierarchy.h>
#include <SAMRAI/hier/PatchLevel.h>
#include <SAMRAI/hier/VariableDatabase.h>
#include <SAMRAI/pdat/CellData.h>
#include <SAMRAI/pdat/CellVariable.h>
#include <SAMRAI/xfer/RefineAlgorithm.h>
#include <SAMRAI/xfer/RefineSchedule.h>

#include <memory>
#include <utility>
#include <vector>

namespace PHARE::amr
{
class TagFilter
{
public:
    explicit TagFilter(int const maxLevels)
        : schedules_(maxLevels)
    {
    }

    // the name can only be registered once at a time: the next simulation of the process
    // registers it again
    ~TagFilter()
    {
        if (scratchIdx_ >= 0)
            SAMRAI::hier::VariableDatabase::getDatabase()->removeVariable("PhareTagFilter");
    }

    void operator()(std::shared_ptr<SAMRAI::hier::PatchHierarchy> const& hierarchy,
                    int const levelNumber, int const tagIndex, double const time, int const K)
    {
        using namespace SAMRAI;
        auto const dim = hierarchy->getDim();
        if (scratchIdx_ < 0)
        {
            auto var    = std::make_shared<pdat::CellVariable<int>>(dim, "PhareTagFilter", 1);
            auto* vardb = hier::VariableDatabase::getDatabase();
            scratchIdx_ = vardb->registerVariableAndContext(
                var, vardb->getContext("PhareTagFilter"), hier::IntVector::getOne(dim));
        }
        auto level = hierarchy->getPatchLevel(levelNumber);
        level->allocatePatchData(scratchIdx_, time);
        for (auto& patch : *level)
        {
            auto s
                = std::dynamic_pointer_cast<pdat::CellData<int>>(patch->getPatchData(scratchIdx_));
            s->fill(0);
            s->copy(*patch->getPatchData(tagIndex));
        }
        auto& cached = schedules_[levelNumber];
        if (cached.first != level)
        {
            xfer::RefineAlgorithm alg;
            alg.registerRefine(scratchIdx_, scratchIdx_, scratchIdx_, nullptr);
            cached = {level, alg.createSchedule(level)};
        }
        cached.second->fillData(time);

        auto const one = hier::IntVector::getOne(dim);
        for (auto& patch : *level)
        {
            auto tags
                = std::dynamic_pointer_cast<pdat::CellData<int>>(patch->getPatchData(tagIndex));
            auto s
                = std::dynamic_pointer_cast<pdat::CellData<int>>(patch->getPatchData(scratchIdx_));
            auto const box = patch->getBox();
            for (auto it = box.begin(), end = box.end(); it != end; ++it)
            {
                pdat::CellIndex const c{*it};
                if ((*tags)(c) != 1)
                    continue;
                int n = 0;
                hier::Box const w{hier::Box::grow(hier::Box(*it, *it, box.getBlockId()), one)};
                for (auto wi = w.begin(), we = w.end(); wi != we; ++wi)
                    n += (*s)(pdat::CellIndex(*wi)) == 1;
                if (n < K)
                    (*tags)(c) = 0;
            }
        }
        level->deallocatePatchData(scratchIdx_);
    }

    // a schedule holds its level: drop those of rebuilt or removed levels, so the old level
    // and its data are freed with the regrid, not at the next filter call on that level number
    void onHierarchyChanged(SAMRAI::hier::PatchHierarchy const& hierarchy)
    {
        for (int ilvl = 0; ilvl < static_cast<int>(schedules_.size()); ++ilvl)
            if (ilvl > hierarchy.getFinestLevelNumber()
                or hierarchy.getPatchLevel(ilvl) != schedules_[ilvl].first)
                schedules_[ilvl] = {};
    }

private:
    int scratchIdx_ = -1;
    std::vector<std::pair<std::shared_ptr<SAMRAI::hier::PatchLevel>,
                          std::shared_ptr<SAMRAI::xfer::RefineSchedule>>>
        schedules_;
};

} // namespace PHARE::amr

#endif
