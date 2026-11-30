#ifndef PHARE_AMR_TAG_FILTER_HPP
#define PHARE_AMR_TAG_FILTER_HPP

// EXPERIMENT (issue #1439): removes isolated tags before SAMRAI buffers and clusters them.
// A tagged cell stays tagged only if at least K of the 3^dim cells around it (itself included)
// are tagged. Neighbours in other patches of the same level are read from a 1-ghost copy of the
// tags filled by a schedule, so the result does not depend on the patch layout.
//   PHARE_TAG_FILTER   0 = off (default), K, or "tip" = the thinnest footprint still told apart
//                      from noise passes: 1D 2 (a pair), 2D 4 (a band's tip + the row behind
//                      it), 3D 7 (a sheet 1 cell thick, a tube 2 cells wide)

#include "phare_mpi.hpp" // IWYU pragma: keep

#include <SAMRAI/hier/PatchHierarchy.h>
#include <SAMRAI/hier/PatchLevel.h>
#include <SAMRAI/hier/VariableDatabase.h>
#include <SAMRAI/pdat/CellData.h>
#include <SAMRAI/pdat/CellVariable.h>
#include <SAMRAI/xfer/RefineAlgorithm.h>
#include <SAMRAI/xfer/RefineSchedule.h>

#include <cstdlib>
#include <memory>
#include <string>
#include <vector>

namespace PHARE::amr
{
class TagFilter
{
public:
    TagFilter(int const dim, int const maxLevels)
        : K_{threshold_(dim)}
        , schedules_(maxLevels)
    {
    }

    bool active() const { return K_ > 0; }

    void operator()(std::shared_ptr<SAMRAI::hier::PatchHierarchy> const& hierarchy,
                    int const levelNumber, int const tagIndex, double const time)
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
                if (n < K_)
                    (*tags)(c) = 0;
            }
        }
        level->deallocatePatchData(scratchIdx_);
    }

private:
    static int threshold_(int const dim)
    {
        auto const* v = std::getenv("PHARE_TAG_FILTER");
        std::string const s{v ? v : "0"};
        constexpr int tip[] = {2, 4, 7};
        return s == "tip" ? tip[dim - 1] : std::stoi(s);
    }

    int const K_;
    int scratchIdx_ = -1;
    std::vector<std::pair<std::shared_ptr<SAMRAI::hier::PatchLevel>,
                          std::shared_ptr<SAMRAI::xfer::RefineSchedule>>>
        schedules_;
};

} // namespace PHARE::amr

#endif
