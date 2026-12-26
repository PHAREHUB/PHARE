#ifndef PHARE_AMR_MESSENGERS_ION_REDRAW_HPP
#define PHARE_AMR_MESSENGERS_ION_REDRAW_HPP

#include "phare_mpi.hpp" // IWYU pragma: keep

#include "core/def.hpp"
#include "core/logger.hpp"

#include "amr/amr_constants.hpp"
#include "amr/data/particles/coarsening/particles_coarsen_operator.hpp"
#include "amr/data/particles/particles_variable_fill_pattern.hpp"
#include "amr/resources_manager/amr_utils.hpp"
#include "amr/utilities/box/amr_box.hpp"

#include "synchronizer_pool.hpp"

#include <SAMRAI/hier/BoxContainer.h>
#include <SAMRAI/hier/IntVector.h>
#include <SAMRAI/hier/PatchHierarchy.h>
#include <SAMRAI/hier/PatchLevel.h>

#include <cstddef>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>


namespace PHARE::amr
{
/** @brief Replaces the coarse ions that lie under a finer level by ions taken from that level.
 *
 * Both levels push ions in the region they share, with fields of different resolutions, so the
 * coarse ions drift away from the fine ones. This matters where the coarse ions act on the
 * solution: those near the border of the fine level leave it to become the plasma outside, are
 * split into its level ghosts, and are deposited on the nodes around it. Behind a shock contained
 * in the fine level, for instance, the plasma coming out would have crossed a coarse shock.
 *
 * - redrawNearBorder(): at each synchronization, only in the coarse cells from which ions can act
 *   on something before the next one. Deeper ions are hidden: fields and moments under the fine
 *   level are coarsened from it.
 * - redrawEverywhere(): before the fine level is replaced or removed, because hidden ions are about
 *   to be split, or to be alone where they are.
 */
template<typename HybridModel>
class IonRedraw
{
    using ResourcesManager = HybridModel::resources_manager_type;
    using Ions             = HybridModel::ions_type;
    using GridLayout       = HybridModel::gridlayout_type;
    using CoarsenOperator  = ParticlesCoarsenOperator<typename Ions::particle_array_type>;
    using level_t          = SAMRAI::hier::PatchLevel;
    using level_ptr        = std::shared_ptr<level_t>;
    using hierarchy_t      = SAMRAI::hier::PatchHierarchy;
    using BoxContainer     = SAMRAI::hier::BoxContainer;

    static constexpr auto dim          = GridLayout::dimension;
    static constexpr auto interp_order = GridLayout::options.interp_order;

    // How far under the fine level a coarse ion can act on the rest during a coarse step.
    // Predictor: it crosses one cell at most, is deposited as far as its shape function reaches,
    // (interp_order + 1) / 2 cells, and Ohm's pressure gradient carries that one cell further.
    // Corrector: other ions read this E from as far as their shape function reaches, then cross
    // one cell at most
    static constexpr int cellsCrossed            = 1 + 1;
    static constexpr int reachOfDepositAndGather = interp_order + 1;
    static constexpr int reachOfPressureGradient = 1;
    static constexpr int borderWidth
        = cellsCrossed + reachOfDepositAndGather + reachOfPressureGradient;

    struct RedrawnCells
    {
        PatchCells<dim> ofFinePatches;
        PatchCells<dim> ofCoarsePatches;
        PatchCells<dim> notOwned; // see makeNonOwnedBoxesFor
    };

public:
    //! nbrRefinedParticles: how many fine ions a coarse one is split into
    IonRedraw(std::shared_ptr<ResourcesManager> const& resourcesManager,
              std::size_t const nbrRefinedParticles)
        : resourcesManager_{resourcesManager}
        , nbrRefinedParticles_{nbrRefinedParticles}
        , synchronizers_{resourcesManager}
    {
    }

    void registerPopulations(std::vector<std::string> const& domainParticles)
    {
        for (auto const& name : domainParticles)
            synchronizers_.add(
                name,
                std::make_shared<CoarsenOperator>(name, nbrRefinedParticles_, cellsToCoarsen_),
                name, std::make_shared<ParticleDomainFillPattern<dim>>());
    }

    // to call from the coarsest level to the finest
    void registerLevel(std::shared_ptr<hierarchy_t> const& hierarchy, level_ptr const& fine)
    {
        auto const fineNumber = fine->getLevelNumber();
        synchronizers_.registerLevel(hierarchy, fine);
        covers_[fineNumber]     = coverOf_(*hierarchy, *fine);
        nearBorder_[fineNumber] = redrawnCells_(*hierarchy, *fine, [&](auto const& coarseBox) {
            return nearBorderIn_(coarseBox, fineNumber);
        });
    }

    void removeLevel(int const fineNumber)
    {
        synchronizers_.removeLevel(fineNumber);
        covers_.erase(fineNumber);
        nearBorder_.erase(fineNumber);
    }


    void redrawNearBorder(Ions& ions, level_t& coarse)
    {
        PHARE_LOG_SCOPE(1, "IonRedraw::redrawNearBorder");

        auto const fineNumber = coarse.getLevelNumber() + 1;
        redraw_(ions, coarse, nearBorder_.at(fineNumber), [&] { synchronizers_.sync(fineNumber); });
    }


    // fine is not in the hierarchy anymore if it is being replaced
    void redrawEverywhere(Ions& ions, hierarchy_t const& hierarchy, level_ptr const& fine)
    {
        PHARE_LOG_SCOPE(1, "IonRedraw::redrawEverywhere");

        auto const coarse = hierarchy.getPatchLevel(fine->getLevelNumber() - 1);
        auto const cover  = coverOf_(hierarchy, *fine);
        auto const cells  = redrawnCells_(
            hierarchy, *fine, [&](auto const& coarseBox) { return coveredIn_(coarseBox, cover); });
        redraw_(ions, *coarse, cells, [&] { synchronizers_.syncTransient(coarse, fine); });
    }


private:
    void redraw_(Ions& ions, level_t& coarse, RedrawnCells const& cells, auto&& coarsenIons)
    {
        auto const eraseIonsIn = [&](PatchCells<dim> const& cellsOfPatches) {
            for (auto& patch : resourcesManager_->enumerate(coarse, ions))
                ions.eraseDomainParticlesIn(cellsOfPatches.at(patch->getGlobalId()));
        };

        eraseIonsIn(cells.ofCoarsePatches);
        *cellsToCoarsen_ = cells.ofFinePatches;
        coarsenIons();
        eraseIonsIn(cells.notOwned); // overlapping patches have received the same ions
    }


    // cellsIn(box) gives the cells to redraw in a box of the coarse level
    static RedrawnCells redrawnCells_(hierarchy_t const& hierarchy, level_t const& fine,
                                      auto&& cellsIn)
    {
        auto const coarseNumber = fine.getLevelNumber() - 1;
        auto const neighbors    = makeSameLevelNeighbors(hierarchy, coarseNumber);

        RedrawnCells cells;
        for (auto const& patch : fine)
            cells.ofFinePatches[patch->getGlobalId()]
                = phareBoxesFrom_(cellsIn(coarsenedPatchBox_(*patch)));

        for (auto const& patch : *hierarchy.getPatchLevel(coarseNumber))
        {
            cells.ofCoarsePatches[patch->getGlobalId()] = phareBoxesFrom_(cellsIn(patch->getBox()));
            cells.notOwned[patch->getGlobalId()] = makeNonOwnedBoxesFor<dim>(*patch, neighbors);
        }
        return cells;
    }


    // the cells of a box of the coarse level that are under the fine one and near its border
    BoxContainer nearBorderIn_(SAMRAI::hier::Box const& coarseBox, int const fineNumber) const
    {
        auto const width   = inEachDirection_(borderWidth);
        auto const& cover  = covers_.at(fineNumber);
        auto const covered = coveredIn_(coarseBox, cover);

        // what is out of a non-periodic domain counts as uncovered: more cells redrawn, no harm
        BoxContainer aroundUncovered{SAMRAI::hier::Box::grow(coarseBox, width)};
        aroundUncovered.removeIntersections(cover);
        aroundUncovered.grow(width);

        auto hidden = covered;
        hidden.removeIntersections(aroundUncovered);

        // The coarse level is itself the fine one of the level below it. The ions it gives to that
        // level, in the same synchronization, have to be right too
        if (auto const coarseNumber = fineNumber - 1; covers_.contains(coarseNumber))
        {
            auto const ratio = inEachDirection_(refinementRatio);
            auto given = nearBorderIn_(SAMRAI::hier::Box::coarsen(coarseBox, ratio), coarseNumber);
            given.refine(ratio);
            hidden.removeIntersections(given);
        }

        auto nearBorder = covered;
        nearBorder.removeIntersections(hidden);
        return nearBorder;
    }


    // disjoint boxes, even if those of the cover overlap
    static BoxContainer coveredIn_(SAMRAI::hier::Box const& box, BoxContainer const& cover)
    {
        BoxContainer uncovered{box};
        uncovered.removeIntersections(cover);
        BoxContainer covered{box};
        covered.removeIntersections(uncovered);
        return covered;
    }


    // the boxes of a level on the mesh of the next coarser one, periodic images included
    static BoxContainer coverOf_(hierarchy_t const& hierarchy, level_t const& fine)
    {
        BoxContainer cover;
        for (auto const& [box, _] : periodicImagesOfLevelBoxes<dim>(hierarchy, fine))
            cover.pushBack(samrai_box_from(box));
        cover.coarsen(inEachDirection_(refinementRatio));
        cover.makeTree(hierarchy.getGridGeometry().get()); // searched for each patch
        return cover;
    }


    static SAMRAI::hier::Box coarsenedPatchBox_(SAMRAI::hier::Patch const& finePatch)
    {
        auto const ratio     = inEachDirection_(refinementRatio);
        auto const coarseBox = SAMRAI::hier::Box::coarsen(finePatch.getBox(), ratio);
        if (not SAMRAI::hier::Box::refine(coarseBox, ratio).isSpatiallyEqual(finePatch.getBox()))
            throw std::runtime_error("IonRedraw: patch " + to_str(finePatch.getBox())
                                     + " covers a part of a coarse cell only");
        return coarseBox;
    }


    static auto phareBoxesFrom_(BoxContainer const& boxes)
    {
        std::vector<core::Box<int, dim>> phareBoxes;
        for (auto const& box : boxes)
            phareBoxes.push_back(phare_box_from<dim>(box));
        return phareBoxes;
    }


    static SAMRAI::hier::IntVector inEachDirection_(int const value)
    {
        return SAMRAI::hier::IntVector{SAMRAI::tbox::Dimension{dim}, value};
    }


    std::shared_ptr<ResourcesManager> resourcesManager_;
    std::size_t nbrRefinedParticles_;

    //! what the coarsen operators read, set before each redraw
    std::shared_ptr<PatchCells<dim>> cellsToCoarsen_ = std::make_shared<PatchCells<dim>>();
    SynchronizerPool<ResourcesManager> synchronizers_;

    // by fine level number, they depend on the boxes of the levels only
    std::map<int, BoxContainer> covers_;
    std::map<int, RedrawnCells> nearBorder_;
};

} // namespace PHARE::amr

#endif
