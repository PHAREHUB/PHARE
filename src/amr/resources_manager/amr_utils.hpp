#ifndef PHARE_AMR_UTILS_HPP
#define PHARE_AMR_UTILS_HPP


#include "core/def.hpp"
#include "phare_mpi.hpp" // IWYU pragma: keep
#include "mpi/mpi_utils.hpp"
#include "core/utilities/meta/for_N.hpp"
#include "core/utilities/array.hpp"
#include "core/utilities/constants.hpp"
#include "core/utilities/box/box.hpp"
#include "core/utilities/box/box_spans.hpp"
#include "core/utilities/range/range.hpp"
#include "core/numerics/moments/level_ghost_ownership.hpp"
#include "core/numerics/ion_updater/level_ghost_cells.hpp"

#include "amr/amr_constants.hpp"
#include "amr/types/amr_types.hpp"
#include "amr/utilities/box/amr_box.hpp"

#include <SAMRAI/hier/Box.h>
#include <SAMRAI/hier/Patch.h>
#include <SAMRAI/hier/IntVector.h>
#include <SAMRAI/hier/PatchData.h>
#include <SAMRAI/hier/PatchLevel.h>
#include <SAMRAI/hier/PatchHierarchy.h>
#include <SAMRAI/hier/BoxOverlap.h>
#include <SAMRAI/hier/HierarchyNeighbors.h>
#include <SAMRAI/geom/CartesianPatchGeometry.h>

#include <limits>
#include <optional>
#include <vector>
#include <sstream>
#include <utility>
#include <iterator>
#include <algorithm>
#include <stdexcept>

namespace PHARE
{
namespace amr
{
    using core::dirX;
    using core::dirY;
    using core::dirZ;

    /**
     * @brief offsetIsZero_ returns true of the transformation has zero offset
     */
    NO_DISCARD bool offsetIsZero(SAMRAI::hier::Transformation const& transformation);



    /**
     * @brief isSameBlock returns true if the transformation is not changing block
     */
    NO_DISCARD bool isSameBlock(SAMRAI::hier::Transformation const& transformation);



    /**
     * @brief AMRToLocal sets the AMRBox to local indexing relative to the referenceAMRBox
     */
    SAMRAI::hier::Box& AMRToLocal(SAMRAI::hier::Box& AMRBox,
                                  SAMRAI::hier::Box const& referenceAMRBox);



    /**
     * @brief AMRToLocal returns a local indexed box relative to the referenceAMRBox from the AMRBox
     */
    NO_DISCARD SAMRAI::hier::Box AMRToLocal(SAMRAI::hier::Box const& AMRBox,
                                            SAMRAI::hier::Box const& referenceAMRBox);



    /**
     * @brief AMRToLocal returns the vector to add to a box to put it in the local index space
     * relative to the referenceAMRBox
     */
    NO_DISCARD SAMRAI::hier::IntVector AMRToLocal(SAMRAI::hier::Box const& referenceAMRBox);


    /**
     * @brief localToAMR returns the vector to add to a box to put it in AMR index space from a
     * local index relative to referenceAMRBox
     */
    NO_DISCARD SAMRAI::hier::IntVector localToAMRVector(SAMRAI::hier::Box const& referenceAMRBox);


    /**
     * @brief AMRToLocal returns a local index relative to the referenceAMRBox lower bound
     *
     */
    template<std::size_t dimension, template<typename, std::size_t> typename Index>
    NO_DISCARD Index<int, dimension> AMRToLocal(Index<int, dimension> index,
                                                SAMRAI::hier::Box const& referenceAMRBox)
    {
        index[dirX] = index[dirX] - referenceAMRBox.lower(dirX);
        if constexpr (dimension > 1)
        {
            index[dirY] = index[dirY] - referenceAMRBox.lower(dirY);
        }
        if constexpr (dimension > 2)
        {
            index[dirZ] = index[dirZ] - referenceAMRBox.lower(dirZ);
        }
        return index;
    }
    /**
     * @brief localToAMR returns a amr index from a  relative index to the referenceAMRBox lower
     * bound
     *
     */
    template<std::size_t dimension, template<typename, std::size_t> typename Index>
    NO_DISCARD Index<int, dimension> localToAMR(Index<int, dimension> index,
                                                SAMRAI::hier::Box const& referenceAMRBox)
    {
        index[dirX] = index[dirX] + referenceAMRBox.lower(dirX);
        if constexpr (dimension > 1)
        {
            index[dirY] = index[dirY] + referenceAMRBox.lower(dirY);
        }
        if constexpr (dimension > 2)
        {
            index[dirZ] = index[dirZ] + referenceAMRBox.lower(dirZ);
        }
        return index;
    }

    /**
     * @brief toCoarseIndex returns a coarse index from a fine index assuming a ratio of 2 in AMR
     * index
     *
     * For positive indices, it is simply index / 2. For negative indices, index / 2 doesnt work
     * because of integer division. For example, -3 / 2 = -1, but we want it to be -2, while for
     * even negative integers e.g. -2 / 2 = -1, this is correct. We thus end up with the following
     * formula for negative indices: index / 2 + index % 2 (remember that in C++ the % is signed)
     * For example, -3 % 2 = -1, so we have -3 / 2 + -1 = -2.
     *
     */
    template<std::size_t dimension, template<typename, std::size_t> typename Index>
    NO_DISCARD Index<int, dimension> toCoarseIndex(Index<int, dimension> fineIndex)
    {
        auto coarseIdx{fineIndex};
        for (auto& idx : coarseIdx)
            idx = (idx >= 0) ? idx / 2 : idx / 2 + idx % 2;
        return coarseIdx;
    }

    //! coarse box covering the given fine box, see toCoarseIndex for negative indices
    template<std::size_t dim>
    NO_DISCARD core::Box<int, dim> coarsen(core::Box<int, dim> const& box)
    {
        return {toCoarseIndex(box.lower), toCoarseIndex(box.upper)};
    }

    /**
     * @brief refinedPosition returns an index refined index with the given ratio
     * bound
     *
     */
    template<std::size_t dimension, template<typename, std::size_t> typename Index>
    NO_DISCARD Index<int, dimension> refinedPosition(Index<int, dimension> index,
                                                     SAMRAI::hier::IntVector const& ratio)
    {
        index[dirX] *= ratio(dirX);
        if constexpr (dimension > 1)
        {
            index[dirY] *= ratio(dirY);
        }
        if constexpr (dimension > 2)
        {
            index[dirZ] *= ratio(dirZ);
        }
        return index;
    }


    template<typename GridLayoutT>
    NO_DISCARD GridLayoutT layoutFromPatch(SAMRAI::hier::Patch const& patch)
    {
        auto constexpr dimension = GridLayoutT::dimension;

        //  We get geometry information from the patch, such as meshSize, and physical origin
        auto patchGeom = std::dynamic_pointer_cast<SAMRAI::geom::CartesianPatchGeometry>(
            patch.getPatchGeometry());

        /*
          if(patchGeom == nullptr)

          We assume that this is a temporary patch used by SAMRAI for data transfers
          Temporary patches are not given a Geometry at this moment so we can't use it.
          This happens in:
           SAMRAI::xfer::RefineTimeTransaction::packStream(tbox::MessageStream&stream)

          SEE: https://github.com/LLNL/SAMRAI/issues/147
        */

        auto const dl = core::for_N_make_array<dimension>([&](auto i) {
            if (patchGeom != nullptr)
                return patchGeom->getDx()[i];
            return 1.0;
        });

        auto const origin = core::for_N_make_array<dimension>([&](auto i) {
            if (patchGeom != nullptr)
                return patchGeom->getXLower()[i];
            return 0.0;
        });

        auto const nbrCell = core::for_N_make_array<dimension>(
            [&](auto i) { return static_cast<std::uint32_t>(patch.getBox().numberCells(i)); });

        return {
            dl,
            nbrCell,
            origin, //
            amr::Box<int, dimension>{patch.getBox()},
            patch.getPatchLevelNumber(), //
        };
    }



    // same-level neighbour boxes of all local patches of level `ilvl`, including periodic images
    NO_DISCARD auto inline makeSameLevelNeighbors(SAMRAI::hier::PatchHierarchy const& hierarchy,
                                                  int const ilvl)
    {
        return SAMRAI::hier::HierarchyNeighbors{hierarchy, ilvl, ilvl};
    }


    // potentially to replace with SAMRAI coarse to fine boundary stuff
    template<typename GridLayoutT> // fow now it gives us a box for only patch ghost layer
    NO_DISCARD auto makeNonLevelGhostBoxFor(SAMRAI::hier::Patch const& patch,
                                            SAMRAI::hier::HierarchyNeighbors const& neighbors)
    {
        auto constexpr dimension       = GridLayoutT::dimension;
        auto const lvlNbr              = patch.getPatchLevelNumber();
        SAMRAI::hier::Box const domain = patch.getBox();
        auto const domBox              = phare_box_from<dimension>(domain);
        auto const particleGhostBox    = grow(domBox, GridLayoutT::options.particle_ghost_width);

        auto const& neighbor_boxes = neighbors.getSameLevelNeighbors(domain, lvlNbr);
        std::vector<core::Box<int, GridLayoutT::dimension>> patchGhostLayerBoxes;
        patchGhostLayerBoxes.reserve(neighbor_boxes.size() + 1);
        patchGhostLayerBoxes.emplace_back(domBox);
        for (auto const& neighbox : neighbor_boxes)
            patchGhostLayerBoxes.emplace_back(
                *(particleGhostBox * phare_box_from<dimension>(neighbox)));

        return patchGhostLayerBoxes;
    }


    // the physical domain at the resolution of `level`, unbounded along periodic directions
    template<std::size_t dimension>
    NO_DISCARD auto physicalDomainClipFor(SAMRAI::hier::PatchHierarchy const& hierarchy,
                                          SAMRAI::hier::PatchLevel const& level)
    {
        auto const& geometry = *hierarchy.getGridGeometry();
        auto const ratio     = level.getRatioToLevelZero();
        auto domain          = geometry.getPhysicalDomain().getBoundingBox();
        domain.refine(ratio);
        auto clip = phare_box_from<dimension>(domain);

        // 0 along non periodic directions
        auto const period = geometry.getPeriodicShift(ratio);
        for (std::size_t d = 0; d < dimension; ++d)
            if (period[d] != 0)
            {
                clip.lower[d] = std::numeric_limits<int>::min() / 2;
                clip.upper[d] = std::numeric_limits<int>::max() / 2;
            }
        return clip;
    }


    // the level ghost cells of `patch` (core::LevelGhostCells), the ones the ion updater uses
    // when domainClip is empty
    template<typename GridLayoutT>
    NO_DISCARD auto makeLevelGhostCellsFor(
        SAMRAI::hier::Patch const& patch, SAMRAI::hier::HierarchyNeighbors const& neighbors,
        std::optional<core::Box<int, GridLayoutT::dimension>> const& domainClip = std::nullopt)
    {
        auto constexpr dimension = GridLayoutT::dimension;
        auto const domBox        = phare_box_from<dimension>(patch.getBox());
        return core::LevelGhostCells<dimension>{
            grow(domBox, GridLayoutT::options.particle_ghost_width),
            makeNonLevelGhostBoxFor<GridLayoutT>(patch, neighbors), domainClip};
    }


    // Cells of `box` that are also covered by a neighbour with a smaller id.
    // `neighbors` is a range of (box, id) pairs. With ids that are unique and totally ordered,
    // every cell covered by at least one box is left out of the result of exactly one box.
    template<typename Box_t, typename Id_t, typename Neighbors>
    NO_DISCARD auto makeNonOwnedBoxes(Box_t const& box, Id_t const& id, Neighbors const& neighbors)
    {
        std::vector<Box_t> nonOwned;
        for (auto const& [neighbox, neighid] : neighbors)
            if (neighid < id)
                if (auto const overlap = box * neighbox)
                    nonOwned.emplace_back(*overlap);
        return nonOwned;
    }


    // Same-level patches may overlap: SAMRAI grows small boxes to the minimum patch size
    // without looking at the other new boxes. A cell covered by several patches is owned by
    // the patch with the smallest GlobalId (lowest owner rank, then lowest local id).
    // Returns the cells of `patch` owned by another patch. Periodic images carry the GlobalId
    // of their patch, so all ranks agree without communication.
    template<std::size_t dimension>
    NO_DISCARD auto makeNonOwnedBoxesFor(SAMRAI::hier::Patch const& patch,
                                         SAMRAI::hier::HierarchyNeighbors const& neighbors)
    {
        auto const& neighbor_boxes
            = neighbors.getSameLevelNeighbors(patch.getBox(), patch.getPatchLevelNumber());
        auto const neighborIds = core::generate_from(
            [](auto const& neighbox) {
                return std::make_pair(phare_box_from<dimension>(neighbox), neighbox.getGlobalId());
            },
            neighbor_boxes);

        return makeNonOwnedBoxes(phare_box_from<dimension>(patch.getBox()), patch.getGlobalId(),
                                 neighborIds);
    }


    // same-level neighbours of the patches of level `ilvl` whose particle ghost box may overlap
    // theirs, periodic images included
    template<typename GridLayoutT>
    NO_DISCARD auto makeLevelGhostNeighbors(SAMRAI::hier::PatchHierarchy const& hierarchy,
                                            int const ilvl)
    {
        auto constexpr ghosts = static_cast<int>(GridLayoutT::options.particle_ghost_width);
        bool constexpr do_same_level_nbrs = true;
        return SAMRAI::hier::HierarchyNeighbors{hierarchy, ilvl, ilvl, do_same_level_nbrs,
                                                core::levelGhostNeighbourWidth(ghosts)};
    }


    // which level ghost particles `patch` deposits, see core::LevelGhostOwnership
    // `neighbors` from makeLevelGhostNeighbors
    template<typename GridLayoutT>
    NO_DISCARD auto makeLevelGhostOwnershipFor(SAMRAI::hier::Patch const& patch,
                                               SAMRAI::hier::HierarchyNeighbors const& neighbors)
    {
        auto constexpr dimension = GridLayoutT::dimension;
        auto constexpr ghosts    = static_cast<int>(GridLayoutT::options.particle_ghost_width);
        auto const neighbours    = core::generate_from(
            [](auto const& neighbox) {
                return std::make_pair(phare_box_from<dimension>(neighbox), neighbox.getGlobalId());
            },
            neighbors.getSameLevelNeighbors(patch.getBox(), patch.getPatchLevelNumber()));
        return core::makeLevelGhostOwnership(phare_box_from<dimension>(patch.getBox()),
                                             patch.getGlobalId(), neighbours, ghosts);
    }


    // all boxes of `level`, from every rank (MPI collective), and their periodic images, each with
    // the GlobalId of its patch
    template<std::size_t dimension>
    NO_DISCARD auto periodicImagesOfLevelBoxes(SAMRAI::hier::PatchHierarchy const& hierarchy,
                                               SAMRAI::hier::PatchLevel const& level)
    {
        // 0 along non periodic directions
        auto const period
            = hierarchy.getGridGeometry()->getPeriodicShift(level.getRatioToLevelZero());
        std::size_t constexpr nbrShifts = dimension == 1 ? 3 : dimension == 2 ? 9 : 27; // 3^dim

        std::vector<std::pair<core::Box<int, dimension>, SAMRAI::hier::GlobalId>> images;
        for (auto const& box : level.getBoxLevel()->getGlobalizedVersion().getGlobalBoxes())
        {
            if (box.isPeriodicImage())
                continue;
            auto const real = phare_box_from<dimension>(box);
            // -1, 0, +1 period along each direction; the all-zero shift adds the box itself, the
            // periodic images among the level's boxes being skipped above
            for (std::size_t i = 0; i < nbrShifts; ++i)
            {
                core::Point<int, dimension> shift;
                bool valid = true;
                for (std::size_t d = 0, k = i; d < dimension; ++d, k /= 3)
                {
                    int const s = static_cast<int>(k % 3) - 1;
                    valid       = valid and (s == 0 or period[d] != 0);
                    shift[d]    = s * period[d];
                }
                if (valid)
                    images.emplace_back(core::shift(real, shift), box.getGlobalId());
            }
        }
        return images;
    }


    // Throws unless every level ghost cell of `patchBox` is owned by exactly one of `boxes` and
    // the ownership in use, `inUse`, is the one built from `boxes`. `boxes`: (box, id) pairs of all
    // same-level patches whose ghost box overlaps that of `patchBox`, periodic images included.
    template<std::size_t dimension, typename Id_t>
    void checkLevelGhostOwnershipOf(
        core::Box<int, dimension> const& patchBox, Id_t const& patchId, auto const& inUse,
        std::vector<std::pair<core::Box<int, dimension>, Id_t>> const& boxes, int const ghosts)
    {
        auto const ghostBox = core::grow(patchBox, ghosts);
        auto const holders  = core::generate_from(
            [&](auto const& entry) {
                return core::makeLevelGhostOwnership(entry.first, entry.second, boxes, ghosts);
            },
            boxes);
        auto const reference = core::makeLevelGhostOwnership(patchBox, patchId, boxes, ghosts);
        auto const plainBoxes
            = core::generate_from([](auto const& entry) { return entry.first; }, boxes);

        core::for_each_point(ghostBox, [&](auto const& cell) {
            if (core::isIn(cell, plainBoxes))
                return; // not a level ghost cell
            std::size_t owners = 0;
            for (auto const& holder : holders)
                owners += holder.owns(cell);
            if (owners != 1 or inUse.owns(cell) != reference.owns(cell))
            {
                std::stringstream ss;
                ss << "level ghost ownership broken at cell " << cell << " of patch " << patchBox
                   << ": " << owners << " owners";
                throw std::runtime_error(ss.str());
            }
        });
    }


    // Checks the level ghost ownership of the local patches of `level`, `ownershipOf(patch)`,
    // against the boxes of the level gathered from all ranks (MPI collective), independently of
    // the SAMRAI neighbour search that built it. Only the boxes whose ghost box overlaps that of a
    // patch can own or cede its level ghost cells, so each patch is checked against those only.
    template<typename GridLayoutT>
    void checkLevelGhostOwnership(SAMRAI::hier::PatchHierarchy const& hierarchy,
                                  SAMRAI::hier::PatchLevel const& level, auto&& ownershipOf)
    {
        auto constexpr dimension = GridLayoutT::dimension;
        auto constexpr ghosts    = static_cast<int>(GridLayoutT::options.particle_ghost_width);

        auto const all = periodicImagesOfLevelBoxes<dimension>(hierarchy, level);
        for (auto const& patch : level)
        {
            auto const patchBox = phare_box_from<dimension>(patch->getBox());
            auto const reach    = core::grow(patchBox, core::levelGhostNeighbourWidth(ghosts));
            std::vector<std::pair<core::Box<int, dimension>, SAMRAI::hier::GlobalId>> nearby;
            std::ranges::copy_if(all, std::back_inserter(nearby), [&](auto const& entry) {
                return (entry.first * reach).has_value();
            });
            checkLevelGhostOwnershipOf(patchBox, patch->getGlobalId(), ownershipOf(*patch), nearby,
                                       ghosts);
        }
    }


    inline auto to_string(auto const& id)
    {
        std::stringstream patchID;
        patchID << id;
        return patchID.str();
    }

    template<typename GridLayout, typename ResMan, typename Action, typename... Args>
    void visitLevel(SAMRAI_Types::level_t& level, ResMan& resman, Action&& action, Args&&... args)
    {
        for (auto& patch : level)
        {
            auto guard        = resman.setOnPatch(*patch, args...);
            GridLayout layout = layoutFromPatch<GridLayout>(*patch);
            action(layout, to_string(patch->getGlobalId()),
                   static_cast<std::size_t>(level.getLevelNumber()));
        }
    }



    template<typename GridLayout, typename ResMan, typename Action, typename... Args>
    void visitHierarchy(SAMRAI::hier::PatchHierarchy& hierarchy, ResMan& resman, Action&& action,
                        int minLevel, int maxLevel, Args&&... args)
    {
        for (int iLevel = minLevel; iLevel < hierarchy.getNumberOfLevels() && iLevel <= maxLevel;
             ++iLevel)
        {
            visitLevel<GridLayout>(*hierarchy.getPatchLevel(iLevel), resman,
                                   std::forward<Action>(action), std::forward<Args>(args)...);
        }
    }


    template<std::size_t dim>
    auto boxesPerRankOn(auto const& level)
    {
        auto const& mapping      = level.getProcessorMapping();
        auto const& global_boxes = level.getBoxes();

        std::vector<std::vector<core::Box<int, dim>>> boxes_per_rank(mpi::size());
        assert(global_boxes.size() == level.getGlobalNumberOfPatches());

        auto gbox_iter = global_boxes.begin();
        for (int i = 0; i < level.getGlobalNumberOfPatches(); ++i, ++gbox_iter)
            boxes_per_rank[mapping.getProcessorAssignment(i)].emplace_back(
                phare_box_from<dim>(*gbox_iter));

        return boxes_per_rank;
    }



    template<typename Action>
    void onLevels(auto& hierarchy, Action&& action, std::size_t const minlvl = 0,
                  std::size_t const maxlvl = MAX_LEVEL_IDX)
    {
        if (hierarchy.getNumberOfLevels() < 1)
            throw std::runtime_error("Hierarchy must have a level");

        std::size_t const hier_levels = hierarchy.getNumberOfLevels() - 1; // size vs index
        std::size_t const max         = hier_levels < maxlvl ? hier_levels : maxlvl;

        for (std::size_t ilvl = minlvl; ilvl <= max; ++ilvl)
            if (auto lvl = hierarchy.getPatchLevel(ilvl))
                action(*lvl);
    }


    /* This function differs from the one above in that the "orMissing(int ilvl)" function will be
       executed when the level does not exist in the hierarchy at the current time, but we want to
       do something anyway for that "index".
    */
    void onLevels(auto& hierarchy, auto&& onLevel, auto&& orMissing, std::size_t const minlvl,
                  std::size_t const maxlvl)
    {
        if (hierarchy.getNumberOfLevels() < 1)
            throw std::runtime_error("Hierarchy must have a level");

        std::size_t const hier_levels   = hierarchy.getNumberOfLevels();
        std::size_t const last_existing = hier_levels - 1;
        std::size_t const max_existing  = std::min(maxlvl, last_existing);

        for (std::size_t ilvl = minlvl; ilvl <= max_existing; ++ilvl)
            onLevel(*hierarchy.getPatchLevel(ilvl));

        for (std::size_t ilvl = std::max(minlvl, hier_levels); ilvl <= maxlvl; ++ilvl)
            orMissing(ilvl);
    }



} // namespace amr
} // namespace PHARE

#endif // UTILS_HPP
