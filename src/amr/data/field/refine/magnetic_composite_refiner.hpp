#ifndef PHARE_MAGNETIC_COMPOSITE_REFINER_HPP
#define PHARE_MAGNETIC_COMPOSITE_REFINER_HPP


#include "phare_mpi.hpp" // IWYU pragma: keep

#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/utilities/numeric.hpp"

#include "coarse_cell_round_out.hpp"
#include "composite_field_refiner.hpp"
#include "field_refiner_kernel.hpp"

#include <SAMRAI/hier/Box.h>
#include <SAMRAI/hier/IntVector.h>

#include <array>
#include <cstddef>
#include <memory>
#include <stdexcept>


namespace PHARE::amr
{

/**
 * @brief Stage 1 of the Balsara divB-free B prolongation: fill every fine face of a B
 * component from its own coarse faces.
 *
 * Per component the fill is the composite one (composite_field_refiner.hpp): the primal-even
 * direction (collocated with coarse) an exact copy, primal-odd (a new fine face) a half-point
 * interpolation, the dual directions the ±¼ child ladder. This stage makes no divB claim — stage
 * 2, the cross-component touch-up (magnetic_refine_patch_strategy.hpp), is what establishes
 * it.
 *
 * What is magnetic here, and the whole reason this is a kernel of its own rather than the plain
 * composite one, is the region gathered: stage 2 reads the shared faces of a whole coarse cell, so
 * stage 1 has to have written them.
 */
template<typename GridLayoutT, typename FieldT, std::size_t order>
class MagneticCompositeRefiner final : public IFieldRefineKernel<GridLayoutT, FieldT>
{
    static constexpr std::size_t dimension = GridLayoutT::dimension;

    using Fill = detail::CompositeFill<GridLayoutT, FieldT, order>;

public:
    void refineBox(FieldT const& sourceField, FieldT& destinationField,
                   SAMRAI::hier::Box const& intersectionBox,
                   std::array<core::QtyCentering, dimension> const& centering,
                   SAMRAI::hier::Box const& destFieldBox, SAMRAI::hier::Box const& sourceFieldBox,
                   SAMRAI::hier::IntVector const& ratio) const override
    {
        Fill::fill(sourceField, destinationField,
                   gatherRegion_(intersectionBox, centering, destFieldBox), centering, destFieldBox,
                   sourceFieldBox, ratio);
    }

    /**
     * @brief One coarse cell more than the fill reads, so that SAMRAI's temporaries hold whole
     * cells of the next coarser level wherever a prolongation reads them.
     *
     * A coarse-interpolation temporary extends this width past the cells to refine, and its edge
     * can cut a cell of the next coarser level in half. The touch-up over a cut cell would read a
     * face SAMRAI may not have copied, while a neighbouring temporary holds the copy: two patches
     * would then get different values for the same fine face. With one more cell, either the cell
     * is whole, and SAMRAI copies all its faces, or it is cut but lies beyond what the fill reads.
     */
    int coarseStencilWidth() const override { return ringWidth_; }

private:
    static constexpr int ringWidth_ = Fill::coarseStencilWidth() + 1;

    static_assert(static_cast<int>(GridLayoutT::options.field_ghost_width) >= ringWidth_,
                  "the ghost cells of a coarse-interpolation temporary must hold its ring");

    /**
     * @brief The fine region to gather for an overlap: whole coarse cells, so the stage-2 touch-up
     * finds every face it reads already written.
     *
     * A B component is primal in at most one direction, its face normal. Without one — the
     * out-of-plane components, By and Bz in 1D, Bz in 2D — the component has no interior face,
     * hence no divB neighbourhood to protect and nothing to round out.
     *
     * With one, round out to whole coarse cells (coarse_cell_round_out.hpp), then re-clip: the
     * overlap arrives already clipped to the allocation, so rounding can push it back out. Widening
     * the gather is safe because the fill writes only still-NaN fine indices, and the fine indices
     * rounded in share the coarse anchors, and the stencil reach, of those already gathered. Faces
     * a rounded B copy already wrote (copiesWholeCoarseCells) are kept, so the touch-up reads
     * same-level data wherever it exists.
     */
    static SAMRAI::hier::Box
    gatherRegion_(SAMRAI::hier::Box const& overlap,
                  std::array<core::QtyCentering, dimension> const& centering,
                  SAMRAI::hier::Box const& destFieldBox)
    {
        auto const primalCount = core::sum_from(
            centering, [](auto const c) { return c == core::QtyCentering::primal ? 1 : 0; });

        if (primalCount > 1)
            throw std::runtime_error(
                "magnetic refiner expects at most one primal (normal) direction");

        if (primalCount == 0)
            return overlap;

        return roundFieldBoxOutToCoarseCells<dimension>(overlap, centering) * destFieldBox;
    }
};


// Single-enumerator dispatch: the order is validated once in RefinementConfig::FROM.
template<typename GridLayoutT, typename FieldT>
std::unique_ptr<IFieldRefineKernel<GridLayoutT, FieldT>>
makeMagneticRefineKernel([[maybe_unused]] FieldRefinementOrder const order)
{
    return std::make_unique<MagneticCompositeRefiner<
        GridLayoutT, FieldT, static_cast<std::size_t>(FieldRefinementOrder::Linear)>>();
}


} // namespace PHARE::amr


#endif
