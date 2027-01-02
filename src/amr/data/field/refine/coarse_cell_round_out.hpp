#ifndef PHARE_AMR_COARSE_CELL_ROUND_OUT_HPP
#define PHARE_AMR_COARSE_CELL_ROUND_OUT_HPP

#include "core/def.hpp"
#include "phare_mpi.hpp" // IWYU pragma: keep

#include "core/data/grid/gridlayoutdefs.hpp"

#include <SAMRAI/hier/Box.h>

#include <array>
#include <cstddef>

namespace PHARE::amr
{
/**
 * @brief The whole-coarse-cell invariant of magnetic prolongation, and the helpers enforcing it.
 *
 * Magnetic prolongation (ratio 2) runs in two stages: stage 1 fills every fine face of the region
 * from the coarse level, then postprocessRefine adds a divergence-equalizing touch-up on top of
 * them. That touch-up reaches exactly one coarse cell: its correction to a face of coarse cell C
 * reads only the fine faces inside C, every one of them written by stage 1.
 *
 * Hence the invariant: the region a magnetic prolongation runs over must be a union of whole
 * coarse cells, so that every touch-up input is in the region and was written. SAMRAI fill
 * boxes do not satisfy it: a recursive schedule's coarse-interpolation temporary plus its ring of
 * d_max_stencil_width cells can cut a coarse cell in half.
 *
 * A cell box is a union of whole coarse cells in a direction iff its lower index is even and its
 * upper index is odd. The corresponding field box, per direction, is
 *   - dual  : rows  2I .. 2J+1  (lower even, upper odd)
 *   - primal: nodes 2I .. 2J+2  (lower even, upper even)
 *
 * Parity is tested with `% 2 != 0`, not `== 1`: AMR indices are signed and routinely negative, and
 * `i % 2` is -1 there.
 */

NO_DISCARD constexpr bool isOddIndex(int const i)
{
    return i % 2 != 0;
}

NO_DISCARD constexpr int roundDownToEven(int const i)
{
    return isOddIndex(i) ? i - 1 : i;
}

NO_DISCARD constexpr int roundUpToOddIndex(int const i)
{
    return isOddIndex(i) ? i : i + 1;
}

NO_DISCARD constexpr int roundUpToEvenIndex(int const i)
{
    return isOddIndex(i) ? i + 1 : i;
}


//! smallest union of whole coarse cells containing the given cell box
template<std::size_t dim>
NO_DISCARD SAMRAI::hier::Box roundCellBoxOutToCoarseCells(SAMRAI::hier::Box box)
{
    for (std::size_t d = 0; d < dim; ++d)
    {
        auto const dir = static_cast<SAMRAI::hier::Box::dir_t>(d);
        box.setLower(dir, roundDownToEven(box.lower(dir)));
        box.setUpper(dir, roundUpToOddIndex(box.upper(dir)));
    }
    return box;
}


//! largest union of whole coarse cells inside the given cell box
template<std::size_t dim>
NO_DISCARD SAMRAI::hier::Box roundCellBoxInToCoarseCells(SAMRAI::hier::Box box)
{
    for (std::size_t d = 0; d < dim; ++d)
    {
        auto const dir = static_cast<SAMRAI::hier::Box::dir_t>(d);
        box.setLower(dir, roundUpToEvenIndex(box.lower(dir)));
        box.setUpper(dir, roundUpToOddIndex(box.upper(dir) - 1));
    }
    return box;
}


//! the same round-out expressed on a field box, i.e. the field box of the rounded-out cell box
template<std::size_t dim>
NO_DISCARD SAMRAI::hier::Box
roundFieldBoxOutToCoarseCells(SAMRAI::hier::Box box,
                              std::array<core::QtyCentering, dim> const& centering)
{
    for (std::size_t d = 0; d < dim; ++d)
    {
        auto const dir = static_cast<SAMRAI::hier::Box::dir_t>(d);
        box.setLower(dir, roundDownToEven(box.lower(dir)));
        box.setUpper(dir, centering[d] == core::QtyCentering::primal
                              ? roundUpToEvenIndex(box.upper(dir))
                              : roundUpToOddIndex(box.upper(dir)));
    }
    return box;
}


/**
 * @brief Does this cell box consist of whole coarse cells, i.e. does it satisfy the invariant?
 *
 * Checking the region once is equivalent to checking every index in it: if the region is a union
 * of whole coarse cells, the coarse cell of every fine face it contains is inside it too.
 */
template<std::size_t dim>
NO_DISCARD bool isWholeCoarseCells(SAMRAI::hier::Box const& box)
{
    for (std::size_t d = 0; d < dim; ++d)
    {
        auto const dir = static_cast<SAMRAI::hier::Box::dir_t>(d);
        if (isOddIndex(box.lower(dir)) or not isOddIndex(box.upper(dir)))
            return false;
    }
    return true;
}


/**
 * @brief True for the quantities whose copies into a coarse-interpolation temporary must cover
 * whole coarse cells: the B components.
 *
 * The divB touch-up on a temporary reads whole coarse cells, but the temporary's edge can cut a
 * coarse cell in half. If B were copied only up to that edge, the faces beyond it would be
 * interpolated from the next coarser level, while a neighbouring temporary holds same-level
 * copies of them, and the two touch-ups would write different values to the shared fine faces.
 */
template<typename PhysicalQuantity>
NO_DISCARD constexpr bool copiesWholeCoarseCells(PhysicalQuantity const qty)
{
    if constexpr (requires { PhysicalQuantity::Bx; })
        return qty == PhysicalQuantity::Bx or qty == PhysicalQuantity::By
               or qty == PhysicalQuantity::Bz;
    else
        return false;
}


} // namespace PHARE::amr

#endif // PHARE_AMR_COARSE_CELL_ROUND_OUT_HPP
