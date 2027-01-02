#ifndef PHARE_AMR_WHOLE_COARSE_CELLS_HPP
#define PHARE_AMR_WHOLE_COARSE_CELLS_HPP

#include "core/def.hpp"
#include "phare_mpi.hpp" // IWYU pragma: keep

#include <SAMRAI/hier/Box.h>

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
 * boxes do not satisfy it: the edge of a recursive schedule's coarse-interpolation temporary can
 * cut a coarse cell in half. MagneticCompositeRefiner::coarseStencilWidth keeps such cells beyond
 * what a prolongation reads, and the touch-up leaves them out.
 *
 * A cell box is a union of whole coarse cells in a direction iff its lower index is even and its
 * upper index is odd.
 *
 * Parity is tested with `% 2 != 0`, not `== 1`: AMR indices are signed and routinely negative, and
 * `i % 2` is -1 there.
 */

NO_DISCARD constexpr bool isOddIndex(int const i)
{
    return i % 2 != 0;
}

NO_DISCARD constexpr int roundDownToOddIndex(int const i)
{
    return isOddIndex(i) ? i : i - 1;
}

NO_DISCARD constexpr int roundUpToEvenIndex(int const i)
{
    return isOddIndex(i) ? i + 1 : i;
}


//! largest union of whole coarse cells inside the given cell box
template<std::size_t dim>
NO_DISCARD SAMRAI::hier::Box roundCellBoxInToCoarseCells(SAMRAI::hier::Box box)
{
    for (std::size_t d = 0; d < dim; ++d)
    {
        auto const dir = static_cast<SAMRAI::hier::Box::dir_t>(d);
        box.setLower(dir, roundUpToEvenIndex(box.lower(dir)));
        box.setUpper(dir, roundDownToOddIndex(box.upper(dir)));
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


} // namespace PHARE::amr

#endif // PHARE_AMR_WHOLE_COARSE_CELLS_HPP
