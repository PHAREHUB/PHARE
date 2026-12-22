#ifndef PHARE_AMR_TAG_CELLS_HPP
#define PHARE_AMR_TAG_CELLS_HPP

#include "phare_mpi.hpp" // IWYU pragma: keep

#include "core/def.hpp"

#include <SAMRAI/hier/Box.h>
#include <SAMRAI/hier/Index.h>
#include <SAMRAI/hier/IntVector.h>

namespace PHARE::amr
{
// 1 is the value SAMRAI's gridding algorithm reads as "refine this cell"
NO_DISCARD inline bool isTagged(int const tagValue)
{
    return tagValue == 1;
}

// the cells within `width` of `cell`, itself included
NO_DISCARD inline SAMRAI::hier::Box cellsAround(SAMRAI::hier::Index const& cell,
                                                SAMRAI::hier::BlockId const& block, int const width)
{
    return SAMRAI::hier::Box::grow(SAMRAI::hier::Box{cell, cell, block},
                                   SAMRAI::hier::IntVector{cell.getDim(), width});
}

} // namespace PHARE::amr

#endif
