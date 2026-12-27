#ifndef PHARE_CORE_NUMERICS_ION_UPDATER_LEVEL_GHOST_CELLS_HPP
#define PHARE_CORE_NUMERICS_ION_UPDATER_LEVEL_GHOST_CELLS_HPP

#include "core/utilities/box/box.hpp"
#include "core/utilities/point/point.hpp"

#include <array>
#include <cstddef>
#include <optional>
#include <vector>

namespace PHARE::core
{
/**
 * @brief The level ghost cells of a patch: the cells of its particle ghost box that no patch of
 * its level covers.
 *
 * nonLevelGhostBoxes is the patch box plus the parts of its particle ghost box covered by
 * same-level neighbours, periodic images included (amr::makeNonLevelGhostBoxFor).
 *
 * The ion updater counts the cells outside a non periodic physical boundary as level ghost
 * cells. A fill from the coarser level never covers them (they belong to the physical boundary
 * condition), so the particles made from the coarser level are restricted to domainClip, the
 * level's physical domain extended without bound along periodic directions.
 */
template<std::size_t dim>
struct LevelGhostCells
{
    using Box_t = Box<int, dim>;

    Box_t ghostBox;
    std::vector<Box_t> nonLevelGhostBoxes;
    std::optional<Box_t> domainClip{};

    template<typename Cell>
    bool contains(Cell const& cell) const
    {
        auto const point = Point<int, dim>{cell};
        return isIn(point, ghostBox) and !isIn(point, nonLevelGhostBoxes)
               and (!domainClip or isIn(point, *domainClip));
    }
};

} // namespace PHARE::core

#endif
