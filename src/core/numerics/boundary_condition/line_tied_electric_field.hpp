#ifndef PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_LINE_TIED_ELECTRIC_FIELD_HPP
#define PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_LINE_TIED_ELECTRIC_FIELD_HPP

#include "core/boundary/boundary_defs.hpp"
#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/data/vecfield/vecfield_component.hpp"
#include "core/numerics/boundary_condition/primitive_boundary_condition.hpp"
#include "core/utilities/box/box.hpp"
#include "core/utilities/box/box_spans.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

namespace PHARE::core
{
/**
 * @brief Electric field on a line-tied wall that moves at a prescribed tangential velocity u.
 *
 * Field lines are frozen in the wall, so the tangential electric field on it is the ideal one,
 *
 *     E_t = -(u x B_n n)_t,    i.e.   E_t1 = -u_t2 B_n,   E_t2 = +u_t1 B_n
 *
 * with (n, t1, t2) the normal and the two tangential directions in cyclic order, and B_n the total
 * normal magnetic field on the wall. It is set on the edges lying on the wall, where Faraday's law
 * reads it to advance B_n on the wall and the tangential field of the first cell: whatever the
 * scheme computed there (upwind and resistive terms included) is replaced, so that the footpoints
 * of the field lines move with the wall and nothing else.
 *
 * B_n sits on the wall faces. It is brought to an edge by the average of the two faces sharing
 * that edge.
 */
template<typename VecFieldT, typename GridLayoutT>
class LineTiedElectricField
{
public:
    static constexpr std::size_t dimension = GridLayoutT::dimension;
    using wall_velocity_type               = WallVelocity<dimension>;

    explicit LineTiedElectricField(std::shared_ptr<wall_velocity_type const> wallVelocity)
        : wallVelocity_{std::move(wallVelocity)}
    {
    }

    /**
     * @param E electric field, already computed on the patch
     * @param B1 evolved magnetic field
     * @param B0 external magnetic field (or a zero vecfield)
     * @param boundaryLocation the wall, which the patch of @p gridLayout must touch
     */
    void apply(VecFieldT& E, auto const& B1, auto const& B0,
               BoundaryLocation const boundaryLocation, GridLayoutT const& gridLayout,
               double const time) const
    {
        Direction const direction = getDirection(boundaryLocation);
        Side const side           = getSide(boundaryLocation);
        std::size_t const iNormal = static_cast<std::size_t>(direction);
        std::size_t const t1      = (iNormal + 1) % 3;
        std::size_t const t2      = (iNormal + 2) % 3;

        auto const normal = static_cast<Component>(iNormal);
        auto const& B1n   = B1(normal);
        auto const& B0n   = B0(normal);

        // E_t1 = -u_t2 <B_n>_t2  and  E_t2 = +u_t1 <B_n>_t1
        setOnWall_(E[t1], (*wallVelocity_)[t2], -1., t2, B1n, B0n, direction, side, gridLayout,
                   time);
        setOnWall_(E[t2], (*wallVelocity_)[t1], +1., t1, B1n, B0n, direction, side, gridLayout,
                   time);
    }

private:
    void setOnWall_(auto& Et, auto const& u, double const sign, std::size_t const iAverage,
                    auto const& B1n, auto const& B0n, Direction const direction, Side const side,
                    GridLayoutT const& gridLayout, double const time) const
    {
        std::size_t const iNormal = static_cast<std::size_t>(direction);

        // the nodes of this component lying on the wall
        auto wall = gridLayout.domainBoxFor(Et);
        auto const iWall = side == Side::Lower ? wall.lower[iNormal] : wall.upper[iNormal];
        wall.lower[iNormal] = iWall;
        wall.upper[iNormal] = iWall;

        std::array<std::vector<double>, dimension> nodes;
        for (auto& coordinate : nodes)
            coordinate.reserve(wall.size());
        for_each_point(wall, [&](auto const& index) {
            auto const amrIndex = gridLayout.localToAMR(index);
            auto const x        = gridLayout.fieldNodeCoordinates(Et, amrIndex);
            for (std::size_t d = 0; d < dimension; ++d)
                nodes[d].push_back(x[d]);
        });
        auto const velocity = evaluateAt<dimension>(u, nodes, time);

        std::size_t iNode = 0;
        for_each_point(wall, [&](auto const& index) {
            double Bn = B1n(index) + B0n(index);
            if (iAverage < dimension)
            {
                auto previous = index;
                previous[iAverage] -= 1;
                Bn = 0.5 * (Bn + B1n(previous) + B0n(previous));
            }
            Et(index) = sign * velocity[iNode] * Bn;
            ++iNode;
        });
    }

    std::shared_ptr<wall_velocity_type const> wallVelocity_;
};

} // namespace PHARE::core

#endif // PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_LINE_TIED_ELECTRIC_FIELD_HPP
