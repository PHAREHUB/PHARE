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
 *
 * Only the edges lying on the wall are set. The ghost edges beyond it keep the values of the
 * condition registered for E on the wall (antisymmetric, as for a wall at rest): nothing reads
 * them, Faraday's law only using the edges of the domain.
 *
 * A motion that follows the contours of B_n (a twist) leaves B_n unchanged: its electric field
 * derives from a potential, E_t = -grad_t(phi). Built as above, the curl of E on the wall only
 * vanishes to the order of the scheme and B_n drifts. When the potential is given, E on each edge
 * is instead the difference of phi between the two nodes of the edge: its circulation around
 * every face of the wall is zero to round-off and B_n does not change. The same holds across AMR
 * levels, a coarse edge holding the mean of the fine edges it is made of.
 */
template<typename VecFieldT, typename GridLayoutT>
class LineTiedElectricField
{
public:
    static constexpr std::size_t dimension = GridLayoutT::dimension;
    using wall_velocity_type               = WallVelocity<dimension>;

    using potential_type = initializer::SpaceTimeFunction<dimension>;

    explicit LineTiedElectricField(std::shared_ptr<wall_velocity_type const> wallVelocity,
                                   std::shared_ptr<potential_type const> potential = nullptr)
        : wallVelocity_{std::move(wallVelocity)}
        , potential_{std::move(potential)}
    {
    }

    NO_DISCARD bool hasPotential() const { return static_cast<bool>(potential_); }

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

        if (potential_)
        {
            setFromPotential_(E[t1], t1, direction, side, gridLayout, time);
            setFromPotential_(E[t2], t2, direction, side, gridLayout, time);
            return;
        }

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
    // the nodes of a tangential component of E lying on the wall
    static auto onWall_(auto const& Et, Direction const direction, Side const side,
                        GridLayoutT const& gridLayout)
    {
        std::size_t const iNormal = static_cast<std::size_t>(direction);
        auto wall                 = gridLayout.domainBoxFor(Et);
        auto const iWall          = side == Side::Lower ? wall.lower[iNormal] : wall.upper[iNormal];
        wall.lower[iNormal]       = iWall;
        wall.upper[iNormal]       = iWall;
        return wall;
    }

    // E along iAlong = -(phi at the upper node of the edge - phi at its lower node) / mesh size
    void setFromPotential_(auto& Et, std::size_t const iAlong, Direction const direction,
                           Side const side, GridLayoutT const& gridLayout, double const time) const
    {
        auto const wall = onWall_(Et, direction, side, gridLayout);

        if (iAlong >= dimension) // nothing varies along this component
        {
            for_each_point(wall, [&](auto const& index) { Et(index) = 0.; });
            return;
        }

        double const d = gridLayout.meshSize()[iAlong];
        std::array<std::vector<double>, dimension> lower, upper;
        for (std::size_t dir = 0; dir < dimension; ++dir)
        {
            lower[dir].reserve(wall.size());
            upper[dir].reserve(wall.size());
        }
        for_each_point(wall, [&](auto const& index) {
            // the edge centre: half a cell from each of its two nodes
            auto const x = gridLayout.fieldNodeCoordinates(Et, gridLayout.localToAMR(index));
            for (std::size_t dir = 0; dir < dimension; ++dir)
            {
                lower[dir].push_back(dir == iAlong ? x[dir] - 0.5 * d : x[dir]);
                upper[dir].push_back(dir == iAlong ? x[dir] + 0.5 * d : x[dir]);
            }
        });
        auto const phiLower = evaluateAt<dimension>(*potential_, lower, time);
        auto const phiUpper = evaluateAt<dimension>(*potential_, upper, time);

        std::size_t iNode = 0;
        for_each_point(wall, [&](auto const& index) {
            Et(index) = -(phiUpper[iNode] - phiLower[iNode]) / d;
            ++iNode;
        });
    }

    void setOnWall_(auto& Et, auto const& u, double const sign, std::size_t const iAverage,
                    auto const& B1n, auto const& B0n, Direction const direction, Side const side,
                    GridLayoutT const& gridLayout, double const time) const
    {
        auto const wall = onWall_(Et, direction, side, gridLayout);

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
    std::shared_ptr<potential_type const> potential_;
};

} // namespace PHARE::core

#endif // PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_LINE_TIED_ELECTRIC_FIELD_HPP
