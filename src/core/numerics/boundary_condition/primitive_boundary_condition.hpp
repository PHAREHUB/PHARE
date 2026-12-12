#ifndef PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_PRIMITIVE_BOUNDARY_CONDITION_HPP
#define PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_PRIMITIVE_BOUNDARY_CONDITION_HPP

#include "core/boundary/boundary_defs.hpp"
#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/def.hpp"
#include "core/utilities/box/box.hpp"
#include "core/utilities/box/box_spans.hpp"
#include "core/utilities/point/point.hpp"
#include "core/utilities/span.hpp"

#include "initializer/data_provider.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace PHARE::core
{
/** @brief The velocity of a moving wall, one user function of space and time per component. */
template<std::size_t dimension>
using WallVelocity = std::array<initializer::SpaceTimeFunction<dimension>, 3>;


/** @brief Values of a user function of space and time at a list of points. */
template<std::size_t dimension>
std::vector<double> evaluateAt(initializer::SpaceTimeFunction<dimension> const& f,
                               std::array<std::vector<double>, dimension> const& coords,
                               double const time)
{
    auto const values
        = std::apply([&](auto const&... xyz) { return f(make_span(xyz)..., time); }, coords);
    if (!values)
        throw std::runtime_error("user function returned no values");
    if (values->size() != coords[0].size())
        throw std::runtime_error("user function returned " + std::to_string(values->size())
                                 + " values, expected " + std::to_string(coords[0].size()));
    return {values->data(), values->data() + values->size()};
}


/** @brief How the velocity is continued in the ghost cells beyond a boundary. */
enum class GhostVelocity : std::uint8_t {
    ZeroGradient, //!< copy of the mirror cell
    FreeSlip,     //!< normal component reversed, tangential components copied
    NoSlip        //!< normal component reversed, tangential components 2 u_wall - mirror
};


/**
 * @brief Boundary condition on the primitive variables of a fluid: velocity and pressure.
 *
 * The conserved momentum and energy are each filled in the ghost cells by their own rule, which
 * sees one quantity only. The pressure deduced from them there is what is left of the ghost energy
 * once the ghost kinetic and magnetic energies are removed, and it has no reason to be the
 * pressure of the mirror cell, nor even to be positive when the magnetic field varies along the
 * normal. This condition is applied once the primitive variables are computed, and decides them
 * directly: the ghost pressure is the pressure of the mirror cell, and the ghost velocity follows
 * @c GhostVelocity.
 *
 * With @c GhostVelocity::NoSlip the fluid sticks to the wall, which moves at the given wall
 * velocity, or stays at rest if none is given. The wall velocity is evaluated on the wall, at the
 * foot of each ghost cell.
 */
template<typename FieldT, typename VecFieldT, typename GridLayoutT>
class PrimitiveBoundaryCondition
{
public:
    static constexpr std::size_t dimension = GridLayoutT::dimension;
    using wall_velocity_type               = WallVelocity<dimension>;
    using box_type                         = Box<std::uint32_t, dimension>;

    explicit PrimitiveBoundaryCondition(GhostVelocity const ghostVelocity,
                                        std::shared_ptr<wall_velocity_type const> wallVelocity
                                        = nullptr)
        : ghostVelocity_{ghostVelocity}
        , wallVelocity_{std::move(wallVelocity)}
    {
        if (wallVelocity_ and ghostVelocity_ != GhostVelocity::NoSlip)
            throw std::runtime_error("a wall velocity is only meaningful for a no-slip wall");
    }

    NO_DISCARD GhostVelocity ghostVelocity() const { return ghostVelocity_; }
    NO_DISCARD bool isDriven() const { return static_cast<bool>(wallVelocity_); }

    /**
     * @brief Set the velocity and the pressure in the ghost cells of @p localGhostBox.
     *
     * @param V velocity, already computed in the mirror cells
     * @param P pressure, already computed in the mirror cells
     * @param boundaryLocation the boundary, which the patch of @p gridLayout must touch
     * @param localGhostBox cell-centered box of ghost cells beyond that boundary, local indexes
     * @param gridLayout layout of the patch
     * @param time time at which the wall velocity is taken
     */
    void apply(VecFieldT& V, FieldT& P, BoundaryLocation const boundaryLocation,
               box_type const& localGhostBox, GridLayoutT const& gridLayout,
               double const time) const
    {
        Direction const direction = getDirection(boundaryLocation);
        Side const side           = getSide(boundaryLocation);
        std::size_t const iNormal = static_cast<std::size_t>(direction);

        auto const mirrorOf = [&](auto const& ghost) {
            return gridLayout.boundaryMirrored(direction, side, QtyCentering::dual, ghost);
        };

        auto const wall = wallVelocityAtFeet_(localGhostBox, mirrorOf, iNormal, gridLayout, time);

        std::size_t iGhost = 0;
        for_each_point(localGhostBox, [&](auto const& ghost) {
            auto const mirror = mirrorOf(ghost);
            P(ghost)          = P(mirror);
            for (std::size_t c = 0; c < 3; ++c)
            {
                auto& v = V[c];
                if (ghostVelocity_ == GhostVelocity::ZeroGradient)
                    v(ghost) = v(mirror);
                else if (c == iNormal)
                    v(ghost) = -v(mirror);
                else if (ghostVelocity_ == GhostVelocity::FreeSlip)
                    v(ghost) = v(mirror);
                else
                    v(ghost) = (wallVelocity_ ? 2. * wall[c][iGhost] : 0.) - v(mirror);
            }
            ++iGhost;
        });
    }

private:
    // the wall velocity at the foot of each ghost cell, in the order for_each_point visits them
    auto wallVelocityAtFeet_(box_type const& localGhostBox, auto const& mirrorOf,
                             std::size_t const iNormal, GridLayoutT const& gridLayout,
                             double const time) const
    {
        std::array<std::vector<double>, 3> wall;
        if (!wallVelocity_)
            return wall;

        std::array<std::vector<double>, dimension> feet;
        for (auto& coordinate : feet)
            coordinate.reserve(localGhostBox.size());

        for_each_point(localGhostBox, [&](auto const& ghost) {
            auto const xGhost = gridLayout.cellCenteredCoordinates(gridLayout.localToAMR(ghost));
            auto const xMirror
                = gridLayout.cellCenteredCoordinates(gridLayout.localToAMR(mirrorOf(ghost)));
            for (std::size_t d = 0; d < dimension; ++d)
                feet[d].push_back(d == iNormal ? 0.5 * (xGhost[d] + xMirror[d]) : xGhost[d]);
        });

        for (std::size_t c = 0; c < 3; ++c)
            if (c != iNormal)
                wall[c] = evaluateAt<dimension>((*wallVelocity_)[c], feet, time);
        return wall;
    }

    GhostVelocity ghostVelocity_;
    std::shared_ptr<wall_velocity_type const> wallVelocity_;
};

} // namespace PHARE::core

#endif // PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_PRIMITIVE_BOUNDARY_CONDITION_HPP
