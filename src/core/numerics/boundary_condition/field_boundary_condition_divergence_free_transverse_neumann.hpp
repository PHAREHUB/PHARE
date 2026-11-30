#ifndef PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_FIELD_BOUNDARY_CONDITION_DIVERGENCE_FREE_TRANSVERSE_NEUMANN_HPP
#define PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_FIELD_BOUNDARY_CONDITION_DIVERGENCE_FREE_TRANSVERSE_NEUMANN_HPP

#include "core/boundary/boundary_defs.hpp"
#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/utilities/box/box_spans.hpp"
#include "core/numerics/boundary_condition/divergence_free_transverse_common.hpp"
#include "core/numerics/boundary_condition/field_boundary_condition.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace PHARE::core
{
/**
 * @brief Boundary condition for the magnetic field B that enforces zero normal derivative on the
 * transverse components and sets the normal component so that the numerical divergence of B is
 * zero.
 *
 * On the transverse components the ghost value mirrors the first interior value (zero normal
 * gradient): B(index) = B(mirror), or, on request, is the odd reflection about the extrapolated
 * wall value (see the constructor). The normal component is then set so that div B = 0.
 *
 * @warning Only valid for vector fields with the same centering as the magnetic field.
 *
 * @tparam VecFieldT Type of the vector field.
 * @tparam GridLayoutT Grid layout configuration.
 *
 */
template<typename VecFieldT, typename GridLayoutT>
class FieldBoundaryConditionDivergenceFreeTransverseNeumann
    : public IFieldBoundaryCondition<VecFieldT, GridLayoutT>
{
public:
    using Super                = IFieldBoundaryCondition<VecFieldT, GridLayoutT>;
    using tensor_quantity_type = Super::tensor_quantity_type;
    using field_type           = Super::field_type;

    static constexpr std::size_t dimension = Super::dimension;
    static constexpr std::size_t N         = Super::N;
    static_assert(
        N == 3,
        "Divergence-free transverse Neumann boundary condition only applies to vector fields.");

    FieldBoundaryConditionDivergenceFreeTransverseNeumann() = default;

    /**
     * @param oddAboutWallValue the transverse ghosts are the odd reflection of the interior about
     * the wall value extrapolated from the first two interior cells, B_wall = (3 B_0 - B_1) / 2:
     * B(ghost) = 2 B_wall - B(mirror), instead of the mirror value. The reconstructed transverse
     * field is then continuous across the wall and equals B_wall there, as the velocity ghost
     * 2u - v of a no-slip wall reconstructs to u. Used by line-tied walls, where the copied
     * ghost would hide the tension built between the wall and the first cell centre.
     */
    explicit FieldBoundaryConditionDivergenceFreeTransverseNeumann(bool const oddAboutWallValue)
        : oddAboutWallValue_{oddAboutWallValue}
    {
    }

    FieldBoundaryConditionDivergenceFreeTransverseNeumann(
        FieldBoundaryConditionDivergenceFreeTransverseNeumann const&)
        = default;
    FieldBoundaryConditionDivergenceFreeTransverseNeumann&
    operator=(FieldBoundaryConditionDivergenceFreeTransverseNeumann const&)
        = default;
    FieldBoundaryConditionDivergenceFreeTransverseNeumann(
        FieldBoundaryConditionDivergenceFreeTransverseNeumann&&)
        = default;
    FieldBoundaryConditionDivergenceFreeTransverseNeumann&
    operator=(FieldBoundaryConditionDivergenceFreeTransverseNeumann&&)
        = default;

    FieldBoundaryConditionType getType() const override
    {
        return FieldBoundaryConditionType::DivergenceFreeTransverseNeumann;
    }

    void apply(VecFieldT& vecField, BoundaryLocation const boundaryLocation,
               Box<std::uint32_t, dimension> const& localGhostBox, GridLayoutT const& gridLayout,
               [[maybe_unused]] double const time) override
    {
        Direction const direction = getDirection(boundaryLocation);
        Side const side           = getSide(boundaryLocation);
        std::size_t const iNormal = static_cast<std::size_t>(direction);

        auto fields = vecField.components();

        assert(gridLayout.centering(vecField) == gridLayout.centering(tensor_quantity_type::B));

        // transverse components: zero normal gradient, B(index) = B(mirror)
        for_N<N>([&](auto iTransverse) {
            if (static_cast<std::size_t>(iTransverse) != iNormal)
            {
                field_type& Bc = std::get<iTransverse>(fields);

                // iNormal < dimension always holds: the std::min is a no-op that only lets GCC
                // prove the index is in bounds, otherwise the 1D instantiation (centering array of
                // size 1) triggers a false-positive -Werror=array-bounds in optimized builds.
                QtyCentering const centering = GridLayoutT::centering(
                    Bc.physicalQuantity())[std::min(iNormal, dimension - 1)];
                auto fieldBox = gridLayout.toFieldBox(localGhostBox, Bc.physicalQuantity());

                for_each_point(fieldBox, [&](auto const& index) {
                    auto const mirrorIndex
                        = gridLayout.boundaryMirrored(direction, side, centering, index);
                    Bc(index) = Bc(mirrorIndex);
                    if (!oddAboutWallValue_)
                        return;
                    // odd reflection about the wall value extrapolated from the first two
                    // interior cells: B_wall = (3 B_0 - B_1) / 2, B(ghost) = 2 B_wall - B(mirror)
                    auto const first = gridLayout.boundaryMirrored(
                        direction, side, centering, closestGhost_(index, iNormal, side, gridLayout,
                                                                  centering));
                    auto second = first;
                    second[iNormal]
                        = side == Side::Lower ? second[iNormal] + 1 : second[iNormal] - 1;
                    double const wall = 1.5 * Bc(first) - 0.5 * Bc(second);
                    Bc(index)         = 2. * wall - Bc(mirrorIndex);
                });
            }
        });

        // set the normal component so the discrete divergence of B is zero, given the transverse
        // ghosts filled above (shared with the transverse-Dirichlet condition).
        applyDivergenceFreeNormalComponent<dimension>(fields, iNormal, side, gridLayout,
                                                      localGhostBox);
    }

private:
    // the ghost point next to the wall on the line of `index` along the normal
    static auto closestGhost_(auto index, std::size_t const iNormal, Side const side,
                              GridLayoutT const& gridLayout, QtyCentering const centering)
    {
        auto const d = static_cast<Direction>(iNormal);
        index[iNormal] = side == Side::Lower ? gridLayout.physicalStartIndex(centering, d) - 1
                                             : gridLayout.physicalEndIndex(centering, d) + 1;
        return index;
    }

    bool oddAboutWallValue_ = false;
}; // class FieldBoundaryConditionDivergenceFreeTransverseNeumann

} // namespace PHARE::core
#endif // PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_FIELD_BOUNDARY_CONDITION_DIVERGENCE_FREE_TRANSVERSE_NEUMANN_HPP
