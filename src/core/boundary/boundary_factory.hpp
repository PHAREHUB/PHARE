#ifndef PHARE_CORE_BOUNDARY_BOUNDARY_FACTORY
#define PHARE_CORE_BOUNDARY_BOUNDARY_FACTORY

#include "core/boundary/boundary.hpp"
#include "core/boundary/boundary_defs.hpp"
#include "core/data/field/field_traits.hpp"
#include "core/data/vecfield/vecfield.hpp"
#include "core/models/external_field_updater.hpp"
#include "core/models/quantities/mhd_quantities.hpp"
#include "core/numerics/primite_conservative_converter/to_conservative_converter.hpp"

#include "initializer/data_provider.hpp"
#include "initializer/dict_utils.hpp"

#include <array>
#include <concepts>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace PHARE::core
{

template<typename T>
concept IsMHDQuantity = std::same_as<T, MHDQuantity>;

/**
 * @brief Contains all the recipes to create a boundary object according to the desired
 * type of physical boundary (reflective, open, ...). It extracts all the necessary data from
 * the input data dict associated to the boundary (value of physical quantities on the boundary for
 * an Inflow condition for instance), and create the right boundary conditions associated to each
 * physical quantity that requires one.
 *
 * @tparam GridLayoutT The type for the grid layout.
 */
template<typename GridLayoutT, IsField FieldT>
class BoundaryFactory
{
public:
    using physical_quantity_type    = decltype(GridLayoutT::options.field_options)::Quantity;
    using field_type                = FieldT;
    using boundary_type             = Boundary<GridLayoutT, FieldT>;
    using boundary_ptr_type         = std::unique_ptr<boundary_type>;
    using scalar_quantity_list_type = std::vector<typename physical_quantity_type::Scalar>;
    using vector_quantity_list_type = std::vector<typename physical_quantity_type::Vector>;
    using external_field_updater_type
        = IExternalFieldUpdater<VecField<FieldT, physical_quantity_type>, GridLayoutT>;

    static constexpr std::size_t dimension = GridLayoutT::dimension;

    using primitive_condition_type      = boundary_type::primitive_condition_type;
    using line_tied_electric_field_type = boundary_type::line_tied_electric_field_type;
    using wall_velocity_type            = WallVelocity<dimension>;

    BoundaryFactory() = delete;

    /**
     * @brief Create a boundary with the type indicated in the input dict, and register to it all
     * corresponding field boundary conditions.
     *
     * @param location The location of the boundary.
     * @param dict Input dictionnary related to the boundary.
     * @param scalars Scalar quantities for which it is necessary to register a field boundary
     *                condition.
     * @param vectors Vector quantities for which it is necessary to register a field boundary
     *                condition.
     * @param gamma Heat capacity ratio, used to compute the inflow total energy.
     * @param externalFieldUpdater Updater of the external field B0, null when there is none. When
     *                             set, the inflow conditions on B1 and Etot1 are built from
     *                             @f$B_{in} - B_0@f$.
     *
     * @return A unique pointer to the created @c Boundary object.
     */
    static boundary_ptr_type
    create(BoundaryLocation location, initializer::PHAREDict const& dict,
           scalar_quantity_list_type const& scalars, vector_quantity_list_type const& vectors,
           double const gamma                                                       = 0.0,
           std::shared_ptr<external_field_updater_type> const& externalFieldUpdater = nullptr)
    {
        BoundaryType const type = cppdict::get_value(dict, "type", BoundaryType::None);
        _model_menu_type const quantities{scalars, vectors};

        // initialize the boundary
        boundary_ptr_type boundary = std::make_unique<boundary_type>(type, location);

        // register the right boundary condition per physical quantity following the boundary type
        switch (type)
        {
            case BoundaryType::None: register_none_conditions_(boundary, quantities); break;
            case BoundaryType::Reflective:
                register_reflective_conditions_(boundary, quantities);
                break;
            case BoundaryType::SuperMagnetofastInflow:
                register_inflow_conditions_(boundary, dict, quantities, gamma,
                                            externalFieldUpdater);
                break;
            case BoundaryType::Open: register_open_conditions_(boundary, quantities); break;
            case BoundaryType::LineTied:
                register_line_tied_conditions_(boundary, dict, quantities);
                break;
            default: throw std::runtime_error("Boundary type not implemented.");
        }
        return boundary;
    }

private:
    /** @brief Utility struct to group scalar and vector quantities together */
    struct _model_menu_type
    {
        scalar_quantity_list_type const& scalars;
        vector_quantity_list_type const& vectors;
    };


    /** @brief Register no-op (None) conditions so a "none" boundary leaves ghosts untouched
     * rather than falling through to another type or throwing "condition not found". */
    static void register_none_conditions_(boundary_ptr_type& boundary,
                                          _model_menu_type const& quantities)
    {
        for (auto const quantity : quantities.scalars)
            boundary->template registerFieldCondition<FieldBoundaryConditionType::None>(quantity);
        for (auto const quantity : quantities.vectors)
            boundary->template registerFieldCondition<FieldBoundaryConditionType::None>(quantity);
    }

    /** @brief Register boundary conditions to make a reflective boundary */
    static void register_reflective_conditions_(boundary_ptr_type& boundary,
                                                _model_menu_type const& quantities)
    {
        if constexpr (!IsMHDQuantity<physical_quantity_type>)
            throw std::runtime_error(
                "Reflective boundary type is only supported by the MHD model.");
        else
        {
            for (auto const quantity : quantities.scalars)
            {
                boundary->template registerFieldCondition<FieldBoundaryConditionType::Neumann>(
                    quantity);
            }
            for (auto const quantity : quantities.vectors)
            {
                switch (quantity)
                {
                    case (physical_quantity_type::Vector::B1):
                        // Fill outside-domain B ghosts with a divergence-free transverse Neumann
                        // extrapolation of the interior field.
                        boundary->template registerFieldCondition<
                            FieldBoundaryConditionType::DivergenceFreeTransverseNeumann>(quantity);
                        break;
                    case (physical_quantity_type::Vector::E):
                        boundary->template registerFieldCondition<
                            FieldBoundaryConditionType::AntiSymmetric>(quantity);
                        break;
                    case (physical_quantity_type::Vector::rhoV):
                        boundary->template registerFieldCondition<
                            FieldBoundaryConditionType::Symmetric>(quantity);
                        break;
                    default:
                        boundary->template registerFieldCondition<FieldBoundaryConditionType::None>(
                            quantity);
                        break;
                }
            }
            boundary->setPrimitiveCondition(
                std::make_shared<primitive_condition_type>(GhostVelocity::FreeSlip));
        }
    }

    /** @brief Register boundary conditions to make a line-tied wall.
     *
     *  The wall is a perfect conductor heavy enough not to feel the plasma: the plasma sticks to
     *  it (no-slip) and the field lines are frozen in it. It is at rest, or moves along itself at
     *  the velocity given under "velocity", three user functions of space and time. The no-slip
     *  velocity and the pressure are set by the primitive condition; the momentum condition below
     *  only serves where the primitive one is not applied, and is exact for a wall at rest. The
     *  tangential electric field vanishes on a wall at rest and is the ideal one, -u x B, on a
     *  moving wall, so that in both cases the footpoints of the field lines follow the wall.
     *  If the motion follows the contours of the normal magnetic field, the user may give under
     *  "potential" the potential this electric field derives from: the normal field on the wall
     *  is then kept to round-off.
     */
    static void register_line_tied_conditions_(boundary_ptr_type& boundary,
                                               initializer::PHAREDict const& data,
                                               _model_menu_type const& quantities)
    {
        if constexpr (!IsMHDQuantity<physical_quantity_type>)
            throw std::runtime_error("LineTied boundary type is only supported by the MHD model.");
        else
        {
            for (auto const quantity : quantities.scalars)
                boundary->template registerFieldCondition<FieldBoundaryConditionType::Neumann>(
                    quantity);

            for (auto const quantity : quantities.vectors)
            {
                switch (quantity)
                {
                    case (physical_quantity_type::Vector::B1):
                        // odd reflection about the extrapolated wall value: the tension at
                        // the wall is that of the field at the wall, not of the first cell
                        boundary->template registerFieldCondition<
                            FieldBoundaryConditionType::DivergenceFreeTransverseNeumann>(
                            quantity, /*oddAboutWallValue=*/true);
                        break;
                    case (physical_quantity_type::Vector::E):
                        boundary->template registerFieldCondition<
                            FieldBoundaryConditionType::AntiSymmetric>(quantity);
                        break;
                    case (physical_quantity_type::Vector::rhoV):
                        boundary->template registerFieldCondition<
                            FieldBoundaryConditionType::Dirichlet>(
                            quantity, std::array<double, 3>{0., 0., 0.},
                            DirichletExtrapolation::Linear);
                        break;
                    default:
                        boundary->template registerFieldCondition<FieldBoundaryConditionType::None>(
                            quantity);
                        break;
                }
            }

            std::shared_ptr<wall_velocity_type const> wallVelocity;
            if (data.contains("velocity"))
                wallVelocity = std::make_shared<wall_velocity_type const>(
                    initializer::parseDimXYZType<initializer::SpaceTimeFunction<dimension>, 3>(
                        data, "velocity"));

            // the potential of the electric field of the wall motion, for motions that have one
            std::shared_ptr<initializer::SpaceTimeFunction<dimension> const> potential;
            if (data.contains("potential"))
            {
                if (!wallVelocity)
                    throw std::runtime_error(
                        "BoundaryFactory: a LineTied 'potential' comes with a 'velocity'.");
                potential = std::make_shared<initializer::SpaceTimeFunction<dimension> const>(
                    data["potential"].template to<initializer::SpaceTimeFunction<dimension>>());
            }

            boundary->setPrimitiveCondition(
                std::make_shared<primitive_condition_type>(GhostVelocity::NoSlip, wallVelocity));
            if (wallVelocity)
                boundary->setLineTiedElectricField(
                    std::make_shared<line_tied_electric_field_type>(wallVelocity, potential));
        }
    }

    /** @brief Register boundary conditions to make an open boundary */
    static void register_open_conditions_(boundary_ptr_type& boundary,
                                          _model_menu_type const& quantities)
    {
        if constexpr (!IsMHDQuantity<physical_quantity_type>)
            throw std::runtime_error("Open boundary type is only supported by the MHD model.");
        else
        {
            for (auto const quantity : quantities.scalars)
            {
                switch (quantity)
                {
                    case (physical_quantity_type::Scalar::rho):
                    case (physical_quantity_type::Scalar::Etot1):
                        boundary
                            ->template registerFieldCondition<FieldBoundaryConditionType::Neumann>(
                                quantity);
                        break;
                    default:
                        boundary->template registerFieldCondition<FieldBoundaryConditionType::None>(
                            quantity);
                }
            }
            for (auto const quantity : quantities.vectors)
            {
                switch (quantity)
                {
                    case (physical_quantity_type::Vector::rhoV):
                        boundary
                            ->template registerFieldCondition<FieldBoundaryConditionType::Neumann>(
                                quantity);
                        break;
                    case (physical_quantity_type::Vector::B1):
                        boundary->template registerFieldCondition<
                            FieldBoundaryConditionType::DivergenceFreeTransverseNeumann>(quantity);
                        break;
                    default:
                        boundary->template registerFieldCondition<FieldBoundaryConditionType::None>(
                            quantity);
                        break;
                }
            }
            boundary->setPrimitiveCondition(
                std::make_shared<primitive_condition_type>(GhostVelocity::ZeroGradient));
        }
    }

    /** @brief Register boundary conditions to make a super-magnetofast inflow boundary.
     *
     *  Density, momentum and total energy are imposed, the latter being computed from the
     *  prescribed inflow state (density, velocity, B, pressure). The magnetic field is imposed
     *  through the motional electric field E = -v x B on the boundary, and its ghosts are filled
     *  with the inflow B by a divergence-free transverse Dirichlet condition. B is the total field:
     *  with an external field B0, the evolved B1 and Etot1 ghosts are built from B - B0.
     */
    static void register_inflow_conditions_(
        boundary_ptr_type& boundary, initializer::PHAREDict const& data,
        _model_menu_type const& quantities, double const gamma,
        std::shared_ptr<external_field_updater_type> const& externalFieldUpdater)
    {
        if constexpr (!IsMHDQuantity<physical_quantity_type>)
            throw std::runtime_error(
                "SuperMagnetofastInflow boundary type is only supported by the MHD model.");
        else
        {
            if (!(gamma > 1.0))
                throw std::runtime_error(
                    "BoundaryFactory: a heat capacity ratio > 1 is required for "
                    "SuperMagnetofastInflow boundaries, got "
                    + std::to_string(gamma) + ".");

            if (!data.contains("B"))
                throw std::runtime_error(
                    "BoundaryFactory: SuperMagnetofastInflow requires the magnetic field 'B'.");

            auto const rho  = data["density"].template to<double>();
            auto const P    = data["pressure"].template to<double>();
            auto const v    = initializer::parseDimXYZType<double, 3>(data, "velocity");
            auto const B    = initializer::parseDimXYZType<double, 3>(data, "B");
            auto const Etot = eosPToEtot(gamma, rho, v[0], v[1], v[2], B[0], B[1], B[2], P);

            for (auto const quantity : quantities.scalars)
            {
                switch (quantity)
                {
                    case (physical_quantity_type::Scalar::rho):
                        boundary->template registerFieldCondition<
                            FieldBoundaryConditionType::Dirichlet>(
                            quantity, rho, DirichletExtrapolation::Constant);
                        break;
                    case (physical_quantity_type::Scalar::Etot1):
                        if (externalFieldUpdater)
                            boundary->template registerFieldCondition<
                                FieldBoundaryConditionType::Etot1FromInflowState>(
                                quantity, gamma, rho, v, B, P, externalFieldUpdater);
                        else
                            boundary->template registerFieldCondition<
                                FieldBoundaryConditionType::Dirichlet>(
                                quantity, Etot, DirichletExtrapolation::Constant);
                        break;
                    default:
                        boundary->template registerFieldCondition<FieldBoundaryConditionType::None>(
                            quantity);
                        break;
                }
            }

            for (auto const quantity : quantities.vectors)
            {
                switch (quantity)
                {
                    case (physical_quantity_type::Vector::rhoV):
                        boundary->template registerFieldCondition<
                            FieldBoundaryConditionType::Dirichlet>(
                            quantity, vToRhoV(rho, v), DirichletExtrapolation::Constant);
                        break;
                    case (physical_quantity_type::Vector::B1):
                        if (externalFieldUpdater)
                            boundary->template registerFieldCondition<
                                FieldBoundaryConditionType::B1FromTotalDirichlet>(
                                quantity, B, externalFieldUpdater);
                        else
                            boundary->template registerFieldCondition<
                                FieldBoundaryConditionType::DivergenceFreeTransverseDirichlet>(
                                quantity, B, DirichletExtrapolation::Constant);
                        break;
                    case (physical_quantity_type::Vector::E):
                        boundary->template registerFieldCondition<
                            FieldBoundaryConditionType::Dirichlet>(
                            quantity,
                            std::array<double, 3>{v[2] * B[1] - v[1] * B[2],
                                                  v[0] * B[2] - v[2] * B[0],
                                                  v[1] * B[0] - v[0] * B[1]},
                            DirichletExtrapolation::Constant);
                        break;
                    default:
                        boundary->template registerFieldCondition<FieldBoundaryConditionType::None>(
                            quantity);
                        break;
                }
            }
        }
    }
};

} // namespace PHARE::core

#endif // PHARE_CORE_BOUNDARY_BOUNDARY_FACTORY
