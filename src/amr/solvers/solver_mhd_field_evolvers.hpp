#ifndef PHARE_AMR_SOLVERS_SOLVER_MHD_FIELD_EVOLVERS_HPP
#define PHARE_AMR_SOLVERS_SOLVER_MHD_FIELD_EVOLVERS_HPP


#include "core/numerics/time_integrator_utils.hpp"
#include "core/numerics/finite_volume_euler/finite_volume_euler.hpp"
#include "core/numerics/constrained_transport/non_ideal_electric_field.hpp"
#include "core/numerics/constrained_transport/upwind_constrained_transport.hpp"
#include "core/numerics/primite_conservative_converter/to_primitive_converter.hpp"
#include "core/numerics/primite_conservative_converter/to_conservative_converter.hpp"

#include "amr/resources_manager/amr_utils.hpp"

#include "solver_field_evolvers.hpp"

namespace PHARE::solver
{


template<typename Model>
class ToConservativeTransformer
{
    using GridLayout = Model::gridlayout_type;
    using level_t    = Model::amr_types::level_t;
    using core_type  = core::ToConservativeConverter<GridLayout>;

public:
    explicit ToConservativeTransformer(level_t& level, auto& model)
        : level{level}
        , model{model}
    {
    }

    void operator()(auto& state, double const gamma)
    {
        auto& rm = *model.resourcesManager;
        for (auto& patch : rm.enumerate(level, state))
        {
            auto const layout = amr::layoutFromPatch<GridLayout>(*patch);
            core_type{layout, gamma}(state.rho, state.V, state.B1, state.P, state.rhoV,
                                     state.Etot1);
        }
    }

    level_t& level;
    Model& model;
};
template<typename Model>
ToConservativeTransformer(typename Model::amr_types::level_t&, Model&)
    -> ToConservativeTransformer<Model>;



template<typename Model>
class ToPrimitiveTransformer
{
    using GridLayout = Model::gridlayout_type;
    using level_t    = Model::amr_types::level_t;
    using core_type  = core::ToPrimitiveConverter<GridLayout>;

public:
    explicit ToPrimitiveTransformer(level_t& level, auto& model)
        : level{level}
        , model{model}
    {
    }

    void operator()(auto& state, double const gamma)
    {
        auto& rm = *model.resourcesManager;
        for (auto& patch : rm.enumerate(level, state))
        {
            auto const layout = amr::layoutFromPatch<GridLayout>(*patch);
            core_type{layout}(gamma, state.rho, state.rhoV, state.B1, state.Etot1, state.V,
                              state.P);
        }
    }

    level_t& level;
    Model& model;
};
template<typename Model>
ToPrimitiveTransformer(typename Model::amr_types::level_t&, Model&)
    -> ToPrimitiveTransformer<Model>;




template<typename Model, typename FVMethod>
class FVMethodTransformer
{
    using GridLayout = Model::gridlayout_type;
    using level_t    = Model::amr_types::level_t;
    using core_type  = FVMethod;

public:
    using info_type   = core_type::Info_t;
    using Equations_t = core_type::Equations_t;

    template<typename T>
    using Rec = core_type::template Rec<T>;

    explicit FVMethodTransformer(level_t& level, auto& model, info_type const& info)
        : level{level}
        , model{model}
        , info{info}
    {
    }


    void operator()(auto& ct_state, auto& non_ideal_electric_state, auto& state, auto& fluxes)
    {
        auto& rm = *model.resourcesManager;
        for (auto& patch : rm.enumerate(level, ct_state, non_ideal_electric_state, state, fluxes,
                                        model.externalFieldManager.state()))
        {
            auto const layout = amr::layoutFromPatch<GridLayout>(*patch);
            core_type finite_volume_method{info, layout};
            model.externalFieldManager.state().visitB0([&](auto const& B0) {
                finite_volume_method(ct_state, non_ideal_electric_state, state, B0, fluxes);
            });
        }
    }

    level_t& level;
    Model& model;
    info_type const& info;
};



template<typename Model>
class FiniteVolumeEulerTransformer
{
    using GridLayout = Model::gridlayout_type;
    using level_t    = Model::amr_types::level_t;
    using core_type  = core::FiniteVolumeEuler<GridLayout>;

public:
    explicit FiniteVolumeEulerTransformer(level_t& level, auto& model)
        : level{level}
        , model{model}
    {
    }

    void operator()(Model::state_type& state, Model::state_type& statenew, auto& fluxes,
                    double const dt)
    {
        auto& rm = *model.resourcesManager;
        for (auto& patch : rm.enumerate(level, state, statenew, fluxes))
        {
            auto const layout = amr::layoutFromPatch<GridLayout>(*patch);
            core_type{layout}(state, statenew, fluxes, dt);
        }
    }


    level_t& level;
    Model& model;
};
template<typename Model>
FiniteVolumeEulerTransformer(typename Model::amr_types::level_t&, Model&)
    -> FiniteVolumeEulerTransformer<Model>;




template<typename Model>
class NonIdealElectricFieldTransformer
{
    using GridLayout = Model::gridlayout_type;
    using level_t    = Model::amr_types::level_t;
    using core_type  = core::NonIdealElectricField<GridLayout>;

public:
    using info_type = core_type::Info_t;

    explicit NonIdealElectricFieldTransformer(level_t& level, Model& model, info_type const& info)
        : level{level}
        , model{model}
        , info{info}
    {
    }

    void operator()(auto& non_ideal_electric_state, auto& mhd_state)
    {
        auto& rm = *model.resourcesManager;
        for (auto& patch : rm.enumerate(level, non_ideal_electric_state, mhd_state,
                                        model.externalFieldManager.state()))
        {
            auto const layout = amr::layoutFromPatch<GridLayout>(*patch);
            model.externalFieldManager.state().visitB0([&](auto const& B0) {
                core_type{info, layout}(non_ideal_electric_state, mhd_state, B0);
            });
        }
    }

    level_t& level;
    Model& model;
    info_type const& info;
};




template<typename GridLayout, typename Model, template<typename> typename Reconstruction>
class ConstrainedTransportTransformer
{
    using level_t   = Model::amr_types::level_t;
    using core_type = core::UpwindConstrainedTransport<GridLayout, Reconstruction>;

public:
    using info_type = core_type::Info_t;

    explicit ConstrainedTransportTransformer(level_t& level, auto& model, info_type const& info)
        : level{level}
        , model{model}
        , info{info}
    {
    }

    void operator()(auto& ct_state, auto& non_ideal_electric_state, auto& mhd_state)
    {
        auto& rm = *model.resourcesManager;
        for (auto& patch : rm.enumerate(level, ct_state, non_ideal_electric_state, mhd_state,
                                        model.externalFieldManager.state()))
        {
            auto const layout = amr::layoutFromPatch<GridLayout>(*patch);
            core_type constrained_transport_{info, layout};
            model.externalFieldManager.state().visitB0([&](auto const& B0) {
                constrained_transport_(ct_state, non_ideal_electric_state, mhd_state, B0);
            });
        }
    }


    level_t& level;
    Model& model;
    info_type const info;
};




template<typename Model>
class ExternalFieldSourceTransformer
{
    using GridLayout = Model::gridlayout_type;
    using level_t    = Model::amr_types::level_t;

public:
    explicit ExternalFieldSourceTransformer(level_t& level, Model& model)
        : level{level}
        , model{model}
    {
    }

    void operator()(Model::state_type& state, auto& sources)
    {
        auto& rm       = *model.resourcesManager;
        auto& external = model.externalFieldManager.state();

        for (auto& patch : rm.enumerate(level, state, sources, external))
        {
            auto const layout = amr::layoutFromPatch<GridLayout>(*patch);
            external.visitDB0dt([&](auto const& dB0dt) {
                for (auto const c : {core::Component::X, core::Component::Y, core::Component::Z})
                {
                    auto& s        = sources.B1_source(c);
                    auto const& dc = dB0dt(c);
                    layout.evalOnBox(s, [&](auto&... args) { s(args...) = -dc(args...); });
                }

                layout.evalOnBox(sources.Etot_source, [&](auto&... args) {
                    sources.Etot_source(args...) = -dotOnCellCenter_(dB0dt, state.B1, {args...});
                });
            });
        }
    }

private:
    static auto dotOnCellCenter_(auto const& A, auto const& B,
                                 core::MeshIndex<GridLayout::dimension> index)
    {
        using Scalar = core::MHDQuantity::Scalar;

        auto const ax
            = GridLayout::template project<Scalar::Bx, Scalar::rho>(A(core::Component::X), index);
        auto const ay
            = GridLayout::template project<Scalar::By, Scalar::rho>(A(core::Component::Y), index);
        auto const az
            = GridLayout::template project<Scalar::Bz, Scalar::rho>(A(core::Component::Z), index);
        auto const bx
            = GridLayout::template project<Scalar::Bx, Scalar::rho>(B(core::Component::X), index);
        auto const by
            = GridLayout::template project<Scalar::By, Scalar::rho>(B(core::Component::Y), index);
        auto const bz
            = GridLayout::template project<Scalar::Bz, Scalar::rho>(B(core::Component::Z), index);

        return ax * bx + ay * by + az * bz;
    }

    level_t& level;
    Model& model;
};




template<typename Model>
class RKUtilsTransformer
{
    using GridLayout = Model::gridlayout_type;
    using level_t    = Model::amr_types::level_t;
    using core_type  = core::RKUtils<GridLayout>;

public:
    void operator()(Model::state_type& res, auto... pairs)
    {
        auto& rm = *model.resourcesManager;
        for (auto& patch : rm.enumerate(level, res, pairs.state...))
        {
            auto const layout = amr::layoutFromPatch<GridLayout>(*patch);
            core_type{layout}(res, pairs...);
        }
    }


    level_t& level;
    Model& model;
};


/**
 * @brief Calls fn(location, boundary) for each domain boundary the patch touches, lower
 * directions first.
 *
 * A ghost cell beyond several boundaries (an edge or a corner of the domain) belongs to the
 * highest direction: conditions applied in this order on the whole ghost slab of each boundary
 * leave it with the value of that direction, whose mirror cell was set by the lower ones.
 */
template<typename BoundaryManager>
void forEachTouchedBoundary(SAMRAI::hier::Patch const& patch, BoundaryManager const& boundaries,
                            std::size_t const dimension, auto&& fn)
{
    auto const geometry = patch.getPatchGeometry();
    for (std::size_t d = 0; d < dimension; ++d)
        for (int side = 0; side < 2; ++side)
        {
            if (!geometry->getTouchesRegularBoundary(static_cast<int>(d), side))
                continue;
            auto const location = static_cast<core::BoundaryLocation>(2 * d + side);
            if (auto const* boundary = boundaries.getBoundary(location))
                fn(location, *boundary);
        }
}


/**
 * @brief Applies the boundary conditions on the primitive variables (velocity and pressure) in
 * the ghost cells beyond the domain boundaries, once those variables are computed.
 */
template<typename Model>
class PrimitiveBoundaryTransformer
{
    using GridLayout = Model::gridlayout_type;
    using level_t    = Model::amr_types::level_t;

    constexpr static auto dimension = GridLayout::dimension;

public:
    explicit PrimitiveBoundaryTransformer(level_t& level, Model& model)
        : level{level}
        , model{model}
    {
    }

    void operator()(auto& state, double const time)
    {
        if (!model.boundaryManager)
            return;

        auto& rm = *model.resourcesManager;
        for (auto& patch : rm.enumerate(level, state))
        {
            auto const layout = amr::layoutFromPatch<GridLayout>(*patch);
            forEachTouchedBoundary(*patch, *model.boundaryManager, dimension,
                                   [&](auto const location, auto const& boundary) {
                                       if (auto const* condition = boundary.getPrimitiveCondition())
                                           condition->apply(state.V, state.P, location,
                                                            ghostSlab_(layout, location), layout,
                                                            time);
                                   });
        }
    }

private:
    // the cell-centered ghost cells of the patch lying beyond a boundary, local indexes
    static auto ghostSlab_(GridLayout const& layout, core::BoundaryLocation const location)
    {
        constexpr auto dual = core::QtyCentering::dual;

        core::Box<std::uint32_t, dimension> slab;
        for (std::size_t d = 0; d < dimension; ++d)
        {
            auto const direction = static_cast<core::Direction>(d);
            slab.lower[d]        = layout.ghostStartIndex(dual, direction);
            slab.upper[d]        = layout.ghostEndIndex(dual, direction);
        }

        auto const normal = core::getDirection(location);
        auto const n      = static_cast<std::size_t>(normal);
        if (core::getSide(location) == core::Side::Lower)
            slab.upper[n] = layout.physicalStartIndex(dual, normal) - 1;
        else
            slab.lower[n] = layout.physicalEndIndex(dual, normal) + 1;
        return slab;
    }

    level_t& level;
    Model& model;
};
template<typename Model>
PrimitiveBoundaryTransformer(typename Model::amr_types::level_t&, Model&)
    -> PrimitiveBoundaryTransformer<Model>;


/**
 * @brief Imposes the electric field of the moving line-tied walls on the edges lying on them,
 * once the electric field of the scheme is computed.
 */
template<typename Model>
class LineTiedElectricFieldTransformer
{
    using GridLayout = Model::gridlayout_type;
    using level_t    = Model::amr_types::level_t;

    constexpr static auto dimension = GridLayout::dimension;

public:
    explicit LineTiedElectricFieldTransformer(level_t& level, Model& model)
        : level{level}
        , model{model}
    {
    }

    void operator()(auto& state, double const time)
    {
        if (!model.boundaryManager)
            return;

        auto& rm       = *model.resourcesManager;
        auto& external = model.externalFieldManager.state();
        for (auto& patch : rm.enumerate(level, state, external))
        {
            auto const layout = amr::layoutFromPatch<GridLayout>(*patch);
            forEachTouchedBoundary(
                *patch, *model.boundaryManager, dimension,
                [&](auto const location, auto const& boundary) {
                    if (auto const* wallField = boundary.getLineTiedElectricField())
                        external.visitB0([&](auto const& B0) {
                            wallField->apply(state.E, state.B1, B0, location, layout, time);
                        });
                });
        }
    }

private:
    level_t& level;
    Model& model;
};
template<typename Model>
LineTiedElectricFieldTransformer(typename Model::amr_types::level_t&, Model&)
    -> LineTiedElectricFieldTransformer<Model>;


template<typename Model>
struct Dispatchers : FieldEvolverDispatchers<Model>
{
    using GridLayout = Model::gridlayout_type;

    // Ampere_t and Faraday_t inherited from FieldEvolverDispatchers<Model>

    using ToPrimitiveConverter_t    = ToPrimitiveTransformer<Model>;
    using ToConservativeConverter_t = ToConservativeTransformer<Model>;

    template<typename FVMethodStrategy>
    using FVMethod_t = FVMethodTransformer<Model, FVMethodStrategy>;

    using FiniteVolumeEuler_t = FiniteVolumeEulerTransformer<Model>;

    using NonIdealElectricField_t = NonIdealElectricFieldTransformer<Model>;

    using ExternalFieldSource_t = ExternalFieldSourceTransformer<Model>;

    using PrimitiveBoundary_t        = PrimitiveBoundaryTransformer<Model>;
    using LineTiedElectricField_t    = LineTiedElectricFieldTransformer<Model>;

    template<template<typename> typename Reconstruction>
    using ConstrainedTransport_t
        = ConstrainedTransportTransformer<GridLayout, Model, Reconstruction>;

    using RKUtils_t = RKUtilsTransformer<Model>;
};



}; // namespace PHARE::solver

#endif // PHARE_AMR_SOLVERS_SOLVER_MHD_FIELD_EVOLVERS_HPP
