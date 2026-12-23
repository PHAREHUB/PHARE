#ifndef PHARE_AMR_SOLVERS_SOLVER_MHD_FIELD_EVOLVERS_HPP
#define PHARE_AMR_SOLVERS_SOLVER_MHD_FIELD_EVOLVERS_HPP


#include "core/numerics/time_integrator_utils.hpp"
#include "core/numerics/finite_volume_euler/finite_volume_euler.hpp"
#include "core/numerics/constrained_transport/non_ideal_electric_field.hpp"
#include "core/numerics/constrained_transport/upwind_constrained_transport.hpp"
#include "core/numerics/primite_conservative_converter/to_primitive_converter.hpp"
#include "core/numerics/point_values_handler/point_value_converter.hpp"

#include "amr/resources_manager/amr_utils.hpp"

#include "solver_field_evolvers.hpp"

namespace PHARE::solver
{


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
            core_type{layout}(gamma, state.rho, state.rhoV, state.B, state.Etot, state.V, state.P);
        }
    }

    void pointValuesOnShrinkedGhostBox(auto& state, double const gamma, std::uint32_t const shrink)
    {
        auto& rm = *model.resourcesManager;
        for (auto& patch : rm.enumerate(level, state))
        {
            auto const layout = amr::layoutFromPatch<GridLayout>(*patch);
            core_type{layout}.pointValuesOnShrinkedGhostBox(gamma, state.rho, state.rhoV, state.B,
                                                            state.Etot, state.V, state.P, shrink);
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
        for (auto& patch : rm.enumerate(level, ct_state, non_ideal_electric_state, state, fluxes))
        {
            auto const layout = amr::layoutFromPatch<GridLayout>(*patch);
            core_type finite_volume_method{info, layout};
            finite_volume_method(ct_state, non_ideal_electric_state, state, fluxes);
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

    void operator()(auto& state, auto& statenew, auto& fluxes, double const dt)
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

    explicit NonIdealElectricFieldTransformer(level_t& level, Model& model, info_type const& info,
                                              bool const pointValues = false)
        : level{level}
        , model{model}
        , info{info}
        , pointValues{pointValues}
    {
    }

    void operator()(auto& non_ideal_electric_state, auto& mhd_state)
    {
        auto& rm = *model.resourcesManager;
        for (auto& patch : rm.enumerate(level, non_ideal_electric_state, mhd_state))
        {
            auto const layout = amr::layoutFromPatch<GridLayout>(*patch);
            core_type{info, layout, pointValues}(non_ideal_electric_state, mhd_state);
        }
    }

    level_t& level;
    Model& model;
    info_type const& info;
    bool const pointValues;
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

    void operator()(auto& ct_state, auto& non_ideal_electric_state, auto& mhd_state, auto& E)
    {
        auto& rm = *model.resourcesManager;
        for (auto& patch : rm.enumerate(level, ct_state, non_ideal_electric_state, mhd_state, E))
        {
            auto const layout = amr::layoutFromPatch<GridLayout>(*patch);
            core_type{info, layout}(ct_state, non_ideal_electric_state, mhd_state, E);
        }
    }


    level_t& level;
    Model& model;
    info_type const info;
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

template<typename Model>
class PointValueTransformer
{
    using GridLayout = Model::gridlayout_type;
    using level_t    = Model::amr_types::level_t;
    using core_type  = core::PointValueConverter<GridLayout>;

public:
    explicit PointValueTransformer(level_t& level, auto& model,
                                   core::ConversionLimiterInfo const& limiter = {})
        : level{level}
        , model{model}
        , limiter{limiter}
    {
    }

    // Flags the troubled cells of each patch in pointValues.troubled. The detector reads the
    // primitives of the cell averages: pointValues.V and P hold them meanwhile, until the
    // point-value primitives overwrite them.
    void detectTroubledCells(auto& pointValues, auto& state, double const gamma)
    {
        auto& rm = *model.resourcesManager;
        for (auto& patch : rm.enumerate(level, pointValues, state))
        {
            auto const layout = amr::layoutFromPatch<GridLayout>(*patch);
            core::ToPrimitiveConverter<GridLayout>{layout}(
                gamma, state.rho, state.rhoV, state.B, state.Etot, pointValues.V, pointValues.P);
            core::TroubledCellDetector<GridLayout>{layout, limiter}(
                state.rho, pointValues.V, pointValues.P, pointValues.sensed, pointValues.troubled);
        }
    }

    void toPointValues(auto& pointValues, auto& state, double const newTime)
    {
        auto& rm = *model.resourcesManager;
        for (auto& patch : rm.enumerate(level, pointValues, state))
        {
            auto const layout = amr::layoutFromPatch<GridLayout>(*patch);
            core_type{layout, limiter}.toPointValues(pointValues, state);
        }
        TimeSetter{level, model, newTime}(pointValues.rho, pointValues.rhoV, pointValues.Etot,
                                          pointValues.B);
    }

    void fluxesToAverages(auto& pointValues, auto& fluxes, auto& E)
    {
        auto& rm = *model.resourcesManager;
        for (auto& patch : rm.enumerate(level, pointValues, fluxes, E))
        {
            auto const layout = amr::layoutFromPatch<GridLayout>(*patch);
            core_type{layout}.fluxesToAverages(pointValues, fluxes, E);
        }
    }

private:
    level_t& level;
    Model& model;
    core::ConversionLimiterInfo limiter;
};

template<typename Model>
PointValueTransformer(typename Model::amr_types::level_t&, Model&) -> PointValueTransformer<Model>;


template<typename Model>
struct Dispatchers : FieldEvolverDispatchers<Model>
{
    using GridLayout = Model::gridlayout_type;

    // Ampere_t and Faraday_t inherited from FieldEvolverDispatchers<Model>

    using ToPrimitiveConverter_t = ToPrimitiveTransformer<Model>;

    template<typename FVMethodStrategy>
    using FVMethod_t = FVMethodTransformer<Model, FVMethodStrategy>;

    using FiniteVolumeEuler_t = FiniteVolumeEulerTransformer<Model>;

    using NonIdealElectricField_t = NonIdealElectricFieldTransformer<Model>;

    template<template<typename> typename Reconstruction>
    using ConstrainedTransport_t
        = ConstrainedTransportTransformer<GridLayout, Model, Reconstruction>;

    using RKUtils_t    = RKUtilsTransformer<Model>;
    using PointValue_t = PointValueTransformer<Model>;
};



}; // namespace PHARE::solver

#endif // PHARE_AMR_SOLVERS_SOLVER_MHD_FIELD_EVOLVERS_HPP
