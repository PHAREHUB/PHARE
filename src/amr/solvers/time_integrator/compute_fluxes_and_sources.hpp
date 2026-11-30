#ifndef PHARE_CORE_NUMERICS_TIME_INTEGRATOR_COMPUTE_FLUXES_AND_SOURCES_HPP
#define PHARE_CORE_NUMERICS_TIME_INTEGRATOR_COMPUTE_FLUXES_AND_SOURCES_HPP

#include "amr/solvers/solver_mhd_field_evolvers.hpp"

#include "core/numerics/godunov_fluxes/godunov_utils.hpp"
#include "core/numerics/constrained_transport/upwind_constrained_transport_utils.hpp"

#include "initializer/data_provider.hpp"

#include <cassert>

namespace PHARE::solver
{
template<typename FVMethodStrategy, typename MHDModel>
class ComputeFluxesAndSources
{
    using level_t = MHDModel::level_t;
    // using Layout        = MHDModel::gridlayout_type;
    using Dispatchers_t = Dispatchers<MHDModel>;

    using Ampere_t = Dispatchers_t::Ampere_t;

    using FVMethod_t     = Dispatchers_t::template FVMethod_t<FVMethodStrategy>;
    using FVMethodInfo_t = FVMethod_t::info_type;

    template<typename T>
    using Rec = FVMethod_t::template Rec<T>;

    using ConstrainedTransport_t     = Dispatchers_t::template ConstrainedTransport_t<Rec>;
    using ConstrainedTransportInfo_t = ConstrainedTransport_t::info_type;

    using NonIdealElectricField_t = Dispatchers_t::NonIdealElectricField_t;
    using NonIdealInfo_t          = NonIdealElectricField_t::info_type;

    using ToPrimitiveConverter_t    = Dispatchers_t::ToPrimitiveConverter_t;
    using ToConservativeConverter_t = Dispatchers_t::ToConservativeConverter_t;
    using ExternalFieldSource_t     = Dispatchers_t::ExternalFieldSource_t;
    using PrimitiveBoundary_t       = Dispatchers_t::PrimitiveBoundary_t;
    using LineTiedElectricField_t   = Dispatchers_t::LineTiedElectricField_t;

    using VecField    = MHDModel::vecfield_type;
    using Equations_t = FVMethod_t::Equations_t;


public:
    ComputeFluxesAndSources(PHARE::initializer::PHAREDict const& dict)
        : fVMethodInfo_{FVMethodInfo_t::FROM(dict["fv_method"])}
        , nonIdealInfo_{NonIdealInfo_t::FROM(dict["fv_method"])}
        , constrainedTransportInfo_{ConstrainedTransportInfo_t::FROM(dict["constrained_transport"])}
        , to_primitive_gamma_{dict["to_primitive"]["heat_capacity_ratio"]}
        , to_conservative_gamma_{dict["to_conservative"]["heat_capacity_ratio"]}
    {
        // eta/nu are duplicated into both info structs
        assert(nonIdealInfo_.eta == constrainedTransportInfo_.eta
               && nonIdealInfo_.nu == constrainedTransportInfo_.nu);
    }

    /**
     * @param stateTime the time of @p state, at which time-dependent boundary conditions (a moving
     * wall) are taken. It differs from @p newTime, the time stamped on the data, at every
     * Runge-Kutta stage but the one starting from the end-of-step state.
     */
    void operator()(MHDModel& model, auto& state, auto& fluxes, auto& sources, auto& bc,
                    level_t& level, double const newTime, double const stateTime)
    {
        ToPrimitiveConverter_t{level, model}(state, to_primitive_gamma_);
        PrimitiveBoundary_t{level, model}(state, stateTime);
        TimeSetter{level, model, newTime}(state.rho, state.rhoV, state.Etot1, state.V, state.P);

        if (nonIdealInfo_.isNonIdeal)
        {
            Ampere_t{level, model}(state.B1, state.J);
            TimeSetter{level, model, newTime}(state.B1, state.J);
            NonIdealElectricField_t{level, model, nonIdealInfo_}(non_ideal_electric_state_, state);
        }

        FVMethod_t{level, model, fVMethodInfo_}(ct_, non_ideal_electric_state_, state, fluxes);
        TimeSetter{level, model, newTime}(state.rho, state.V, state.P, state.J);

        // unecessary if we decide to store both primitive and conservative variables
        ToConservativeConverter_t{level, model}(state, to_conservative_gamma_);
        TimeSetter{level, model, newTime}(state.rho, state.V, state.P, state.rhoV, state.Etot1);

        ConstrainedTransport_t{level, model,
                               constrainedTransportInfo_}(ct_, non_ideal_electric_state_, state);

        bc.fillElectricGhosts(state.E, level, newTime);
        LineTiedElectricField_t{level, model}(state, stateTime);
        ExternalFieldSource_t{level, model}(state, sources);
    }

    void registerResources(MHDModel& model)
    {
        model.resourcesManager->registerResources(ct_);
        model.resourcesManager->registerResources(non_ideal_electric_state_);
    }

    void allocate(MHDModel& model, auto& patch, double const allocateTime) const
    {
        model.resourcesManager->allocate(ct_, patch, allocateTime);
        model.resourcesManager->allocate(non_ideal_electric_state_, patch, allocateTime);
    }

private:
    FVMethodInfo_t fVMethodInfo_;
    NonIdealInfo_t nonIdealInfo_;
    ConstrainedTransportInfo_t constrainedTransportInfo_;

    core::UpwindConstrainedTransportState<VecField> ct_{};
    core::NonIdealElectricFieldState<VecField> non_ideal_electric_state_{nonIdealInfo_.isNonIdeal};
    double to_primitive_gamma_;
    double to_conservative_gamma_;
};
} // namespace PHARE::solver

#endif
