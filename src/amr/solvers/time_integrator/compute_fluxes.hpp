#ifndef PHARE_CORE_NUMERICS_TIME_INTEGRATOR_COMPUTE_FLUXES_HPP
#define PHARE_CORE_NUMERICS_TIME_INTEGRATOR_COMPUTE_FLUXES_HPP

#include "amr/solvers/solver_mhd_field_evolvers.hpp"

#include "core/numerics/godunov_fluxes/godunov_utils.hpp"
#include "core/numerics/constrained_transport/upwind_constrained_transport_utils.hpp"

#include "initializer/data_provider.hpp"

#include <cassert>

namespace PHARE::solver
{
template<typename FVMethodStrategy, typename MHDModel, typename PointValueApproximation>
class ComputeFluxes
{
    using level_t       = MHDModel::level_t;
    using Dispatchers_t = Dispatchers<MHDModel>;

    using FVMethod_t     = Dispatchers_t::template FVMethod_t<FVMethodStrategy>;
    using FVMethodInfo_t = FVMethod_t::info_type;

    template<typename T>
    using Rec = FVMethod_t::template Rec<T>;

    using ConstrainedTransport_t     = Dispatchers_t::template ConstrainedTransport_t<Rec>;
    using ConstrainedTransportInfo_t = ConstrainedTransport_t::info_type;

    using NonIdealElectricField_t = Dispatchers_t::NonIdealElectricField_t;
    using NonIdealInfo_t          = NonIdealElectricField_t::info_type;

    // from point values, CT and the flux averaging read the non-ideal EMF beyond the cell box
    constexpr static bool pointValues = Rec<typename MHDModel::gridlayout_type>::pointValues;

    using VecField = MHDModel::vecfield_type;


public:
    explicit ComputeFluxes(PHARE::initializer::PHAREDict const& dict)
        : fVMethodInfo_{FVMethodInfo_t::FROM(dict["fv_method"])}
        , nonIdealInfo_{NonIdealInfo_t::FROM(dict["fv_method"])}
        , constrainedTransportInfo_{ConstrainedTransportInfo_t::FROM(dict["constrained_transport"])}
        , gamma_{dict["to_primitive"]["heat_capacity_ratio"]}
    {
        // eta/nu are duplicated into both info structs
        assert(nonIdealInfo_.eta == constrainedTransportInfo_.eta
               && nonIdealInfo_.nu == constrainedTransportInfo_.nu);
    }

    // The flux pipeline runs on the approximation's point values: the state itself at second
    // order, a separate point-value state at fourth order, whose fluxes and EMF are then turned
    // back into face and edge averages.
    void operator()(MHDModel& model, auto& state, auto& fluxes, auto& bc, level_t& level,
                    double const newTime)
    {
        auto& numericalState = approximation_.averageStateToPointValues(
            model, state, level, newTime, gamma_, nonIdealInfo_.isNonIdeal);

        if (nonIdealInfo_.isNonIdeal)
        {
            NonIdealElectricField_t nonIdeal{level, model, nonIdealInfo_, pointValues};
            if constexpr (pointValues)
                nonIdeal(non_ideal_electric_state_, numericalState, state);
            else
                nonIdeal(non_ideal_electric_state_, numericalState);
        }

        FVMethod_t{level, model, fVMethodInfo_}(ct_, non_ideal_electric_state_, numericalState,
                                                fluxes);

        ConstrainedTransport_t{level, model, constrainedTransportInfo_}(
            ct_, non_ideal_electric_state_, numericalState, state.E);

        approximation_.pointValueFluxesToAverages(model, fluxes, state.E, level, newTime);

        bc.fillElectricGhosts(state.E, level, newTime);
    }

    void registerResources(MHDModel& model)
    {
        model.resourcesManager->registerResources(approximation_);
        model.resourcesManager->registerResources(ct_);
        model.resourcesManager->registerResources(non_ideal_electric_state_);
    }

    void allocate(MHDModel& model, auto& patch, double const allocateTime) const
    {
        model.resourcesManager->allocate(approximation_, patch, allocateTime);
        model.resourcesManager->allocate(ct_, patch, allocateTime);
        model.resourcesManager->allocate(non_ideal_electric_state_, patch, allocateTime);
    }

private:
    FVMethodInfo_t fVMethodInfo_;
    NonIdealInfo_t nonIdealInfo_;
    ConstrainedTransportInfo_t constrainedTransportInfo_;

    PointValueApproximation approximation_{};
    core::UpwindConstrainedTransportState<VecField> ct_{};
    core::NonIdealElectricFieldState<VecField> non_ideal_electric_state_{
        nonIdealInfo_.isNonIdeal, pointValues&& nonIdealInfo_.isHall};
    double gamma_;
};
} // namespace PHARE::solver

#endif
