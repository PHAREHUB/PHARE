#ifndef PHARE_CORE_NUMERICS_TIME_INTEGRATOR_COMPUTE_FLUXES_HPP
#define PHARE_CORE_NUMERICS_TIME_INTEGRATOR_COMPUTE_FLUXES_HPP

#include "amr/solvers/solver_mhd_field_evolvers.hpp"

#include "core/models/options/mhd_options_def.hpp"
#include "core/numerics/godunov_fluxes/godunov_fluxes.hpp"
#include "core/numerics/godunov_fluxes/godunov_utils.hpp"
#include "core/numerics/reconstructions/reconstruction_scheme.hpp"
#include "core/numerics/constrained_transport/upwind_constrained_transport_utils.hpp"
#include "core/utilities/meta/enum_meta.hpp"

#include "initializer/data_provider.hpp"

#include <cassert>
#include <stdexcept>
#include <string>

namespace PHARE::solver
{
template<typename FVMethodStrategies, typename MHDModel>
class ComputeFluxes
{
    using level_t = MHDModel::level_t;
    // using Layout        = MHDModel::gridlayout_type;
    using Dispatchers_t = Dispatchers<MHDModel>;

    using Ampere_t = Dispatchers_t::Ampere_t;

    using FVMethodInfo_t             = core::GodunovInfo;
    using ConstrainedTransportInfo_t = core::UpwindConstrainedTransportInfo;

    using Scheme_t = FVMethodStrategies::Scheme_t;

    using NonIdealElectricField_t = Dispatchers_t::NonIdealElectricField_t;
    using NonIdealInfo_t          = NonIdealElectricField_t::info_type;

    using ToPrimitiveConverter_t    = Dispatchers_t::ToPrimitiveConverter_t;
    using ToConservativeConverter_t = Dispatchers_t::ToConservativeConverter_t;

    using VecField = MHDModel::vecfield_type;

    static MHDOpts::RiemannSolverType riemannFrom_(PHARE::initializer::PHAREDict const& dict)
    {
        auto const value = dict["riemann"].template to<int>();
        if (value < 0 or value >= static_cast<int>(MHDOpts::RiemannSolverType::count))
            throw std::runtime_error("Error - unknown MHD Riemann solver " + std::to_string(value));
        return static_cast<MHDOpts::RiemannSolverType>(value);
    }

    static Scheme_t schemeFrom_(PHARE::initializer::PHAREDict const& dict)
    {
        Scheme_t const scheme{
            static_cast<MHDOpts::ReconstructionScheme>(dict["reconstruction"].template to<int>())};
        core::ConstexprLift<Scheme_t>::lift(scheme);
        return scheme;
    }


public:
    ComputeFluxes(PHARE::initializer::PHAREDict const& dict)
        : fVMethodInfo_{FVMethodInfo_t::FROM(dict["fv_method"])}
        , nonIdealInfo_{NonIdealInfo_t::FROM(dict["fv_method"])}
        , constrainedTransportInfo_{ConstrainedTransportInfo_t::FROM(dict["constrained_transport"])}
        , scheme_{schemeFrom_(dict["fv_method"])}
        , riemann_{riemannFrom_(dict["fv_method"])}
        , to_primitive_gamma_{dict["to_primitive"]["heat_capacity_ratio"]}
        , to_conservative_gamma_{dict["to_conservative"]["heat_capacity_ratio"]}
    {
        // eta/nu are duplicated into both info structs
        assert(nonIdealInfo_.eta == constrainedTransportInfo_.eta
               && nonIdealInfo_.nu == constrainedTransportInfo_.nu);
    }

    void operator()(MHDModel& model, auto& state, auto& fluxes, auto& bc, level_t& level,
                    double const newTime)
    {
        ToPrimitiveConverter_t{level, model}(state, to_primitive_gamma_);
        TimeSetter{level, model, newTime}(state.rho, state.rhoV, state.Etot, state.V, state.P);

        if (nonIdealInfo_.isNonIdeal)
        {
            Ampere_t{level, model}(state.B, state.J);
            TimeSetter{level, model, newTime}(state.B, state.J);
            NonIdealElectricField_t{level, model, nonIdealInfo_}(non_ideal_electric_state_, state);
        }

        core::Constexprifier{scheme_, riemann_}(
            [&]<MHDOpts::ReconstructionScheme scheme, MHDOpts::RiemannSolverType riemann>() {
                using FVMethod_t = Dispatchers_t::template FVMethod_t<
                    typename FVMethodStrategies::template strategy<scheme, riemann>>;
                FVMethod_t{level, model, fVMethodInfo_}(ct_, non_ideal_electric_state_, state,
                                                        fluxes);
            });
        TimeSetter{level, model, newTime}(state.rho, state.V, state.P, state.J);

        // unecessary if we decide to store both primitive and conservative variables
        ToConservativeConverter_t{level, model}(state, to_conservative_gamma_);
        TimeSetter{level, model, newTime}(state.rho, state.V, state.P, state.rhoV, state.Etot);

        core::Constexprifier{scheme_}([&]<MHDOpts::ReconstructionScheme scheme>() {
            using ConstrainedTransport_t = Dispatchers_t::template ConstrainedTransport_t<
                core::ReconstructionOf<scheme>::template type>;
            ConstrainedTransport_t{level, model, constrainedTransportInfo_}(
                ct_, non_ideal_electric_state_, state);
        });

        bc.fillElectricGhosts(state.E, level, newTime);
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
    Scheme_t const scheme_;
    MHDOpts::RiemannSolverType const riemann_;

    core::UpwindConstrainedTransportState<VecField> ct_{};
    core::NonIdealElectricFieldState<VecField> non_ideal_electric_state_{nonIdealInfo_.isNonIdeal};
    double to_primitive_gamma_;
    double to_conservative_gamma_;
};
} // namespace PHARE::solver

#endif
