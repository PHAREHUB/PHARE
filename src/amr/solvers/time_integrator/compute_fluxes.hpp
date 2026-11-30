#ifndef PHARE_CORE_NUMERICS_TIME_INTEGRATOR_COMPUTE_FLUXES_HPP
#define PHARE_CORE_NUMERICS_TIME_INTEGRATOR_COMPUTE_FLUXES_HPP

#include "amr/solvers/solver_mhd_field_evolvers.hpp"

#include "core/numerics/godunov_fluxes/godunov_utils.hpp"
#include "core/numerics/constrained_transport/upwind_constrained_transport_utils.hpp"

#include "initializer/data_provider.hpp"

#include <cassert>
#include <stdexcept>

namespace PHARE::solver
{
template<typename FVMethodStrategy, typename MHDModel>
class ComputeFluxes
{
    using level_t = MHDModel::level_t;
    // using Layout        = MHDModel::gridlayout_type;
    using Dispatchers_t = Dispatchers<MHDModel>;

    using Ampere_t                   = Dispatchers_t::Ampere_t;
    using DissipativeElectricField_t = Dispatchers_t::DissipativeElectricField_t;

    using FVMethod_t     = Dispatchers_t::template FVMethod_t<FVMethodStrategy>;
    using FVMethodInfo_t = FVMethod_t::info_type;

    constexpr static auto Hall = FVMethod_t::Hall;

    template<typename T>
    using Rec = FVMethod_t::template Rec<T>;

    using ConstrainedTransport_t     = Dispatchers_t::template ConstrainedTransport_t<Rec, Hall>;
    using ConstrainedTransportInfo_t = ConstrainedTransport_t::info_type;

    using PoyntingCorrection_t = Dispatchers_t::template PoyntingCorrection_t<Rec>;

    using ToPrimitiveConverter_t    = Dispatchers_t::ToPrimitiveConverter_t;
    using ToConservativeConverter_t = Dispatchers_t::ToConservativeConverter_t;

    using VecField = MHDModel::vecfield_type;


public:
    ComputeFluxes(PHARE::initializer::PHAREDict const& dict)
        : fVMethodInfo_{FVMethodInfo_t::FROM(dict["fv_method"])}
        , constrainedTransportInfo_{ConstrainedTransportInfo_t::FROM(dict["constrained_transport"])}
        , to_primitive_gamma_{dict["to_primitive"]["heat_capacity_ratio"]}
        , to_conservative_gamma_{dict["to_conservative"]["heat_capacity_ratio"]}
        , needsCurrent_{Hall || fVMethodInfo_.isResistive() || fVMethodInfo_.isHyperResistive()}
    {
        // eta/nu are duplicated into both info structs
        assert(fVMethodInfo_.eta == constrainedTransportInfo_.eta
               && fVMethodInfo_.nu == constrainedTransportInfo_.nu);

        // hyper-resistivity is only meaningful alongside the Hall term
        if constexpr (!Hall)
            if (fVMethodInfo_.isHyperResistive())
                throw std::runtime_error(
                    "Error - hyper-resistivity (nu > 0) requires the Hall term to be enabled");

        if constexpr (!FVMethod_t::supports_poynting_flux_from_ct)
            if (fVMethodInfo_.poynting_flux_from_ct)
                throw std::runtime_error(
                    "Error - poynting_flux_from_ct is not available with the HLLD Riemann solver");
    }

    void operator()(MHDModel& model, auto& state, auto& fluxes, auto& bc, level_t& level,
                    double const newTime)
    {
        ToPrimitiveConverter_t{level, model}(state, to_primitive_gamma_);
        TimeSetter{level, model, newTime}(state.rho, state.rhoV, state.Etot, state.V, state.P);

        if (needsCurrent_)
        {
            Ampere_t{level, model}(state.B, state.J);
            TimeSetter{level, model, newTime}(state.B, state.J);
        }

        if (isDissipative_)
            DissipativeElectricField_t{level, model, fVMethodInfo_}(dissipative_electric_state_,
                                                                    state);

        FVMethod_t{level, model, fVMethodInfo_}(ct_, dissipative_electric_state_, state, fluxes);
        TimeSetter{level, model, newTime}(state.rho, state.V, state.P, state.J);

        // unecessary if we decide to store both primitive and conservative variables
        ToConservativeConverter_t{level, model}(state, to_conservative_gamma_);
        TimeSetter{level, model, newTime}(state.rho, state.V, state.P, state.rhoV, state.Etot);

        ConstrainedTransport_t{level, model,
                               constrainedTransportInfo_}(ct_, dissipative_electric_state_, state);

        bc.fillElectricGhosts(state.E, level, newTime);

        if (fVMethodInfo_.poynting_flux_from_ct)
            PoyntingCorrection_t{level, model}(ct_, state, fluxes);
    }

    void registerResources(MHDModel& model)
    {
        model.resourcesManager->registerResources(ct_);
        model.resourcesManager->registerResources(dissipative_electric_state_);
    }

    void allocate(MHDModel& model, auto& patch, double const allocateTime) const
    {
        model.resourcesManager->allocate(ct_, patch, allocateTime);
        model.resourcesManager->allocate(dissipative_electric_state_, patch, allocateTime);
    }

private:
    FVMethodInfo_t fVMethodInfo_;
    ConstrainedTransportInfo_t constrainedTransportInfo_;
    bool const isDissipative_{fVMethodInfo_.isResistive() || fVMethodInfo_.isHyperResistive()};

    core::UpwindConstrainedTransportState<VecField> ct_{Hall};
    core::DissipativeElectricFieldState<VecField> dissipative_electric_state_{isDissipative_};
    double to_primitive_gamma_;
    double to_conservative_gamma_;
    bool needsCurrent_;
};
} // namespace PHARE::solver

#endif
