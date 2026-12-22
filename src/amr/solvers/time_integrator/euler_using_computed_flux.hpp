#ifndef PHARE_CORE_NUMERICS_TIME_INTEGRATOR_EULER_USING_COMPUTED_FLUX_HPP
#define PHARE_CORE_NUMERICS_TIME_INTEGRATOR_EULER_USING_COMPUTED_FLUX_HPP


#include "amr/solvers/solver_mhd_field_evolvers.hpp"
#include "core/numerics/primite_conservative_converter/mhd_conversion.hpp"
#include "initializer/data_provider.hpp"

namespace PHARE::solver
{
template<typename MHDModel>
class EulerUsingComputedFlux
{
    using level_t = MHDModel::level_t;
    // using Layout        = MHDModel::gridlayout_type;
    using Dispatchers_t = Dispatchers<MHDModel>;

    using FiniteVolumeEuler_t = Dispatchers_t::FiniteVolumeEuler_t;
    using Faraday_t           = Dispatchers_t::Faraday_t;
    using GridLayout          = MHDModel::gridlayout_type;

public:
    EulerUsingComputedFlux(PHARE::initializer::PHAREDict const& dict)
        : gamma_{dict["to_primitive"]["heat_capacity_ratio"].template to<double>()}
        , pressureFloor_{cppdict::get_value(dict, "to_primitive/pressure_floor", 0.0)}
    {
    }

    // we provide dt here because we sometimes need it to be different from newTime-currentTime, for
    // example in the case of some rk integration methods
    void operator()(MHDModel& model, auto& state, auto& statenew, auto& E, auto& fluxes,
                    auto& sources, auto& bc, level_t& level, double const newTime, double const dt)
    {
        FiniteVolumeEuler_t{level, model}(state, statenew, fluxes, dt);
        TimeSetter{level, model, newTime}(state.rho, state.rhoV, state.Etot1);

        Faraday_t{level, model}(state.B1, E, statenew.B1, dt);

        applySources_(model, statenew, sources, level, dt);

        if (pressureFloor_ > 0.)
            applyPressureFloor_(model, statenew, level);

        TimeSetter{level, model, newTime}(statenew.B1);

        model.updateExternalField(level, newTime);

        bc.fillStateGhosts(statenew, level, newTime);
    }

private:
    // The pressure is what is left of the energy once the kinetic and magnetic energies are
    // removed. In a strongly magnetized plasma that remainder is smaller than the truncation
    // error of the other two and can come out negative. Where it falls under the floor, the
    // energy of the cell is raised to that of the floor pressure: energy is created there.
    void applyPressureFloor_(MHDModel& model, auto& statenew, level_t& level)
    {
        using Scalar = core::MHDQuantity::Scalar;

        auto& rm = *model.resourcesManager;
        for (auto& patch : rm.enumerate(level, statenew))
        {
            auto const layout = amr::layoutFromPatch<GridLayout>(*patch);

            auto const& rho  = statenew.rho;
            auto const& rhoV = statenew.rhoV;
            auto const& B1   = statenew.B1;
            auto& Etot1      = statenew.Etot1;

            layout.evalOnBox(Etot1, [&](auto&... args) {
                core::MeshIndex<GridLayout::dimension> const index{args...};
                auto const r   = rho(index);
                auto const vx  = rhoV(core::Component::X)(index) / r;
                auto const vy  = rhoV(core::Component::Y)(index) / r;
                auto const vz  = rhoV(core::Component::Z)(index) / r;
                auto const b1x = GridLayout::template project<Scalar::Bx, Scalar::rho>(
                    B1(core::Component::X), index);
                auto const b1y = GridLayout::template project<Scalar::By, Scalar::rho>(
                    B1(core::Component::Y), index);
                auto const b1z = GridLayout::template project<Scalar::Bz, Scalar::rho>(
                    B1(core::Component::Z), index);

                // written so that a NaN pressure is caught too
                if (!(core::eosEtot1ToP(gamma_, r, vx, vy, vz, b1x, b1y, b1z, Etot1(index))
                      >= pressureFloor_))
                    Etot1(index)
                        = core::eosPToEtot1(gamma_, r, vx, vy, vz, b1x, b1y, b1z, pressureFloor_);
            });
        }
    }

    void applySources_(MHDModel& model, auto& statenew, auto& sources, level_t& level,
                       double const dt)
    {
        auto& rm = *model.resourcesManager;
        for (auto& patch : rm.enumerate(level, statenew, sources))
        {
            auto const layout = amr::layoutFromPatch<GridLayout>(*patch);

            auto& Etot1    = statenew.Etot1;
            auto const& sE = sources.Etot_source;
            layout.evalOnBox(Etot1, [&](auto&... args) { Etot1(args...) += dt * sE(args...); });

            for (auto const c : {core::Component::X, core::Component::Y, core::Component::Z})
            {
                auto& B1c       = statenew.B1(c);
                auto const& sBc = sources.B1_source(c);
                layout.evalOnBox(B1c, [&](auto&... args) { B1c(args...) += dt * sBc(args...); });
            }
        }
    }

    double gamma_;
    double pressureFloor_;
};


} // namespace PHARE::solver

#endif
