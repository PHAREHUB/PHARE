#ifndef PHARE_AMR_SOLVERS_SOLVER_HYBRID_FIELD_EVOLVERS_HPP
#define PHARE_AMR_SOLVERS_SOLVER_HYBRID_FIELD_EVOLVERS_HPP

#include "core/errors.hpp"
#include "core/numerics/ohm/ohm.hpp"
#include "mpi/mpi_utils.hpp"
#include "solver_field_evolvers.hpp"

namespace PHARE::solver
{


// The electron density, flux and pressure Ohm's law reads, from the ion moments and J
template<typename Model>
void updateElectrons(typename Model::amr_types::level_t& level, Model& model)
{
    auto& electrons          = model.state.electrons;
    auto const updatePatches = [&]() {
        for (auto& patch : model.resourcesManager->enumerate(level, electrons))
            electrons.update(amr::layoutFromPatch<typename Model::gridlayout_type>(*patch));
    };

    // only the filter can throw: no global reduction without it
    if (not electrons.filtersNoise())
        return updatePatches();

    // one patch's error is thrown on every rank, none is left waiting in the next exchange
    try
    {
        updatePatches();
    }
    catch (core::DictionaryException const& ex)
    {
        PHARE_LOG_ERROR(ex());
    }
    if (mpi::any_errors())
        throw core::DictionaryException{}("ID", "updateElectrons");
}


template<typename Model>
class OhmLevelTransformer
{
    using GridLayout = Model::gridlayout_type;
    using level_t    = Model::amr_types::level_t;
    using info_type  = core::OhmInfo;
    using core_type  = core::Ohm<GridLayout>;

public:
    explicit OhmLevelTransformer(info_type const& info, level_t& level, Model& model)
        : info_{info}
        , level_{level}
        , model_{model}
    {
    }

    void operator()(GridLayout& layout, auto&&... args) { core_type{info_, layout}(args...); }

    void operator()(auto& B, auto& J, auto& E, auto& electrons)
    {
        auto& rm = *model_.resourcesManager;
        for (auto& patch : rm.enumerate(level_, electrons, B, J, E))
        {
            auto layout = amr::layoutFromPatch<GridLayout>(*patch);
            // Ohm takes the electron flux n Ve = Ji - J on the E nodes, formed where J and E
            // live (#1577), not Ve on the moment nodes
            (*this)(layout, electrons.density(), electrons.flux(), electrons.pressureTerm(), B, J,
                    E);
        }
    }

    void operator()(auto& B, auto& E, auto& electrons) { (*this)(B, model_.state.J, E, electrons); }

    info_type info_;
    level_t& level_;
    Model& model_;
};

template<typename Model>
OhmLevelTransformer(core::OhmInfo, typename Model::amr_types::level_t&, Model&)
    -> OhmLevelTransformer<Model>;


} // namespace PHARE::solver


#endif /* PHARE_AMR_SOLVERS_SOLVER_HYBRID_FIELD_EVOLVERS_HPP */
