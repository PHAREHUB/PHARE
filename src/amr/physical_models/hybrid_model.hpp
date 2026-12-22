#ifndef PHARE_HYBRID_MODEL_HPP
#define PHARE_HYBRID_MODEL_HPP


#include "amr/messengers/hybrid_messenger_info.hpp"
#include "amr/physical_models/external_field_manager.hpp"
#include "amr/physical_models/model_stats.hpp"
#include "amr/physical_models/physical_model.hpp"
#include "amr/resources_manager/amr_utils.hpp"
#include "amr/resources_manager/resources_manager.hpp"

#include "core/boundary/boundary_manager.hpp"
#include "core/data/ions/particle_initializers/particle_initializer_factory.hpp"
#include "core/def.hpp"
#include "core/models/hybrid_state.hpp"
#include "core/utilities/numeric.hpp"

#include "initializer/data_provider.hpp"

#include "mpi/mpi_utils.hpp"

#include <string>
#include <vector>


namespace PHARE::solver
{
/**
 * @brief The HybridModel class is a concrete implementation of a IPhysicalModel. The class
 * holds a HybridState and a ResourcesManager.
 */
template<typename GridLayoutT, typename Electromag, typename Ions, typename Electrons,
         typename AMR_Types, typename Grid_t>
class HybridModel : public IPhysicalModel<AMR_Types>
{
public:
    static constexpr auto dimension    = GridLayoutT::dimension;
    static constexpr auto interp_order = GridLayoutT::options.interp_order;

    using Interface              = IPhysicalModel<AMR_Types>;
    using amr_types              = AMR_Types;
    using electrons_t            = Electrons;
    using patch_t                = AMR_Types::patch_t;
    using level_t                = AMR_Types::level_t;
    using physical_quantity_type = core::HybridQuantity;
    using gridlayout_type        = GridLayoutT;
    using electromag_type        = Electromag;
    using vecfield_type          = Electromag::vecfield_type;
    using field_type             = vecfield_type::field_type;
    using grid_type              = Grid_t;
    using ions_type              = Ions;
    using particle_array_type    = Ions::particle_array_type;
    using resources_manager_type = amr::ResourcesManager<gridlayout_type, grid_type>;
    using boundary_manager_type  = core::BoundaryManager<gridlayout_type, field_type>;
    using ParticleInitializerFactory
        = core::ParticleInitializerFactory<particle_array_type, gridlayout_type>;
    using external_field_manager_type = ExternalFieldManager<vecfield_type, gridlayout_type>;

    static constexpr std::string_view model_type_name = "HybridModel";
    static inline std::string const model_name{model_type_name};


    core::HybridState<Electromag, Ions, Electrons> state;
    external_field_manager_type externalFieldManager;
    std::shared_ptr<resources_manager_type> resourcesManager;
    std::shared_ptr<boundary_manager_type> boundaryManager;


    void initialize(level_t& level) override;


    /**
     * @brief allocate uses the ResourcesManager to allocate HybridState physical quantities on
     * the given Patch at the given allocateTime
     */
    virtual void allocate(patch_t& patch, double const allocateTime) override
    {
        resourcesManager->allocate(state, patch, allocateTime);
        resourcesManager->allocate(externalFieldManager.state(), patch, allocateTime);
    }




    /**
     * @brief fillMessengerInfo describes which variables of the model are to be initialized or
     * filled at ghost nodes.
     */
    void fillMessengerInfo(std::unique_ptr<amr::IMessengerInfo> const& info) const override;


    NO_DISCARD auto setOnPatch(patch_t& patch)
    {
        return resourcesManager->setOnPatch(patch, *this);
    }


    HybridModel(PHARE::initializer::PHAREDict const& dict,
                std::shared_ptr<resources_manager_type> const& _resourcesManager)
        : IPhysicalModel<AMR_Types>{model_name}
        , state{dict}
        , externalFieldManager{model_name, dict}
        , resourcesManager{_resourcesManager}
    {
        // no boundary conditions in hybrid for now, but boundaryManager needed by the messenger, so
        // we create a dummy one
        if (dict.contains("grid"))
            core::validatePhysicalBoundariesDeclared<dimension>(dict["grid"]);
        auto const has_bcs = dict.contains("grid") && dict["grid"].contains("domain_boundaries");
        boundaryManager    = std::make_shared<boundary_manager_type>(
            has_bcs ? dict["grid"]["domain_boundaries"] : PHARE::initializer::PHAREDict{},
            std::vector<core::HybridQuantity::Scalar>{},
            std::vector<core::HybridQuantity::Vector>{});
    }

    void initializeExternalField(level_t& level, double time) override
    {
        externalFieldManager.initialize(*resourcesManager, level, time);
    }

    void updateExternalField(level_t& level, double time) override
    {
        externalFieldManager.update(*resourcesManager, level, time);
    }

    virtual ~HybridModel() override {}

    std::vector<LevelSummary> summarize(auto& hierarchy, std::size_t const minlvl,
                                        std::size_t const maxlvl);

    //-------------------------------------------------------------------------
    //                  start the ResourcesUser interface
    //-------------------------------------------------------------------------

    NO_DISCARD bool isUsable() const { return core::isUsable(state, externalFieldManager.state()); }
    NO_DISCARD bool isSettable() const
    {
        return core::isSettable(state, externalFieldManager.state());
    }

    NO_DISCARD auto getCompileTimeResourcesViewList() const
    {
        return std::forward_as_tuple(state, externalFieldManager.state());
    }

    NO_DISCARD auto getCompileTimeResourcesViewList()
    {
        return std::forward_as_tuple(state, externalFieldManager.state());
    }

    //-------------------------------------------------------------------------
    //                  ends the ResourcesUser interface
    //-------------------------------------------------------------------------

    std::unordered_map<std::string, std::shared_ptr<core::NdArrayVector<dimension, int>>> tags;
};




//-------------------------------------------------------------------------
//                             definitions
//-------------------------------------------------------------------------


template<typename GridLayoutT, typename Electromag, typename Ions, typename Electrons,
         typename AMR_Types, typename Grid_t>
auto HybridModel<GridLayoutT, Electromag, Ions, Electrons, AMR_Types, Grid_t>::summarize(
    auto& hierarchy, std::size_t const minlvl, std::size_t const maxlvl)
    -> std::vector<LevelSummary>
{
    auto& rm = *this->resourcesManager;

    std::vector<LevelSummary> levels; // rank 0 only

    auto on_level = [&](auto& lvl) mutable {
        auto const lcl = core::sum_from(rm.enumerate(lvl, state.ions), [&](auto const&) {
            return core::sum_from(state.ions,
                                  [](auto const& pop) { return pop.domainParticles().size(); });
        });

        auto const on_lvl  = mpi::sum_on_rank_0(lcl);
        auto const max_lcl = mpi::max(lcl);

        auto const level_stats = LevelStats<GridLayoutT, physical_quantity_type>::GET(
                                     lvl, GridLayoutT::options.field_ghost_width)
                                     .collect(lvl);

        if (mpi::rank() == 0)
        {
            auto& level = levels.emplace_back(level_stats.summary(lvl.getLevelNumber(), "hybrid"));
            level["particles"]          = on_lvl;
            level["particle_imbalance"] = imbalance(max_lcl, on_lvl);
        }
    };

    amr::onLevels(hierarchy, on_level, minlvl, maxlvl);

    return levels;
}


template<typename GridLayoutT, typename Electromag, typename Ions, typename Electrons,
         typename AMR_Types, typename Grid_t>
void HybridModel<GridLayoutT, Electromag, Ions, Electrons, AMR_Types, Grid_t>::initialize(
    level_t& level)
{
    auto& rm = *(this->resourcesManager);
    for (auto& patch : rm.enumerate(level, *this))
    {
        // first initialize the ions
        auto layout = amr::layoutFromPatch<gridlayout_type>(*patch);
        auto& ions  = state.ions;

        for (auto& pop : ions)
        {
            auto const& info         = pop.particleInitializerInfo();
            auto particleInitializer = ParticleInitializerFactory::create(info, pop.name());
            particleInitializer->loadParticles(pop.domainParticles(), layout);
        }

        state.electromag.initialize(layout);
    }
}



template<typename GridLayoutT, typename Electromag, typename Ions, typename Electrons,
         typename AMR_Types, typename Grid_t>
void HybridModel<GridLayoutT, Electromag, Ions, Electrons, AMR_Types, Grid_t>::fillMessengerInfo(
    std::unique_ptr<amr::IMessengerInfo> const& info) const
{
    auto& hybridInfo = dynamic_cast<amr::HybridMessengerInfo&>(*info);

    // only the charge density and the charge flux, which give the electron velocity,
    // are communicated. The mass density and the bulk velocity are diagnostics only
    hybridInfo.modelMagnetic      = state.electromag.B.name();
    hybridInfo.modelElectric      = state.electromag.E.name();
    hybridInfo.modelIonDensity    = state.ions.chargeDensityName();
    hybridInfo.modelIonChargeFlux = state.ions.chargeFlux().name();

    hybridInfo.initElectric.emplace_back(state.electromag.E.name());
    hybridInfo.initMagnetic.emplace_back(state.electromag.B.name());

    hybridInfo.ghostElectric.push_back(hybridInfo.modelElectric);
    hybridInfo.ghostMagnetic.push_back(hybridInfo.modelMagnetic);

    auto transform_ = [](auto& ions, auto& inserter) {
        std::transform(std::begin(ions), std::end(ions), std::back_inserter(inserter),
                       [](auto const& pop) { return pop.name(); });
    };
    transform_(state.ions, hybridInfo.interiorParticles);
    transform_(state.ions, hybridInfo.levelGhostParticlesOld);
    transform_(state.ions, hybridInfo.levelGhostParticlesNew);
    transform_(state.ions, hybridInfo.patchGhostParticles);

    for (auto const& pop : state.ions)
    {
        hybridInfo.ghostFlux.emplace_back(pop.flux().name());
        hybridInfo.sumBorderFields.emplace_back(pop.particleDensity().name());
    }

    hybridInfo.rebalancedMomentFields
        = {state.ions.chargeDensityName(), state.ions.massDensityName()};
    hybridInfo.rebalancedMomentVecFields
        = {state.ions.chargeFlux().name(), state.ions.velocity().name()};
    for (auto const& pop : state.ions)
    {
        hybridInfo.rebalancedMomentFields.emplace_back(pop.particleDensity().name());
        hybridInfo.rebalancedMomentFields.emplace_back(pop.chargeDensity().name());
        hybridInfo.rebalancedMomentVecFields.emplace_back(pop.flux().name());
    }
}




template<typename Model>
auto constexpr is_hybrid_model(Model* m) -> decltype(m->model_type_name, bool())
{
    return Model::model_type_name == "HybridModel";
}

template<typename... Args>
auto constexpr is_hybrid_model(Args...)
{
    return false;
}

template<typename Model>
auto constexpr is_hybrid_model_v = is_hybrid_model(static_cast<Model*>(nullptr));



} // namespace PHARE::solver

#endif
