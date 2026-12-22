#ifndef PHARE_MHD_MODEL_HPP
#define PHARE_MHD_MODEL_HPP

#include "core/boundary/boundary_manager.hpp"
#include "core/def.hpp"
#include "core/models/quantities/mhd_quantities.hpp"
#include "phare_mpi.hpp" // IWYU pragma: keep
#include "core/models/mhd_state.hpp"

#include "amr/messengers/mhd_messenger_info.hpp"
#include "amr/physical_models/external_field_manager.hpp"
#include "amr/physical_models/model_stats.hpp"
#include "amr/physical_models/physical_model.hpp"
#include "amr/resources_manager/amr_utils.hpp"
#include "amr/resources_manager/resources_manager.hpp"

#include "mpi/mpi_utils.hpp"

#include <SAMRAI/hier/PatchLevel.h>

#include <memory>
#include <string>
#include <string_view>
#include <vector>


namespace PHARE::solver
{
template<typename GridLayoutT, typename VecFieldT, typename AMR_Types, typename Grid_t>
class MHDModel : public IPhysicalModel<AMR_Types>
{
public:
    static constexpr auto dimension = GridLayoutT::dimension;

    using amr_types = AMR_Types;
    using patch_t   = amr_types::patch_t;
    using level_t   = amr_types::level_t;
    using Interface = IPhysicalModel<AMR_Types>;

    using physical_quantity_type      = core::MHDQuantity;
    using vecfield_type               = VecFieldT;
    using field_type                  = vecfield_type::field_type;
    using state_type                  = core::MHDState<vecfield_type>;
    using gridlayout_type             = GridLayoutT;
    using grid_type                   = Grid_t;
    using resources_manager_type      = amr::ResourcesManager<gridlayout_type, Grid_t>;
    using boundary_manager_type       = core::BoundaryManager<gridlayout_type, field_type>;
    using external_field_manager_type = ExternalFieldManager<vecfield_type, gridlayout_type>;

    static constexpr std::string_view model_type_name = "MHDModel";
    static inline std::string const model_name{model_type_name};

    state_type state;
    external_field_manager_type externalFieldManager;
    std::shared_ptr<resources_manager_type> resourcesManager;
    std::shared_ptr<boundary_manager_type> boundaryManager;
    double gamma_; //!< heat capacity ratio

    // diagnostics buffers
    vecfield_type V_diag_{"diagnostics_V_", core::MHDQuantity::Vector::V};
    field_type P_diag_{"diagnostics_P_", core::MHDQuantity::Scalar::P};

    // maybe these could have a single allocation shared for hybrid and mhd, as they are strictly
    // temporaries. Right now the hybrid version is in the hybrid_hybrid_messenger_strategy.hpp
    field_type tmpField_{"PHARE_sumField_MHD", core::MHDQuantity::Scalar::ScalarAllPrimal};
    vecfield_type tmpVec_{"PHARE_sumVec_MHD", core::MHDQuantity::Vector::VecAllPrimal};

    void initialize(level_t& level) override;


    void allocate(patch_t& patch, double const allocateTime) override
    {
        resourcesManager->allocate(state, patch, allocateTime);
        resourcesManager->allocate(V_diag_, patch, allocateTime);
        resourcesManager->allocate(P_diag_, patch, allocateTime);
        resourcesManager->allocate(tmpField_, patch, allocateTime);
        resourcesManager->allocate(tmpVec_, patch, allocateTime);
        resourcesManager->allocate(externalFieldManager.state(), patch, allocateTime);
    }


    void fillMessengerInfo(std::unique_ptr<amr::IMessengerInfo> const& info) const override;

    NO_DISCARD auto setOnPatch(patch_t& patch)
    {
        return resourcesManager->setOnPatch(patch, *this);
    }

    explicit MHDModel(PHARE::initializer::PHAREDict const& dict,
                      std::shared_ptr<resources_manager_type> const& _resourcesManager)
        : IPhysicalModel<AMR_Types>{model_name}
        , state{dict["mhd_state"]}
        , externalFieldManager{model_name, dict}
        , resourcesManager{_resourcesManager}
        , gamma_{dict["mhd_state"]["to_conservative_init"]["heat_capacity_ratio"]}
    {
        resourcesManager->registerResources(V_diag_);
        resourcesManager->registerResources(P_diag_);
        resourcesManager->registerResources(tmpField_);
        resourcesManager->registerResources(tmpVec_);

        std::vector<core::MHDQuantity::Scalar> scalarQuantities
            = {core::MHDQuantity::Scalar::rho, core::MHDQuantity::Scalar::Etot};
        std::vector<core::MHDQuantity::Vector> vectorQuantities = {
            core::MHDQuantity::Vector::B,
            core::MHDQuantity::Vector::E,
            core::MHDQuantity::Vector::rhoV,
        };

        if (dict.contains("grid"))
            core::validatePhysicalBoundariesDeclared<dimension>(dict["grid"]);
        auto const has_bcs = dict.contains("grid") && dict["grid"].contains("domain_boundaries");
        boundaryManager    = std::make_shared<boundary_manager_type>(
            has_bcs ? dict["grid"]["domain_boundaries"] : PHARE::initializer::PHAREDict{},
            scalarQuantities, vectorQuantities, gamma_);
    }

    void initializeExternalField(level_t& level, double time) override
    {
        externalFieldManager.initialize(*resourcesManager, level, time);
    }

    void updateExternalField(level_t& level, double time) override
    {
        externalFieldManager.update(*resourcesManager, level, time);
    }

    ~MHDModel() override = default;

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

template<typename GridLayoutT, typename VecFieldT, typename AMR_Types, typename Grid_t>
void MHDModel<GridLayoutT, VecFieldT, AMR_Types, Grid_t>::initialize(level_t& level)
{
    auto& rm = *(this->resourcesManager);
    for (auto& patch : rm.enumerate(level, *this))
    {
        auto layout = amr::layoutFromPatch<GridLayoutT>(*patch);
        state.initialize(layout);
    }
}

template<typename GridLayoutT, typename VecFieldT, typename AMR_Types, typename Grid_t>
auto MHDModel<GridLayoutT, VecFieldT, AMR_Types, Grid_t>::summarize(auto& hierarchy,
                                                                    std::size_t const minlvl,
                                                                    std::size_t const maxlvl)
    -> std::vector<LevelSummary>
{
    std::vector<LevelSummary> levels; // rank 0 only

    auto on_level = [&](auto& lvl) mutable {
        auto const level_stats = LevelStats<GridLayoutT, physical_quantity_type>::GET(
                                     lvl, GridLayoutT::options.field_ghost_width)
                                     .collect(lvl);

        if (mpi::rank() == 0)
            levels.emplace_back(level_stats.summary(lvl.getLevelNumber(), "mhd"));
    };

    amr::onLevels(hierarchy, on_level, minlvl, maxlvl);

    return levels;
}

template<typename GridLayoutT, typename VecFieldT, typename AMR_Types, typename Grid_t>
void MHDModel<GridLayoutT, VecFieldT, AMR_Types, Grid_t>::fillMessengerInfo(
    std::unique_ptr<amr::IMessengerInfo> const& info) const
{
    auto& MHDInfo = dynamic_cast<amr::MHDMessengerInfo&>(*info);

    MHDInfo.modelDensity     = state.rho.name();
    MHDInfo.modelVelocity    = state.V.name();
    MHDInfo.modelMagnetic    = state.B.name();
    MHDInfo.modelPressure    = state.P.name();
    MHDInfo.modelMomentum    = state.rhoV.name();
    MHDInfo.modelTotalEnergy = state.Etot.name();
    MHDInfo.modelElectric    = state.E.name();

    MHDInfo.initDensity.push_back(MHDInfo.modelDensity);
    MHDInfo.initMomentum.push_back(MHDInfo.modelMomentum);
    MHDInfo.initMagnetic.push_back(MHDInfo.modelMagnetic);
    MHDInfo.initTotalEnergy.push_back(MHDInfo.modelTotalEnergy);

    MHDInfo.ghostDensity.push_back(MHDInfo.modelDensity);
    MHDInfo.ghostVelocity.push_back(MHDInfo.modelVelocity);
    MHDInfo.ghostMagnetic.push_back(MHDInfo.modelMagnetic);
    MHDInfo.ghostPressure.push_back(MHDInfo.modelPressure);
    MHDInfo.ghostMomentum.push_back(MHDInfo.modelMomentum);
    MHDInfo.ghostTotalEnergy.push_back(MHDInfo.modelTotalEnergy);
    MHDInfo.ghostElectric.push_back(MHDInfo.modelElectric);
}


template<typename Model>
auto constexpr is_mhd_model(Model* m) -> decltype(m->model_type_name, bool())
{
    return Model::model_type_name == "MHDModel";
}

template<typename... Args>
auto constexpr is_mhd_model(Args...)
{
    return false;
}

template<typename Model>
auto constexpr is_mhd_model_v = is_mhd_model(static_cast<Model*>(nullptr));


} // namespace PHARE::solver

#endif
