#ifndef PHARE_SOLVER_PPC_HPP
#define PHARE_SOLVER_PPC_HPP

#include "phare_mpi.hpp" // IWYU pragma: keep
#include "core/models/quantities/hybrid_quantities.hpp"
#include "core/numerics/ohm/ohm.hpp"
#include "core/utilities/algorithm.hpp"
#include "mpi/mpi_utils.hpp"
#include "core/data/vecfield/vecfield.hpp"
#include "core/numerics/ion_updater/ion_updater.hpp"
#include "core/numerics/collisions/collisions.hpp"
#include "core/numerics/riemann_solvers/mhd_speeds.hpp"

#include "amr/solvers/solver.hpp"
#include "amr/messengers/hybrid_messenger.hpp"
#include "amr/resources_manager/amr_utils.hpp"
#include "amr/solvers/solver_field_evolvers.hpp"
#include "amr/solvers/solver_hybrid_field_evolvers.hpp"
#include "amr/physical_models/physical_model.hpp"
#include "amr/messengers/hybrid_messenger_info.hpp"

#include <SAMRAI/hier/Patch.h>
#include "SAMRAI/hier/PatchLevel.h"

#include <iostream>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <unordered_map>
#include <cmath>


namespace PHARE::solver
{
// -----------------------------------------------------------------------------

template<typename HybridModel, typename AMR_Types>
class SolverPPC : public ISolver<AMR_Types>
{
private:
    static constexpr auto dimension = HybridModel::dimension;

    using Electromag       = HybridModel::electromag_type;
    using Ions             = HybridModel::ions_type;
    using ParticleArray    = Ions::particle_array_type;
    using VecFieldT        = HybridModel::vecfield_type;
    using GridLayout       = HybridModel::gridlayout_type;
    using Scalar           = GridLayout::Scalar;
    using ResourcesManager = HybridModel::resources_manager_type;
    using IPhysicalModel_t = IPhysicalModel<AMR_Types>;
    using IMessenger       = amr::IMessenger<IPhysicalModel_t>;
    using HybridMessenger  = amr::HybridMessenger<HybridModel>;

    using FE_t         = FieldEvolverDispatchers<HybridModel>;
    using Faraday_t    = FE_t::Faraday_t;
    using Ampere_t     = FE_t::Ampere_t;
    using Ohm_t        = OhmLevelTransformer<HybridModel>;
    using IonUpdater_t = PHARE::core::IonUpdater<Ions, Electromag, GridLayout>;

    Electromag electromagPred_{"EMPred"};
    Electromag electromagAvg_{"EMAvg"};

    VecFieldT Bold_{this->name() + "_Bold", core::HybridQuantity::Vector::B};
    VecFieldT fluxSumE_{this->name() + "_fluxSumE", core::HybridQuantity::Vector::E};
    std::unordered_map<std::size_t, double> oldTime_;

    core::OhmInfo ohm_info;
    IonUpdater_t ionUpdater_;
    core::Collisions<Ions> collisions_;
    std::size_t collisionSteps_ = 0;
    bool collisionsWarned_      = false;


public:
    using patch_t     = AMR_Types::patch_t;
    using level_t     = AMR_Types::level_t;
    using hierarchy_t = AMR_Types::hierarchy_t;
    using level_ptr   = AMR_Types::level_ptr;


    explicit SolverPPC(PHARE::initializer::PHAREDict const& dict)
        : ISolver<AMR_Types>{"PPC"}
        , ohm_info{core::OhmInfo::FROM(dict["ohm"])}
        , ionUpdater_{dict["ion_updater"]}
        , collisions_{core::CollisionInfo::FROM(dict)}

    {
    }

    ~SolverPPC() override = default;


    std::string modelName() const override { return HybridModel::model_name; }

    void fillMessengerInfo(std::unique_ptr<amr::IMessengerInfo> const& info) const override;


    void registerResources(IPhysicalModel_t& model) override;


    void allocate(IPhysicalModel_t& model, patch_t& patch,
                  double const allocateTime) const override;

    void prepareStep(IPhysicalModel_t& model, level_t& level, double const currentTime) override;

    void accumulateFluxSum(IPhysicalModel_t& model, level_t& level, double const coef) override;

    void resetFluxSum(IPhysicalModel_t& model, level_t& level) override;

    void reflux(IPhysicalModel_t& model, level_t& level, IMessenger& messenger,
                double const time) override;

    double computeStableDt(IPhysicalModel_t& model, level_t& level,
                           CFLNumbers const& cflNumbers) override;

    void advanceLevel(hierarchy_t const& hierarchy, int const levelNumber, IPhysicalModel_t& model,
                      IMessenger& fromCoarserMessenger, double const currentTime,
                      double const newTime) override;


    void onRegrid() override
    {
        boxing.clear();
        ionUpdater_.reset();
    }



    NO_DISCARD auto getCompileTimeResourcesViewList()
    {
        return std::forward_as_tuple(Bold_, fluxSumE_);
    }

    NO_DISCARD auto getCompileTimeResourcesViewList() const
    {
        return std::forward_as_tuple(Bold_, fluxSumE_);
    }


private:
    using Messenger = amr::HybridMessenger<HybridModel>;


    void predictor1_(level_t& level, HybridModel& model, Messenger& fromCoarser,
                     double const currentTime, double const newTime);


    void predictor2_(level_t& level, HybridModel& model, Messenger& fromCoarser,
                     double const currentTime, double const newTime);


    void corrector_(level_t& level, HybridModel& model, Messenger& fromCoarser,
                    double const currentTime, double const newTime);


    void average_(level_t& level, HybridModel& model, Messenger& fromCoarser,
                  double const currentTime, double const newTime);


    // once per run, when more than 1% of all pairs deflect beyond s = 1 at a non thermal speed.
    // The counters add up from the start of the run, so a problem appearing late is diluted.
    void warnOnCollisions_()
    {
        if (collisionsWarned_) // the same on all ranks
            return;
        auto const& counters = collisions_.counters();
        auto const total     = [](std::size_t const local) {
            auto const all = mpi::collect(local);
            return std::accumulate(all.begin(), all.end(), std::size_t{0});
        };
        auto const tooManyLargeS = total(counters.large_s) * 100 > total(counters.pairs);
        if (tooManyLargeS and mpi::rank() == 0)
            std::cerr << "WARNING: collisions: s > 1 for more than 1% of the pairs, reduce the "
                         "time step or 'every'\n";
        collisionsWarned_ = tooManyLargeS;
    }

    void moveIons_(level_t& level, HybridModel& model, Messenger& fromCoarser,
                   double const currentTime, double const newTime, core::UpdaterMode mode);

    // the steps of moveIons_
    void pushIons_(level_t& level, HybridModel& model, double const dt, core::UpdaterMode mode);
    void exchangeLeavers_(level_t& level, HybridModel& model, Messenger& fromCoarser,
                          double const newTime);
    void collide_(level_t& level, HybridModel& model, double const currentTime,
                  double const newTime);
    void depositDomain_(level_t& level, HybridModel& model);
    void completeMoments_(level_t& level, HybridModel& model, Messenger& fromCoarser,
                          double const newTime);

    auto const& patchBoxing_(level_t const& level, patch_t const& patch) const
    {
        return boxing.at(level.getLevelNumber()).patches.at(amr::to_string(patch.getGlobalId()));
    }


    void make_boxes(hierarchy_t const& hierarchy, level_ptr const& level)
    {
        auto& levelBoxing = boxing[level->getLevelNumber()] = LevelBoxing{level, {}};

        auto const neighbors = amr::makeSameLevelNeighbors(hierarchy, level->getLevelNumber());

        for (auto const& patch : *level)
            if (auto [it, suc] = levelBoxing.patches.try_emplace(
                    amr::to_string(patch->getGlobalId()),
                    Boxing_t{amr::layoutFromPatch<GridLayout>(*patch),
                             amr::makeNonLevelGhostBoxFor<GridLayout>(*patch, neighbors),
                             amr::makeNonOwnedBoxesFor<GridLayout::dimension>(*patch, neighbors)});
                !suc)
                throw std::runtime_error("boxing map insertion failure");
    }

    auto& setup_level(hierarchy_t const& hierarchy, int const levelNumber)
    {
        auto level = hierarchy.getPatchLevel(levelNumber);
        // level may have been removed and re-created without a regrid notification
        auto const it            = boxing.find(levelNumber);
        bool const needsCreating = it == boxing.end() or it->second.level.lock() != level;
        if (needsCreating)
            make_boxes(hierarchy, level);
        return *level;
    }

    void update_electrons(auto& level, auto& model)
    {
        auto& rm = *model.resourcesManager;
        for (auto& patch : rm.enumerate(level, model.state.electrons))
            model.state.electrons.update(amr::layoutFromPatch<GridLayout>(*patch));
    }


    using Boxing_t = core::UpdaterSelectionBoxing<IonUpdater_t, GridLayout>;
    struct LevelBoxing
    {
        std::weak_ptr<level_t> level; // identity of the level the boxes were built for
        std::unordered_map<std::string /*patchid*/, Boxing_t> patches;
    };
    std::unordered_map<int /*level*/, LevelBoxing> boxing;


}; // end solverPPC



// -----------------------------------------------------------------------------



template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::registerResources(IPhysicalModel_t& model)
{
    auto& hmodel = dynamic_cast<HybridModel&>(model);
    hmodel.resourcesManager->registerResources(electromagPred_);
    hmodel.resourcesManager->registerResources(electromagAvg_);

    hmodel.resourcesManager->registerResources(Bold_);
    hmodel.resourcesManager->registerResources(fluxSumE_);
}




template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::allocate(IPhysicalModel_t& model, patch_t& patch,
                                                 double const allocateTime) const
{
    auto& hmodel = dynamic_cast<HybridModel&>(model);
    hmodel.resourcesManager->allocate(electromagPred_, patch, allocateTime);
    hmodel.resourcesManager->allocate(electromagAvg_, patch, allocateTime);

    hmodel.resourcesManager->allocate(Bold_, patch, allocateTime);
    hmodel.resourcesManager->allocate(fluxSumE_, patch, allocateTime);
}




template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::fillMessengerInfo(
    std::unique_ptr<amr::IMessengerInfo> const& info) const
{
    auto& hybridInfo = dynamic_cast<amr::HybridMessengerInfo&>(*info);

    auto const& Eavg  = electromagAvg_.E;
    auto const& Bpred = electromagPred_.B;

    hybridInfo.ghostElectric.emplace_back(Eavg.name());
    hybridInfo.initMagnetic.emplace_back(Bpred.name());
    hybridInfo.ghostMagnetic.emplace_back(Bpred.name());
    hybridInfo.refluxElectric  = Eavg.name();
    hybridInfo.fluxSumElectric = fluxSumE_.name();
}


template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::prepareStep(IPhysicalModel_t& model, level_t& level,
                                                    double const currentTime)
{
    oldTime_[level.getLevelNumber()] = currentTime;

    auto& hybridModel = dynamic_cast<HybridModel&>(model);
    auto& B           = hybridModel.state.electromag.B;

    for (auto& patch : level)
    {
        auto dataOnPatch = hybridModel.resourcesManager->setOnPatch(*patch, B, Bold_);

        hybridModel.resourcesManager->setTime(Bold_, *patch, currentTime);

        Bold_.copyData(B);
    }
}


template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::accumulateFluxSum(IPhysicalModel_t& model, level_t& level,
                                                          double const coef)
{
    PHARE_LOG_SCOPE(1, "SolverPPC::accumulateFluxSum");

    auto& hybridModel = dynamic_cast<HybridModel&>(model);
    auto& Eavg        = electromagAvg_.E;
    auto& rm          = *hybridModel.resourcesManager;

    for (auto& patch : rm.enumerate(level, fluxSumE_, Eavg))
        core::operate<core::PlusEqualsProduct>(fluxSumE_, Eavg, coef);
}


template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::resetFluxSum(IPhysicalModel_t& model, level_t& level)
{
    PHARE_LOG_SCOPE(1, "SolverPPC::resetFluxSum");

    auto& hybridModel = dynamic_cast<HybridModel&>(model);

    for (auto& patch : level)
    {
        auto const& layout = amr::layoutFromPatch<GridLayout>(*patch);
        auto _             = hybridModel.resourcesManager->setOnPatch(*patch, fluxSumE_);

        fluxSumE_.zero();
    }
}


template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::reflux(IPhysicalModel_t& model, level_t& level,
                                               IMessenger& messenger, double const time)
{
    auto& hybridModel     = dynamic_cast<HybridModel&>(model);
    auto& hybridMessenger = dynamic_cast<HybridMessenger&>(messenger);
    auto& Eavg            = electromagAvg_.E;
    auto& B               = hybridModel.state.electromag.B;
    auto dt               = time - oldTime_[level.getLevelNumber()];

    Faraday_t{level, hybridModel}(Bold_, Eavg, B, dt);

    hybridMessenger.fillMagneticGhosts(B, level, time);
}


template<typename HybridModel, typename AMR_Types>
double SolverPPC<HybridModel, AMR_Types>::computeStableDt(IPhysicalModel_t& model, level_t& level,
                                                          CFLNumbers const& cflNumbers)
{
    PHARE_LOG_SCOPE(1, "SolverPPC::computeStableDt");

    throw std::runtime_error("Adaptive time-stepping not ready in hybrid.");

    double const wave = cflNumbers.wave;

    auto& hybridModel = dynamic_cast<HybridModel&>(model);
    auto& n           = hybridModel.state.ions.massDensity();
    auto& B           = hybridModel.state.electromag.B;

    // whistler wave cfl criterion
    double dt = std::numeric_limits<double>::max();

    auto& rm = *hybridModel.resourcesManager;
    for (auto& patch : rm.enumerate(level, n, B))
    {
        auto const& layout = amr::layoutFromPatch<GridLayout>(*patch);

        auto const meshSize = layout.meshSize();

        auto const& Bx = B(core::Component::X);
        auto const& By = B(core::Component::Y);
        auto const& Bz = B(core::Component::Z);

        layout.evalOnBox(n, [&](auto&... args) mutable {
            core::MeshIndex<dimension> const index{args...};

            auto const rho = n(index);
            auto const bx  = GridLayout::template project<Scalar::Bx, Scalar::rho>(Bx, index);
            auto const by  = GridLayout::template project<Scalar::By, Scalar::rho>(By, index);
            auto const bz  = GridLayout::template project<Scalar::Bz, Scalar::rho>(Bz, index);

            auto const BdotB = bx * bx + by * by + bz * bz;

            double invDtWhistler = 0;
            for (std::size_t d = 0; d < dimension; ++d)
                invDtWhistler
                    += core::compute_whistler_(1.0 / meshSize[d], rho, BdotB) / meshSize[d];

            dt = std::min(dt, wave / invDtWhistler);
        });
    }

    return dt;
}



template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::advanceLevel(hierarchy_t const& hierarchy,
                                                     int const levelNumber,
                                                     IPhysicalModel_t& level_model,
                                                     IMessenger& fromCoarserMessenger,
                                                     double const currentTime, double const newTime)
{
    PHARE_LOG_SCOPE(1, "SolverPPC::advanceLevel");

    auto& model       = dynamic_cast<HybridModel&>(level_model);
    auto& fromCoarser = dynamic_cast<HybridMessenger&>(fromCoarserMessenger);
    auto& level       = setup_level(hierarchy, levelNumber);

    predictor1_(level, model, fromCoarser, currentTime, newTime);

    average_(level, model, fromCoarser, currentTime, newTime);

    moveIons_(level, model, fromCoarser, currentTime, newTime, core::UpdaterMode::domain_only);

    predictor2_(level, model, fromCoarser, currentTime, newTime);


    average_(level, model, fromCoarser, currentTime, newTime);

    moveIons_(level, model, fromCoarser, currentTime, newTime, core::UpdaterMode::all);

    corrector_(level, model, fromCoarser, currentTime, newTime);

    model.updateExternalField(level, newTime);
}




template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::predictor1_(level_t& level, HybridModel& model,
                                                    Messenger& fromCoarser,
                                                    double const currentTime, double const newTime)
{
    PHARE_LOG_SCOPE(1, "SolverPPC::predictor1_");

    TimeSetter setTime{level, model, newTime};

    Faraday_t faraday{level, model};
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::predictor1_.faraday");
        auto const dt = newTime - currentTime;
        faraday(model.state.electromag.B, model.state.electromag.E, electromagPred_.B, dt);
        setTime(electromagPred_.B);
    }
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::predictor1_.faraday::schedules");
        fromCoarser.fillMagneticGhosts(electromagPred_.B, level, newTime);
    }

    Ampere_t ampere{level, model};
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::predictor1_.ampere");
        ampere(electromagPred_.B, model.state.J);
        setTime(model.state.J);
    }


    Ohm_t ohm{ohm_info, level, model};
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::predictor1_.ohm");
        update_electrons(level, model);
        ohm(electromagPred_.B, electromagPred_.E, model.state.electrons);
        setTime(electromagPred_.E);
    }
}


template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::predictor2_(level_t& level, HybridModel& model,
                                                    Messenger& fromCoarser,
                                                    double const currentTime, double const newTime)
{
    PHARE_LOG_SCOPE(1, "SolverPPC::predictor2_");

    TimeSetter setTime{level, model, newTime};

    Faraday_t faraday{level, model};
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::predictor2_.faraday");
        auto dt = newTime - currentTime;
        faraday(model.state.electromag.B, electromagAvg_.E, electromagPred_.B, dt);
        setTime(electromagPred_.B);
    }
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::predictor2_.faraday::schedules");
        fromCoarser.fillMagneticGhosts(electromagPred_.B, level, newTime);
    }

    Ampere_t ampere{level, model};
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::predictor2_.ampere");
        ampere(electromagPred_.B, model.state.J);
        setTime(model.state.J);
    }

    Ohm_t ohm{ohm_info, level, model};
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::predictor2_.ohm");
        update_electrons(level, model);
        ohm(electromagPred_.B, electromagPred_.E, model.state.electrons);
        setTime(electromagPred_.E);
    }
}




template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::corrector_(level_t& level, HybridModel& model,
                                                   Messenger& fromCoarser, double const currentTime,
                                                   double const newTime)
{
    PHARE_LOG_SCOPE(1, "SolverPPC::corrector_");

    auto levelNumber = level.getLevelNumber();
    TimeSetter setTime{level, model, newTime};

    auto& electromag = model.state.electromag;
    Faraday_t faraday{level, model};
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::corrector_.faraday");
        auto dt = newTime - currentTime;
        faraday(electromag.B, electromagAvg_.E, electromag.B, dt);
        setTime(model.state.electromag.B);
    }
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::corrector_.faraday::schedules");
        fromCoarser.fillMagneticGhosts(model.state.electromag.B, level, newTime);
    }

    Ampere_t ampere{level, model};
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::corrector_.ampere");
        ampere(electromag.B, model.state.J);
        setTime(model.state.J);
    }

    Ohm_t ohm{ohm_info, level, model};
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::corrector_.ohm");

        update_electrons(level, model);
        ohm(electromag.B, electromag.E, model.state.electrons);
        setTime(model.state.electromag.E);
    }
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::corrector_.ohm::schedules");
        fromCoarser.fillElectricGhosts(model.state.electromag.E, level, newTime);
    }
}



template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::average_(level_t& level, HybridModel& model,
                                                 Messenger& fromCoarser, double const currentTime,
                                                 double const newTime)
{
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::average_");

        TimeSetter setTime{level, model, newTime};
        auto& rm         = *model.resourcesManager;
        auto& electromag = model.state.electromag;
        for (auto& _ : rm.enumerate(level, electromag, electromagPred_, electromagAvg_))
        {
            PHARE::core::average(electromag.B, electromagPred_.B, electromagAvg_.B);
            PHARE::core::average(electromag.E, electromagPred_.E, electromagAvg_.E);
        }

        setTime(electromagAvg_.B);
        setTime(electromagAvg_.E);
    }


    // the following will fill E on all edges of all ghost cells, including those
    // on domain border. For level ghosts, electric field will be obtained from
    // next coarser level E average

    PHARE_LOG_SCOPE(1, "SolverPPC::average::schedules");
    fromCoarser.fillElectricGhosts(electromagAvg_.E, level, (currentTime + newTime) / 2.);
}


void _debug_log_move_ions(auto& level, auto& model)
{
    auto& rm                              = *model.resourcesManager;
    std::size_t nbrLevelGhostOldParticles = 0;
    std::size_t nbrLevelGhostParticles    = 0;

    for (auto& patch : rm.enumerate(level, model.state.ions))
    {
        for (auto& pop : model.state.ions)
        {
            nbrLevelGhostOldParticles += pop.levelGhostParticlesOld().size();
            nbrLevelGhostParticles += pop.levelGhostParticles().size();

            if (nbrLevelGhostOldParticles < nbrLevelGhostParticles
                and nbrLevelGhostOldParticles > 0)
                throw std::runtime_error("Error - there are less old level ghost particles ("
                                         + std::to_string(nbrLevelGhostOldParticles)
                                         + ") than pushable ("
                                         + std::to_string(nbrLevelGhostParticles) + ")");
        }
    }
}


template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::moveIons_(level_t& level, HybridModel& model,
                                                  Messenger& fromCoarser, double const currentTime,
                                                  double const newTime, core::UpdaterMode mode)
{
    PHARE_DEBUG_DO(_debug_log_move_ions(level, model);)

    TimeSetter setTime{level, model, newTime};
    auto& ions = model.state.ions;

    pushIons_(level, model, newTime - currentTime, mode);
    setTime(ions); // before calling the messenger

    // the domain_only predictor deposits its pushed copies in the updater. Otherwise the
    // moments are deposited once every particle sits on the patch owning its cell, as at
    // level initialization: a particle leaving for a neighbor is deposited there, as a domain
    // particle, and the border sums complete the nodes shared by patches.
    if (mode != core::UpdaterMode::domain_only)
    {
        exchangeLeavers_(level, model, fromCoarser, newTime);
        collide_(level, model, currentTime, newTime); // every cell's particles are on one patch
        depositDomain_(level, model);
    }

    completeMoments_(level, model, fromCoarser, newTime);
}


template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::pushIons_(level_t& level, HybridModel& model,
                                                  double const dt, core::UpdaterMode mode)
{
    auto& rm   = *model.resourcesManager;
    auto& ions = model.state.ions;
    try
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::moveIons");
        for (auto& patch : rm.enumerate(level, ions, electromagAvg_))
            ionUpdater_.updatePopulations(ions, electromagAvg_, patchBoxing_(level, *patch), dt,
                                          mode);
    }
    catch (core::DictionaryException const& ex)
    {
        PHARE_LOG_ERROR(ex());
    }
    if (mpi::any_errors())
        throw core::DictionaryException{}("ID", "Updater::updatePopulations");
}


// hands each leaving particle to the patch owning its cell, as a domain particle
template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::exchangeLeavers_(level_t& level, HybridModel& model,
                                                         Messenger& fromCoarser,
                                                         double const newTime)
{
    PHARE_LOG_SCOPE(1, "SolverPPC::moveIons::fillIonGhostParticles");
    auto& rm   = *model.resourcesManager;
    auto& ions = model.state.ions;

    // the filter below is exact only if the updater kept owned domain particles only
    PHARE_DEBUG_DO({
        for (auto& patch : rm.enumerate(level, ions))
        {
            auto const& boxes = patchBoxing_(level, *patch);
            for (auto const& pop : ions)
                for (auto const& particle : pop.domainParticles())
                    if (!boxes.isOwned(particle.iCell))
                        throw std::runtime_error("domain particle outside owned cells");
        }
    })

    fromCoarser.fillIonGhostParticles(ions, level, newTime);

    // the exchange hands a leaving particle to every patch whose domain contains its
    // cell; on overlapping patches only the owner keeps it
    for (auto& patch : rm.enumerate(level, ions))
        ions.eraseDomainParticlesIn(patchBoxing_(level, *patch).nonOwnedBoxes);
}


// collides the domain particles of each patch, every `every` steps, over `every` steps
template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::collide_(level_t& level, HybridModel& model,
                                                 double const currentTime, double const newTime)
{
    auto const dt   = newTime - currentTime;
    auto const step = std::llround(currentTime / dt); // the same after a restart
    if (!collisions_.collidesAt(step))
        return;

    PHARE_LOG_SCOPE(1, "SolverPPC::moveIons::collisions");
    using core::collisions::combine;
    auto& rm               = *model.resourcesManager;
    auto& ions             = model.state.ions;
    auto const key         = combine(combine(collisions_.seed, level.getLevelNumber()), step);
    auto const collisionDt = dt * collisions_.every;
    for (auto& patch : rm.enumerate(level, ions))
        collisions_(ions, patchBoxing_(level, *patch).domainBox, key, collisionDt);

    auto constexpr warningCheckEvery = 100; // collision steps, a collective MPI call each
    if (++collisionSteps_ % warningCheckEvery == 0)
        warnOnCollisions_();
}


template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::depositDomain_(level_t& level, HybridModel& model)
{
    PHARE_LOG_SCOPE(1, "SolverPPC::moveIons::depositDomain");
    auto& rm   = *model.resourcesManager;
    auto& ions = model.state.ions;
    for (auto& patch : rm.enumerate(level, ions))
        ionUpdater_.depositDomain(ions, patchBoxing_(level, *patch).layout);
}


// level ghost particles, border sums, then the total moments and their ghosts
template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::completeMoments_(level_t& level, HybridModel& model,
                                                         Messenger& fromCoarser,
                                                         double const newTime)
{
    auto& rm   = *model.resourcesManager;
    auto& ions = model.state.ions;

    // level ghost particles are deposited by one patch each, the border sums then add them up
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::moveIons::fillIonPopMomentGhosts");
        fromCoarser.fillIonPopMomentGhosts(ions, level, newTime);
    }
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::moveIons::fillFluxBorders");
        fromCoarser.fillFluxBorders(ions, level, newTime);
    }
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::moveIons::fillDensityBorders");
        fromCoarser.fillDensityBorders(ions, level, newTime);
    }

    for (auto& patch : rm.enumerate(level, ions))
        ionUpdater_.updateIons(ions, amr::layoutFromPatch<GridLayout>(*patch));

    {
        PHARE_LOG_SCOPE(1, "SolverPPC::moveIons::fillIonMomentGhosts");
        fromCoarser.fillIonMomentGhosts(ions, level, newTime);
    }
}



} // namespace PHARE::solver




#endif
