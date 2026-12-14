#ifndef PHARE_SIMULATOR_SIMULATOR_HPP
#define PHARE_SIMULATOR_SIMULATOR_HPP

#include "phare_solver.hpp"

#include "core/def.hpp"
#include "core/errors.hpp"
#include "core/logger.hpp"
#include "core/utilities/env.hpp"
#include "core/utilities/scratch.hpp"
#include "mpi/mpi_utils.hpp"
#include "core/utilities/timestamps.hpp"

#include "amr/wrappers/hierarchy.hpp"
#include "amr/wrappers/integrator.hpp"
#include "amr/messengers/refinement_config.hpp"
#include "amr/tagging/tagger_factory.hpp"
#include "amr/messengers/messenger_factory.hpp"
#include "amr/load_balancing/load_balancer_details.hpp"
#include "amr/load_balancing/load_balancer_manager.hpp"
#include "amr/load_balancing/load_balancer_estimator_hybrid.hpp"
#include "amr/load_balancing/load_balancer_estimator_mhd.hpp"

#include "diagnostic/diagnostics.hpp"

#include "restarts/restarts.hpp"
#include "simulator/simulator_def.hpp"

#include <stdexcept>
#include <vector>
#include <string>
#include <algorithm>


namespace PHARE
{

template<auto opts>
class Simulator : public ISimulator
{
public:
    auto static constexpr options = opts;

    std::size_t static constexpr dimension     = opts.dimension;
    std::size_t static constexpr interp_order  = opts.interp_order;
    std::size_t static constexpr nbRefinedPart = opts.nbRefinedPart;

    using SAMRAITypes            = PHARE::amr::SAMRAI_Types;
    using PHARETypes             = solver::PHARE_Types<opts>;
    using IPhysicalModel         = PHARE::solver::IPhysicalModel<SAMRAITypes>;
    using MessengerFactory       = PHARETypes::MessengerFactory;
    using MultiPhysicsIntegrator = PHARETypes::MultiPhysicsIntegrator_t;
    using SimFunctorParams       = core::PHARE_Sim_Types::SimFunctorParams;
    using SimFunctors            = core::PHARE_Sim_Types::SimulationFunctors;
    using Integrator             = PHARE::amr::Integrator<dimension>;


    // does nothing that can throw, see setup()
    Simulator(std::shared_ptr<PHARE::amr::Hierarchy> const& hierarchy) noexcept
        : hierarchy_{hierarchy}
    {
    }

    // throwing setup, the destructor still runs if it throws
    void setup(PHARE::initializer::PHAREDict const& dict);

    ~Simulator()
    {
        if (coutbuf != nullptr)
            std::cout.rdbuf(coutbuf);
        core::clean_scratch<double>();
    }


    NO_DISCARD double startTime() override { return startTime_; }
    NO_DISCARD double endTime() override { return finalTime_; }
    NO_DISCARD double timeStep() override { return dt_; }
    NO_DISCARD double currentTime() override { return currentTime_; }
    // constant dt: after time_step_nbr steps, t is final_time give or take the rounding of the
    // sum of the steps, so steps are counted rather than t compared. Adaptive dt: the last step
    // lands on final_time exactly.
    NO_DISCARD bool finished() override
    {
        if (timeStepType_ == core::TimeStepType::adaptive)
            return !(currentTime_ < finalTime_);
        return stepsTaken_ >= timeStepNbr_;
    }

    void initialize() override;
    double advance() override;

    std::vector<int> const& domainBox() const override { return hierarchy_->domainBox(); }
    std::vector<double> const& cellWidth() const override { return hierarchy_->cellWidth(); }
    std::size_t interporder() const override { return interp_order; }

    NO_DISCARD auto& getHybridModel() { return hyb_.model_; }
    NO_DISCARD auto& getMHDModel() { return mhd_.model_; }
    NO_DISCARD auto& getMultiPhysicsIntegrator() { return multiphysInteg_; }

    NO_DISCARD std::string to_str() override;

    bool dump_diagnostics(double timestamp, double timestep) override
    {
        bool dumped = false;
        for (auto& dMan : dMans_)
            dumped = dMan->dump(timestamp, timestep) or dumped;
        return dumped;
    }
    bool dump_restarts(double timestamp, double timestep) override
    {
        if (rMan_)
            return rMan_->dump(timestamp, timestep);
        return false;
    }

    // closes diagnostic files left open by flush_every, the next dump reopens them
    void flush_diagnostics() override
    {
        for (auto& dMan : dMans_)
            dMan->flush();
    }



protected:
    // provided to force flush for diags
    void reset_dman() { this->dMans_.clear(); }

private:
    auto find_model(std::string name);

    std::unique_ptr<std::ofstream> static log_file()
    {
        // ".log" directory is not created here, but in simulator.py
        if (auto log = core::get_env("PHARE_LOG"))
        {
            if (log == "RANK_FILES")
                return std::make_unique<std::ofstream>(".log/" + std::to_string(mpi::rank())
                                                       + ".out");


            if (log == "DATETIME_FILES")
            {
                auto date_time = mpi::date_time();
                auto rank      = std::to_string(mpi::rank());
                auto size      = std::to_string(mpi::size());
                return std::make_unique<std::ofstream>(".log/" + date_time + "_" + rank + "_of_"
                                                       + size + ".out");
            }

            if (log == "NULL")
                return std::make_unique<std::ofstream>("/dev/null");

            if (log != "CLI")
                throw std::runtime_error(
                    "PHARE_LOG invalid type, valid keys are RANK_FILES/DATETIME_FILES/CLI/NULL");
        }

        return nullptr;
    }

    std::unique_ptr<std::ofstream> log_out;
    std::streambuf* coutbuf = nullptr;
    std::shared_ptr<PHARE::amr::Hierarchy> hierarchy_;

protected:
    std::unique_ptr<Integrator> integrator_;

private:
    std::vector<std::string> modelNames_;
    std::vector<PHARE::amr::MessengerDescriptor> descriptors_;
    MessengerFactory messengerFactory_{{}};


    int maxLevelNumber_              = 0;
    int maxMHDLevel_                 = 0;
    double dt_                       = 0;
    core::TimeStepType timeStepType_ = core::TimeStepType::constant;
    int timeStepNbr_                 = 0;
    double startTime_                = 0;
    double finalTime_                = 0;
    double currentTime_              = 0;
    int stepsTaken_                  = 0; // by this job, for a constant dt
    std::size_t fineDumpLvlMax       = 0;
    bool isInitialized               = false;

    bool allowEmergencyDumps = false;

    // empty when opts has the corresponding model disabled, see phare_solver.hpp
    solver::HybridSimState<opts> hyb_;
    solver::MHDSimState<opts> mhd_;

    // at most one manager per model, each built from that model's resources. With both models
    // each manager writes the levels of its model only, the MHD one first (diagnostics_init)
    std::vector<std::unique_ptr<PHARE::diagnostic::IDiagnosticsManager>> dMans_;
    // the diagnostic files the managers have created so far, for those several managers write
    std::shared_ptr<std::unordered_set<std::string>> diagFilesOfTheRun_
        = std::make_shared<std::unordered_set<std::string>>();
    // One for the run, whatever its models: a restart file is the whole hierarchy.
    std::unique_ptr<PHARE::restarts::IRestartsManager> rMan_;

    // the patch data of every model of the run, those SAMRAI writes in a restart file
    // (ResourcesManagerGlobals::registerForRestarts)
    struct ResourcesOfTheRun
    {
        NO_DISCARD auto restart_patch_data_ids() const
        {
            return amr::ResourcesManagerGlobals::ALL_IDS();
        }
    };
    ResourcesOfTheRun resourcesOfTheRun_;

    SimFunctors functors_;

    SimFunctors functors_setup(PHARE::initializer::PHAREDict const& dict)
    {
        return {{"pre_advance", {/*empty vector*/}}};
    }

    std::shared_ptr<MultiPhysicsIntegrator> multiphysInteg_{nullptr};



    void diagnostics_init(initializer::PHAREDict const&, auto& model, int minLevel, int maxLevel);
    void restarts_init(initializer::PHAREDict const&, auto& resourcesManager);
    void check_coupled_run(initializer::PHAREDict const&);
    void hybrid_register(initializer::PHAREDict const&);
    void hybrid_init(initializer::PHAREDict const&);
    void mhd_register(initializer::PHAREDict const&);
    void mhd_init(initializer::PHAREDict const&);
    void finalize_init(PHARE::initializer::PHAREDict const& dict);

    void handle_dictionary_exception(core::DictionaryException const& ex);
};


namespace
{
    inline auto logging(std::unique_ptr<std::ofstream>& log_out)
    {
        std::streambuf* buf = nullptr;
        if (log_out)
        {
            buf = std::cout.rdbuf();
            std::cout.rdbuf(log_out->rdbuf());
        }
        return buf;
    }
} // namespace



//-----------------------------------------------------------------------------
//                           Definitions
//-----------------------------------------------------------------------------

// the diagnostics of a model, on the levels [minLevel, maxLevel] it is registered on
template<auto opts>
void Simulator<opts>::diagnostics_init(initializer::PHAREDict const& dict, auto& model,
                                       int const minLevel, int const maxLevel)
{
    using Model = std::decay_t<decltype(model)>;

    if (bool const coupled = find_model("HybridModel") and find_model("MHDModel"); coupled)
    {
        // The model's data exists on its levels only: its manager is bound to them, for regular,
        // per-level and emergency dumps alike.
        initializer::PHAREDict bounded = dict;
        bounded["min_level"]           = minLevel;
        bounded["max_level"]           = maxLevel;

        // Both models write these quantities, each on its levels of the same file: the manager
        // that dumps one first in the run creates its file, the other adds to it. Which one
        // comes first depends on the dump: MHD for a dump of every level, hybrid for a dump of
        // one of its levels alone.
        bounded["shared_quantities"] = std::vector<std::string>{"/EM_B", "/EM_B0", "/tags"};

        dMans_.push_back(PHARE::diagnostic::DiagnosticsManagerResolver::make_unique(
            *hierarchy_, model, bounded, diagFilesOfTheRun_));
    }
    else
        dMans_.push_back(
            PHARE::diagnostic::DiagnosticsManagerResolver::make_unique(*hierarchy_, model, dict));

    dMans_.back()->requests_on_step_grid(timeStepType_ == core::TimeStepType::constant);

    if (dict.contains("fine_dump_lvl_max"))
    {
        auto fine_dump_lvl_max = dict["fine_dump_lvl_max"].template to<int>();

        if (fine_dump_lvl_max > 0)
        { // copy for later
            this->fineDumpLvlMax                  = static_cast<std::size_t>(fine_dump_lvl_max);
            functors_["pre_advance"]["fine_dump"] = [&](SimFunctorParams const& params) {
                std::size_t level_nbr = params["level_nbr"].template to<int>();
                auto timestamp        = params["timestamp"].template to<double>();

                // a manager skips the levels of another model
                if (this->fineDumpLvlMax >= level_nbr)
                    for (auto& dMan : this->dMans_)
                        dMan->dump_level(level_nbr, timestamp);
            };
        }
    }

    this->allowEmergencyDumps = cppdict::get_value(dict, "allow_emergency_dumps", false);
}

template<auto opts>
void Simulator<opts>::finalize_init(initializer::PHAREDict const& dict)
{
    auto const lb_info = amr::LoadBalancerDetails::FROM(dict["simulation"]["AMR"]["loadbalancing"]);
    auto lbm_          = std::make_unique<amr::LoadBalancerManager<opts.dimension>>(dict);
    auto loadBalancer_db = std::make_shared<SAMRAI::tbox::MemoryDatabase>("LoadBalancerDB");
    loadBalancer_db->putDouble("flexible_load_tolerance", lb_info.tolerance);
    auto loadBalancer = std::make_shared<SAMRAI::mesh::CascadePartitioner>(
        SAMRAI::tbox::Dimension{dimension}, "LoadBalancer", loadBalancer_db);

    // Load balancers break with refinement boxes - only tagging supported
    /*
      P=0000000:Program abort called in file ``/.../SAMRAI/xfer/RefineSchedule.cpp'' at line
      369 P=0000000:ERROR MESSAGE: P=0000000:RefineSchedule:RefineSchedule error: We are not
      currently P=0000000:supporting RefineSchedules with the source level finer
      P=0000000:than the destination level
    */
    if (lb_info.active and !dict["simulation"]["AMR"]["refinement"].contains("tagging"))
        throw std::runtime_error("LoadBalancer is not supported with refinement boxes");

    if (lb_info.active)
    {
        if constexpr (has_hybrid_v<opts>)
        {
            if (find_model("HybridModel"))
            {
                auto lbe_ = std::make_shared<amr::LoadBalancerEstimatorHybrid<PHARETypes>>(
                    lb_info.mode, lbm_->getId());
                lbm_->addLoadBalancerEstimator(maxMHDLevel_, maxLevelNumber_ - 1, std::move(lbe_));
            }
        }
        if constexpr (has_mhd_v<opts>)
        {
            if (find_model("MHDModel"))
            {
                auto lbe_
                    = std::make_shared<amr::LoadBalancerEstimatorMHD<PHARETypes>>(lbm_->getId());
                lbm_->addLoadBalancerEstimator(0, maxMHDLevel_ - 1, std::move(lbe_));
            }
        }
        lbm_->setLoadBalancer(loadBalancer);
    }
    auto const lbm_id = lbm_->getId(); // moved on next line
    multiphysInteg_->setLoadBalancerManager(std::move(lbm_));

    integrator_ = std::make_unique<Integrator>(dict, hierarchy_, multiphysInteg_, multiphysInteg_,
                                               loadBalancer, finalTime_, lb_info, lbm_id);
    startTime_   = integrator_->currentTime();
    currentTime_ = startTime_;

    // check SAMRAI and PHARE's time consistency after a restart
    if (auto const phareStartTime = cppdict::get_value(dict, "simulation/start_time", startTime_);
        phareStartTime != startTime_)
        throw std::runtime_error(
            "Simulator: PHARE start time " + core::to_string_exact(phareStartTime)
            + " differs from the restored time " + core::to_string_exact(startTime_)
            + " of restart folder "
            + cppdict::get_value(dict, "simulation/restarts/loadPath", std::string{}));

    multiphysInteg_->setRestartTime(startTime_);
}


template<auto opts>
void Simulator<opts>::restarts_init(initializer::PHAREDict const& dict, auto& resourcesManager)
{
    if (dict["simulation"].contains("restarts"))
    {
        rMan_ = restarts::RestartsManagerResolver::make_unique(*hierarchy_, resourcesManager,
                                                               dict["simulation"]["restarts"]);
        rMan_->requests_on_step_grid(timeStepType_ == core::TimeStepType::constant);
    }
}


// a run with both models: MHD on levels [0, max_mhd_level), hybrid on the levels above
template<auto opts>
void Simulator<opts>::check_coupled_run(initializer::PHAREDict const& dict)
{
    if (maxMHDLevel_ < 1 or maxMHDLevel_ >= maxLevelNumber_)
        throw std::runtime_error("a run with both models needs 0 < max_mhd_level ("
                                 + std::to_string(maxMHDLevel_) + ") < max_nbr_levels ("
                                 + std::to_string(maxLevelNumber_) + ")");

    // in adaptive mode the integrator asks every level's solver for a stable time step, which the
    // hybrid solver cannot give
    if (timeStepType_ != core::TimeStepType::constant)
        throw std::runtime_error("a run with both models needs a fixed time_step");

    // one vtkhdf file holds every level of a quantity under one layout, which two managers
    // writing each its own levels do not give
    if (auto const format
        = cppdict::get_value(dict, "simulation/diagnostics/format", std::string{"phareh5"});
        dict["simulation"].contains("diagnostics") and format != "phareh5")
        throw std::runtime_error("a run with both models writes phareh5 diagnostics only, not "
                                 + format);
}


// the hybrid model and its solver, on levels [max_mhd_level, max_nbr_levels)
template<auto opts>
void Simulator<opts>::hybrid_register(initializer::PHAREDict const& dict)
{
    using HybridModel = PHARETypes::Hybrid::Model_t;
    using SolverPPC   = PHARETypes::Hybrid::Solver_t;
    using ResMan_t    = HybridModel::resources_manager_type;

    hyb_.resman_ = std::make_shared<ResMan_t>();
    hyb_.model_  = std::make_shared<HybridModel>(dict["simulation"], hyb_.resman_);
    hyb_.resman_->registerResources(hyb_.model_->state); // still valid, never moved
    hyb_.resman_->registerResources(hyb_.model_->externalFieldManager.state());

    multiphysInteg_->registerModel(maxMHDLevel_, maxLevelNumber_ - 1, hyb_.model_);

    multiphysInteg_->registerAndInitSolver(maxMHDLevel_, maxLevelNumber_ - 1,
                                           std::make_unique<SolverPPC>(dict["simulation"]["algo"]));
}


// the hybrid tagger and outputs, once the messengers are set up
template<auto opts>
void Simulator<opts>::hybrid_init(initializer::PHAREDict const& dict)
{
    using HybridModel = PHARETypes::Hybrid::Model_t;

    // hard coded for now, should get some params later from the dict
    if (dict["simulation"]["AMR"]["refinement"].contains("tagging"))
    {
        if (dict["simulation"]["AMR"]["refinement"]["tagging"]["method"].template to<std::string>()
            != "none")
        {
            auto hybridTagger_ = amr::TaggerFactory<HybridModel>::make(
                dict["simulation"]["AMR"]["refinement"]["tagging"]);
            multiphysInteg_->registerTagger(maxMHDLevel_, maxLevelNumber_ - 1,
                                            std::move(hybridTagger_));
        }
    }

    if (dict["simulation"].contains("diagnostics"))
        diagnostics_init(dict["simulation"]["diagnostics"], *hyb_.model_, maxMHDLevel_,
                         maxLevelNumber_ - 1);

    if (!find_model("MHDModel"))
        restarts_init(dict, *hyb_.resman_);
}


// the MHD model and its solver, on levels [0, max_mhd_level)
template<auto opts>
void Simulator<opts>::mhd_register(initializer::PHAREDict const& dict)
{
    using MHDModel  = PHARETypes::MHD::Model_t;
    using SolverMHD = PHARETypes::MHD::Solver_t;
    using ResMan_t  = MHDModel::resources_manager_type;

    mhd_.resman_ = std::make_shared<ResMan_t>();
    mhd_.model_  = std::make_shared<MHDModel>(dict["simulation"], mhd_.resman_);
    mhd_.resman_->registerResources(mhd_.model_->state);
    mhd_.resman_->registerResources(mhd_.model_->externalFieldManager.state());

    multiphysInteg_->registerModel(0, maxMHDLevel_ - 1, mhd_.model_);

    multiphysInteg_->registerAndInitSolver(0, maxMHDLevel_ - 1,
                                           std::make_unique<SolverMHD>(dict["simulation"]["algo"]));
}


// the MHD tagger and outputs, once the messengers are set up
template<auto opts>
void Simulator<opts>::mhd_init(initializer::PHAREDict const& dict)
{
    using MHDModel = PHARETypes::MHD::Model_t;

    if (dict["simulation"]["AMR"]["refinement"].contains("tagging"))
    {
        if (dict["simulation"]["AMR"]["refinement"]["tagging"]["method"].template to<std::string>()
            != "none")
        {
            auto mhdTagger_ = amr::TaggerFactory<MHDModel>::make(
                dict["simulation"]["AMR"]["refinement"]["tagging"]);
            multiphysInteg_->registerTagger(0, maxMHDLevel_ - 1, std::move(mhdTagger_));
        }
    }

    if (dict["simulation"].contains("diagnostics"))
        diagnostics_init(dict["simulation"]["diagnostics"], *mhd_.model_, 0, maxMHDLevel_ - 1);

    if (!find_model("HybridModel"))
        restarts_init(dict, *mhd_.resman_);
}



template<auto opts>
void Simulator<opts>::setup(PHARE::initializer::PHAREDict const& dict)
{
    if (bool const already_setup = multiphysInteg_ != nullptr; already_setup)
        throw std::runtime_error("Simulator::setup already called");

    log_out = log_file();
    coutbuf = logging(log_out);

    if (!hierarchy_)
        throw std::runtime_error("NO HIERARCHY!");

    modelNames_       = dict["simulation"]["models"].template to<std::vector<std::string>>();
    descriptors_      = PHARE::amr::makeDescriptors(modelNames_);
    messengerFactory_ = MessengerFactory{descriptors_, PHARE::amr::RefinementConfig::FROM(dict),
                                         PHARE::amr::MHDHybridConfig::FROM(dict)};
    maxLevelNumber_   = dict["simulation"]["AMR"]["max_nbr_levels"].template to<int>();
    maxMHDLevel_      = dict["simulation"]["AMR"]["max_mhd_level"].template to<int>();
    dt_               = cppdict::get_value(dict, "simulation/time_step/value", 0.);
    timeStepType_
        = cppdict::get_value(dict, "simulation/time_step/mode", core::TimeStepType::constant);
    timeStepNbr_    = cppdict::get_value(dict, "simulation/time_step_nbr", 0);
    finalTime_      = dict["simulation"]["final_time"].template to<double>();
    functors_       = functors_setup(dict);
    multiphysInteg_ = std::make_shared<MultiPhysicsIntegrator>(dict["simulation"], functors_);

    // the build enabling a model (static_assert in solver::PHARE_Types) is not enough: the dict
    // still has to ask for one of them by name.
    bool const useHybrid = find_model("HybridModel");
    bool const useMHD    = find_model("MHDModel");

    if (useHybrid and !has_hybrid_v<opts>)
        throw std::runtime_error("HybridModel requested but this build has no hybrid support");
    if (useMHD and !has_mhd_v<opts>)
        throw std::runtime_error("MHDModel requested but this build has no MHD support");

    if (!useHybrid and !useMHD)
    {
        std::string names;
        for (auto const& name : modelNames_)
            names += (names.empty() ? "" : ", ") + name;
        throw std::runtime_error("unsupported model, none of [" + names
                                 + "] is supported by this build");
    }

    if (useHybrid and useMHD)
        check_coupled_run(dict);

    // every model is registered on its levels before the messengers between levels are made
    if constexpr (has_hybrid_v<opts>)
        if (useHybrid)
            hybrid_register(dict);
    if constexpr (has_mhd_v<opts>)
        if (useMHD)
            mhd_register(dict);

    multiphysInteg_->registerAndSetupMessengers(messengerFactory_);

    // MHD first: the managers of the models dump in this order, from the coarsest levels
    if constexpr (has_mhd_v<opts>)
        if (useMHD)
            mhd_init(dict);
    if constexpr (has_hybrid_v<opts>)
        if (useHybrid)
            hybrid_init(dict);

    // With both models, the restart files hold the patch data of the two: the ids a restarted
    // run asks SAMRAI to read back are those of both resources managers, in one list.
    if (useHybrid and useMHD)
        restarts_init(dict, resourcesOfTheRun_);

    finalize_init(dict);

    amr::ResourcesManagerGlobals::registerForRestarts();
}



template<auto opts>
std::string Simulator<opts>::to_str()
{
    std::stringstream ss;
    ss << "PHARE SIMULATOR\n";
    ss << "------------------------------------\n";
    ss << "interpolation order  : " << interp_order << "\n";
    ss << "dimension            : " << dimension << "\n";
    ss << "time step            : " << dt_ << "\n";
    ss << "number of time steps : " << timeStepNbr_ << "\n";
    if constexpr (has_hybrid_v<opts>)
    {
        if (hyb_.model_)
            ss << core::to_str(hyb_.model_->state);
    }
    if constexpr (has_mhd_v<opts>)
    {
        if (mhd_.model_)
            ss << core::to_str(mhd_.model_->state);
    }
    return ss.str();
}




template<auto opts>
void Simulator<opts>::initialize()
{
    PHARE_LOG_SCOPE(1, "Simulator::initialize");

    if (bool const needs_setup = multiphysInteg_ == nullptr; needs_setup)
        throw std::runtime_error("Simulator::initialize: setup() needs to be called first");

    std::optional<std::string> error = std::nullopt;

    try
    {
        if (isInitialized)
            throw std::runtime_error("cannot initialize  - simulator already isInitialized");

        if (integrator_ == nullptr)
            throw std::runtime_error("Error - Simulator has no integrator");

        integrator_->initialize();

        // First dt_ for the init dump
        if (timeStepType_ == core::TimeStepType::adaptive)
        {
            double const dt = multiphysInteg_->initialStableDt(*hierarchy_, currentTime_);
            dt_ = finalTime_ > currentTime_ ? std::min(dt, finalTime_ - currentTime_) : dt;
        }
    }
    catch (core::DictionaryException const& ex)
    {
        handle_dictionary_exception(ex);
        error = std::string{"DICTIONARY EXCEPTION CAUGHT: "} + ex.what();
        PHARE_LOG_ERROR(*error);
    }
    catch (std::exception const& e)
    {
        error = std::string{"EXCEPTION CAUGHT: "} + e.what();
        PHARE_LOG_ERROR(*error);
    }
    catch (...)
    {
        error = "UNKNOWN EXCEPTION CAUGHT";
        PHARE_LOG_ERROR(*error);
    }

    if (mpi::any_errors())
    {
        this->dMans_.clear(); // closes/flushes hdf5 files
        if (error)
            throw std::runtime_error(*error);
        throw std::runtime_error("forcing error");
    }

    isInitialized = true;

    if (hierarchy_->isFromRestart())
        hierarchy_->closeRestartFile();
}


template<auto opts>
double Simulator<opts>::advance()
{
    PHARE_LOG_SCOPE(1, "Simulator::advance");

    std::optional<std::string> error = std::nullopt;

    try
    {
        if (!integrator_)
            throw std::runtime_error("Error - no valid integrator in the simulator");

        if (finished())
            throw std::runtime_error(
                "Simulator::advance: the simulation is already at its final time "
                + core::to_string_exact(finalTime_));

        // SAMRAI keeps the time: it adds dt each step, so the time is all a restart needs to go
        // on exactly as the run it continues. With a constant dt every step is dt, the last one
        // too: a run that goes further takes the very same steps. Adaptive dt: the last step is
        // cut to the time remaining and lands on the final time exactly.
        bool last = false;
        if (timeStepType_ == core::TimeStepType::adaptive)
        {
            double constexpr sliver = 1e-6;
            double const stable     = multiphysInteg_->computeStableDt(*hierarchy_, currentTime_);
            double const remaining  = finalTime_ - currentTime_;
            last                    = remaining - stable <= sliver * stable;
            dt_                     = last ? remaining : stable;
        }

        if (last)
            integrator_->advanceTo(finalTime_);
        else
            integrator_->advance(dt_);
        ++stepsTaken_;
        currentTime_ = integrator_->currentTime();
    }
    catch (core::DictionaryException const& ex)
    {
        handle_dictionary_exception(ex);
        error = std::string{"DICTIONARY EXCEPTION CAUGHT: "} + ex.what();
        PHARE_LOG_ERROR(*error);
    }
    catch (std::exception const& e)
    {
        error = std::string{"EXCEPTION CAUGHT: "} + e.what();
        PHARE_LOG_ERROR(*error);
    }
    catch (...)
    {
        error = "UNKNOWN EXCEPTION CAUGHT";
        PHARE_LOG_ERROR(*error);
    }

    if (mpi::any_errors())
    {
        this->dMans_.clear(); // closes/flushes hdf5 files
        if (error)
            throw std::runtime_error(*error);
        throw std::runtime_error("forcing error");
    }

    return dt_;
}

template<auto opts>
void Simulator<opts>::handle_dictionary_exception(core::DictionaryException const& ex)
{
    constexpr static std::array dump_exceptions{"Updater::updatePopulations",
                                                "HybridLevelInitializer::initialize",
                                                "SolverMHD::advanceLevel"};
    if (this->allowEmergencyDumps)
        for (auto const& exception_id : dump_exceptions)
            if (ex.id() == exception_id)
                // from level 0, and a manager skips the levels of another model
                for (int ilvl = 0; ilvl < hierarchy_->getMaxNumberOfLevels(); ++ilvl)
                    for (auto& dMan : this->dMans_)
                        dMan->dump_level(ilvl, currentTime_);
}

template<auto opts>
auto Simulator<opts>::find_model(std::string name)
{
    if (modelNames_.empty())
        throw std::runtime_error("Simulator: No models found!");
    return std::find(std::begin(modelNames_), std::end(modelNames_), name) != std::end(modelNames_);
}


template<typename Simulator>
std::unique_ptr<Simulator> makeSimulator(std::shared_ptr<amr::Hierarchy> const& hierarchy)
{
    auto sim = std::make_unique<Simulator>(hierarchy);
    sim->setup(initializer::PHAREDictHandler::INSTANCE().dict()); // owned: destructed on throw
    return sim;
}


struct SimulatorMaker
{
    SimulatorMaker(std::shared_ptr<PHARE::amr::Hierarchy>& hierarchy)
        : hierarchy_{hierarchy}
    {
    }

    std::shared_ptr<PHARE::amr::Hierarchy>& hierarchy_;

    template<auto opts>
    std::unique_ptr<ISimulator> operator()(SimOpts const& r_opts)
    {
        if (r_opts == opts)
            return makeSimulator<Simulator<opts>>(hierarchy_);
        return nullptr;
    }
};


} // namespace PHARE

#endif /*PHARE_SIMULATOR_SIMULATOR_H*/
