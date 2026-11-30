#ifndef INTEGRATOR_HPP
#define INTEGRATOR_HPP

#include "core/logger.hpp"

#include "phare_mpi.hpp" // IWYU pragma: keep
#include "mpi/mpi_utils.hpp"


#include <SAMRAI/mesh/BalanceUtilities.h>
#include <SAMRAI/algs/TimeRefinementIntegrator.h>
#include <SAMRAI/geom/CartesianGridGeometry.h>
#include <SAMRAI/hier/Box.h>
#include <SAMRAI/hier/BoxContainer.h>
#include <SAMRAI/hier/IntVector.h>
#include <SAMRAI/hier/PatchHierarchy.h>
#include <SAMRAI/mesh/TileClustering.h>

#include <sstream>
#include <SAMRAI/mesh/BergerRigoutsos.h>
#include <SAMRAI/mesh/GriddingAlgorithm.h>
#include <SAMRAI/mesh/StandardTagAndInitialize.h>
#include <SAMRAI/mesh/CascadePartitioner.h>
#include <SAMRAI/tbox/Database.h>
#include <SAMRAI/tbox/DatabaseBox.h>
#include <SAMRAI/tbox/InputManager.h>
#include <SAMRAI/tbox/MemoryDatabase.h>
#include <SAMRAI/tbox/RestartManager.h>

#include <limits>
#include <stdexcept>
#include <tuple>


#include "initializer/data_provider.hpp"
#include "core/utilities/timestamps.hpp"

#include "amr/load_balancing/load_balancer_details.hpp"
#include "amr/load_balancing/coarsest_rebalance_check.hpp"
#include "amr/wrappers/regrid_cadence.hpp"


namespace PHARE::amr
{

template<std::size_t _dimension>
class Integrator
{
    bool static _is_tagging_refinement(initializer::PHAREDict const& dict)
    {
        return cppdict::get_value(dict, "simulation/AMR/refinement/tagging/method",
                                  std::string{"none"})
               == std::string{"auto"};
    }

    // L0 is MHD if there are any MHD levels, only a hybrid L0 is ever rebalanced explicitly
    bool static _is_hybrid_coarsest(initializer::PHAREDict const& dict)
    {
        return cppdict::get_value(dict, "simulation/AMR/max_mhd_level", 0) == 0;
    }


public:
    static constexpr std::size_t dimension = _dimension;

    double currentTime() const { return timeRefIntegrator_->getIntegratorTime(); }

    // one step of dt: SAMRAI adds dt to its time
    void advance(double const dt)
    {
        bool rebalance_coarsest_now = _should_rebalance_now();
        timeRefIntegrator_->advanceHierarchy(dt, rebalance_coarsest_now);
        ++time_step_idx;
    }

    // one step that ends exactly at newTime (the final time)
    void advanceTo(double const newTime)
    {
        auto const t = currentTime();

        // the dt such that SAMRAI's t + dt lands on newTime exactly
        advance(core::dt_between(t, newTime));

        if (!core::reaches_target(currentTime(), newTime))
            throw std::runtime_error(
                "Integrator::advanceTo: SAMRAI time " + core::to_string_exact(currentTime())
                + " did not land on the new time " + core::to_string_exact(newTime)
                + " from t = " + core::to_string_exact(t));
    }

    void initialize() { timeRefIntegrator_->initializeHierarchy(); }

    auto griddingAlgorithm() const { return timeRefIntegrator_->getGriddingAlgorithm(); }

    Integrator(PHARE::initializer::PHAREDict const& dict,
               std::shared_ptr<SAMRAI::hier::PatchHierarchy> hierarchy,
               std::shared_ptr<SAMRAI::algs::TimeRefinementLevelStrategy> timeRefLevelStrategy,
               std::shared_ptr<SAMRAI::mesh::StandardTagAndInitStrategy> tagAndInitStrategy,
               std::shared_ptr<SAMRAI::mesh::CascadePartitioner> loadBalancer, //
               double endTime, amr::LoadBalancerDetails const& lb_info, int loadBalancerPatchId);

private:
    amr::LoadBalancerDetails const lb_info_;
    bool const is_tagging_refinement = false;
    bool const is_hybrid_coarsest    = false;
    int loadBalancerPatchId_         = -1;
    std::size_t time_step_idx        = 0;
    CoarsestRebalanceCheck auto_rebalance_check_;


    std::shared_ptr<SAMRAI::algs::TimeRefinementIntegrator> timeRefIntegrator_;


    // essentially CascadePartitioner::computeNonUniformWorkload which is private
    auto computeNonUniformWorkLoadForLevel0() const
    {
        auto const& L0 = *timeRefIntegrator_->getPatchHierarchy()->getPatchLevel(0);
        double load    = 0.0;
        for (SAMRAI::hier::PatchLevel::iterator ip(L0.begin()); ip != L0.end(); ++ip)
        {
            std::shared_ptr<SAMRAI::hier::Patch> const& patch = *ip;
            load += SAMRAI::mesh::BalanceUtilities::computeNonUniformWorkload(
                patch, loadBalancerPatchId_, patch->getBox());
        }
        return load;
    }

    bool _should_rebalance_now();

    bool cadence_rebalance_check()
    {
        return (time_step_idx == 0 and lb_info_.on_init)
               or (lb_info_.every > 0 and time_step_idx > 0
                   and time_step_idx % lb_info_.every == 0);
    }

    bool tolerance_rebalance_check()
    {
        return auto_rebalance_check_([&] {
            PHARE_LOG_SCOPE(1, "Integrator::_should_rebalance_now::automatic");
            return mpi::collect(computeNonUniformWorkLoadForLevel0());
        });
    }

    std::function<bool()> _rebalance_check;
};




//-----------------------------------------------------------------------------
//                           Definitions
//-----------------------------------------------------------------------------


template<std::size_t dimension>
std::shared_ptr<SAMRAI::tbox::MemoryDatabase>
getUserRefinementBoxesDatabase(PHARE::initializer::PHAREDict const& amr);




template<std::size_t _dimension>
Integrator<_dimension>::Integrator(
    PHARE::initializer::PHAREDict const& dict,
    std::shared_ptr<SAMRAI::hier::PatchHierarchy> hierarchy,
    std::shared_ptr<SAMRAI::algs::TimeRefinementLevelStrategy> timeRefLevelStrategy,
    std::shared_ptr<SAMRAI::mesh::StandardTagAndInitStrategy> tagAndInitStrategy,
    std::shared_ptr<SAMRAI::mesh::CascadePartitioner> loadBalancer, double endTime,
    amr::LoadBalancerDetails const& lb_info, int loadBalancerPatchId)
    : lb_info_{lb_info}
    , is_tagging_refinement{_is_tagging_refinement(dict)}
    , is_hybrid_coarsest{_is_hybrid_coarsest(dict)}
    , loadBalancerPatchId_{loadBalancerPatchId}
    , auto_rebalance_check_{lb_info_}
    , _rebalance_check{lb_info_.automatic ? std::bind(&Integrator::tolerance_rebalance_check, this)
                                          : std::bind(&Integrator::cadence_rebalance_check, this)}
{
    loadBalancer->setSAMRAI_MPI(
        SAMRAI::tbox::SAMRAI_MPI::getSAMRAIWorld()); // TODO Is it really needed ?

    auto refineDB    = getUserRefinementBoxesDatabase<dimension>(dict["simulation"]["AMR"]);
    auto standardTag = std::make_shared<SAMRAI::mesh::StandardTagAndInitialize>(
        "StandardTagAndInitialize", tagAndInitStrategy.get(), refineDB);

    auto clustering = [&]() -> std::shared_ptr<SAMRAI::mesh::BoxGeneratorStrategy> {
        if (!dict["simulation"]["AMR"].contains("clustering"))
            throw std::runtime_error(std::string{"clustering type not specificed"});

        auto clustering_type = dict["simulation"]["AMR"]["clustering"].template to<std::string>();

        if (clustering_type == "berger")
        {
            std::shared_ptr<SAMRAI::tbox::Database> bergerDB
                = std::make_shared<SAMRAI::tbox::MemoryDatabase>("Bergerdb");
            bergerDB->putIntegerVector("max_box_size", std::vector<int>(dimension, 10));
            return std::make_shared<SAMRAI::mesh::BergerRigoutsos>(
                SAMRAI::tbox::Dimension{dimension}, bergerDB);
        }

        if (clustering_type == "tile")
        {
            // EXPERIMENT (#1439): PHARE_TILE_SIZE ("4" or "8,4") overrides SAMRAI's default (8)
            std::shared_ptr<SAMRAI::tbox::Database> tileDB
                = std::make_shared<SAMRAI::tbox::MemoryDatabase>("TileClustering");
            if (auto const* ts = std::getenv("PHARE_TILE_SIZE"))
            {
                std::vector<int> sizes;
                std::stringstream ss{ts};
                for (std::string v; std::getline(ss, v, ',');)
                    sizes.push_back(std::stoi(v));
                sizes.resize(dimension, sizes.back());
                tileDB->putIntegerVector("tile_size", sizes);
            }
            return std::make_shared<SAMRAI::mesh::TileClustering>(
                SAMRAI::tbox::Dimension{dimension}, tileDB);
        }

        throw std::runtime_error(std::string{"Unknown clustering type "} + clustering_type);
    }();

    auto gridding = std::make_shared<SAMRAI::mesh::GriddingAlgorithm>(
        hierarchy, "GriddingAlgorithm", std::shared_ptr<SAMRAI::tbox::Database>{}, standardTag,
        clustering, loadBalancer);

    std::shared_ptr<SAMRAI::tbox::Database> db
        = std::make_shared<SAMRAI::tbox::MemoryDatabase>("TRIdb");


    db->putDouble("start_time", 0.0);
    db->putDouble("end_time", endTime);

    // PHARE never asks SAMRAI whether steps remain, so this limit must not bind. With
    // read_on_restart, SAMRAI refuses a restart whose level-0 step count is above it.
    db->putInteger("max_integrator_steps", std::numeric_limits<int>::max());

    db->putIntegerVector(
        "tag_buffer", std::vector<int>(hierarchy->getMaxNumberOfLevels(),
                                       dict["simulation"]["AMR"]["tag_buffer"].template to<int>()));

    // After each substep of a refined level, SAMRAI caps the bound on the next one at grow_dt
    // times the previous bound. SAMRAI's default is 1: the bound could then only shrink. 1e3 is
    // large enough for the cap never to act, so that the substep follows the bound PHARE
    // returns (MultiPhysicsIntegrator::advanceLevel) upwards as well as downwards.
    db->putDouble("grow_dt", 1e3);

    // On a restart, SAMRAI takes end_time, grow_dt, max_integrator_steps and tag_buffer from the
    // restart file and ignores the values above, unless read_on_restart is set.
    db->putBool("read_on_restart", true);


    auto cadence = std::make_shared<RegridCadenceGridding>(
        gridding, hierarchy, tagAndInitStrategy.get(),
        cppdict::get_value(dict, "simulation/time_step/value", 0.),
        dict["simulation"]["AMR"]["tag_buffer"].template to<int>());

    timeRefIntegrator_ = std::make_shared<SAMRAI::algs::TimeRefinementIntegrator>(
        "TimeRefinementIntegrator", db, hierarchy, timeRefLevelStrategy, cadence);

    if (SAMRAI::tbox::RestartManager::getManager()->isFromRestart())
    {
        // the step count goes on from the restored one, so that a rebalance cadence keeps the
        // steps of the run the restart continues
        time_step_idx = static_cast<std::size_t>(timeRefIntegrator_->getIntegratorStep());

        // With refinement boxes, SAMRAI rebuilds the refined levels at a regrid only when the
        // boxes changed, and decides so by comparing the tagging method in use with the one it
        // used at the previous regrid. Restart files do not keep that memory: a restarted run
        // would find the boxes new at its first regrid and rebuild levels that the run it
        // continues kept (particles reordered, ghost fields refilled), and the two runs would
        // part. SAMRAI compares only when the step it is given changes, and the regrids of the
        // refined levels during the first step after the restart are given the restored step.
        // So we ask for the boxes twice: at another step, which records the method in use (and
        // finds it new, as the first call of any run does), then at the restored step, which
        // finds it unchanged, as the run that did not stop would.
        if (!is_tagging_refinement and hierarchy->getMaxNumberOfLevels() > 1)
        {
            auto const step = timeRefIntegrator_->getIntegratorStep();
            auto const time = timeRefIntegrator_->getIntegratorTime();
            for (auto const cycle : {step + 1, step})
            {
                SAMRAI::hier::BoxContainer boxes;
                std::ignore = standardTag->getUserSuppliedRefineBoxes(boxes, 0, cycle, time);
            }
        }
    }
}

template<std::size_t _dimension>
bool Integrator<_dimension>::_should_rebalance_now()
{
    if (is_tagging_refinement and is_hybrid_coarsest and lb_info_.active)
        return _rebalance_check();

    return false;
}

template<std::size_t dimension>
std::shared_ptr<SAMRAI::tbox::MemoryDatabase>
getUserRefinementBoxesDatabase(PHARE::initializer::PHAREDict const& amr)
{
    auto const& refinement = amr["refinement"];
    auto maxLevelNumber    = amr["max_nbr_levels"].template to<int>();
    if (refinement.contains("boxes"))
    {
        auto& refDict = refinement["boxes"];

        std::shared_ptr<SAMRAI::tbox::MemoryDatabase> refinementBoxesDatabase
            = std::make_shared<SAMRAI::tbox::MemoryDatabase>("StandardTagAndInitialize");

        // user refinement boxes are always defined at t=0
        // auto at0db = refinementBoxesDatabase->putDatabase("at_0");
        // at0db->putInteger("cycle", 0);
        // auto tag0db = at0db->putDatabase("tag_0");
        std::cout << "tagging method is set to REFINE_BOXES\n";
        refinementBoxesDatabase->putString("tagging_method", "REFINE_BOXES");


        for (int levelNumber = 0; levelNumber < maxLevelNumber; ++levelNumber)
        {
            // not all levels are necessarily specified for refinement
            // cppdict will throw when trying to access key L{i} with i = levelNumber
            std::string levelString{"L" + std::to_string(levelNumber)};
            if (refDict.contains(levelString))
            {
                auto& levelDict = refDict[levelString];
                auto samraiDim  = SAMRAI::tbox::Dimension{dimension};
                auto nbrBoxes   = levelDict["nbr_boxes"].template to<int>();
                auto levelDB
                    = refinementBoxesDatabase->putDatabase("level_" + std::to_string(levelNumber));

                std::vector<SAMRAI::tbox::DatabaseBox> dbBoxes;
                for (int iBox = 0; iBox < nbrBoxes; ++iBox)
                {
                    int lower[dimension];
                    int upper[dimension];
                    auto& boxDict = levelDict["B" + std::to_string(iBox)];

                    lower[0] = boxDict["lower"]["x"].template to<int>();
                    upper[0] = boxDict["upper"]["x"].template to<int>();

                    if constexpr (dimension >= 2)
                    {
                        lower[1] = boxDict["lower"]["y"].template to<int>();
                        upper[1] = boxDict["upper"]["y"].template to<int>();
                    }

                    if constexpr (dimension == 3)
                    {
                        lower[2] = boxDict["lower"]["z"].template to<int>();
                        upper[2] = boxDict["upper"]["z"].template to<int>();
                    }

                    dbBoxes.push_back(SAMRAI::tbox::DatabaseBox(samraiDim, lower, upper));
                }
                levelDB->putDatabaseBoxVector("boxes", dbBoxes);
            }
        } // end loop on levels
        return refinementBoxesDatabase;
    }
    else if (refinement.contains("tagging"))
    {
        std::shared_ptr<SAMRAI::tbox::MemoryDatabase> tagDB
            = std::make_shared<SAMRAI::tbox::MemoryDatabase>("StandardTagAndInitialize");
        tagDB->putString("tagging_method", "GRADIENT_DETECTOR");
        return tagDB;
    }
    return nullptr;
}

} // namespace PHARE::amr


#endif // INTEGRATOR_HPP
