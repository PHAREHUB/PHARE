#ifndef PHARE_HYBRID_HYBRID_MESSENGER_STRATEGY_HPP
#define PHARE_HYBRID_HYBRID_MESSENGER_STRATEGY_HPP

#include "core/def.hpp" // IWYU pragma: keep
#include "core/logger.hpp"
#include "phare_mpi.hpp" // IWYU pragma: keep
#include "core/data/ndarray/ndarray_vector.hpp"
#include "core/models/quantities/hybrid_quantities.hpp"
#include "core/numerics/interpolator/interpolator.hpp"
#include "core/numerics/moments/moments.hpp"
#include "core/utilities/logic.hpp"

#include "refiner_pool.hpp"
#include "synchronizer_pool.hpp"

#include "amr/data/field/coarsening/moments_coarsener.hpp"
#include "amr/types/amr_types.hpp"
#include "amr/messengers/messenger_info.hpp"
#include "amr/resources_manager/amr_utils.hpp"
#include "amr/messengers/hybrid_messenger_info.hpp"
#include "amr/messengers/hybrid_messenger_strategy.hpp"
#include "amr/data/field/refine/magnetic_refine_patch_strategy.hpp"
#include "amr/data/field/coarsening/electric_field_coarsener.hpp"
#include "amr/data/field/field_variable_fill_pattern.hpp"
#include "amr/data/field/refine/field_refine_operator.hpp"
#include "amr/data/field/refine/composite_field_refiner.hpp"
#include "amr/data/field/refine/magnetic_composite_refiner.hpp"
#include "amr/messengers/refinement_config.hpp"
#include "amr/data/field/coarsening/field_coarsen_operator.hpp"
#include "amr/data/field/coarsening/default_field_coarsener.hpp"
#include "amr/data/particles/particles_variable_fill_pattern.hpp"
#include "amr/data/field/time_interpolate/field_linear_time_interpolate.hpp"

#include <SAMRAI/hier/IntVector.h>
#include <SAMRAI/hier/Patch.h>
#include <SAMRAI/xfer/RefineSchedule.h>
#include <SAMRAI/xfer/RefineAlgorithm.h>
#include <SAMRAI/hier/CoarseFineBoundary.h>
#include <SAMRAI/xfer/BoxGeometryVariableFillPattern.h>

#include <map>
#include <array>
#include <cmath>
#include <memory>
#include <string>
#include <vector>
#include <utility>
#include <iomanip>
#include <iostream>




namespace PHARE
{
namespace amr
{
    /** \brief An HybridMessenger is the specialization of a HybridMessengerStrategy for hybrid
     * to hybrid data communications.
     */
    template<typename HybridModel, typename RefinementParams>
    class HybridHybridMessengerStrategy : public HybridMessengerStrategy<HybridModel>
    {
        using amr_types     = HybridModel::amr_types;
        using level_t       = amr_types::level_t;
        using patch_t       = amr_types::patch_t;
        using hierarchy_t   = amr_types::hierarchy_t;
        using level_ptr     = amr_types::level_ptr;
        using hierarchy_ptr = amr_types::hierarchy_ptr;

        using GridT             = HybridModel::grid_type;
        using IonsT             = HybridModel::ions_type;
        using ElectromagT       = HybridModel::electromag_type;
        using VecFieldT         = HybridModel::vecfield_type;
        using TensorFieldT      = IonsT::tensorfield_type;
        using GridLayoutT       = HybridModel::gridlayout_type;
        using FieldT            = VecFieldT::field_type;
        using VectorFieldDataT  = TensorFieldData<1, GridLayoutT, GridT, core::HybridQuantity>;
        using ResourcesManagerT = HybridModel::resources_manager_type;
        using BoundaryManagerT  = HybridModel::boundary_manager_type;
        using IPhysicalModel    = HybridModel::Interface;

        static constexpr std::size_t dimension   = GridLayoutT::dimension;
        static constexpr std::size_t interpOrder = GridLayoutT::options.interp_order;

        using InteriorParticleRefineOp = RefinementParams::InteriorParticleRefineOp;
        using CoarseToFineRefineOpOld  = RefinementParams::CoarseToFineRefineOpOld;
        using CoarseToFineRefineOpNew  = RefinementParams::CoarseToFineRefineOpNew;

        using FieldTimeInterp = FieldLinearTimeInterpolate<GridLayoutT, GridT>;

        using VecFieldTimeInterp
            = VecFieldLinearTimeInterpolate<GridLayoutT, GridT, core::HybridQuantity>;

        template<typename Policy>
        using FieldCoarsenOp = FieldCoarsenOperator<GridLayoutT, GridT, Policy>;

        template<typename Policy>
        using VecFieldCoarsenOp
            = VecFieldCoarsenOperator<GridLayoutT, GridT, Policy, core::HybridQuantity>;

        using DefaultFieldCoarsenOp    = FieldCoarsenOp<DefaultFieldCoarsener<dimension>>;
        using DefaultVecFieldCoarsenOp = VecFieldCoarsenOp<DefaultFieldCoarsener<dimension>>;
        using MomentsFieldCoarsenOp    = FieldCoarsenOp<MomentsCoarsener<dimension>>;
        using MomentsVecFieldCoarsenOp = VecFieldCoarsenOp<MomentsCoarsener<dimension>>;
        using ElectricFieldCoarsenOp   = VecFieldCoarsenOp<ElectricFieldCoarsener<dimension>>;

    public:
        static inline std::string const stratName    = "HybridModel-HybridModel";
        static constexpr std::size_t rootLevelNumber = 0;


        HybridHybridMessengerStrategy(std::shared_ptr<ResourcesManagerT> const& manager,
                                      std::shared_ptr<BoundaryManagerT> const& boundaryManager,
                                      int const firstLevel,
                                      RefinementConfig const& refinementConfig = {})

            : HybridMessengerStrategy<HybridModel>{stratName}
            , resourcesManager_{manager}
            , boundaryManager_{boundaryManager}
            , firstLevel_{firstLevel}
        {
            makeRefineOperators_(refinementConfig);

            resourcesManager_->registerResources(Bold_);
            resourcesManager_->registerResources(Eold_);
            resourcesManager_->registerResources(chargeDensityOld_);
            resourcesManager_->registerResources(chargeFluxOld_);
            resourcesManager_->registerResources(sumVec_);
            resourcesManager_->registerResources(sumField_);
            resourcesManager_->registerResources(sumTensor_);
        }

        virtual ~HybridHybridMessengerStrategy() = default;



        /* ------------------------------------------------------------------------
                        methods used for the IMessenger interface
           ------------------------------------------------------------------------ */


        /**
         * @brief allocate the messenger strategy internal variables to the model
         * resourceManager
         */
        void allocate(patch_t& patch, double const allocateTime) const override
        {
            resourcesManager_->allocate(Bold_, patch, allocateTime);
            resourcesManager_->allocate(Eold_, patch, allocateTime);
            resourcesManager_->allocate(chargeDensityOld_, patch, allocateTime);
            resourcesManager_->allocate(chargeFluxOld_, patch, allocateTime);
            resourcesManager_->allocate(sumVec_, patch, allocateTime);
            resourcesManager_->allocate(sumField_, patch, allocateTime);
            resourcesManager_->allocate(sumTensor_, patch, allocateTime);
        }



        /**
         * @brief setup creates all SAMRAI algorithms to communicate data involved in a
         * messenger between the coarse and fine levels.
         *
         * This method creates the SAMRAI algorithms for communications associated between pairs
         * of variables. The function does not create the SAMRAI schedules since they depend on
         * the levels
         */
        void registerQuantities([[maybe_unused]] std::unique_ptr<IMessengerInfo> fromCoarserInfo,
                                std::unique_ptr<IMessengerInfo> fromFinerInfo) override
        {
            std::unique_ptr<HybridMessengerInfo> hybridInfo{
                dynamic_cast<HybridMessengerInfo*>(fromFinerInfo.release())};

            auto&& [b_id] = resourcesManager_->getIDsList(hybridInfo->modelMagnetic);

            magneticRefinePatchStrategy_.registerIDs(b_id);

            // we do not overwrite interior on patch ghost filling. In theory this doesn't matter
            // much since the only interior values are the outermost layer of faces of the domain,
            // and should be near equal from one patch to the other.
            BalgoPatchGhost.registerRefine(b_id, b_id, b_id, nullptr,
                                           nonOverwriteInteriorTFfillPattern);


            // for regrid, we need to overwrite the interior or else only the new ghosts would be
            // filled. We also need to use the regrid operator, which checks for nans before filling
            // the new values, as we do not want to overwrite the copy that was already done for the
            // faces that were already there before regrid.
            BregridAlgo.registerRefine(b_id, b_id, b_id, BRefineOp_,
                                       overwriteInteriorTFfillPattern);

            auto&& [e_id] = resourcesManager_->getIDsList(hybridInfo->modelElectric);


            EalgoPatchGhost.registerRefine(e_id, e_id, e_id, EfieldRefineOp_,
                                           nonOverwriteInteriorTFfillPattern);

            auto&& [e_reflux_id]  = resourcesManager_->getIDsList(hybridInfo->refluxElectric);
            auto&& [e_fluxsum_id] = resourcesManager_->getIDsList(hybridInfo->fluxSumElectric);


            RefluxAlgo.registerCoarsen(e_reflux_id, e_fluxsum_id, electricFieldCoarseningOp_);

            // we then need to refill the ghosts so that they agree with the newly refluxed cells

            PatchGhostRefluxedAlgo.registerRefine(e_reflux_id, e_reflux_id, e_reflux_id,
                                                  EfieldRefineOp_,
                                                  nonOverwriteInteriorTFfillPattern);

            filtersNoise_ = hybridInfo->filtersNoise;
            for (auto const& name : hybridInfo->filteredElectromag)
            {
                auto&& [id] = resourcesManager_->getIDsList(name);
                filteredElectromagAlgoPatchGhost.registerRefine(id, id, id, nullptr,
                                                                nonOverwriteInteriorTFfillPattern);
            }

            registerGhostComms_(hybridInfo);
            registerInitComms(hybridInfo);
            registerSyncComms(hybridInfo);
        }



        void registerLevel(hierarchy_ptr const& hierarchy, int const levelNumber) override
        {
            // the level is new: drop the schedules of the level it replaces, rebuild same-level
            sameLevelBuiltOn_.erase(levelNumber);
            interLevelBuiltOn_.erase(levelNumber);
            removeInterLevelSchedules_(levelNumber);
            buildSameLevelSchedules_(hierarchy, levelNumber);
            sameLevelBuiltOn_[levelNumber] = levelsOf_(hierarchy, levelNumber, levelNumber);

            // inter-level schedules read the coarser levels, which may still be replaced before
            // the hierarchy settles (e.g. a level-0 rebalance), so onHierarchyChanged builds them
        }



        // Rebuilds the schedules of levelNumber that were built from a level since replaced.
        // Building a schedule is MPI-collective: all ranks take the same branches, because
        // SAMRAI replaces a level on all ranks at once.
        void onHierarchyChanged(hierarchy_ptr const& hierarchy, int const levelNumber) override
        {
            if (!builtOnCurrentLevels_(sameLevelBuiltOn_, hierarchy, levelNumber, levelNumber))
            {
                buildSameLevelSchedules_(hierarchy, levelNumber);
                sameLevelBuiltOn_[levelNumber] = levelsOf_(hierarchy, levelNumber, levelNumber);
            }

            if (levelNumber != rootLevelNumber
                and !builtOnCurrentLevels_(interLevelBuiltOn_, hierarchy, rootLevelNumber,
                                           levelNumber))
            {
                interLevelBuiltOn_.erase(levelNumber);
                removeInterLevelSchedules_(levelNumber);
                buildInterLevelSchedules_(hierarchy, levelNumber);
                interLevelBuiltOn_[levelNumber]
                    = levelsOf_(hierarchy, rootLevelNumber, levelNumber);
            }
        }



        void removeLevel(int const levelNumber) override
        {
            sameLevelBuiltOn_.erase(levelNumber);
            interLevelBuiltOn_.erase(levelNumber);
            removeInterLevelSchedules_(levelNumber);
            removeSameLevelSchedules_(levelNumber);
        }



        /**
         * @brief regrid performs the regriding communications for Hybrid to Hybrid messengers
         , all quantities that are in initialization refiners need to be regridded
         */
        void regrid(hierarchy_ptr const& hierarchy, int const levelNumber,
                    level_ptr const& oldLevel, IPhysicalModel& model,
                    double const initDataTime) override
        {
            auto& hybridModel = dynamic_cast<HybridModel&>(model);
            auto level        = hierarchy->getPatchLevel(levelNumber);

            bool const isRegriddingL0 = levelNumber == 0 and oldLevel;

            magneticRegriding_(hierarchy, level, oldLevel, hybridModel, initDataTime);
            electricInitRefiners_.regrid(hierarchy, levelNumber, oldLevel, initDataTime);
            domainParticlesRefiners_.regrid(hierarchy, levelNumber, oldLevel, initDataTime);

            // a level 0 rebalance moves the moments too (ghost nodes included): the level has
            // no new cell, and its totals are the ones synchronized from level 1, which a
            // deposit of its particles would lose (see HybridLevelInitializer)
            if (isRegriddingL0)
                momentRebalanceRefiners_.regrid(hierarchy, levelNumber, oldLevel, initDataTime);


            // we now call only levelGhostParticlesOld.fill() and not .regrid()
            // regrid() would refine from next coarser in regions of level not overlaping
            // oldLevel, but copy from domain particles of oldLevel where there is an
            // overlap while we do not a priori see why this could be wrong,but this led to
            // occasional failures of the SAMRAI MPI module. See
            // https://github.com/PHAREHUB/PHARE/issues/604 calling .fill() ensures that
            // levelGhostParticlesOld particles are filled exclusively from spliting next
            // coarser domain ones like when a new finest level is created.


            if (levelNumber != rootLevelNumber)
            {
                lvlGhostPartOldRefiners_.fillTransient(hierarchy, level, initDataTime);
                copyLevelGhostOldToPushable_(*level, model);
            }

            // levelGhostNew will be refined in next firstStep

            // after filling the new level with the regrid schedule, some
            // nodes may not have been copied correctly, due to a bug in SAMRAI
            // it seems these nodes are only on ghost box border if that border
            // overlaps an old level patch border. See https://github.com/LLNL/SAMRAI/pull/293
        }

        std::string fineModelName() const override { return HybridModel::model_name; }

        std::string coarseModelName() const override { return HybridModel::model_name; }


        std::unique_ptr<IMessengerInfo> emptyInfoFromCoarser() override
        {
            return std::make_unique<HybridMessengerInfo>();
        }

        std::unique_ptr<IMessengerInfo> emptyInfoFromFiner() override
        {
            return std::make_unique<HybridMessengerInfo>();
        }

        /**
         * @brief initLevel is used to initialize hybrid data on the level levelNumer at
         * time initDataTime from hybrid coarser data.
         */
        void initLevel(hierarchy_ptr const& hierarchy, IPhysicalModel& model, level_t& level,
                       double const initDataTime) override
        {
            auto levelNumber = level.getLevelNumber();

            auto const levelPtr = hierarchy->getPatchLevel(levelNumber);

            // init-only schedules are used once, so they are built at fill time, not stored
            BalgoInit
                .createSchedule(levelPtr, nullptr, levelNumber - 1, hierarchy,
                                &magneticRefinePatchStrategy_)
                ->fillData(initDataTime);
            electricInitRefiners_.fillTransient(hierarchy, levelPtr, initDataTime);

            // no need to call these :
            // magGhostsRefiners_.fill(levelNumber, initDataTime);
            // elecGhostsRefiners_.fill(levelNumber, initDataTime);
            // because the SAMRAI schedules in the 'init' communicators
            // already fill the patch ghost box from the neighbor interior box.
            // so ghost nodes are already filled .

            PHARE_LOG_START(3, "hybhybmessengerStrat::initLevel : interior part fill schedule");
            domainParticlesRefiners_.fillTransient(hierarchy, levelPtr, initDataTime);
            PHARE_LOG_STOP(3, "hybhybmessengerStrat::initLevel : interior part fill schedule");

            lvlGhostPartOldRefiners_.fillTransient(hierarchy, levelPtr, initDataTime);


            // levelGhostParticles will be pushed during the advance phase
            // they need to be identical to levelGhostParticlesOld before advance
            copyLevelGhostOldToPushable_(level, model);
        }



        /* ------------------------------------------------------------------------
                     methods used for the HybridMessenger interface
           ------------------------------------------------------------------------ */


        void fillMagneticGhosts(VecFieldT& B, level_t const& level, double const fillTime) override
        {
            PHARE_LOG_SCOPE(3, "HybridHybridMessengerStrategy::fillMagneticGhosts");

            setNaNsOnVecfieldGhosts(B, level);
            magGhostsRefiners_.fill(B, level.getLevelNumber(), fillTime);
        }

        void fillElectricGhosts(VecFieldT& E, level_t const& level, double const fillTime) override
        {
            PHARE_LOG_SCOPE(3, "HybridHybridMessengerStrategy::fillElectricGhosts");

            setNaNsOnVecfieldGhosts(E, level);
            elecGhostsRefiners_.fill(E, level.getLevelNumber(), fillTime);
        }

        void copyFilteredElectromagPatchGhosts(level_t const& level, double const fillTime) override
        {
            PHARE_LOG_SCOPE(3, "HybridHybridMessengerStrategy::copyFilteredElectromagPatchGhosts");

            filteredElectromagPatchGhostsSchedules.at(level.getLevelNumber())->fillData(fillTime);
        }




        /**
         * @brief fillIonGhostParticles will fill the interior ghost particle array from
         * neighbor patches of the same level. Before doing that, it empties the array for
         * all populations
         */
        void fillIonGhostParticles(IonsT& ions, level_t& level, double const fillTime) override
        {
            PHARE_LOG_SCOPE(1, "HybridHybridMessengerStrategy::fillIonGhostParticles");

            domainGhostPartRefiners_.fill(level.getLevelNumber(), fillTime);

            for (auto patch : resourcesManager_->enumerate(level, ions))
                for (auto& pop : ions)
                    pop.patchGhostParticles().clear();
        }



        // the border sums add, in place, the deposits of the patches sharing a node, in the same
        // order on all of them (see field_border_sum.hpp)
        void fillFluxBorders(IonsT& ions, level_t& level, double const fillTime) override
        {
            assert(popFluxBorderSumRefiners_.size() == ions.size());
            for (auto& refiner : popFluxBorderSumRefiners_)
                refiner.fill(level.getLevelNumber(), fillTime);
        }

        void fillDensityBorders(IonsT& ions, level_t& level, double const fillTime) override
        {
            // one particle density per population, the charge density is computed from it
            assert(popDensityBorderSumRefiners_.size() == ions.size());
            for (auto& refiner : popDensityBorderSumRefiners_)
                refiner.fill(level.getLevelNumber(), fillTime);
        }


        /**
         * @brief fillIonMomentGhosts fills the ghost nodes of the total ion charge density and
         * charge flux, then averages this flux to the E nodes: Ohm reads the density and the
         * averaged flux one node beyond the patch (#1577).
         *
         * The averaged flux has no ghosts of its own to communicate. Refined from the coarser
         * level as E is, it would take coarse nodes the density does not take, some with negative
         * weights: at the edge of a void their ratio is then no mean of ion velocities and has no
         * bound. The density and the flux on the moment nodes are refined with the same weights.
         *
         * The level ghost particles complete every domain node, border included, but not the node
         * beyond the level. Same-level ghosts are copied from the neighbour's domain, level ghosts
         * are refined from the coarser level in space and in time (between the old copies saved
         * by prepareStep and the current moments), like E and B. Domain nodes are not touched.
         * For the root level, see completeRootIonMomentGhosts_.
         */
        void fillIonMomentGhosts(IonsT& ions, level_t& level, double const fillTime) override
        {
            PHARE_LOG_SCOPE(1, "HybridHybridMessengerStrategy::fillIonMomentGhosts");
            if (level.getLevelNumber() == rootLevelNumber)
                completeRootIonMomentGhosts_(fillTime);
            else
                fillIonMomentGhostsCheckingNaN_(ions, level, [&]() {
                    momentGhostsRefiners_.fill(level.getLevelNumber(), fillTime);
                });
            averageChargeFluxToENodes_(ions, level);
        }

        void fillIonMomentGhosts(hierarchy_ptr const& hierarchy, IonsT& ions, level_t& level,
                                 double const fillTime) override
        {
            PHARE_LOG_SCOPE(1, "HybridHybridMessengerStrategy::fillIonMomentGhosts(transient)");
            auto const levelNumber = level.getLevelNumber();
            if (levelNumber == rootLevelNumber)
                completeRootIonMomentGhosts_(fillTime);
            else
                fillIonMomentGhostsCheckingNaN_(ions, level, [&]() {
                    momentGhostsRefiners_.fillTransient(
                        hierarchy, hierarchy->getPatchLevel(levelNumber), fillTime);
                });
            averageChargeFluxToENodes_(ions, level);
        }



        /**
         * @brief fillIonPopMomentGhosts works on moment ghost nodes
         *
         * level border nodes receive the deposition
         * of level ghost [old,new] particles for all populations, linear time interpolation
         * is used to get the contribution of old/new particles.
         * Each patch deposits the level ghost particles it owns only, so this is called before
         * the border sums, which add these deposits to the other patches and complete the
         * border nodes.
         */
        void fillIonPopMomentGhosts(IonsT& ions, level_t& level,
                                    double const afterPushTime) override
        {
            PHARE_LOG_SCOPE(1, "HybridHybridMessengerStrategy::fillIonPopMomentGhosts");

            auto alpha = timeInterpCoef_(afterPushTime, level.getLevelNumber());
            if (level.getLevelNumber() > 0 and (alpha < 0 or alpha > 1))
            {
                std::cout << std::setprecision(12) << alpha << "\n";
                throw std::runtime_error("ion moment ghost time interp coef invalid : alpha: "
                                         + std::to_string(alpha) + " beforePushTime "
                                         + std::to_string(afterPushTime) + " on level "
                                         + std::to_string(level.getLevelNumber()));
            }
            for (auto const& patch : level)
            {
                auto dataOnPatch = resourcesManager_->setOnPatch(*patch, ions);
                auto layout      = layoutFromPatch<GridLayoutT>(*patch);

                for (auto& pop : ions)
                {
                    auto& particleDensity = pop.particleDensity();
                    auto& flux            = pop.flux();

                    if (level.getLevelNumber() > 0) // no levelGhost on root level
                    {
                        // levelGhostParticlesOld and New, those this patch owns, with (1-alpha)
                        // and alpha coefs, respectively
                        auto const& ownership = levelGhostOwnership_.at(level.getLevelNumber())
                                                    .at(patch->getGlobalId());
                        core::depositOwned(interpolate_, pop.levelGhostParticlesOld(),
                                           particleDensity, flux, layout, ownership, 1. - alpha);
                        core::depositOwned(interpolate_, pop.levelGhostParticlesNew(),
                                           particleDensity, flux, layout, ownership, alpha);
                    }
                }
            }
        }


        // at level initialization, each patch deposits the levelGhostParticlesOld it owns, from
        // the ownership built with the level's schedules
        void depositLevelGhostParticlesOld(IonsT& ions, level_t& level) override
        {
            auto const& ownership = levelGhostOwnership_.at(level.getLevelNumber());
            for (auto& patch : resourcesManager_->enumerate(level, ions))
            {
                auto const layout = layoutFromPatch<GridLayoutT>(*patch);
                core::depositParticles(ions, layout, interpolate_,
                                       core::LevelGhostDeposit{ownership.at(patch->getGlobalId())});
            }
        }


        /**
         * @brief firstStep : in the HybridHybridMessengerStrategy, the firstStep method is
         * used to get level border ghost particles from the next coarser level. These
         * particles are defined in the future at the time the method is called because the
         * coarser level is ahead in time. These particles are communicated only at first
         * step of a substepping cycle. They will be used with the levelGhostParticlesOld
         * particles to get the moments on level border nodes. The method is does nothing if
         * the level is the root level because the root level cannot get levelGhost from
         * next coarser (it has none).
         */
        void firstStep(IPhysicalModel& /*model*/, level_t& level, double const currentTime,
                       double const prevCoarserTime, double const newCoarserTime) override
        {
            PHARE_LOG_SCOPE(3, "HybridHybridMessengerStrategy::firstStep");

            auto levelNumber = level.getLevelNumber();
            if (newCoarserTime < prevCoarserTime)
                throw std::runtime_error(
                    "Error : prevCoarserTime (" + std::to_string(prevCoarserTime)
                    + ") should be < newCoarserTime (" + std::to_string(prevCoarserTime) + ")");

            // root level has no levelghost particles
            if (levelNumber != 0)
            {
                PHARE_LOG_START(3, "HybridHybridMessengerStrategy::firstStep.fill");
                lvlGhostPartNewRefiners_.fill(levelNumber, currentTime);
                PHARE_LOG_STOP(3, "HybridHybridMessengerStrategy::firstStep.fill");

                // during firstStep() coarser level and current level are at the same time
                // so 'time' is also the beforePushCoarseTime_
                beforePushCoarseTime_[levelNumber] = prevCoarserTime;
                afterPushCoarseTime_[levelNumber]  = newCoarserTime;
            }
        }


        /**
         * @brief lastStep is used to perform operations at the last step of a substepping
         * cycle. It is called after the level is advanced. Here for hybrid-hybrid messages,
         * the method moves levelGhostParticlesNew particles into levelGhostParticlesOld
         * ones. Then levelGhostParticlesNew are emptied since it will be filled again at
         * firstStep of the next substepping cycle. the new CoarseToFineOld content is then
         * copied to levelGhostParticles so that they can be pushed during the next subcycle
         */
        void lastStep(IPhysicalModel& model, level_t& level) override
        {
            if (level.getLevelNumber() == 0)
                return;

            PHARE_LOG_SCOPE(3, "HybridHybridMessengerStrategy::lastStep");

            auto& hybridModel = static_cast<HybridModel&>(model);
            for (auto& patch : level)
            {
                auto& ions       = hybridModel.state.ions;
                auto dataOnPatch = resourcesManager_->setOnPatch(*patch, ions);
                for (auto& pop : ions)
                {
                    auto& levelGhostParticlesOld = pop.levelGhostParticlesOld();
                    auto& levelGhostParticlesNew = pop.levelGhostParticlesNew();
                    auto& levelGhostParticles    = pop.levelGhostParticles();

                    std::swap(levelGhostParticlesNew, levelGhostParticlesOld);
                    levelGhostParticlesNew.clear();
                    levelGhostParticles = levelGhostParticlesOld;
                }
            }
        }




        /**
         * @brief prepareStep is the concrete implementation of the
         * HybridMessengerStrategy::prepareStep method For hybrid-Hybrid communications.
         * This method copies the electromagnetic field defined at t=n. Since prepareStep()
         * is called just before advancing the level, this operation actually saves the t=n
         * versions of B and E into the messenger. When the time comes that the next finer
         * level needs to time interpolate these quantities at its ghost nodes, this level
         * will be able to interpolate at required time because the t=n fields of previous
         * next coarser step will be in the messenger. The same holds for the total ion charge
         * density and charge flux, whose level ghosts the finer level refines too.
         */
        void prepareStep(IPhysicalModel& model, level_t& level, double currentTime) override
        {
            PHARE_LOG_SCOPE(3, "HybridHybridMessengerStrategy::prepareStep");

            auto& hybridModel = static_cast<HybridModel&>(model);
            for (auto& patch : level)
            {
                auto dataOnPatch = resourcesManager_->setOnPatch(
                    *patch, hybridModel.state.electromag, hybridModel.state.J,
                    hybridModel.state.ions, Bold_, Eold_, chargeDensityOld_, chargeFluxOld_);

                auto const keepOldCopy = [&](auto& old, auto const& current) {
                    resourcesManager_->setTime(old, *patch, currentTime);
                    old.copyData(current);
                };
                keepOldCopy(Bold_, hybridModel.state.electromag.B);
                keepOldCopy(Eold_, hybridModel.state.electromag.E);
                keepOldCopy(chargeDensityOld_, hybridModel.state.ions.chargeDensity());
                keepOldCopy(chargeFluxOld_, hybridModel.state.ions.chargeFlux());
            }
        }




        void fillRootGhosts(IPhysicalModel& model, level_t& level,
                            double const initDataTime) override
        {
            auto levelNumber = level.getLevelNumber();
            assert(levelNumber == 0);

            auto& hybridModel = static_cast<HybridModel&>(model);

            // TODO : still useful?
            elecGhostsRefiners_.fill(hybridModel.state.electromag.E, levelNumber, initDataTime);

            // Ampere and Ohm at initialization and the first particle push read the B ghosts.
            // Unfilled, they hold the initial condition at their own coordinate, which across a
            // periodic boundary is not the value of the domain node they stand for.
            auto& B = hybridModel.state.electromag.B;
            fillMagneticGhosts(B, level, initDataTime);

            // A face on a periodic boundary is initialised twice, at x=0 and at x=L: make every
            // patch holding it agree once, before anything reads B. This must follow the ghost
            // fill: the max runs over whole ghost overlaps, so ghosts still holding initializer
            // values would leak into the interior.
            magMaxRootRefiners_.fill(B, levelNumber, initDataTime);

            // at some point in the future levelGhostParticles could be filled with injected
            // particles depending on the domain boundary condition.
            //
            // J ghosts need no filling here: J is computed locally by Ampere on
            // physical+1, exactly the layer the Ohm laplacian reads.
            //
            // do we need moment ghosts filled here?
            // a priori no because those are at this time only needed for coarsening, which
            // will not happen before the first advance
        }



        void synchronize(level_t& level) override
        {
            PHARE_LOG_SCOPE(3, "HybridHybridMessengerStrategy::synchronize");

            auto levelNumber = level.getLevelNumber();
            PHARE_LOG_LINE_STR("synchronizing level " + std::to_string(levelNumber));

            // call coarsning schedules...
            electroSynchronizers_.sync(levelNumber);
            chargeDensitySynchronizers_.sync(levelNumber);
            ionChargeFluxSynchronizers_.sync(levelNumber);
        }

        // this function coarsens the fluxSum onto the corresponding coarser fluxes (E in hybrid),
        // and fills the patch ghosts, making it ready for the faraday in the solver.reflux()
        void reflux(int const coarserLevelNumber, int const fineLevelNumber,
                    double const syncTime) override
        {
            refluxSchedules.at(fineLevelNumber)->coarsenData();
            patchGhostRefluxedSchedules.at(coarserLevelNumber)->fillData(syncTime);
        }

        // after coarsening, domain nodes have been updated and therefore patch ghost nodes
        // will probably stop having the exact same value as their overlapped neighbor
        // note that NONE of the refiners used here overwrite interior nodes
        // because the point is to re-sync patch ghost nodes with overlaped domain nodes
        void postSynchronize(IPhysicalModel& model, level_t& level, double const time) override
        {
            auto levelNumber  = level.getLevelNumber();
            auto& hybridModel = static_cast<HybridModel&>(model);

            PHARE_LOG_LINE_STR("postSynchronize level " + std::to_string(levelNumber));

            // this electric schedule should probably only be a patch ghost one
            // since levelghost nodes are not affected by the coarsening
            elecGhostsRefiners_.fill(hybridModel.state.electromag.E, levelNumber, time);

            copyIonMomentPatchGhosts_(levelNumber, time);
            averageChargeFluxToENodes_(hybridModel.state.ions, level);
        }

    private:
        // On the root level the border sums complete the node Ohm reads. The noise filter reads
        // every ghost layer, and the sums can miss a deposit on the outermost one (patches G + 1
        // cells apart, #1575)
        void completeRootIonMomentGhosts_(double const time)
        {
            if (filtersNoise_)
                copyIonMomentPatchGhosts_(rootLevelNumber, time);
        }

        // the density and the charge flux, from the domain of the neighbour patches
        void copyIonMomentPatchGhosts_(int const levelNumber, double const time)
        {
            chargeDensityPatchGhostsRefiners_.fill(levelNumber, time);
            chargeFluxPatchGhostsRefiners_.fill(levelNumber, time);
        }

        void buildSameLevelSchedules_(hierarchy_ptr const& hierarchy, int const levelNumber)
        {
            auto const level = hierarchy->getPatchLevel(levelNumber);

            if (levelNumber != rootLevelNumber)
            {
                auto& ownership = levelGhostOwnership_[levelNumber];
                ownership = makeLevelGhostOwnershipOfLevel<GridLayoutT>(*hierarchy, levelNumber);
                PHARE_DEBUG_DO(checkLevelGhostOwnership<GridLayoutT>(
                                   *hierarchy, *level, [&](auto const& patch) -> auto const& {
                                       return ownership.at(patch.getGlobalId());
                                   });)
            }

            magPatchGhostsRefineSchedules[levelNumber]
                = BalgoPatchGhost.createSchedule(level, &magneticRefinePatchStrategy_);

            elecPatchGhostsRefineSchedules[levelNumber] = EalgoPatchGhost.createSchedule(level);

            if (filtersNoise_)
                filteredElectromagPatchGhostsSchedules[levelNumber]
                    = filteredElectromagAlgoPatchGhost.createSchedule(level);

            // technically not needed for finest as refluxing is not done onto it.
            patchGhostRefluxedSchedules[levelNumber] = PatchGhostRefluxedAlgo.createSchedule(level);

            // on the root level there is no coarser source, so these are same-level schedules
            if (levelNumber == rootLevelNumber)
            {
                elecGhostsRefiners_.registerLevel(hierarchy, level);
                magGhostsRefiners_.registerLevel(hierarchy, level);
                magMaxRootRefiners_.registerLevel(hierarchy, level);
            }
            domainGhostPartRefiners_.registerLevel(hierarchy, level);

            chargeDensityPatchGhostsRefiners_.registerLevel(hierarchy, level);
            chargeFluxPatchGhostsRefiners_.registerLevel(hierarchy, level);

            for (auto& refiner : popFluxBorderSumRefiners_)
                refiner.registerLevel(hierarchy, level);

            for (auto& refiner : popDensityBorderSumRefiners_)
                refiner.registerLevel(hierarchy, level);
        }



        void buildInterLevelSchedules_(hierarchy_ptr const& hierarchy, int const levelNumber)
        {
            auto const level = hierarchy->getPatchLevel(levelNumber);

            elecGhostsRefiners_.registerLevel(hierarchy, level);
            magGhostsRefiners_.registerLevel(hierarchy, level);
            momentGhostsRefiners_.registerLevel(hierarchy, level);

            // refluxing
            auto const& coarseLevel      = hierarchy->getPatchLevel(levelNumber - 1);
            refluxSchedules[levelNumber] = RefluxAlgo.createSchedule(coarseLevel, level);

            lvlGhostPartNewRefiners_.registerLevel(hierarchy, level);

            // and these for coarsening
            electroSynchronizers_.registerLevel(hierarchy, level);
            chargeDensitySynchronizers_.registerLevel(hierarchy, level);
            ionChargeFluxSynchronizers_.registerLevel(hierarchy, level);
        }



        // the levels lo..hi of the hierarchy, recorded against the schedules built from them
        static auto levelsOf_(hierarchy_ptr const& hierarchy, int const lo, int const hi)
        {
            std::vector<std::weak_ptr<level_t>> levels;
            for (auto ilvl = lo; ilvl <= hi; ++ilvl)
                levels.emplace_back(hierarchy->getPatchLevel(ilvl));
            return levels;
        }

        // whether the schedules of level hi were built against the current levels lo..hi
        static bool builtOnCurrentLevels_(auto const& builtOn, hierarchy_ptr const& hierarchy,
                                          int const lo, int const hi)
        {
            auto const it = builtOn.find(hi);
            if (it == builtOn.end())
                return false;
            for (auto ilvl = lo; ilvl <= hi; ++ilvl)
                if (it->second[ilvl - lo].lock() != hierarchy->getPatchLevel(ilvl))
                    return false;
            return true;
        }

        void removeInterLevelSchedules_(int const levelNumber)
        {
            elecGhostsRefiners_.removeLevel(levelNumber);
            magGhostsRefiners_.removeLevel(levelNumber);
            momentGhostsRefiners_.removeLevel(levelNumber);
            lvlGhostPartNewRefiners_.removeLevel(levelNumber);
            electroSynchronizers_.removeLevel(levelNumber);
            chargeDensitySynchronizers_.removeLevel(levelNumber);
            ionChargeFluxSynchronizers_.removeLevel(levelNumber);
            refluxSchedules.erase(levelNumber);
        }

        // what buildSameLevelSchedules_ made for a level other than the root
        void removeSameLevelSchedules_(int const levelNumber)
        {
            levelGhostOwnership_.erase(levelNumber);
            magPatchGhostsRefineSchedules.erase(levelNumber);
            elecPatchGhostsRefineSchedules.erase(levelNumber);
            filteredElectromagPatchGhostsSchedules.erase(levelNumber);
            patchGhostRefluxedSchedules.erase(levelNumber);
            domainGhostPartRefiners_.removeLevel(levelNumber);
            chargeDensityPatchGhostsRefiners_.removeLevel(levelNumber);
            chargeFluxPatchGhostsRefiners_.removeLevel(levelNumber);
            for (auto& refiner : popFluxBorderSumRefiners_)
                refiner.removeLevel(levelNumber);
            for (auto& refiner : popDensityBorderSumRefiners_)
                refiner.removeLevel(levelNumber);
        }

        // Select the field-refinement operators once at construction. The composite runtime
        // kernels are built from the configured order; B uses the stage-1 magnetic kernel (fills
        // every fine face; the magnetic patch strategy runs the stage-2 divB touch-up afterward).
        // Particle refine operators (interior / level-ghost) are NOT touched.
        void makeRefineOperators_(RefinementConfig const& config)
        {
            auto fieldKernel = [&] {
                return std::make_shared<KernelFieldRefineOperator<GridLayoutT, GridT>>(
                    makeRefineKernel<GridLayoutT, GridT>(config.order));
            };
            auto vecKernel = [&] {
                return std::make_shared<KernelVecFieldRefineOperator<VectorFieldDataT>>(
                    makeRefineKernel<GridLayoutT, GridT>(config.order));
            };
            auto magKernel = [&] {
                return std::make_shared<KernelVecFieldRefineOperator<VectorFieldDataT>>(
                    makeMagneticRefineKernel<GridLayoutT, GridT>(config.order));
            };

            fieldRefineOp_  = fieldKernel();
            BInitRefineOp_  = magKernel();
            BRefineOp_      = magKernel();
            EfieldRefineOp_ = vecKernel();
            vecFieldRefineOp_ = vecKernel();
        }

        void registerGhostComms_(std::unique_ptr<HybridMessengerInfo> const& info)
        {
            // *********************************************************************
            // all of the ghost refiners take the nonOverwriteInteriorTFfillPattern as
            // domain nodes are already computed
            // *********************************************************************


            // model-E and Eavg C-F ghosts are time interpolated between the coarse E
            // snapshots Eold_ (t=n) and model E (t=n+1). Eavg is filled at the half-time
            // abscissa by the solver; model-E at newTime.
            elecGhostsRefiners_.addTimeRefiners(info->ghostElectric, info->modelElectric,
                                                Eold_.name(), EfieldRefineOp_, vecFieldTimeOp_,
                                                nonOverwriteInteriorTFfillPattern);

            // total ion moments beyond the patch, for Ohm: C-F ghosts time interpolated between
            // chargeDensityOld_/chargeFluxOld_ (t=n) and the coarser moments (t=n+1), like E
            // (#1577)
            momentGhostsRefiners_.addTimeRefiner(info->modelIonDensity, info->modelIonDensity,
                                                 chargeDensityOld_.name(), fieldRefineOp_,
                                                 fieldTimeOp_, info->modelIonDensity,
                                                 nonOverwriteInteriorFieldFillPattern);
            momentGhostsRefiners_.addTimeRefiner(info->modelIonChargeFlux, info->modelIonChargeFlux,
                                                 chargeFluxOld_.name(), vecFieldRefineOp_,
                                                 vecFieldTimeOp_, info->modelIonChargeFlux,
                                                 nonOverwriteInteriorTFfillPattern);


            // we need a separate patch strategy for each refiner so that each one can register
            // their required ids
            magneticPatchStratPerGhostRefiner_ = [&]() {
                std::vector<std::shared_ptr<
                    MagneticRefinePatchStrategy<VectorFieldDataT, BoundaryManagerT>>>
                    result;

                result.reserve(info->ghostMagnetic.size());

                for (auto const& key : info->ghostMagnetic)
                {
                    auto&& [id] = resourcesManager_->getIDsList(key);

                    auto patch_strat = std::make_shared<
                        MagneticRefinePatchStrategy<VectorFieldDataT, BoundaryManagerT>>(
                        *boundaryManager_);

                    patch_strat->registerIDs(id);

                    result.push_back(patch_strat);
                }
                return result;
            }();

            // B (and Bpred) C-F ghosts are time interpolated between Bold_ (t=n) and model
            // B (t=n+1). Per-refiner magnetic patch strategy is carried through so the
            // divB touch-up still runs after spatial refine.
            for (std::size_t i = 0; i < info->ghostMagnetic.size(); ++i)
            {
                magGhostsRefiners_.addTimeRefiner(
                    info->ghostMagnetic[i], info->modelMagnetic, Bold_.name(), BRefineOp_,
                    vecFieldTimeOp_, info->ghostMagnetic[i], nonOverwriteInteriorTFfillPattern,
                    magneticPatchStratPerGhostRefiner_[i]);
            }

            magMaxRootRefiners_.addStaticRefiner(
                info->modelMagnetic, info->modelMagnetic, nullptr, info->modelMagnetic,
                std::make_shared<
                    TensorFieldGhostInterpOverlapFillPattern<GridLayoutT, /*rank_=*/1>>());


            // J has no refiner: it is never communicated, each level computes it
            // locally via Ampere on physical+1 from the time-refined B ghosts.

            // same level schedule: patch ghost nodes are copied from neighbor patches at the
            // same time, no time interpolation
            chargeDensityPatchGhostsRefiners_.addStaticRefiner(
                info->modelIonDensity, fieldRefineOp_, info->modelIonDensity,
                nonOverwriteInteriorFieldFillPattern);
            chargeFluxPatchGhostsRefiners_.addStaticRefiner(
                info->modelIonChargeFlux, vecFieldRefineOp_, info->modelIonChargeFlux,
                nonOverwriteInteriorTFfillPattern);
        }




        void registerInitComms(std::unique_ptr<HybridMessengerInfo> const& info)
        {
            auto b_id = resourcesManager_->getID(info->modelMagnetic);
            BalgoInit.registerRefine(*b_id, *b_id, *b_id, BInitRefineOp_,
                                     overwriteInteriorTFfillPattern);

            // no fill pattern given for this init
            // will use boxgeometryvariable fillpattern, itself using the
            // field geometry with overwrite_interior true from SAMRAI
            // we could set the overwriteInteriorTFfillPattern it would be the same
            electricInitRefiners_.addStaticRefiners(info->initElectric, EfieldRefineOp_,
                                                    info->initElectric);

            // level 0 only, never refined: an op for the schedule to be valid
            momentRebalanceRefiners_.addStaticRefiners(info->rebalancedMomentFields, fieldRefineOp_,
                                                       info->rebalancedMomentFields);
            momentRebalanceRefiners_.addStaticRefiners(info->rebalancedMomentVecFields,
                                                       vecFieldRefineOp_,
                                                       info->rebalancedMomentVecFields);


            domainParticlesRefiners_.addStaticRefiners(
                info->interiorParticles, interiorParticleRefineOp_, info->interiorParticles);


            lvlGhostPartOldRefiners_.addStaticRefiners(info->levelGhostParticlesOld,
                                                       levelGhostParticlesOldOp_,
                                                       info->levelGhostParticlesOld);


            lvlGhostPartNewRefiners_.addStaticRefiners(info->levelGhostParticlesNew,
                                                       levelGhostParticlesNewOp_,
                                                       info->levelGhostParticlesNew);


            domainGhostPartRefiners_.addStaticRefiners(
                info->patchGhostParticles, nullptr, info->patchGhostParticles,
                std::make_shared<ParticleDomainFromGhostFillPattern<GridLayoutT>>());


            for (auto const& vecfield : info->ghostFlux)
                popFluxBorderSumRefiners_.emplace_back(resourcesManager_)
                    .addStaticRefiner(
                        vecfield, nullptr, vecfield,
                        std::make_shared<
                            TensorFieldGhostInterpOverlapFillPattern<GridLayoutT, /*rank_=*/1>>());

            for (auto const& field : info->sumBorderFields)
                popDensityBorderSumRefiners_.emplace_back(resourcesManager_)
                    .addStaticRefiner(
                        field, nullptr, field,
                        std::make_shared<FieldGhostInterpOverlapFillPattern<GridLayoutT>>());
        }



        void registerSyncComms(std::unique_ptr<HybridMessengerInfo> const& info)
        {
            electroSynchronizers_.add(info->modelElectric, electricFieldCoarseningOp_,
                                      info->modelElectric);

            // Ohm reads the charge flux, averaged to the E nodes, one node beyond the box E is
            // computed on: its patch ghosts are refilled after sync, like those of the density
            ionChargeFluxSynchronizers_.add(info->modelIonChargeFlux, vecFieldMomentsCoarseningOp_,
                                            info->modelIonChargeFlux);

            chargeDensitySynchronizers_.add(info->modelIonDensity, fieldMomentsCoarseningOp_,
                                            info->modelIonDensity);
        }




        void copyLevelGhostOldToPushable_(level_t& level, IPhysicalModel& model)
        {
            auto& hybridModel = static_cast<HybridModel&>(model);
            for (auto& patch : level)
            {
                auto& ions       = hybridModel.state.ions;
                auto dataOnPatch = resourcesManager_->setOnPatch(*patch, ions);
                for (auto& pop : ions)
                {
                    auto& levelGhostParticlesOld = pop.levelGhostParticlesOld();
                    auto& levelGhostParticles    = pop.levelGhostParticles();

                    levelGhostParticles = levelGhostParticlesOld;
                }
            }
        }




        double timeInterpCoef_(double const afterPushTime, std::size_t levelNumber)
        {
            return (afterPushTime - beforePushCoarseTime_[levelNumber])
                   / (afterPushCoarseTime_[levelNumber] - beforePushCoarseTime_[levelNumber]);
        }




        void magneticRegriding_(hierarchy_ptr const& hierarchy, level_ptr const& level,
                                level_ptr const& oldLevel, HybridModel& hybridModel,
                                double const initDataTime)
        {
            auto magSchedule = BregridAlgo.createSchedule(
                level, oldLevel, level->getNextCoarserHierarchyLevelNumber(), hierarchy,
                &magneticRefinePatchStrategy_);
            magSchedule->fillData(initDataTime);
        }


        /** * @brief setNaNsOnFieldGhosts sets NaNs on all the ghost nodes of the field on this
         * patch.
         *
         * The ghost refiners (magGhostsRefiners_, elecGhostsRefiners_) run one
         * SAMRAI RefineSchedule per fill. It first copies from the interiors of the other
         * patches of the same level (patch ghosts, periodic images included), then refines from
         * the coarser level only where no patch of this level overlaps (level ghosts). The refine
         * operators only write nodes that are still NaN, so the NaNs left after the copy are
         * exactly the level ghost nodes, and the nodes the copy already filled are not
         * overwritten. Setting NaNs on the patch ghosts too is therefore harmless: the copy
         * fills them before the refinement reads anything.
         *
         * This is needed because the schedule copy is done before refinement
         * as a result of FieldVariable::fineBoundaryRepresentsVariable=false
         */
        void setNaNsOnFieldGhosts(FieldT& field)
        {
            auto const nGhosts = GridLayoutT::nDNbrGhosts(core::QtyCentering::primal)[0];
            field[core::NdArrayMask{0, nGhosts - 1}]
                = std::numeric_limits<typename FieldT::type>::quiet_NaN();
        }

        void setNaNsOnFieldGhosts(FieldT& field, level_t const& level)
        {
            for ([[maybe_unused]] auto& patch : resourcesManager_->enumerate(level, field))
                setNaNsOnFieldGhosts(field);
        }

        void setNaNsOnVecfieldGhosts(VecFieldT& vf, level_t const& level)
        {
            for ([[maybe_unused]] auto& patch : resourcesManager_->enumerate(level, vf))
                for (auto& field : vf)
                    setNaNsOnFieldGhosts(field);
        }

        // The refine operators write only nodes that are still NaN (composite_field_refiner.hpp),
        // so the ghosts are set to NaN before the fill. Hybrid runs are periodic, so every ghost
        // node is reached by a copy (periodic images included) or a refinement, and a NaN left
        // afterwards is a bug in the fill. Non-periodic hybrid boundaries would need a boundary
        // condition for these moments, like E and B.
        void fillIonMomentGhostsCheckingNaN_(IonsT& ions, level_t& level, auto&& fill)
        {
            setNaNOnOhmMomentGhosts_(ions, level);
            fill();
            // debug builds only, like the MHD NaN check: this runs twice per step on every
            // refined level, and a missed ghost is a code bug, not a runtime condition, so release
            // builds pay neither the scan nor a global reduction. The throw is local.
            PHARE_DEBUG_DO(throwIfNaNLeftInOhmMoments_(ions, level);)
        }

        // the ion current Ohm reads, once the ghosts of the charge flux are filled
        void averageChargeFluxToENodes_(IonsT& ions, level_t& level)
        {
            for (auto& patch : resourcesManager_->enumerate(level, ions))
                ions.computeChargeFluxOnENodes(layoutFromPatch<GridLayoutT>(*patch));
        }

        // the total ion moments Ohm needs beyond the patch
        static auto ohmMoments_(IonsT& ions)
        {
            auto& flux = ions.chargeFlux();
            return std::array<FieldT*, 4>{&ions.chargeDensity(), &flux[0], &flux[1], &flux[2]};
        }

        void setNaNOnOhmMomentGhosts_(IonsT& ions, level_t& level)
        {
            for ([[maybe_unused]] auto& patch : resourcesManager_->enumerate(level, ions))
                for (auto* moment : ohmMoments_(ions))
                    setNaNsOnFieldGhosts(*moment);
        }

        void throwIfNaNLeftInOhmMoments_(IonsT& ions, level_t& level)
        {
            auto const hasNaN = [](FieldT const* moment) {
                return core::any(*moment, [](auto const value) { return std::isnan(value); });
            };
            for ([[maybe_unused]] auto& patch : resourcesManager_->enumerate(level, ions))
                if (core::any(ohmMoments_(ions), hasNaN))
                    throw std::runtime_error(
                        "fillIonMomentGhosts: NaN left in the ion moment ghosts of level "
                        + std::to_string(level.getLevelNumber()));
        }

        VecFieldT Bold_{stratName + "_Bold", core::HybridQuantity::Vector::B};
        VecFieldT Eold_{stratName + "_Eold", core::HybridQuantity::Vector::E};
        // t=n copies of the total ion moments that finer levels refine onto their level ghosts
        FieldT chargeDensityOld_{stratName + "_chargeDensityOld",
                                 core::HybridQuantity::Scalar::rho};
        VecFieldT chargeFluxOld_{stratName + "_chargeFluxOld", core::HybridQuantity::Vector::V};

        // scratch fields of the diagnostics, which use them under these names
        // (diagnostic_model_view.hpp)
        TensorFieldT sumTensor_{"PHARE_sumTensor", core::HybridQuantity::Tensor::M};
        VecFieldT sumVec_{"PHARE_sumVec", core::HybridQuantity::Vector::V};
        FieldT sumField_{"PHARE_sumField", core::HybridQuantity::Scalar::rho};




        //! ResourceManager shared with other objects (like the HybridModel)
        std::shared_ptr<ResourcesManagerT> resourcesManager_;
        std::shared_ptr<BoundaryManagerT> boundaryManager_;


        int const firstLevel_;
        std::unordered_map<std::size_t, double> beforePushCoarseTime_;
        std::unordered_map<std::size_t, double> afterPushCoarseTime_;

        core::Interpolator<dimension, interpOrder> interpolate_;

        using rm_t                    = ResourcesManagerT;
        using RefineOperator          = SAMRAI::hier::RefineOperator;
        using TimeInterpolateOperator = SAMRAI::hier::TimeInterpolateOperator;

        // these refiners are used to initialize electromagnetic fields when creating
        // a new level (initLevel) or regridding (regrid)
        using InitRefinerPool             = RefinerPool<rm_t, RefinerType::InitField>;
        using GhostRefinerPool            = RefinerPool<rm_t, RefinerType::GhostField>;
        using InitDomPartRefinerPool      = RefinerPool<rm_t, RefinerType::InitInteriorPart>;
        using LevelBorderFieldRefinerPool = RefinerPool<rm_t, RefinerType::LevelBorderField>;
        using DomainGhostPartRefinerPool  = RefinerPool<rm_t, RefinerType::ExteriorGhostParticles>;
        using PatchGhostRefinerPool       = RefinerPool<rm_t, RefinerType::PatchGhostField>;
        using FieldGhostSumRefinerPool    = RefinerPool<rm_t, RefinerType::PatchFieldBorderSum>;
        using VecFieldGhostSumRefinerPool = RefinerPool<rm_t, RefinerType::PatchVecFieldBorderSum>;
        using VecFieldGhostMaxRefinerPool = RefinerPool<rm_t, RefinerType::PatchVecFieldBorderMax>;
        using FieldFillPattern_t          = FieldFillPattern<dimension>;
        using TensorFieldFillPattern_t    = TensorFieldFillPattern<dimension /*, rank=1*/>;

        //! += flux on ghost box overlap incomplete population moment nodes
        std::vector<VecFieldGhostSumRefinerPool> popFluxBorderSumRefiners_;
        //! += density on ghost box overlap incomplete population moment nodes
        std::vector<FieldGhostSumRefinerPool> popDensityBorderSumRefiners_;

        InitRefinerPool electricInitRefiners_{resourcesManager_};

        //! the ion moments of level 0, moved by a rebalance
        InitRefinerPool momentRebalanceRefiners_{resourcesManager_};


        SAMRAI::xfer::RefineAlgorithm BalgoPatchGhost;
        SAMRAI::xfer::RefineAlgorithm BalgoInit;
        SAMRAI::xfer::RefineAlgorithm BregridAlgo;
        SAMRAI::xfer::RefineAlgorithm EalgoPatchGhost;
        std::map<int, std::shared_ptr<SAMRAI::xfer::RefineSchedule>> magPatchGhostsRefineSchedules;
        std::map<int, std::shared_ptr<SAMRAI::xfer::RefineSchedule>> magGhostsRefineSchedules;
        std::map<int, std::shared_ptr<SAMRAI::xfer::RefineSchedule>> BpredGhostsRefineSchedules;
        std::map<int, std::shared_ptr<SAMRAI::xfer::RefineSchedule>> elecPatchGhostsRefineSchedules;

        // with the noise filter only: E and B filtered for the ion push, in a single message
        bool filtersNoise_ = false;
        SAMRAI::xfer::RefineAlgorithm filteredElectromagAlgoPatchGhost;
        std::map<int, std::shared_ptr<SAMRAI::xfer::RefineSchedule>>
            filteredElectromagPatchGhostsSchedules;

        SAMRAI::xfer::CoarsenAlgorithm RefluxAlgo{SAMRAI::tbox::Dimension{dimension}};
        SAMRAI::xfer::RefineAlgorithm PatchGhostRefluxedAlgo;
        std::map<int, std::shared_ptr<SAMRAI::xfer::CoarsenSchedule>> refluxSchedules;
        std::map<int, std::shared_ptr<SAMRAI::xfer::RefineSchedule>> patchGhostRefluxedSchedules;

        // Level objects each level's schedules were built against: {L} for same-level schedules,
        // [root, L] for inter-level ones (coarse interpolation can read below L-1). SAMRAI
        // replaces a reinitialised level object and never changes a kept one in place.
        std::map<int, std::vector<std::weak_ptr<level_t>>> sameLevelBuiltOn_;
        std::map<int, std::vector<std::weak_ptr<level_t>>> interLevelBuiltOn_;

        //! store refiners for electric fields that need ghosts to be filled
        GhostRefinerPool elecGhostsRefiners_{resourcesManager_};

        GhostRefinerPool magGhostsRefiners_{resourcesManager_};
        // root level only, for the one-time B equalization in fillRootGhosts
        VecFieldGhostMaxRefinerPool magMaxRootRefiners_{resourcesManager_};

        // moment ghosts
        // On a refined level the level ghost particles complete the domain nodes, border
        // included, but leave the level ghost nodes incomplete (missing the outside
        // contribution). Ohm reads the total charge density and the charge flux there,
        // so their ghosts are refined from the coarser level (fillIonMomentGhosts). The deposit
        // stays: at interp order >= 2, level ghost particles also contribute to domain nodes.
        GhostRefinerPool momentGhostsRefiners_{resourcesManager_};

        PatchGhostRefinerPool chargeDensityPatchGhostsRefiners_{resourcesManager_};
        PatchGhostRefinerPool chargeFluxPatchGhostsRefiners_{resourcesManager_};

        // pool of refiners for interior particles of each population
        // and the associated refinement operator
        InitDomPartRefinerPool domainParticlesRefiners_{resourcesManager_};

        using RefOp_ptr = std::shared_ptr<RefineOperator>;

        RefOp_ptr interiorParticleRefineOp_{std::make_shared<InteriorParticleRefineOp>()};

        //! store communicators for coarse to fine particles old
        // pools of refiners to fill level ghost particles, old and new ones
        // and their associated refinement operator
        static auto constexpr LGRefT = RefinerType::LevelBorderParticles;
        RefinerPool<rm_t, LGRefT> lvlGhostPartOldRefiners_{resourcesManager_};
        RefinerPool<rm_t, LGRefT> lvlGhostPartNewRefiners_{resourcesManager_};
        RefOp_ptr levelGhostParticlesOldOp_{std::make_shared<CoarseToFineRefineOpOld>()};
        RefOp_ptr levelGhostParticlesNewOp_{std::make_shared<CoarseToFineRefineOpNew>()};

        // per level and patch, the level ghost particles the patch deposits
        std::map<int, std::map<SAMRAI::hier::GlobalId,
                               core::LevelGhostOwnership<GridLayoutT::dimension>>>
            levelGhostOwnership_;


        //! to grab particle leaving neighboring patches and inject into domain
        DomainGhostPartRefinerPool domainGhostPartRefiners_{resourcesManager_};

        SynchronizerPool<rm_t> chargeDensitySynchronizers_{resourcesManager_};
        SynchronizerPool<rm_t> ionChargeFluxSynchronizers_{resourcesManager_};
        SynchronizerPool<rm_t> electroSynchronizers_{resourcesManager_};


        // built in the ctor body (makeRefineOperators_) from the composite runtime kernels.
        RefOp_ptr fieldRefineOp_;


        RefOp_ptr BInitRefineOp_;
        RefOp_ptr BRefineOp_;
        RefOp_ptr EfieldRefineOp_;
        RefOp_ptr vecFieldRefineOp_; //!< for the charge flux: same weights as fieldRefineOp_
        std::shared_ptr<FieldFillPattern_t> nonOverwriteInteriorFieldFillPattern
            = std::make_shared<FieldFillPattern<dimension>>(); // stateless (mostly)

        std::shared_ptr<TensorFieldFillPattern_t> nonOverwriteInteriorTFfillPattern
            = std::make_shared<TensorFieldFillPattern<dimension /*, rank=1*/>>();

        std::shared_ptr<TensorFieldFillPattern<dimension, 1, /*overwrite_interior=*/true>>
            overwriteInteriorTFfillPattern
            = std::make_shared<TensorFieldFillPattern<dimension, 1, /*overwrite_interior=*/true>>();

        std::shared_ptr<TimeInterpolateOperator> vecFieldTimeOp_{
            std::make_shared<VecFieldTimeInterp>()};
        std::shared_ptr<TimeInterpolateOperator> fieldTimeOp_{std::make_shared<FieldTimeInterp>()};

        using CoarsenOperator_ptr = std::shared_ptr<SAMRAI::hier::CoarsenOperator>;

        CoarsenOperator_ptr fieldMomentsCoarseningOp_{std::make_shared<MomentsFieldCoarsenOp>()};
        CoarsenOperator_ptr vecFieldMomentsCoarseningOp_{
            std::make_shared<MomentsVecFieldCoarsenOp>()};
        CoarsenOperator_ptr electricFieldCoarseningOp_{std::make_shared<ElectricFieldCoarsenOp>()};

        MagneticRefinePatchStrategy<VectorFieldDataT, BoundaryManagerT>
            magneticRefinePatchStrategy_{*boundaryManager_};

        std::vector<
            std::shared_ptr<MagneticRefinePatchStrategy<VectorFieldDataT, BoundaryManagerT>>>
            magneticPatchStratPerGhostRefiner_;
    };


} // namespace amr

} // namespace PHARE

#endif
