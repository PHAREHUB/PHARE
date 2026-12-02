#ifndef PHARE_MHD_HYBRID_MESSENGER_STRATEGY_HPP
#define PHARE_MHD_HYBRID_MESSENGER_STRATEGY_HPP

#include "core/def.hpp"
#include "core/logger.hpp"
#include "core/data/ndarray/ndarray_vector.hpp"
#include "core/models/quantities/mhd_quantities.hpp"
#include "core/numerics/interpolator/interpolator.hpp"
#include "core/numerics/moments/moments.hpp"
#include "core/numerics/ohm/ohm_from_fluid.hpp"
#include "core/utilities/random.hpp"

#include "amr/messengers/hybrid_messenger_info.hpp"
#include "amr/messengers/hybrid_messenger_strategy.hpp"
#include "amr/messengers/mhd_messenger.hpp"
#include "amr/messengers/mhd_messenger_info.hpp"
#include "amr/messengers/mhd_hybrid_spawn_patch_strategy.hpp"
#include "amr/messengers/composite_refine_patch_strategy.hpp"
#include "amr/messengers/refinement_config.hpp"
#include "amr/messengers/refiner_pool.hpp"
#include "amr/resources_manager/amr_utils.hpp"
#include "amr/data/field/field_variable_fill_pattern.hpp"
#include "amr/data/field/refine/field_refine_operator.hpp"
#include "amr/data/field/refine/field_refine_patch_strategy.hpp"
#include "amr/data/field/refine/composite_field_refiner.hpp"
#include "amr/data/field/refine/magnetic_composite_refiner.hpp"
#include "amr/data/field/refine/magnetic_refine_patch_strategy.hpp"
#include "amr/data/field/time_interpolate/field_linear_time_interpolate.hpp"
#include "amr/data/particles/particles_variable_fill_pattern.hpp"

#include "mpi/mpi_utils.hpp"

#include <SAMRAI/xfer/RefineAlgorithm.h>
#include <SAMRAI/xfer/RefineSchedule.h>
#include <SAMRAI/xfer/PatchLevelInteriorFillPattern.h>

#include "initializer/data_provider.hpp"

#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <optional>
#include <memory>
#include <random>
#include <string>
#include <vector>

namespace PHARE
{
namespace amr
{
    //! what the messenger between the last MHD level and the first hybrid level needs to know of
    //! the MHD solver
    struct MHDHybridConfig
    {
        bool mhdHall = false; //!< the MHD levels solve Hall MHD

        static MHDHybridConfig FROM(PHARE::initializer::PHAREDict const& dict)
        {
            return {.mhdHall = cppdict::get_value(dict, "simulation/algo/fv_method/hall", false)};
        }
    };


    /**
     * @brief Messenger between the last MHD level and the first hybrid level.
     *
     * The first hybrid level carries a copy of the MHD conserved state (rho, rhoV, Etot, B, the
     * MHD model's own patch data), the "shadow", filled from the MHD level below by the
     * schedules and operators MHD level pairs use. From it:
     * - the hybrid B, same staggering as the MHD B, is copied from the shadow B: everywhere when
     *   the level is made, where the level is new at regrid, and on the level ghost nodes at each
     *   fill, the shadow ghosts being interpolated linearly in time between the MHD level's state
     *   at the start and at the end of its step;
     * - the particles are made from the shadow by the last strategy of these schedules
     *   (MHDHybridSpawnPatchStrategy), over the fill boxes SAMRAI hands it: the domain at level
     *   creation, the cells new to the level at regrid, and the level ghost cells for the old
     *   and new level ghost particles of each coarse step;
     * - the hybrid E is refined, as between two hybrid levels, from an E the last MHD level holds
     *   in the hybrid form (the "mirror"): the hybrid Ohm's law evaluated on its state
     *   (OhmFromFluid), at the start and at the end of its step. The level ghosts of E are
     *   interpolated linearly in time between the two, and the whole E of a new level, or where
     *   the level is new at regrid, is refined from the one at the time of the fill.
     * Same-level communications are those of two hybrid levels.
     *
     * The fills of the finer hybrid levels, between two hybrid levels, read below the first
     * hybrid level where it does not cover them (SAMRAI's recursive coarse interpolation). The
     * last MHD level therefore holds, under the names a hybrid level holds them, what those fills
     * read: the mirror B (the MHD B, same staggering) and E, at the end of its step as the
     * hybrid model's B and E, at its start as the substep start copies (HybridSubstepStartNames),
     * and empty particle arrays of each population. The level ghost particles of the second
     * hybrid level are made, in the cells the first hybrid level does not cover, by the same
     * spawn from the MHD state refined there (the level ghost particle source,
     * levelGhostParticleSource()).
     */
    template<typename MHDModel, typename HybridModel>
    class MHDHybridMessengerStrategy : public HybridMessengerStrategy<HybridModel>
    {
        using IonsT          = HybridModel::ions_type;
        using VecFieldT      = HybridModel::vecfield_type;
        using FieldT         = VecFieldT::field_type;
        using GridLayoutT    = HybridModel::gridlayout_type;
        using GridT          = HybridModel::grid_type;
        using IPhysicalModel = HybridModel::Interface;
        using amr_types      = HybridModel::amr_types;
        using patch_t        = amr_types::patch_t;
        using level_t        = amr_types::level_t;
        using hierarchy_t    = amr_types::hierarchy_t;
        using level_ptr      = amr_types::level_ptr;
        using hierarchy_ptr  = amr_types::hierarchy_ptr;

        using MHDLayout      = MHDModel::gridlayout_type;
        using MHDGrid        = MHDModel::grid_type;
        using MHDField       = MHDModel::field_type;
        using MHDVecField    = MHDModel::vecfield_type;
        using MHDResMan      = MHDModel::resources_manager_type;
        using MHDBoundaryMan = MHDModel::boundary_manager_type;
        using HybResMan      = HybridModel::resources_manager_type;
        using HybBoundaryMan = HybridModel::boundary_manager_type;

        using HybVecFieldData = TensorFieldData<1, GridLayoutT, GridT, core::HybridQuantity>;
        using MHDLevelOhm     = core::OhmFromFluid<GridLayoutT, MHDLayout>;
        using MHDMessengerT   = MHDMessenger<MHDModel>;
        using MHDFieldData    = FieldData<MHDLayout, MHDGrid, core::MHDQuantity::Scalar>;
        using MHDVecFieldData = TensorFieldData<1, MHDLayout, MHDGrid, core::MHDQuantity>;

        using SpawnStrategy = MHDHybridSpawnPatchStrategy<MHDModel, HybridModel>;

        static constexpr std::size_t dimension   = GridLayoutT::dimension;
        static constexpr std::size_t interpOrder = GridLayoutT::options.interp_order;

    public:
        static inline std::string const stratName = "MHDModel-HybridModel";

        MHDHybridMessengerStrategy(MHDModel const& mhdModel, HybridModel const& hybridModel,
                                   int const firstLevel,
                                   RefinementConfig const& refinementConfig = {},
                                   MHDHybridConfig const& config            = {})
            : HybridMessengerStrategy<HybridModel>{stratName}
            , mhdRM_{mhdModel.resourcesManager}
            , hybRM_{hybridModel.resourcesManager}
            , mhdBoundaryManager_{mhdModel.boundaryManager}
            , hybBoundaryManager_{hybridModel.boundaryManager}
            , firstLevel_{firstLevel}
            , mhdHall_{config.mhdHall}
            , electrons_{hybridModel.state.electrons}
            , rho_{mhdModel.state.rho.name(), core::MHDQuantity::Scalar::rho}
            , rhoV_{mhdModel.state.rhoV.name(), core::MHDQuantity::Vector::rhoV}
            , Etot_{mhdModel.state.Etot.name(), core::MHDQuantity::Scalar::Etot}
            , B_{mhdModel.state.B.name(), core::MHDQuantity::Vector::B}
            , modelB_{hybridModel.state.electromag.B.name(), core::HybridQuantity::Vector::B}
            , modelE_{hybridModel.state.electromag.E.name(), core::HybridQuantity::Vector::E}
        {
            for (auto const& pop : hybridModel.state.ions)
                populationNames_.push_back(pop.name());

            // the shadow ghosts give the hybrid ghosts, so they must reach as far (mhd_options.hpp)
            static_assert(MHDLayout::options.field_ghost_width
                          >= GridLayoutT::options.field_ghost_width);

            makeRefineOperators_(refinementConfig);

            // Pe at the electron density, which is the ion charge density sum_s(q_s f_s n): the
            // spawn takes the ion pressure P - Pe, the E of the MHD level -grad(Pe)/ne
            auto const& electrons = hybridModel.state.electrons;
            spawn_                = std::make_shared<SpawnStrategy>(
                mhdRM_, hybRM_,
                typename SpawnStrategy::ShadowNames{rho_.name(), rhoV_.name(), Etot_.name(),
                                                    B_.name()},
                mhdModel.gamma_, [&electrons](double const ne) { return electrons.pressureAt(ne); },
                spawnPopulations_(hybridModel.state.ions));
            particleSource_ = std::make_shared<RecursionFrameSpawn>(*this);

            hybRM_->registerResources(substepStartB_);
            hybRM_->registerResources(substepStartE_);
            hybRM_->registerResources(mirrorJ_);
            hybRM_->registerResources(mirrorNe_);
            hybRM_->registerResources(mirrorVe_);
            hybRM_->registerResources(mirrorPressureTerm_);
        }

        virtual ~MHDHybridMessengerStrategy() = default;


        // the shadow is allocated on the first hybrid level only, the one this messenger is for.
        // The mirror is allocated on the last MHD level when first computed (computeMirror_).
        void allocate(patch_t& patch, double const allocateTime) const override
        {
            hybRM_->allocate(substepStartB_, patch, allocateTime);
            hybRM_->allocate(substepStartE_, patch, allocateTime);
            mhdRM_->allocate(rho_, patch, allocateTime);
            mhdRM_->allocate(rhoV_, patch, allocateTime);
            mhdRM_->allocate(Etot_, patch, allocateTime);
            mhdRM_->allocate(B_, patch, allocateTime);
        }


        void registerQuantities(std::unique_ptr<IMessengerInfo> /*fromCoarserInfo*/,
                                std::unique_ptr<IMessengerInfo> fromFinerInfo) override
        {
            std::unique_ptr<HybridMessengerInfo> hybridInfo{
                dynamic_cast<HybridMessengerInfo*>(fromFinerInfo.release())};

            registerShadowComms_();
            registerHybridSameLevelComms_(*hybridInfo);
        }


        void registerLevel(hierarchy_ptr const& hierarchy, int const levelNumber) override
        {
            assertFirstLevel_(levelNumber);
            hierarchy_ = hierarchy;
            interLevelBuiltOn_.reset();
            shadowGhostRefiners_.removeLevel(levelNumber);
            elecGhostsRefiners_.removeLevel(levelNumber);
            buildSameLevelSchedules_(hierarchy, levelNumber);
            sameLevelBuiltOn_ = levelsOf_(hierarchy, levelNumber, levelNumber);
            // the schedules from the MHD level are built by onHierarchyChanged, once the
            // hierarchy has settled
        }


        // Rebuilds the schedules built from a level since replaced. MPI-collective, see
        // HybridHybridMessengerStrategy::onHierarchyChanged.
        void onHierarchyChanged(hierarchy_ptr const& hierarchy, int const levelNumber) override
        {
            assertFirstLevel_(levelNumber);
            hierarchy_ = hierarchy;
            if (!builtOnCurrentLevels_(sameLevelBuiltOn_, hierarchy, levelNumber, levelNumber))
            {
                buildSameLevelSchedules_(hierarchy, levelNumber);
                sameLevelBuiltOn_ = levelsOf_(hierarchy, levelNumber, levelNumber);
            }
            if (!builtOnCurrentLevels_(interLevelBuiltOn_, hierarchy, 0, levelNumber))
            {
                auto const level = hierarchy->getPatchLevel(levelNumber);
                shadowGhostRefiners_.removeLevel(levelNumber);
                shadowGhostRefiners_.registerLevel(hierarchy, level);
                elecGhostsRefiners_.removeLevel(levelNumber);
                elecGhostsRefiners_.registerLevel(hierarchy, level);
                interLevelBuiltOn_ = levelsOf_(hierarchy, 0, levelNumber);
            }
        }

        void removeLevel(int const /*levelNumber*/) override {}

        std::unique_ptr<IMessengerInfo> emptyInfoFromCoarser() override
        {
            return std::make_unique<MHDMessengerInfo>();
        }

        std::unique_ptr<IMessengerInfo> emptyInfoFromFiner() override
        {
            return std::make_unique<HybridMessengerInfo>();
        }

        std::string fineModelName() const override { return HybridModel::model_name; }

        std::string coarseModelName() const override { return MHDModel::model_name; }


        /**
         * @brief A new first hybrid level: the shadow refined from the MHD level, the hybrid B
         * copied from it, the domain particles made in every cell of the level, E refined from
         * the mirror of the MHD level's state at initDataTime, then the level ghost particles.
         */
        void initLevel(hierarchy_ptr const& hierarchy, IPhysicalModel& model, level_t& level,
                       double const initDataTime) override
        {
            auto& hybridModel  = dynamic_cast<HybridModel&>(model);
            auto& ions         = hybridModel.state.ions;
            auto const ln      = level.getLevelNumber();
            auto const levelPh = hierarchy->getPatchLevel(ln);
            assertFirstLevel_(ln);

            {
                SpawnTarget target{*spawn_, SpawnSet::domain, mhdStateIndex_, initDataTime, ions};
                shadowInitRefiners_.fillTransient(hierarchy, levelPh, initDataTime);
            }
            copyShadowB_(level, hybridModel.state.electromag.B, /*onlyNaN=*/false);

            computeMirrorNow_(*mhdLevel_(*hierarchy), initDataTime);
            electricInitRefiners_.fillTransient(hierarchy, levelPh, initDataTime);

            spawnLevelGhosts_(hierarchy, level, hybridModel, SpawnSet::levelGhostOld, initDataTime,
                              /*transient=*/true);
            copyLevelGhostOldToPushable_(level, ions);
        }


        /**
         * @brief The first hybrid level on new boxes: what the old level covered is copied from
         * it (B, E, domain particles), the rest refined or made from the MHD level, as for a new
         * level; the level ghost particles are made again over the whole new border.
         */
        void regrid(hierarchy_ptr const& hierarchy, int const levelNumber,
                    level_ptr const& oldLevel, IPhysicalModel& model,
                    double const initDataTime) override
        {
            assertFirstLevel_(levelNumber);
            auto& hybridModel = dynamic_cast<HybridModel&>(model);
            auto& ions        = hybridModel.state.ions;
            auto& B           = hybridModel.state.electromag.B;
            auto level        = hierarchy->getPatchLevel(levelNumber);

            // the old shadow takes the old hybrid B: the copy into the new level carries it, and
            // the divergence-preserving refinement of the new faces matches it at the interface
            copyHybridBToShadow_(*oldLevel, B);

            domainParticlesCopy_
                .createSchedule(std::make_shared<SAMRAI::xfer::PatchLevelInteriorFillPattern>(),
                                level, oldLevel)
                ->fillData(initDataTime);

            {
                SpawnTarget target{*spawn_, SpawnSet::domain, mhdStateIndex_, initDataTime, ions};
                shadowInitRefiners_.regrid(hierarchy, levelNumber, oldLevel, initDataTime);
            }
            copyShadowB_(*level, B, /*onlyNaN=*/false);

            computeMirrorNow_(*mhdLevel_(*hierarchy), initDataTime);
            electricInitRefiners_.regrid(hierarchy, levelNumber, oldLevel, initDataTime);

            spawnLevelGhosts_(hierarchy, *level, hybridModel, SpawnSet::levelGhostOld, initDataTime,
                              /*transient=*/true);
            copyLevelGhostOldToPushable_(*level, ions);
        }


        /**
         * @brief B ghosts: patch ghosts from the same level, level ghosts from the shadow, whose
         * ghosts are refined from the MHD level at fillTime, interpolated linearly between the
         * MHD state at the start and at the end of its step.
         */
        void fillMagneticGhosts(VecFieldT& B, level_t const& level, double const fillTime) override
        {
            PHARE_LOG_SCOPE(3, "MHDHybridMessengerStrategy::fillMagneticGhosts");

            setNaNsOnVecfieldGhosts_(*hybRM_, B, level);
            magPatchGhostsRefiners_.fillByKey(B.name(), level.getLevelNumber(), fillTime);
            fillShadowGhosts_(level, B, fillTime);
            copyShadowB_(level, B, /*onlyNaN=*/true);
        }


        /**
         * @brief E ghosts as between two hybrid levels: patch ghosts from the same level, level
         * ghosts refined from the mirror of the MHD level, interpolated linearly in time between
         * the start and the end of its step. Only ghost nodes are written, the level border edges
         * keep the value the hybrid Ohm gave them.
         */
        void fillElectricGhosts(VecFieldT& E, level_t const& level, double const fillTime) override
        {
            PHARE_LOG_SCOPE(3, "MHDHybridMessengerStrategy::fillElectricGhosts");

            setNaNsOnVecfieldGhosts_(*hybRM_, E, level);
            elecGhostsRefiners_.fillByKey(E.name(), level.getLevelNumber(), fillTime);
        }


        // particles leaving a patch into its same-level neighbours, as between hybrid levels
        void fillIonGhostParticles(IonsT& ions, level_t& level, double const fillTime) override
        {
            PHARE_LOG_SCOPE(1, "MHDHybridMessengerStrategy::fillIonGhostParticles");

            domainGhostPartRefiners_.fill(level.getLevelNumber(), fillTime);

            for (auto patch : hybRM_->enumerate(level, ions))
                for (auto& pop : ions)
                    pop.patchGhostParticles().clear();
        }


        // see HybridHybridMessengerStrategy::fillIonPopMomentGhosts
        void fillIonPopMomentGhosts(IonsT& ions, level_t& level,
                                    double const afterPushTime) override
        {
            PHARE_LOG_SCOPE(1, "MHDHybridMessengerStrategy::fillIonPopMomentGhosts");

            auto const alpha = timeInterpCoef_(afterPushTime);
            if (alpha < 0 or alpha > 1)
                throw std::runtime_error("ion moment ghost time interp coef invalid : alpha: "
                                         + std::to_string(alpha) + " afterPushTime "
                                         + std::to_string(afterPushTime) + " on level "
                                         + std::to_string(level.getLevelNumber()));

            auto const& ownership = levelGhostOwnership_;
            for (auto const& patch : hybRM_->enumerate(level, ions))
            {
                auto const layout = layoutFromPatch<GridLayoutT>(*patch);
                auto const& owned = ownership.at(patch->getGlobalId());
                for (auto& pop : ions)
                {
                    core::depositOwned(interpolate_, pop.levelGhostParticlesOld(),
                                       pop.particleDensity(), pop.flux(), layout, owned,
                                       1. - alpha);
                    core::depositOwned(interpolate_, pop.levelGhostParticlesNew(),
                                       pop.particleDensity(), pop.flux(), layout, owned, alpha);
                }
            }
        }


        // each patch deposits the old level ghost particles it owns
        void depositLevelGhostParticlesOld(IonsT& ions, level_t& level) override
        {
            for (auto& patch : hybRM_->enumerate(level, ions))
            {
                auto const layout = layoutFromPatch<GridLayoutT>(*patch);
                core::depositParticles(
                    ions, layout, interpolate_,
                    core::LevelGhostDeposit{levelGhostOwnership_.at(patch->getGlobalId())});
            }
        }


        void fillFluxBorders(IonsT& ions, level_t& level, double const fillTime) override
        {
            assert(popFluxBorderSumRefiners_.size() == ions.size());
            for (auto& refiner : popFluxBorderSumRefiners_)
                refiner.fill(level.getLevelNumber(), fillTime);
        }

        void fillDensityBorders(IonsT& ions, level_t& level, double const fillTime) override
        {
            assert(popDensityBorderSumRefiners_.size() == ions.size());
            for (auto& refiner : popDensityBorderSumRefiners_)
                refiner.fill(level.getLevelNumber(), fillTime);
        }


        /**
         * @brief The MHD level has reached the end of its step: the new level ghost particles
         * are made from its state at newCoarserTime, the mirror from its state at the start and
         * at the end of the step.
         */
        void firstStep(IPhysicalModel& model, level_t& level, double const /*currentTime*/,
                       double const prevCoarserTime, double const newCoarserTime) override
        {
            PHARE_LOG_SCOPE(3, "MHDHybridMessengerStrategy::firstStep");

            if (newCoarserTime < prevCoarserTime)
                throw std::runtime_error(
                    "Error : prevCoarserTime (" + std::to_string(prevCoarserTime)
                    + ") should be < newCoarserTime (" + std::to_string(newCoarserTime) + ")");

            // the MHD level holds the end state of one more step
            ++mhdStateIndex_;
            spawnLevelGhosts_(nullptr, level, dynamic_cast<HybridModel&>(model),
                              SpawnSet::levelGhostNew, newCoarserTime, /*transient=*/false);

            auto& mhdLevel = *mhdLevel_(levelHierarchy_(level));
            computeMirror_(mhdLevel, rhoOld_, rhoVOld_, BOld_, substepStartB_, substepStartE_,
                           prevCoarserTime);
            computeMirror_(mhdLevel, rho_, rhoV_, B_, modelB_, modelE_, newCoarserTime);

            beforePushCoarseTime_ = prevCoarserTime;
            afterPushCoarseTime_  = newCoarserTime;
        }


        // the new level ghost particles become the old ones, see HybridHybridMessengerStrategy
        void lastStep(IPhysicalModel& model, level_t& level) override
        {
            PHARE_LOG_SCOPE(3, "MHDHybridMessengerStrategy::lastStep");

            auto& ions = static_cast<HybridModel&>(model).state.ions;
            for (auto& patch : hybRM_->enumerate(level, ions))
                for (auto& pop : ions)
                {
                    std::swap(pop.levelGhostParticlesNew(), pop.levelGhostParticlesOld());
                    pop.levelGhostParticlesNew().clear();
                    pop.levelGhostParticles() = pop.levelGhostParticlesOld();
                }
        }


        // B and E at the substep start, for the time interpolation of the ghosts of a finer
        // hybrid level, as HybridHybridMessengerStrategy::prepareStep
        void prepareStep(IPhysicalModel& model, level_t& level, double const currentTime) final
        {
            auto& electromag = static_cast<HybridModel&>(model).state.electromag;
            for (auto& patch :
                 hybRM_->enumerate(level, electromag, substepStartB_, substepStartE_))
            {
                hybRM_->setTime(substepStartB_, *patch, currentTime);
                hybRM_->setTime(substepStartE_, *patch, currentTime);
                substepStartB_.copyData(electromag.B);
                substepStartE_.copyData(electromag.E);
            }
        }

        void fillRootGhosts(IPhysicalModel& /*model*/, level_t& /*level*/,
                            double const /*initDataTime*/) final
        {
        }

        void synchronize(level_t& /*level*/) final
        {
            // COUPLING-M3: hybrid moments and B coarsened onto the covered MHD cells
        }

        void reflux(int const /*coarserLevelNumber*/, int const /*fineLevelNumber*/,
                    double const /*syncTime*/) override
        {
            // COUPLING-M3: hybrid flux sums (with Pe) coarsened onto the MHD flux sums
        }

        void postSynchronize(IPhysicalModel& /*model*/, level_t& /*level*/,
                             double const /*time*/) override
        {
            // COUPLING-M3: refill the first hybrid level's ghosts after a finer level synced
        }


        //! the particle source of the level ghost particle fills of the second hybrid level
        std::shared_ptr<LevelGhostParticleSource> levelGhostParticleSource() const
        {
            return particleSource_;
        }

        //! the base of the particle generators of the populations without a seed of their own,
        //! drawn once per simulation, the same on all ranks
        std::uint64_t spawnSeedBase() const { return seedBase_; }

        //! the index of the MHD state the spawn draws from, which keys its generators with the
        //! seed: the number of MHD steps made since the first hybrid level exists (the coarse
        //! step index for a level made at the start), the same on all ranks
        std::uint64_t mhdStateIndex() const { return mhdStateIndex_; }

    private:
        // sets the particles the fills make while in scope
        struct SpawnTarget
        {
            SpawnTarget(
                SpawnStrategy& spawn, SpawnSet const set, std::uint64_t const stateIndex,
                double const time, IonsT& ions,
                std::map<SAMRAI::hier::GlobalId, core::LevelGhostCells<dimension>> levelGhostCells
                = {})
                : spawn_{spawn}
            {
                spawn_.setTarget(set, stateIndex, time, &ions, std::move(levelGhostCells));
            }
            ~SpawnTarget() { spawn_.clearTarget(); }

            SpawnStrategy& spawn_;
        };


        // the finer hybrid levels have the messenger between two hybrid levels
        void assertFirstLevel_(int const levelNumber) const
        {
            if (levelNumber != firstLevel_)
                throw std::runtime_error(
                    "MHD-hybrid messenger used for level " + std::to_string(levelNumber)
                    + ", it handles the first hybrid level " + std::to_string(firstLevel_)
                    + " only (finer hybrid levels are not supported yet)");
        }


        // the populations as declared for a run with both models (pharein MHDModel)
        std::vector<SpawnPopulation> spawnPopulations_(IonsT const& ions)
        {
            std::vector<SpawnPopulation> populations;
            bool anyUnseeded = false;
            for (auto const& pop : ions)
                anyUnseeded = anyUnseeded or !hasSeed_(pop.particleInitializerInfo());

            if (anyUnseeded)
                seedBase_ = mpi::all_get_from_rank_0([]() {
                    std::random_device device;
                    return std::size_t{(std::uint64_t{device()} << 32) ^ std::uint64_t{device()}};
                });

            for (auto const& pop : ions)
            {
                auto const& info = pop.particleInitializerInfo();
                populations.push_back(SpawnPopulation{
                    .name     = pop.name(),
                    .mass     = pop.mass(),
                    .charge   = pop.charge(),
                    .fraction = info["fraction"].template to<double>(),
                    .nbrPartPerCell
                    = static_cast<std::uint32_t>(info["nbr_part_per_cell"].template to<int>()),
                    .seed = hasSeed_(info) ? seedOf_(info) : seedBase_});
            }
            return populations;
        }

        static bool hasSeed_(auto const& info)
        {
            return info.contains("init") and info["init"].contains("seed")
                   and info["init"]["seed"].template to<std::optional<std::size_t>>().has_value();
        }

        static std::uint64_t seedOf_(auto const& info)
        {
            return *info["init"]["seed"].template to<std::optional<std::size_t>>();
        }


        void makeRefineOperators_(RefinementConfig const& config)
        {
            mhdFieldRefineOp_ = std::make_shared<KernelFieldRefineOperator<MHDLayout, MHDGrid>>(
                makeRefineKernel<MHDLayout, MHDGrid>(config.order));
            mhdVecFieldRefineOp_ = std::make_shared<KernelVecFieldRefineOperator<MHDVecFieldData>>(
                makeRefineKernel<MHDLayout, MHDGrid>(config.order));
            mhdBRefineOp_ = std::make_shared<KernelVecFieldRefineOperator<MHDVecFieldData>>(
                makeMagneticRefineKernel<MHDLayout, MHDGrid>(config.order));
            // as HybridHybridMessengerStrategy::makeRefineOperators_
            EfieldRefineOp_ = std::make_shared<KernelVecFieldRefineOperator<HybVecFieldData>>(
                makeRefineKernel<GridLayoutT, GridT>(config.order));
        }


        // the patch strategies of the MHD state, as between two MHD levels, then the spawn,
        // which reads B after the divergence-preserving touch-up
        std::shared_ptr<CompositeRefinePatchStrategy> makeShadowStrategy_() const
        {
            auto const [rhoId, rhoVId, EtotId, BId]
                = mhdRM_->getIDsList(rho_.name(), rhoV_.name(), Etot_.name(), B_.name());

            auto magStrat = std::make_shared<MHDMagneticStrategy>(*mhdBoundaryManager_);
            magStrat->registerIDs(BId);
            auto rhoStrat = std::make_shared<MHDFieldStrategy>(*mhdBoundaryManager_);
            rhoStrat->registerIDs(rhoId);
            auto rhoVStrat = std::make_shared<MHDVecFieldStrategy>(*mhdBoundaryManager_);
            rhoVStrat->registerIDs(rhoVId);
            auto EtotStrat = std::make_shared<MHDFieldStrategy>(*mhdBoundaryManager_);
            EtotStrat->registerIDs(EtotId);

            return std::make_shared<CompositeRefinePatchStrategy>(
                std::vector<CompositeRefinePatchStrategy::strategy_ptr>{
                    magStrat, rhoStrat, rhoVStrat, EtotStrat, spawn_});
        }


        // the shadow is filled as an MHD level from the MHD level below
        // (see MHDMessenger::registerInitComms_ and registerGhostComms_)
        void registerShadowComms_()
        {
            auto const strategy = makeShadowStrategy_();

            shadowInitRefiners_.addRefiner(
                B_.name(),
                {{.dst         = B_.name(),
                  .src         = B_.name(),
                  .refineOp    = mhdBRefineOp_,
                  .fillPattern = overwriteInteriorMHDTFfillPattern_},
                 {.dst = rho_.name(), .src = rho_.name(), .refineOp = mhdFieldRefineOp_},
                 {.dst = rhoV_.name(), .src = rhoV_.name(), .refineOp = mhdVecFieldRefineOp_},
                 {.dst = Etot_.name(), .src = Etot_.name(), .refineOp = mhdFieldRefineOp_}},
                strategy);

            shadowGhostRefiners_.addRefiner(B_.name(),
                                            {{.dst         = B_.name(),
                                              .src         = B_.name(),
                                              .told        = MHDMessenger<MHDModel>::BOldName,
                                              .tnew        = B_.name(),
                                              .refineOp    = mhdBRefineOp_,
                                              .timeOp      = mhdVecFieldTimeOp_,
                                              .fillPattern = nonOverwriteInteriorMHDTFfillPattern_},
                                             {.dst         = rho_.name(),
                                              .src         = rho_.name(),
                                              .told        = MHDMessenger<MHDModel>::rhoOldName,
                                              .tnew        = rho_.name(),
                                              .refineOp    = mhdFieldRefineOp_,
                                              .timeOp      = mhdFieldTimeOp_,
                                              .fillPattern = nonOverwriteMHDFieldFillPattern_},
                                             {.dst         = rhoV_.name(),
                                              .src         = rhoV_.name(),
                                              .told        = MHDMessenger<MHDModel>::rhoVOldName,
                                              .tnew        = rhoV_.name(),
                                              .refineOp    = mhdVecFieldRefineOp_,
                                              .timeOp      = mhdVecFieldTimeOp_,
                                              .fillPattern = nonOverwriteInteriorMHDTFfillPattern_},
                                             {.dst         = Etot_.name(),
                                              .src         = Etot_.name(),
                                              .told        = MHDMessenger<MHDModel>::EtotOldName,
                                              .tnew        = Etot_.name(),
                                              .refineOp    = mhdFieldRefineOp_,
                                              .timeOp      = mhdFieldTimeOp_,
                                              .fillPattern = nonOverwriteMHDFieldFillPattern_}},
                                            strategy);
        }


        // as between two hybrid levels (HybridHybridMessengerStrategy)
        void registerHybridSameLevelComms_(HybridMessengerInfo const& info)
        {
            for (auto const& name : info.ghostMagnetic)
            {
                auto&& [id] = hybRM_->getIDsList(name);
                auto strat  = std::make_shared<HybMagneticStrategy>(*hybBoundaryManager_);
                strat->registerIDs(id);
                magPatchGhostsRefiners_.addStaticRefiner(name, nullptr, name,
                                                         nonOverwriteInteriorTFfillPattern_, strat);
            }

            // E from the mirror on the MHD level, as between two hybrid levels
            // (HybridHybridMessengerStrategy::registerGhostComms_ and registerInitComms): the
            // ghosts between its start and end of step, a new level from it at the fill time
            // (told = tnew: SAMRAI copies told when the fill time is its time)
            elecGhostsRefiners_.addTimeRefiners(
                info.ghostElectric, info.modelElectric, substepStartE_.name(), EfieldRefineOp_,
                hybVecFieldTimeOp_, nonOverwriteInteriorTFfillPattern_);
            for (auto const& name : info.initElectric)
                electricInitRefiners_.addTimeRefiner(name, info.modelElectric, info.modelElectric,
                                                     EfieldRefineOp_, hybVecFieldTimeOp_, name);

            domainGhostPartRefiners_.addStaticRefiners(
                info.patchGhostParticles, nullptr, info.patchGhostParticles,
                std::make_shared<ParticleDomainFromGhostFillPattern<GridLayoutT>>());

            for (auto const& name : info.interiorParticles)
            {
                auto&& [id] = hybRM_->getIDsList(name);
                domainParticlesCopy_.registerRefine(id, id, id, nullptr);
            }

            for (auto const& vecfield : info.ghostFlux)
                popFluxBorderSumRefiners_.emplace_back(hybRM_).addStaticRefiner(
                    vecfield, nullptr, vecfield,
                    std::make_shared<
                        TensorFieldGhostInterpOverlapFillPattern<GridLayoutT, /*rank_=*/1>>());

            for (auto const& field : info.sumBorderFields)
                popDensityBorderSumRefiners_.emplace_back(hybRM_).addStaticRefiner(
                    field, nullptr, field,
                    std::make_shared<FieldGhostInterpOverlapFillPattern<GridLayoutT>>());
        }


        void buildSameLevelSchedules_(hierarchy_ptr const& hierarchy, int const levelNumber)
        {
            auto const level = hierarchy->getPatchLevel(levelNumber);

            levelGhostOwnership_.clear();
            auto const neighbors = makeLevelGhostNeighbors<GridLayoutT>(*hierarchy, levelNumber);
            for (auto const& patch : *level)
                levelGhostOwnership_.emplace(
                    patch->getGlobalId(),
                    makeLevelGhostOwnershipFor<GridLayoutT>(*patch, neighbors));
            PHARE_DEBUG_DO(checkLevelGhostOwnership<GridLayoutT>(
                               *hierarchy, *level, [&](auto const& patch) -> auto const& {
                                   return levelGhostOwnership_.at(patch.getGlobalId());
                               });)

            magPatchGhostsRefiners_.registerLevel(hierarchy, level);
            domainGhostPartRefiners_.registerLevel(hierarchy, level);
            for (auto& refiner : popFluxBorderSumRefiners_)
                refiner.registerLevel(hierarchy, level);
            for (auto& refiner : popDensityBorderSumRefiners_)
                refiner.registerLevel(hierarchy, level);
        }


        static auto levelsOf_(hierarchy_ptr const& hierarchy, int const lo, int const hi)
        {
            std::vector<std::weak_ptr<level_t>> levels;
            for (auto ilvl = lo; ilvl <= hi; ++ilvl)
                levels.emplace_back(hierarchy->getPatchLevel(ilvl));
            return levels;
        }

        static bool builtOnCurrentLevels_(auto const& builtOn, hierarchy_ptr const& hierarchy,
                                          int const lo, int const hi)
        {
            if (!builtOn)
                return false;
            for (auto ilvl = lo; ilvl <= hi; ++ilvl)
                if ((*builtOn)[ilvl - lo].lock() != hierarchy->getPatchLevel(ilvl))
                    return false;
            return true;
        }


        /**
         * @brief Makes the old or new level ghost particles of the level, replacing those it
         * holds: the shadow ghosts are filled at `time`, and the spawn strategy makes particles in
         * the level ghost cells of the fill boxes. `hierarchy` is needed for a transient
         * schedule (level creation and regrid), the stored one is used otherwise.
         */
        void spawnLevelGhosts_(hierarchy_ptr const& hierarchy, level_t& level, HybridModel& model,
                               SpawnSet const set, double const time, bool const transient)
        {
            auto const ln = level.getLevelNumber();
            auto& ions    = model.state.ions;
            for (auto& patch : hybRM_->enumerate(level, ions))
                for (auto& pop : ions)
                    (set == SpawnSet::levelGhostOld ? pop.levelGhostParticlesOld()
                                                    : pop.levelGhostParticlesNew())
                        .clear();

            prepareShadowGhostFill_(level, model.state.electromag.B);
            SpawnTarget target{*spawn_, set, mhdStateIndex_, time, ions, levelGhostCells_(level)};
            if (transient)
                shadowGhostRefiners_.fillTransient(hierarchy, hierarchy->getPatchLevel(ln), time);
            else
                shadowGhostRefiners_.fillByKey(B_.name(), ln, time);
        }


        // per patch, the level ghost cells inside the physical domain
        auto levelGhostCells_(level_t& level) const
        {
            std::map<SAMRAI::hier::GlobalId, core::LevelGhostCells<dimension>> cells;
            auto const& hierarchy = levelHierarchy_(level);
            auto const neighbors  = makeSameLevelNeighbors(hierarchy, level.getLevelNumber());
            auto const clip       = physicalDomainClipFor<dimension>(hierarchy, level);
            for (auto const& patch : level)
                cells.emplace(patch->getGlobalId(),
                              makeLevelGhostCellsFor<GridLayoutT>(*patch, neighbors, clip));
            return cells;
        }

        // the hierarchy the shadow ghost schedules of `level` were built on
        SAMRAI::hier::PatchHierarchy const& levelHierarchy_(level_t const& level) const
        {
            if (!hierarchy_)
                throw std::runtime_error("MHD-hybrid messenger: no hierarchy registered for level "
                                         + std::to_string(level.getLevelNumber()));
            return *hierarchy_;
        }


        /**
         * @brief The shadow ghosts of `level` at fillTime: the shadow B interior takes the
         * hybrid B (the divergence-preserving refinement of the level ghost faces matches the
         * faces of the level border), then its ghosts are refined from the MHD level.
         */
        void fillShadowGhosts_(level_t const& level, VecFieldT& hybridB, double const fillTime)
        {
            prepareShadowGhostFill_(level, hybridB);
            shadowGhostRefiners_.fillByKey(B_.name(), level.getLevelNumber(), fillTime);
        }

        // the NaN shadow ghosts are those the fill refines (see setNaNsOnFieldGhosts_)
        void prepareShadowGhostFill_(level_t const& level, VecFieldT& hybridB)
        {
            copyHybridBToShadow_(level, hybridB);
            for (auto& patch : mhdRM_->enumerate(level, rho_, rhoV_, Etot_, B_))
            {
                setNaNsOnFieldGhosts_<MHDLayout>(rho_);
                setNaNsOnFieldGhosts_<MHDLayout>(Etot_);
                for (auto& component : rhoV_)
                    setNaNsOnFieldGhosts_<MHDLayout>(component);
                for (auto& component : B_)
                    setNaNsOnFieldGhosts_<MHDLayout>(component);
            }
        }


        //! hybrid B := shadow B on the hybrid ghost box, or on its NaN nodes only
        void copyShadowB_(level_t const& level, VecFieldT& hybridB, bool const onlyNaN)
        {
            for (auto& patch : hybRM_->enumerate(level, hybridB))
            {
                auto const onPatch   = mhdRM_->setOnPatch(*patch, B_);
                auto const hybLayout = layoutFromPatch<GridLayoutT>(*patch);
                auto const mhdLayout = layoutFromPatch<MHDLayout>(*patch);
                for (auto const component : components_)
                {
                    auto& dst       = hybridB(component);
                    auto const& src = B_(component);
                    hybLayout.ghost_amr_lcl_idx(dst, [&](auto const& amr, auto const& local) {
                        if (!onlyNaN or std::isnan(dst(local)))
                            dst(local) = src(mhdLayout.AMRToLocal(amr));
                    });
                }
            }
        }

        //! shadow B := hybrid B on the hybrid domain nodes, boundary faces included
        void copyHybridBToShadow_(level_t const& level, VecFieldT& hybridB)
        {
            for (auto& patch : hybRM_->enumerate(level, hybridB))
            {
                auto const onPatch   = mhdRM_->setOnPatch(*patch, B_);
                auto const hybLayout = layoutFromPatch<GridLayoutT>(*patch);
                auto const mhdLayout = layoutFromPatch<MHDLayout>(*patch);
                for (auto const component : components_)
                {
                    auto const& src = hybridB(component);
                    auto& dst       = B_(component);
                    hybLayout.domain_amr_lcl_idx(src, [&](auto const& amr, auto const& local) {
                        dst(mhdLayout.AMRToLocal(amr)) = src(local);
                    });
                }
            }
        }


        //! the last MHD level, below the first hybrid level
        level_ptr mhdLevel_(SAMRAI::hier::PatchHierarchy const& hierarchy) const
        {
            return hierarchy.getPatchLevel(firstLevel_ - 1);
        }


        /**
         * @brief The mirror of the MHD state (rho, rhoV, B) of the MHD level, stamped at `time`,
         * on each of its patches: Bh := B on the hybrid ghost box, E := the hybrid Ohm's law on
         * the state. The mirror, its scratch and the empty particle arrays are allocated on the
         * level's patches the first time (and on the new patches of a regridded level).
         * An error stops every rank (stopCoupledRun): the ranks fill schedules right after.
         */
        void computeMirror_(level_t& mhdLevel, MHDField& rho, MHDVecField& rhoV, MHDVecField& B,
                            VecFieldT& Bh, VecFieldT& E, double const time)
        {
            PHARE_LOG_SCOPE(3, "MHDHybridMessengerStrategy::computeMirror_");

            for (auto& patch : mhdLevel)
            {
                for (auto* vecfield : {&modelB_, &modelE_, &substepStartB_, &substepStartE_,
                                       &mirrorJ_, &mirrorVe_, &mirrorPressureTerm_})
                    hybRM_->allocate(*vecfield, *patch, time);
                hybRM_->allocate(mirrorNe_, *patch, time);
                for (auto const& name : populationNames_)
                    if (auto const id = *hybRM_->getID(name); !patch->checkAllocated(id))
                        patch->allocatePatchData(id, time);
            }

            auto const pressureTerm = [this](auto const& layout, auto const& ne, auto& term) {
                electrons_.pressureTermAt(layout, ne, term);
            };
            try
            {
                for (auto& patch : hybRM_->enumerate(mhdLevel, E, Bh, mirrorJ_, mirrorNe_,
                                                     mirrorVe_, mirrorPressureTerm_))
                {
                    auto const onPatch   = mhdRM_->setOnPatch(*patch, rho, rhoV, B);
                    auto const hybLayout = layoutFromPatch<GridLayoutT>(*patch);
                    auto const mhdLayout = layoutFromPatch<MHDLayout>(*patch);
                    MHDLevelOhm{hybLayout, mhdLayout, spawn_->chargePerMass(),
                                mhdHall_}(rho, rhoV, B, Bh, mirrorJ_, mirrorNe_, mirrorVe_,
                                          mirrorPressureTerm_, pressureTerm, E);
                    hybRM_->setTime(Bh, *patch, time);
                    hybRM_->setTime(E, *patch, time);
                }
            }
            catch (std::exception const& e)
            {
                stopCoupledRun(std::string{e.what()} + ", time " + std::to_string(time));
            }
        }

        // the mirror at the start and at the end of the step both of the MHD state at `time`: a
        // new or regridded first hybrid level, whose fills until the next step are not
        // interpolated in time
        void computeMirrorNow_(level_t& mhdLevel, double const time)
        {
            computeMirror_(mhdLevel, rho_, rhoV_, B_, substepStartB_, substepStartE_, time);
            computeMirror_(mhdLevel, rho_, rhoV_, B_, modelB_, modelE_, time);
        }


        /**
         * @brief The level ghost particle source (LevelGhostParticleSource) of the second hybrid
         * level. Its fills register the MHD state as sources, refined as for the shadow, and
         * the spawn strategy, after the strategies of the MHD state, makes in the temporary
         * levels at the first hybrid level's resolution the particles of the cells that level
         * does not cover, from the MHD state of index mhdStateIndex_ (SpawnSet::recursionFrame).
         * The MHD state needs to be allocated on the levels the fills read, the MHD levels and
         * the first hybrid level (the shadow); SAMRAI allocates it on the temporary levels and,
         * for the time of the fill, on the second hybrid level.
         */
        class RecursionFrameSpawn : public LevelGhostParticleSource
        {
        public:
            explicit RecursionFrameSpawn(MHDHybridMessengerStrategy& messenger)
                : messenger_{messenger}
            {
            }

            int levelNumber() const override { return messenger_.firstLevel_ + 1; }

            void registerSources(SAMRAI::xfer::RefineAlgorithm& algorithm) const override
            {
                auto& m                                 = messenger_;
                auto const [rhoId, rhoVId, EtotId, BId] = m.mhdRM_->getIDsList(
                    m.rho_.name(), m.rhoV_.name(), m.Etot_.name(), m.B_.name());
                algorithm.registerRefine(BId, BId, BId, m.mhdBRefineOp_,
                                         m.nonOverwriteInteriorMHDTFfillPattern_);
                algorithm.registerRefine(rhoId, rhoId, rhoId, m.mhdFieldRefineOp_,
                                         m.nonOverwriteMHDFieldFillPattern_);
                algorithm.registerRefine(rhoVId, rhoVId, rhoVId, m.mhdVecFieldRefineOp_,
                                         m.nonOverwriteInteriorMHDTFfillPattern_);
                algorithm.registerRefine(EtotId, EtotId, EtotId, m.mhdFieldRefineOp_,
                                         m.nonOverwriteMHDFieldFillPattern_);
            }

            SAMRAI::xfer::RefinePatchStrategy* strategy() override
            {
                if (!strategy_)
                    strategy_ = messenger_.makeShadowStrategy_();
                return strategy_.get();
            }

            void beginFill(int const destinationLevel, double const time) override
            {
                auto& m = messenger_;
                if (!m.hierarchy_)
                    throw std::runtime_error("MHD-hybrid messenger: no hierarchy registered");
                auto const clip = physicalDomainClipFor<dimension>(
                    *m.hierarchy_, *m.hierarchy_->getPatchLevel(m.firstLevel_));
                m.spawn_->setRecursionFrameTarget(m.mhdStateIndex_, time, m.firstLevel_,
                                                  destinationLevel, clip);
            }

            void endFill() override { messenger_.spawn_->clearTarget(); }

        private:
            MHDHybridMessengerStrategy& messenger_;
            std::shared_ptr<SAMRAI::xfer::RefinePatchStrategy> strategy_;
        };


        void copyLevelGhostOldToPushable_(level_t& level, IonsT& ions)
        {
            for (auto& patch : hybRM_->enumerate(level, ions))
                for (auto& pop : ions)
                    pop.levelGhostParticles() = pop.levelGhostParticlesOld();
        }


        double timeInterpCoef_(double const afterPushTime) const
        {
            return (afterPushTime - beforePushCoarseTime_)
                   / (afterPushCoarseTime_ - beforePushCoarseTime_);
        }


        /** NaN on every ghost node of the field, so that the refinement, which writes only NaN
         * nodes, fills those the copy from the same level did not (see
         * HybridHybridMessengerStrategy::setNaNsOnFieldGhosts).
         */
        template<typename Layout>
        static void setNaNsOnFieldGhosts_(auto& field)
        {
            auto const nGhosts = Layout::nDNbrGhosts(core::QtyCentering::primal)[0];
            field[core::NdArrayMask{0, nGhosts - 1}]
                = std::numeric_limits<typename std::decay_t<decltype(field)>::type>::quiet_NaN();
        }

        static void setNaNsOnVecfieldGhosts_(auto& rm, VecFieldT& vf, level_t const& level)
        {
            for ([[maybe_unused]] auto& patch : rm.enumerate(level, vf))
                for (auto& field : vf)
                    setNaNsOnFieldGhosts_<GridLayoutT>(field);
        }


        using MHDFieldStrategy    = FieldRefinePatchStrategy<MHDFieldData, MHDBoundaryMan>;
        using MHDVecFieldStrategy = FieldRefinePatchStrategy<MHDVecFieldData, MHDBoundaryMan>;
        using MHDMagneticStrategy = MagneticRefinePatchStrategy<MHDVecFieldData, MHDBoundaryMan>;
        using HybMagneticStrategy = MagneticRefinePatchStrategy<HybVecFieldData, HybBoundaryMan>;

        using ElectronsT = std::decay_t<decltype(std::declval<HybridModel>().state.electrons)>;

        static constexpr std::array components_{core::Component::X, core::Component::Y,
                                                core::Component::Z};

        std::shared_ptr<MHDResMan> mhdRM_;
        std::shared_ptr<HybResMan> hybRM_;
        std::shared_ptr<MHDBoundaryMan> mhdBoundaryManager_;
        std::shared_ptr<HybBoundaryMan> hybBoundaryManager_;
        int const firstLevel_;
        bool const mhdHall_;
        ElectronsT const& electrons_; //!< the hybrid electron closure

        // the shadow: views of the MHD model's conserved state, allocated on this level
        MHDField rho_;
        MHDVecField rhoV_;
        MHDField Etot_;
        MHDVecField B_;

        // the MHD state at the start of the step of the MHD level (MHDMessenger::prepareStep)
        MHDField rhoOld_{MHDMessengerT::rhoOldName, core::MHDQuantity::Scalar::rho};
        MHDVecField rhoVOld_{MHDMessengerT::rhoVOldName, core::MHDQuantity::Vector::rhoV};
        MHDVecField BOld_{MHDMessengerT::BOldName, core::MHDQuantity::Vector::B};

        // the fields at the substep start, for a finer hybrid level
        VecFieldT substepStartB_{HybridSubstepStartNames::B, core::HybridQuantity::Vector::B};
        VecFieldT substepStartE_{HybridSubstepStartNames::E, core::HybridQuantity::Vector::E};

        // on the last MHD level, the mirror: the hybrid model's B and E (the end of its step) and
        // the substep start copies above (its start), and the hybrid fields the evaluation of E
        // works with (OhmFromFluid)
        VecFieldT modelB_;
        VecFieldT modelE_;
        VecFieldT mirrorJ_{stratName + "_mirrorJ", core::HybridQuantity::Vector::J};
        FieldT mirrorNe_{stratName + "_mirrorNe", core::HybridQuantity::Scalar::rho};
        VecFieldT mirrorVe_{stratName + "_mirrorVe", core::HybridQuantity::Vector::V};
        VecFieldT mirrorPressureTerm_{stratName + "_mirrorPressureTerm",
                                      core::HybridQuantity::Vector::E};

        std::uint64_t seedBase_      = 0;
        std::uint64_t mhdStateIndex_ = 0;
        std::shared_ptr<SpawnStrategy> spawn_;
        std::vector<std::string> populationNames_;
        std::shared_ptr<LevelGhostParticleSource> particleSource_;

        double beforePushCoarseTime_ = 0;
        double afterPushCoarseTime_  = 0;

        core::Interpolator<dimension, interpOrder> interpolate_;

        using RefOp_ptr  = std::shared_ptr<SAMRAI::hier::RefineOperator>;
        using TimeOp_ptr = std::shared_ptr<SAMRAI::hier::TimeInterpolateOperator>;

        RefOp_ptr mhdFieldRefineOp_;
        RefOp_ptr mhdVecFieldRefineOp_;
        RefOp_ptr mhdBRefineOp_;
        RefOp_ptr EfieldRefineOp_;
        TimeOp_ptr hybVecFieldTimeOp_{std::make_shared<
            VecFieldLinearTimeInterpolate<GridLayoutT, GridT, core::HybridQuantity>>()};
        TimeOp_ptr mhdFieldTimeOp_{
            std::make_shared<FieldLinearTimeInterpolate<MHDLayout, MHDGrid>>()};
        TimeOp_ptr mhdVecFieldTimeOp_{std::make_shared<
            VecFieldLinearTimeInterpolate<MHDLayout, MHDGrid, core::MHDQuantity>>()};

        std::shared_ptr<FieldFillPattern<dimension>> nonOverwriteMHDFieldFillPattern_
            = std::make_shared<FieldFillPattern<dimension>>();
        std::shared_ptr<TensorFieldFillPattern<dimension>> nonOverwriteInteriorMHDTFfillPattern_
            = std::make_shared<TensorFieldFillPattern<dimension>>();
        std::shared_ptr<TensorFieldFillPattern<dimension, 1, /*overwrite_interior=*/true>>
            overwriteInteriorMHDTFfillPattern_
            = std::make_shared<TensorFieldFillPattern<dimension, 1, true>>();
        std::shared_ptr<TensorFieldFillPattern<dimension>> nonOverwriteInteriorTFfillPattern_
            = std::make_shared<TensorFieldFillPattern<dimension>>();

        // shadow fills from the MHD level
        RefinerPool<MHDResMan, RefinerType::InitField> shadowInitRefiners_{mhdRM_};
        RefinerPool<MHDResMan, RefinerType::GhostField> shadowGhostRefiners_{mhdRM_};

        // E from the mirror on the MHD level: ghosts (with the same-level copy), new level
        RefinerPool<HybResMan, RefinerType::GhostField> elecGhostsRefiners_{hybRM_};
        RefinerPool<HybResMan, RefinerType::InitField> electricInitRefiners_{hybRM_};

        // same level
        RefinerPool<HybResMan, RefinerType::PatchGhostField> magPatchGhostsRefiners_{hybRM_};
        RefinerPool<HybResMan, RefinerType::ExteriorGhostParticles> domainGhostPartRefiners_{
            hybRM_};
        std::vector<RefinerPool<HybResMan, RefinerType::PatchVecFieldBorderSum>>
            popFluxBorderSumRefiners_;
        std::vector<RefinerPool<HybResMan, RefinerType::PatchFieldBorderSum>>
            popDensityBorderSumRefiners_;
        // regrid: the domain particles of the old level, copied where it covers the new one
        SAMRAI::xfer::RefineAlgorithm domainParticlesCopy_;

        std::map<SAMRAI::hier::GlobalId, core::LevelGhostOwnership<dimension>> levelGhostOwnership_;

        std::optional<std::vector<std::weak_ptr<level_t>>> sameLevelBuiltOn_;
        std::optional<std::vector<std::weak_ptr<level_t>>> interLevelBuiltOn_;
        hierarchy_ptr hierarchy_;
    };


} // namespace amr
} // namespace PHARE

#endif
