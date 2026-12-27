#ifndef PHARE_MHD_HYBRID_MESSENGER_STRATEGY_HPP
#define PHARE_MHD_HYBRID_MESSENGER_STRATEGY_HPP

#include "core/def.hpp"
#include "core/logger.hpp"
#include "core/data/ndarray/ndarray_vector.hpp"
#include "core/models/quantities/mhd_quantities.hpp"
#include "core/numerics/ampere/ampere.hpp"
#include "core/numerics/godunov_fluxes/godunov_utils.hpp"
#include "core/numerics/interpolator/interpolator.hpp"
#include "core/numerics/moments/fluid_flux_from_moments.hpp"
#include "core/numerics/moments/moments.hpp"
#include "core/numerics/primite_conservative_converter/to_conservative_converter.hpp"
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
#include "amr/samrai.hpp"
#include "amr/data/field/field_variable_fill_pattern.hpp"
#include "amr/data/field/coarsening/default_field_coarsener.hpp"
#include "amr/data/field/coarsening/field_coarsen_operator.hpp"
#include "amr/data/field/refine/field_refine_operator.hpp"
#include "amr/data/field/refine/field_refine_patch_strategy.hpp"
#include "amr/data/field/refine/composite_field_refiner.hpp"
#include "amr/data/field/refine/magnetic_composite_refiner.hpp"
#include "amr/data/field/refine/magnetic_refine_patch_strategy.hpp"
#include "amr/data/field/time_interpolate/field_linear_time_interpolate.hpp"
#include "amr/data/particles/particles_variable_fill_pattern.hpp"

#include "mpi/mpi_utils.hpp"

#include <SAMRAI/tbox/Database.h>
#include <SAMRAI/tbox/Serializable.h>
#include <SAMRAI/xfer/CoarsenAlgorithm.h>
#include <SAMRAI/xfer/CoarsenSchedule.h>
#include <SAMRAI/xfer/RefineAlgorithm.h>
#include <SAMRAI/xfer/RefineSchedule.h>
#include <SAMRAI/xfer/PatchLevelInteriorFillPattern.h>

#include "initializer/data_provider.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <optional>
#include <memory>
#include <random>
#include <ranges>
#include <stdexcept>
#include <string>
#include <vector>

namespace PHARE
{
namespace amr
{
    /**
     * @brief What the ion part of the mass, momentum and energy fluxes handed back to the MHD
     * level is built from, on the faces of the border of the first hybrid level:
     * - moments: the ion moments deposited at the substep ends (core::fluidFluxFromMoments);
     * - crossingsMass: the mass flux from the particles crossing the border during the substeps
     *   (core::BoundaryCrossings), momentum and energy as with moments;
     * - crossings, the default: the mass, the ion momentum (bulk and pressure) and the ion
     *   kinetic energy (bulk, enthalpy and heat flux) the crossing particles carry.
     * The field parts (electron pressure, magnetic stress, electron enthalpy flux, Poynting
     * flux) are those of moments in every case, and so are the faces inside the level.
     */
    enum class BoundaryFlux { moments, crossingsMass, crossings };


    //! what the messenger between the last MHD level and the first hybrid level needs to know of
    //! the coupling. The MHD levels of a run with both models solve Hall MHD: ideal MHD below a
    //! hybrid level is not supported.
    struct MHDHybridConfig
    {
        //! simulation/algo/coupling/boundary_flux: "moments", "crossings_mass" or "crossings"
        BoundaryFlux boundaryFlux = BoundaryFlux::crossings;
        //! simulation/algo/coupling/crossing_velocity: "held" or "centred"
        core::CrossingVelocity crossingVelocity = core::CrossingVelocity::held;

        //! the resistivities of the Ohm's law of the hybrid levels (simulation/algo/ohm)
        double hybridEta             = 0.;
        double hybridNu              = 0.;
        core::HyperMode hybridNuMode = core::HyperMode::constant;

        core::OhmInfo hybridOhm() const { return {hybridEta, hybridNu, hybridNuMode}; }

        static MHDHybridConfig FROM(PHARE::initializer::PHAREDict const& dict)
        {
            auto const& simulation = dict["simulation"];
            if (bothModels_(simulation)
                and !cppdict::get_value(dict, "simulation/algo/fv_method/hall", false))
                throw std::runtime_error(
                    "MHD-hybrid coupling: the MHD levels of a run with both models must solve "
                    "Hall MHD (hall = true), ideal MHD below a hybrid level is not supported");
            bool const hasOhm = simulation.contains("algo") and simulation["algo"].contains("ohm");
            auto const ohm    = hasOhm ? core::OhmInfo::FROM(simulation["algo"]["ohm"])
                                       : core::OhmInfo{0., 0., core::HyperMode::constant};
            auto const boundaryFlux = cppdict::get_value(
                dict, "simulation/algo/coupling/boundary_flux", std::string{"crossings"});
            auto const crossingVelocity = cppdict::get_value(
                dict, "simulation/algo/coupling/crossing_velocity", std::string{"held"});
            return {.boundaryFlux     = boundaryFluxFrom(boundaryFlux),
                    .crossingVelocity = crossingVelocityFrom(crossingVelocity),
                    .hybridEta        = ohm.eta,
                    .hybridNu         = ohm.nu,
                    .hybridNuMode     = ohm.hyper_mode};
        }

        static BoundaryFlux boundaryFluxFrom(std::string const& name)
        {
            if (name == "moments")
                return BoundaryFlux::moments;
            if (name == "crossings_mass")
                return BoundaryFlux::crossingsMass;
            if (name == "crossings")
                return BoundaryFlux::crossings;
            throw std::runtime_error("MHD-hybrid coupling: unknown boundary_flux " + name);
        }

        static core::CrossingVelocity crossingVelocityFrom(std::string const& name)
        {
            if (name == "held")
                return core::CrossingVelocity::held;
            if (name == "centred")
                return core::CrossingVelocity::centred;
            throw std::runtime_error("MHD-hybrid coupling: unknown crossing_velocity " + name);
        }

    private:
        static bool bothModels_(PHARE::initializer::PHAREDict const& simulation)
        {
            if (!simulation.contains("models"))
                return false;
            auto const models = simulation["models"].template to<std::vector<std::string>>();
            auto const has    = [&](std::string const& name) {
                return std::find(models.begin(), models.end(), name) != models.end();
            };
            return has("MHDModel") and has("HybridModel");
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
     *   in the hybrid form (the "mirror"): the hybrid Ohm's law, with the resistive and
     *   hyper-resistive terms of the hybrid levels, evaluated on its state (OhmFromFluid), at the
     *   start and at the end of its step, with the Hall term: the MHD levels solve Hall
     *   MHD. The level ghosts of E are interpolated linearly in time between the two, and
     *   the whole E of a new level, or where the level is new at regrid, is refined from the one
     *   at the time of the fill.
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
     *
     * Back from the first hybrid level to the last MHD level, at the end of each step of the MHD
     * level (see the integrator's standardLevelSynchronization), as between two MHD levels: the
     * MHD level redoes its step from its state at the start with, on the faces and edges under
     * the hybrid level, the fluxes and E of the hybrid level (reflux), then the cells it covers
     * take its state (synchronize):
     * - E: the E the hybrid Faraday law applied, summed over the substeps with their weights
     *   (the flux sum of the hybrid solver), so that the MHD B under and around the hybrid level
     *   is the coarsened hybrid B;
     * - mass, momentum and total energy fluxes: built from the ion moments deposited at the
     *   substep ends and the fields there (core::fluidFluxFromMoments), at the faces of the
     *   hybrid level, integrated in time by the trapezoid rule over the substeps; the Poynting
     *   flux, built with the E of each substep, by the midpoint rule. On the border of the
     *   level the ion part is, by default, that of the particles crossing it (BoundaryFlux);
     * - covered cells: rho, rhoV and Etot from the coarsened deposited moments
     *   (coarsenStateOntoMHD_).
     */
    template<typename MHDModel, typename HybridModel>
    class MHDHybridMessengerStrategy : public HybridMessengerStrategy<HybridModel>
    {
        using IonsT          = HybridModel::ions_type;
        using VecFieldT      = HybridModel::vecfield_type;
        using FieldT         = VecFieldT::field_type;
        using TensorFieldT   = IonsT::tensorfield_type;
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
        using MHDStateT     = MHDModel::state_type;
        using MHDFluxes     = core::AllFluxes<MHDField, MHDVecField>;
        using Crossings     = HybridMessengerStrategy<HybridModel>::Crossings;

        static constexpr std::size_t dimension   = GridLayoutT::dimension;
        static constexpr std::size_t interpOrder = GridLayoutT::options.interp_order;

    public:
        static inline std::string const stratName = "MHDModel-HybridModel";

        /**
         * @brief For tests: replaces the fluxes the hybrid level hands back, the Poynting flux
         * included, by those it returns for each face at each time the fluxes are evaluated: the
         * mass, the three momentum and the total energy fluxes through the face of normal
         * `direction` of AMR index `face`, at `time`.
         */
        using FluxInjection = std::function<std::array<double, 5>(
            std::size_t direction, core::Point<int, dimension> const& face, double time)>;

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
            , hybridOhm_{config.hybridOhm()}
            , boundaryFlux_{config.boundaryFlux}
            , crossingVelocity_{config.crossingVelocity}
            , electrons_{hybridModel.state.electrons}
            , rho_{mhdModel.state.rho.name(), core::MHDQuantity::Scalar::rho}
            , rhoV_{mhdModel.state.rhoV.name(), core::MHDQuantity::Vector::rhoV}
            , Etot_{mhdModel.state.Etot.name(), core::MHDQuantity::Scalar::Etot}
            , B_{mhdModel.state.B.name(), core::MHDQuantity::Vector::B}
            , modelB_{hybridModel.state.electromag.B.name(), core::HybridQuantity::Vector::B}
            , modelE_{hybridModel.state.electromag.E.name(), core::HybridQuantity::Vector::E}
            , gamma_{mhdModel.gamma_}
            , mhdState_{mhdModel.state}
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
            hybRM_->registerResources(diagnosticsField_);
            hybRM_->registerResources(diagnosticsVec_);
            hybRM_->registerResources(diagnosticsTensor_);

            for (auto* field : {&depRho_, &depNe_})
                hybRM_->registerResources(*field);
            for (auto* vecfield :
                 {&depMassFlux_, &depChargeFlux_, &depMomentumX_, &depMomentumY_, &depJ_})
                hybRM_->registerResources(*vecfield);
            mhdRM_->registerResources(pointFlux_);
            mhdRM_->registerResources(prevFlux_);
            for (auto* field : {&cellRho_, &cellNe_})
                mhdRM_->registerResources(*field);
            for (auto* vecfield : {&cellMassFlux_, &cellMomentumX_, &cellMomentumY_})
                mhdRM_->registerResources(*vecfield);
        }

        virtual ~MHDHybridMessengerStrategy() = default;


        // the shadow is allocated on the first hybrid level only, the one this messenger is for.
        // The mirror is allocated on the last MHD level when first computed (computeMirror_).
        void allocate(patch_t& patch, double const allocateTime) const override
        {
            hybRM_->allocate(substepStartB_, patch, allocateTime);
            hybRM_->allocate(substepStartE_, patch, allocateTime);
            hybRM_->allocate(diagnosticsField_, patch, allocateTime);
            hybRM_->allocate(diagnosticsVec_, patch, allocateTime);
            hybRM_->allocate(diagnosticsTensor_, patch, allocateTime);
            mhdRM_->allocate(rho_, patch, allocateTime);
            mhdRM_->allocate(rhoV_, patch, allocateTime);
            mhdRM_->allocate(Etot_, patch, allocateTime);
            mhdRM_->allocate(B_, patch, allocateTime);

            for (auto* field : {&depRho_, &depNe_})
                hybRM_->allocate(*field, patch, allocateTime);
            for (auto* vecfield :
                 {&depMassFlux_, &depChargeFlux_, &depMomentumX_, &depMomentumY_, &depJ_})
                hybRM_->allocate(*vecfield, patch, allocateTime);
            mhdRM_->allocate(pointFlux_, patch, allocateTime);
            mhdRM_->allocate(prevFlux_, patch, allocateTime);
            mhdRM_->allocate(*fluxSum_, patch, allocateTime);
            mhdRM_->allocate(*fluxSumE_, patch, allocateTime);
            allocateCellMoments_(patch, allocateTime);
        }


        //! the messenger of the MHD levels, which fills the ghosts of the last MHD level
        void setMHDMessenger(MHDMessengerT& messenger) { mhdMessenger_ = &messenger; }


        void registerQuantities(std::unique_ptr<IMessengerInfo> fromCoarserInfo,
                                std::unique_ptr<IMessengerInfo> fromFinerInfo) override
        {
            std::unique_ptr<HybridMessengerInfo> hybridInfo{
                dynamic_cast<HybridMessengerInfo*>(fromFinerInfo.release())};
            std::unique_ptr<MHDMessengerInfo> mhdInfo{
                dynamic_cast<MHDMessengerInfo*>(fromCoarserInfo.release())};

            registerShadowComms_();
            registerHybridSameLevelComms_(*hybridInfo);
            registerReturnComms_(*mhdInfo, *hybridInfo);
        }


        void registerLevel(hierarchy_ptr const& hierarchy, int const levelNumber) override
        {
            assertFirstLevel_(levelNumber);
            hierarchy_ = hierarchy;
            interLevelBuiltOn_.reset();
            shadowGhostRefiners_.removeLevel(levelNumber);
            elecGhostsRefiners_.removeLevel(levelNumber);
            refluxSchedule_.reset();
            syncSchedule_.reset();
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
                auto const mhdLevel = hierarchy->getPatchLevel(levelNumber - 1);
                refluxSchedule_     = mhdMessenger_->makeRefluxSchedule(mhdLevel, level);
                syncSchedule_       = syncAlgo_.createSchedule(mhdLevel, level);
                interLevelBuiltOn_  = levelsOf_(hierarchy, 0, levelNumber);
            }
        }

        // The first hybrid level is not there (yet, or in a hierarchy cut down to its MHD
        // levels): nothing built on it, or from the MHD level for it, is kept.
        void removeLevel(int const levelNumber) override
        {
            assertFirstLevel_(levelNumber);
            sameLevelBuiltOn_.reset();
            interLevelBuiltOn_.reset();

            // from the MHD level
            shadowGhostRefiners_.removeLevel(levelNumber);
            elecGhostsRefiners_.removeLevel(levelNumber);
            refluxSchedule_.reset();
            syncSchedule_.reset();

            // same level, what buildSameLevelSchedules_ made
            levelGhostOwnership_.clear();
            inLevelBoxes_.clear();
            crossings_.clear();
            magPatchGhostsRefiners_.removeLevel(levelNumber);
            domainGhostPartRefiners_.removeLevel(levelNumber);
            for (auto& refiner : popFluxBorderSumRefiners_)
                refiner.removeLevel(levelNumber);
            for (auto& refiner : popDensityBorderSumRefiners_)
                refiner.removeLevel(levelNumber);
            for (auto& refiner : depositBorderSums_)
                refiner.removeLevel(levelNumber);
            for (auto& refiner : depositVecBorderSums_)
                refiner.removeLevel(levelNumber);
            chargeDensityPatchGhostsRefiners_.removeLevel(levelNumber);
        }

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
            levelAt_(hybridModel, initDataTime);
        }


        /**
         * @brief The first hybrid level on new boxes: what the old level covered is copied from
         * it (B, E, domain particles), the rest refined or made from the MHD level, as for a new
         * level; the level ghost particles are made again over the whole new border.
         *
         * Mass is conserved one way only. Cells that become hybrid receive particles whose
         * weights sum to rho dV: exact. Cells that return to MHD keep the density of the last
         * synchronisation (the coarsened node deposit of the particles, coarsenStateOntoMHD_),
         * not the mass of the particles they held: each regrid that removes hybrid cells changes
         * the total mass by a zero-mean amount of the size of the particle noise, measured at
         * about 0.6 / sqrt(number of particles in the MHD cell) of the mass of each such cell.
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
            levelAt_(hybridModel, initDataTime);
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

            // the fluxes handed back to the MHD level are summed from the next substep start
            hybridModel_        = &dynamic_cast<HybridModel&>(model);
            levelGhostsSwapped_ = false;
            startOfCoarseStep_  = true;
            clearCrossings_();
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
            // the old level ghost particles are now those of the end of the MHD step
            levelGhostsSwapped_ = true;
        }


        // B and E at the substep start, for the time interpolation of the ghosts of a finer
        // hybrid level, as HybridHybridMessengerStrategy::prepareStep
        void prepareStep(IPhysicalModel& model, level_t& level, double const currentTime) final
        {
            // the state at the substep start is the end of the previous substep, after the
            // finer levels synchronized onto it: its fluxes, with the substep start fields
            // still those of the previous substep
            hybridModel_ = &static_cast<HybridModel&>(model);
            accumulateFluxes_(*hybridModel_, level, currentTime);

            auto& electromag = static_cast<HybridModel&>(model).state.electromag;
            for (auto& patch : hybRM_->enumerate(level, electromag, substepStartB_, substepStartE_))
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

        /**
         * @brief The cells of the MHD level the hybrid level covers take its state, at the end of
         * the MHD step, after the MHD step is redone with the fluxes of the hybrid level (the
         * integrator calls reflux first). Then the ghosts of the MHD state are refilled, the
         * mirror at the end of the step is computed again from the new state, the old level
         * ghost particles of the next step are made again from it, and with them the moments of
         * the hybrid level are deposited again where these particles reach, and the level ghosts
         * of its B and E filled again.
         */
        void synchronize(level_t& level) final
        {
            PHARE_LOG_SCOPE(3, "MHDHybridMessengerStrategy::synchronize");

            assertFirstLevel_(level.getLevelNumber());
            auto& model     = hybridModel_or_throw_();
            auto const time = afterPushCoarseTime_;
            auto& mhdLevel  = *mhdLevel_(levelHierarchy_(level));

            coarsenStateOntoMHD_(model, level, mhdLevel, time);

            mhdMessenger_->fillStateGhosts(mhdState_, mhdLevel, time);
            computeMirror_(mhdLevel, rho_, rhoV_, B_, modelB_, modelE_, time);

            // What the hybrid level holds at `time` from the MHD state before it was corrected,
            // and the next step reads before any fill: the moments of the nodes its level ghost
            // particles reach (read by the first Ohm's law of the next step), and the level
            // ghosts of B (SolverPPC::average_ averages B, ghosts included, into the B that
            // pushes the particles). Both, and E, again from the corrected state.
            auto& ions = model.state.ions;
            if (beforeMomentRefresh_)
                beforeMomentRefresh_(model, level);
            auto const before = saveMoments_(level, ions);
            auto reach        = levelGhostReach_(level, ions, time);

            spawnLevelGhosts_(nullptr, level, model, SpawnSet::levelGhostOld, time,
                              /*transient=*/false);
            copyLevelGhostOldToPushable_(level, ions);

            addReach_(reach, levelGhostReach_(level, ions, time));
            depositMoments_(model, level, time);
            keepRefreshedMomentsOnly_(level, ions, before, reach);

            fillMagneticGhosts(model.state.electromag.B, level, time);
            fillElectricGhosts(model.state.electromag.E, level, time);
        }


        /**
         * @brief The MHD level coarserLevelNumber is to redo its step with, on the faces and
         * edges under the hybrid level, the fluxes and the E the hybrid level summed over its
         * substeps; the last point of the time integration of the fluxes is syncTime. As between
         * two MHD levels (MHDMessenger::reflux), the patch ghosts of the coarse fluxes and E are
         * then refilled.
         */
        void reflux(int const coarserLevelNumber, int const fineLevelNumber,
                    double const syncTime) override
        {
            PHARE_LOG_SCOPE(3, "MHDHybridMessengerStrategy::reflux");

            assertFirstLevel_(fineLevelNumber);
            auto& model = hybridModel_or_throw_();
            auto& level = *hierarchy_->getPatchLevel(fineLevelNumber);

            accumulateFluxes_(model, level, syncTime);
            if (boundaryFlux_ != BoundaryFlux::moments and !fluxInjection_)
                addCrossingFluxes_(level);
            copyFaradaySumToMHD_(level);

            refluxSchedule_->coarsenData();
            mhdMessenger_->refillRefluxedPatchGhosts(coarserLevelNumber, syncTime);
        }


        /**
         * @brief After a finer hybrid level synchronized onto the first hybrid level and that
         * level redid its Faraday step (SolverPPC::reflux), the ghosts of what changed are
         * refilled, as HybridHybridMessengerStrategy::postSynchronize does for its levels: E, and
         * the patch ghosts of the ion charge density.
         */
        void postSynchronize(IPhysicalModel& model, level_t& level, double const time) override
        {
            assertFirstLevel_(level.getLevelNumber());
            auto& hybridModel = static_cast<HybridModel&>(model);
            fillElectricGhosts(hybridModel.state.electromag.E, level, time);
            chargeDensityPatchGhostsRefiners_.fill(level.getLevelNumber(), time);
        }


        /**
         * @brief The ion moments of the populations, the electron density, J and the electron
         * pressure that the fluxes and the synchronization use, deposited at `time` on `level`
         * (depositFluidMoments_), at each face of each patch: fn(direction, face, point), with
         * `direction` an integral constant, `face` the AMR index of the face, and point a
         * core::HybridFluidPoint. Used by the fluxes handed back, and by tests.
         */
        template<typename Fn>
        void forEachFacePoint(HybridModel& model, level_t& level, double const time, Fn&& fn)
        {
            depositFluidMoments_(model, level, time);
            forEachFacePoint_(model, level,
                              [&](auto const& /*patch*/, auto const direction, auto const& face,
                                  auto const& /*mhdLocal*/,
                                  auto const& point) { fn(direction, face, point); });
        }

        //! for tests, see FluxInjection; an empty function restores the fluxes of the moments
        void setFluxInjection(FluxInjection injection) { fluxInjection_ = std::move(injection); }

        //! the particles crossing the border of the level, unless the fluxes are the moments'
        Crossings* boundaryCrossings(patch_t const& patch) override
        {
            if (boundaryFlux_ == BoundaryFlux::moments)
                return nullptr;
            auto& crossings    = crossings_[patch.getGlobalId()];
            crossings.velocity = crossingVelocity_;
            return &crossings;
        }

        BoundaryFlux boundaryFlux() const { return boundaryFlux_; }

        //! for tests: fn(crossing) for each core::BoundaryCrossing the patches of this rank
        //! counted since the start of the MHD step (the last one after its synchronization)
        template<typename Fn>
        void forEachBoundaryCrossing(Fn&& fn) const
        {
            for (auto const& [_, crossings] : crossings_)
                for (auto const& crossing : crossings.crossings)
                    fn(crossing);
        }

        //! for tests: the mass of the crossings no border face took (core::BoundaryCrossings)
        double unattributedCrossingMass() const
        {
            double mass = 0;
            for (auto const& [_, crossings] : crossings_)
                mass += crossings.unattributed;
            return mass;
        }

        /**
         * @brief For tests: fn(direction, face, mass, momentum, energy) at each domain face of
         * each patch of `level`, the fluxes handed back at the last reflux (the time averages
         * over the MHD step the MHD level redid its step with), `face` its AMR index.
         */
        template<typename Fn>
        void forEachHandedFlux(level_t& level, Fn&& fn)
        {
            for (auto& patch : mhdRM_->enumerate(level, *fluxSum_))
            {
                auto const layout = layoutFromPatch<MHDLayout>(*patch);
                core::for_N<dimension>([&](auto const direction) {
                    constexpr std::size_t d = direction;
                    auto f                  = fluxOf_<d>(*fluxSum_);
                    layout.domain_amr_lcl_idx(f.rho, [&](auto const& amr, auto const& local) {
                        std::array<double, 3> momentum;
                        for (std::size_t c = 0; c < 3; ++c)
                            momentum[c] = f.rhoV(components_[c])(local);
                        fn(d, amr, f.rho(local), momentum, f.Etot(local));
                    });
                });
            }
        }

        //! for tests: called in synchronize just before the moments of the hybrid level are
        //! deposited again, with the hybrid model and level
        void setBeforeMomentRefresh(std::function<void(HybridModel&, level_t&)> fn)
        {
            beforeMomentRefresh_ = std::move(fn);
        }

        //! the adiabatic index the fluxes and the synchronization use, the MHD model's
        double gamma() const { return gamma_; }

        //! the names of the fluid moments deposited on the hybrid level, for tests
        struct DepositNames
        {
            std::string rho, massFlux, ne, chargeFlux, momentumX, momentumY;
        };
        DepositNames depositNames() const
        {
            return {depRho_.name(),        depMassFlux_.name(),  depNe_.name(),
                    depChargeFlux_.name(), depMomentumX_.name(), depMomentumY_.name()};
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

            // a restarted run goes on with the base of the run it continues
            if (anyUnseeded and !restartState_.restored())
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

            inLevelBoxes_.clear();
            crossings_.clear();
            auto const sameLevel = makeSameLevelNeighbors(*hierarchy, levelNumber);
            for (auto const& patch : *level)
                inLevelBoxes_.emplace(patch->getGlobalId(),
                                      makeNonLevelGhostBoxFor<GridLayoutT>(*patch, sameLevel));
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
            for (auto& refiner : depositBorderSums_)
                refiner.registerLevel(hierarchy, level);
            for (auto& refiner : depositVecBorderSums_)
                refiner.registerLevel(hierarchy, level);
            chargeDensityPatchGhostsRefiners_.registerLevel(hierarchy, level);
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
                    // the MHD levels solve Hall MHD, see MHDHybridConfig
                    constexpr bool hall = true;
                    MHDLevelOhm{hybLayout, mhdLayout, spawn_->chargePerMass(), hall,
                                hybridOhm_}(rho, rhoV, B, Bh, mirrorJ_, mirrorNe_, mirrorVe_,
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


        // the moments of the level from its domain particles and its old level ghost particles,
        // as the level initialization deposits them (HybridLevelInitializer)
        void depositMoments_(HybridModel& model, level_t& level, double const time)
        {
            auto& ions = model.state.ions;
            for (auto& patch : hybRM_->enumerate(level, ions))
            {
                auto const layout = layoutFromPatch<GridLayoutT>(*patch);
                core::resetMoments(ions);
                core::depositParticles(ions, layout, interpolate_, core::DomainDeposit{});
            }
            depositLevelGhostParticlesOld(ions, level);
            fillFluxBorders(ions, level, time);
            fillDensityBorders(ions, level, time);
            for (auto& patch : hybRM_->enumerate(level, ions))
            {
                ions.computeChargeDensity();
                ions.computeBulkVelocity();
                ions.computeChargeFlux();
            }
        }

        // the nodes of a moment the synchronization of a finer hybrid level writes: none, the
        // nodes of the patch (the coarsening, HybridHybridMessengerStrategy::synchronize), or
        // those and the patch ghost nodes (postSynchronize refills the charge density's)
        enum class FinerWrites { none, patchNodes, allNodes };

        // fn(field, FinerWrites) for each moment the deposit computes, populations first
        template<typename Fn>
        static void forEachMoment_(IonsT& ions, Fn&& fn)
        {
            for (auto& pop : ions)
            {
                fn(pop.particleDensity(), FinerWrites::none);
                fn(pop.chargeDensity(), FinerWrites::none);
                for (std::size_t c = 0; c < pop.flux().size(); ++c)
                    fn(pop.flux()[c], FinerWrites::none);
            }
            fn(ions.massDensity(), FinerWrites::none);
            for (std::size_t c = 0; c < ions.velocity().size(); ++c)
                fn(ions.velocity()[c], FinerWrites::none);
            fn(ions.chargeDensity(), FinerWrites::allNodes);
            for (std::size_t c = 0; c < ions.chargeFlux().size(); ++c)
                fn(ions.chargeFlux()[c], FinerWrites::patchNodes);
        }

        // per patch, the values of each moment of forEachMoment_
        auto saveMoments_(level_t& level, IonsT& ions)
        {
            std::vector<std::vector<std::vector<double>>> saved;
            for (auto& patch : hybRM_->enumerate(level, ions))
            {
                auto& onPatch = saved.emplace_back();
                forEachMoment_(ions, [&](auto const& field, FinerWrites) {
                    onPatch.emplace_back(field.data(), field.data() + field.size());
                });
            }
            return saved;
        }

        // per patch, the nodes the old level ghost particles deposit onto, through the border
        // sums too; the moments are left holding that deposit only
        auto levelGhostReach_(level_t& level, IonsT& ions, double const time)
        {
            for (auto& patch : hybRM_->enumerate(level, ions))
                core::resetMoments(ions);
            depositLevelGhostParticlesOld(ions, level);
            fillDensityBorders(ions, level, time);

            std::vector<std::vector<bool>> reach;
            for (auto& patch : hybRM_->enumerate(level, ions))
            {
                auto& onPatch = reach.emplace_back(ions.chargeDensity().size(), false);
                for (auto const& pop : ions)
                {
                    auto const& n = pop.particleDensity();
                    if (n.size() != onPatch.size())
                        throw std::runtime_error("moments of different sizes");
                    for (std::size_t i = 0; i < n.size(); ++i)
                        onPatch[i] = onPatch[i] or n.data()[i] != 0.;
                }
            }
            return reach;
        }

        static void addReach_(auto& reach, auto const& more)
        {
            for (std::size_t p = 0; p < reach.size(); ++p)
                for (std::size_t i = 0; i < reach[p].size(); ++i)
                    reach[p][i] = reach[p][i] or more[p][i];
        }

        // the node boxes, in the index space of `level`, of the next finer level's boxes and
        // their periodic images; none without a finer level
        std::vector<core::Box<int, dimension>> finerNodeBoxes_(level_t const& level) const
        {
            auto const& hierarchy  = levelHierarchy_(level);
            auto const finerNumber = level.getLevelNumber() + 1;
            std::vector<core::Box<int, dimension>> boxes;
            if (finerNumber >= hierarchy.getNumberOfLevels())
                return boxes;

            auto const& finer = *hierarchy.getPatchLevel(finerNumber);
            auto const ratio  = finer.getRatioToCoarserLevel();
            auto const floorDiv
                = [](int const a, int const r) { return a >= 0 ? a / r : -((-a + r - 1) / r); };
            for (auto const& [box, id] : periodicImagesOfLevelBoxes<dimension>(hierarchy, finer))
            {
                auto& nodes = boxes.emplace_back(box);
                for (std::size_t d = 0; d < dimension; ++d)
                {
                    nodes.lower[d] = floorDiv(box.lower[d], ratio(d));
                    nodes.upper[d] = floorDiv(box.upper[d], ratio(d)) + 1;
                }
            }
            return boxes;
        }

        /*
         * Of the moments deposited again, keeps those of the nodes the level ghost particles
         * reach, except where the synchronization of the finer hybrid level wrote them: these
         * keep, as between two hybrid levels, the moments coarsened from the finer level. Every
         * other value is put back as it was.
         */
        void keepRefreshedMomentsOnly_(level_t& level, IonsT& ions, auto const& before,
                                       auto const& reach)
        {
            auto const finerBoxes = finerNodeBoxes_(level);
            std::size_t p         = 0;
            for (auto& patch : hybRM_->enumerate(level, ions))
            {
                auto const layout = layoutFromPatch<GridLayoutT>(*patch);
                auto const& rho   = ions.chargeDensity();

                // per node: under the finer level as a ghost node (1) or a patch node (2)
                std::vector<std::uint8_t> under(rho.size(), 0);
                auto const patchNodes = layout.AMRBoxFor(rho);
                layout.ghost_amr_lcl_idx(rho, [&](auto const& amr, auto const& lcl) {
                    if (core::isIn(amr, finerBoxes))
                        under[&rho(lcl) - rho.data()] = core::isIn(amr, patchNodes) ? 2 : 1;
                });

                auto const& reached = reach[p];
                auto const& saved   = before[p];
                ++p;
                std::size_t k = 0;
                forEachMoment_(ions, [&](auto& field, FinerWrites const writes) {
                    auto const& old = saved[k++];
                    for (std::size_t i = 0; i < field.size(); ++i)
                    {
                        bool const finerWrote
                            = (writes == FinerWrites::allNodes and under[i] > 0)
                              or (writes == FinerWrites::patchNodes and under[i] == 2);
                        if (!reached[i] or finerWrote)
                            field.data()[i] = old[i];
                    }
                });
            }
        }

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



        // ------------------------------------------------------------------------------------
        //  back to the MHD level: fluxes, E, state of the covered cells
        // ------------------------------------------------------------------------------------

        HybridModel& hybridModel_or_throw_() const
        {
            if (!hybridModel_)
                throw std::runtime_error("MHD-hybrid messenger: no hybrid model seen yet");
            return *hybridModel_;
        }

        // the level was made or regridded at `time`: its old level ghost particles are those of
        // that time and it has not stepped yet
        void levelAt_(HybridModel& model, double const time)
        {
            hybridModel_          = &model;
            beforePushCoarseTime_ = time;
            afterPushCoarseTime_  = time;
            levelGhostsSwapped_   = true;
            startOfCoarseStep_    = true;
            clearCrossings_();
        }


        // the MHD solver's flux sums and E sum, which the reflux between two MHD levels
        // coarsens, are allocated on this level too and receive the fluxes and the E sum of the
        // hybrid level (MHDMessenger::makeRefluxSchedule). The deposited moments are summed over
        // the patch borders as the population moments are.
        void registerReturnComms_(MHDMessengerInfo const& mhdInfo,
                                  HybridMessengerInfo const& hybridInfo)
        {
            if (mhdInfo.fluxSum.rho_fx.empty() or mhdInfo.fluxSumElectric.empty())
                throw std::runtime_error("MHD-hybrid messenger: the MHD solver gave no flux sums");
            if (hybridInfo.refluxElectric.empty() or hybridInfo.fluxSumElectric.empty())
                throw std::runtime_error("MHD-hybrid messenger: the hybrid solver gave no E sum");

            fluxSum_.emplace(fluxViews_(mhdInfo.fluxSum));
            fluxSumE_.emplace(mhdInfo.fluxSumElectric, core::MHDQuantity::Vector::E);
            faradayE_.emplace(hybridInfo.refluxElectric, core::HybridQuantity::Vector::E);
            faradaySum_.emplace(hybridInfo.fluxSumElectric, core::HybridQuantity::Vector::E);

            depositBorderSums_.clear();
            depositVecBorderSums_.clear();
            for (auto const* field : {&depRho_, &depNe_})
                depositBorderSums_.emplace_back(hybRM_).addStaticRefiner(
                    field->name(), nullptr, field->name(),
                    std::make_shared<FieldGhostInterpOverlapFillPattern<GridLayoutT>>());
            for (auto const* vecfield :
                 {&depMassFlux_, &depChargeFlux_, &depMomentumX_, &depMomentumY_})
                depositVecBorderSums_.emplace_back(hybRM_).addStaticRefiner(
                    vecfield->name(), nullptr, vecfield->name(),
                    std::make_shared<
                        TensorFieldGhostInterpOverlapFillPattern<GridLayoutT, /*rank_=*/1>>());

            // as HybridHybridMessengerStrategy, after a finer hybrid level synchronized
            chargeDensityPatchGhostsRefiners_.addStaticRefiner(hybridInfo.modelIonDensity, nullptr,
                                                               hybridInfo.modelIonDensity,
                                                               nonOverwriteMHDFieldFillPattern_);

            // the cell averages of the moments, coarsened as cell averages
            for (auto const* field : {&cellRho_, &cellNe_})
            {
                auto const id = *mhdRM_->getID(field->name());
                syncAlgo_.registerCoarsen(id, id, cellCoarsenOp_);
            }
            for (auto const* vecfield : {&cellMassFlux_, &cellMomentumX_, &cellMomentumY_})
            {
                auto const id = *mhdRM_->getID(vecfield->name());
                syncAlgo_.registerCoarsen(id, id, cellVecCoarsenOp_);
            }
        }


        static MHDFluxes fluxViews_(core::AllFluxesNames const& n)
        {
            using S = core::MHDQuantity::Scalar;
            using V = core::MHDQuantity::Vector;
            return MHDFluxes{{n.rho_fx, S::ScalarFlux_x}, {n.rhoV_fx, V::VecFlux_x},
                             {n.B_fx, V::VecFlux_x},      {n.Etot_fx, S::ScalarFlux_x},
                             {n.rho_fy, S::ScalarFlux_y}, {n.rhoV_fy, V::VecFlux_y},
                             {n.B_fy, V::VecFlux_y},      {n.Etot_fy, S::ScalarFlux_y},
                             {n.rho_fz, S::ScalarFlux_z}, {n.rhoV_fz, V::VecFlux_z},
                             {n.B_fz, V::VecFlux_z},      {n.Etot_fz, S::ScalarFlux_z}};
        }

        static MHDFluxes fluxViews_(std::string const& prefix)
        {
            core::AllFluxesNames n;
            for (auto [name, flux] : {std::pair{&n.rho_fx, "rho_fx"},
                                      {&n.rhoV_fx, "rhoV_fx"},
                                      {&n.B_fx, "B_fx"},
                                      {&n.Etot_fx, "Etot_fx"},
                                      {&n.rho_fy, "rho_fy"},
                                      {&n.rhoV_fy, "rhoV_fy"},
                                      {&n.B_fy, "B_fy"},
                                      {&n.Etot_fy, "Etot_fy"},
                                      {&n.rho_fz, "rho_fz"},
                                      {&n.rhoV_fz, "rhoV_fz"},
                                      {&n.B_fz, "B_fz"},
                                      {&n.Etot_fz, "Etot_fz"}})
                *name = prefix + "_" + flux;
            return fluxViews_(n);
        }


        // the mass, momentum and energy fluxes of direction d
        template<std::size_t d>
        static auto fluxOf_(MHDFluxes& fluxes)
        {
            struct
            {
                MHDField& rho;
                MHDVecField& rhoV;
                MHDField& Etot;
            } of{d == 0   ? fluxes.rho_fx
                 : d == 1 ? fluxes.rho_fy
                          : fluxes.rho_fz,
                 d == 0   ? fluxes.rhoV_fx
                 : d == 1 ? fluxes.rhoV_fy
                          : fluxes.rhoV_fz,
                 d == 0   ? fluxes.Etot_fx
                 : d == 1 ? fluxes.Etot_fy
                          : fluxes.Etot_fz};
            return of;
        }

        template<std::size_t d>
        static constexpr auto faceQuantity_()
        {
            using S = core::MHDQuantity::Scalar;
            return d == 0 ? S::ScalarFlux_x : d == 1 ? S::ScalarFlux_y : S::ScalarFlux_z;
        }

        // the hybrid field of quantity Q, linearly interpolated at the face of normal d whose
        // index, local to the hybrid layout, is i
        template<auto Q, std::size_t d>
        static double toFace_(auto const& field, core::MeshIndex<dimension> const& i)
        {
            return core::project<GridLayoutT::centering(Q),
                                 MHDLayout::centering(faceQuantity_<d>())>(field, i);
        }

        template<auto Qx, auto Qy, auto Qz, std::size_t d>
        static std::array<double, 3> toFace3_(auto const& vecfield,
                                              core::MeshIndex<dimension> const& i)
        {
            return {toFace_<Qx, d>(vecfield(core::Component::X), i),
                    toFace_<Qy, d>(vecfield(core::Component::Y), i),
                    toFace_<Qz, d>(vecfield(core::Component::Z), i)};
        }

        // the mean of the hybrid field of quantity Q (a moment, on the nodes) over the corners
        // of the cell whose index, local to the hybrid layout, is i
        template<auto Q>
        static double toCell_(auto const& field, core::MeshIndex<dimension> const& i)
        {
            return core::project<GridLayoutT::centering(Q),
                                 MHDLayout::centering(core::MHDQuantity::Scalar::rho)>(field, i);
        }


        // the six components of the momentum flux deposit, as core::MomentumTensorInterpolator
        // reads them: xx, xy, xz in depMomentumX_, yy, yz, zz in depMomentumY_
        struct MomentumRows
        {
            VecFieldT& x;
            VecFieldT& y;

            auto operator()()
            {
                return std::forward_as_tuple(x(core::Component::X), x(core::Component::Y),
                                             x(core::Component::Z), y(core::Component::X),
                                             y(core::Component::Y), y(core::Component::Z));
            }
        };

        // the weights of the old and new level ghost particles at `time`, as the moments of the
        // level ghost nodes (fillIonPopMomentGhosts): once lastStep made the new ones old, or
        // before the first step, the old ones are those of the time of the level
        std::array<double, 2> levelGhostWeights_(double const time) const
        {
            if (levelGhostsSwapped_)
                return {1., 0.};
            auto const alpha = timeInterpCoef_(time);
            return {1. - alpha, alpha};
        }

        static auto ownedBy_(auto& particles, auto const& ownership)
        {
            return particles | std::views::filter([&ownership](auto const& particle) {
                       return ownership.owns(particle.iCell);
                   });
        }

        /**
         * @brief Deposits, from the particles of `level` at `time`, the sums over the
         * populations of m_s n_s, m_s F_s, q_s n_s, q_s F_s and m_s sum_p w v v (see
         * core::HybridFluidPoint): the domain particles of each patch, the level ghost particles
         * it owns weighted in time, then the sums over the patch borders, as the population
         * moments of the hybrid solver are. J, for the electron velocity, is the curl of B.
         */
        void depositFluidMoments_(HybridModel& model, level_t& level, double const time)
        {
            auto& ions                        = model.state.ions;
            auto& B                           = model.state.electromag.B;
            auto const [oldWeight, newWeight] = levelGhostWeights_(time);

            for (auto& patch :
                 hybRM_->enumerate(level, ions, B, depRho_, depNe_, depMassFlux_, depChargeFlux_,
                                   depMomentumX_, depMomentumY_, depJ_))
            {
                depRho_.zero();
                depNe_.zero();
                for (auto* vecfield :
                     {&depMassFlux_, &depChargeFlux_, &depMomentumX_, &depMomentumY_})
                    vecfield->zero();

                auto const layout = layoutFromPatch<GridLayoutT>(*patch);
                auto const& owned = levelGhostOwnership_.at(patch->getGlobalId());
                MomentumRows momentum{depMomentumX_, depMomentumY_};
                for (auto& pop : ions)
                {
                    auto const deposit = [&](auto&& particles, double const weight) {
                        if (weight == 0.)
                            return;
                        interpolate_(particles, depRho_, depMassFlux_, layout, pop.mass() * weight);
                        interpolate_(particles, depNe_, depChargeFlux_, layout,
                                     pop.charge() * weight);
                        momentumInterpolate_(particles, momentum, layout, pop.mass() * weight);
                    };
                    deposit(pop.domainParticles(), 1.);
                    deposit(ownedBy_(pop.levelGhostParticlesOld(), owned), oldWeight);
                    deposit(ownedBy_(pop.levelGhostParticlesNew(), owned), newWeight);
                }
                core::Ampere<GridLayoutT>{layout}(B, depJ_);
            }

            for (auto& sum : depositBorderSums_)
                sum.fill(level.getLevelNumber(), time);
            for (auto& sum : depositVecBorderSums_)
                sum.fill(level.getLevelNumber(), time);
        }


        /**
         * @brief fn(patch, direction, face, mhdLocal, point) at each face of each patch of `level`,
         * from the deposited moments (depositFluidMoments_) and B: `direction` an integral
         * constant, `face` the AMR index of the face, mhdLocal its index local to the MHD layout,
         * point the core::HybridFluidPoint there, every quantity linearly interpolated from its
         * own staggering. The flux views of pointFlux_ are set on the patch.
         */
        template<typename Fn>
        void forEachFacePoint_(HybridModel& model, level_t& level, Fn&& fn)
        {
            using HQ = core::HybridQuantity::Scalar;
            auto& B  = model.state.electromag.B;

            for (auto& patch :
                 hybRM_->enumerate(level, B, depRho_, depNe_, depMassFlux_, depChargeFlux_,
                                   depMomentumX_, depMomentumY_, depJ_))
            {
                auto const onPatch   = mhdRM_->setOnPatch(*patch, pointFlux_);
                auto const mhdLayout = layoutFromPatch<MHDLayout>(*patch);
                auto const hybLayout = layoutFromPatch<GridLayoutT>(*patch);

                core::for_N<dimension>([&](auto const direction) {
                    constexpr std::size_t d = direction;
                    auto const& faces       = fluxOf_<d>(pointFlux_).rho;
                    mhdLayout.domain_amr_lcl_idx(faces, [&](auto const& amr, auto const& local) {
                        auto const i = hybLayout.AMRToLocal(amr).template as<std::size_t>();
                        core::HybridFluidPoint p;
                        p.rho          = toFace_<HQ::rho, d>(depRho_, i);
                        p.ne           = toFace_<HQ::rho, d>(depNe_, i);
                        p.massFlux     = toFace3_<HQ::Vx, HQ::Vy, HQ::Vz, d>(depMassFlux_, i);
                        p.chargeFlux   = toFace3_<HQ::Vx, HQ::Vy, HQ::Vz, d>(depChargeFlux_, i);
                        auto const Mx  = toFace3_<HQ::Vx, HQ::Vy, HQ::Vz, d>(depMomentumX_, i);
                        auto const My  = toFace3_<HQ::Vx, HQ::Vy, HQ::Vz, d>(depMomentumY_, i);
                        p.momentumFlux = {Mx[0], Mx[1], Mx[2], My[0], My[1], My[2]};
                        p.B            = toFace3_<HQ::Bx, HQ::By, HQ::Bz, d>(B, i);
                        p.J            = toFace3_<HQ::Jx, HQ::Jy, HQ::Jz, d>(depJ_, i);
                        p.Pe           = electrons_.pressureAt(p.ne);
                        fn(*patch, direction, amr, local, p);
                    });
                });
            }
        }


        // pointFlux_ := the mass, momentum and energy fluxes of the hybrid level at `time`,
        // without the Poynting flux, at every face
        void evaluatePointFluxes_(HybridModel& model, level_t& level, double const time)
        {
            for ([[maybe_unused]] auto& patch : mhdRM_->enumerate(level, pointFlux_))
                pointFlux_.zero();

            if (fluxInjection_)
            {
                for (auto& patch : mhdRM_->enumerate(level, pointFlux_))
                {
                    auto const layout = layoutFromPatch<MHDLayout>(*patch);
                    core::for_N<dimension>([&](auto const direction) {
                        constexpr std::size_t d = direction;
                        auto f                  = fluxOf_<d>(pointFlux_);
                        layout.domain_amr_lcl_idx(f.rho, [&](auto const& amr, auto const& local) {
                            auto const v = fluxInjection_(d, amr, time);
                            f.rho(local) = v[0];
                            for (std::size_t c = 0; c < 3; ++c)
                                f.rhoV(components_[c])(local) = v[1 + c];
                            f.Etot(local) = v[4];
                        });
                    });
                }
                return;
            }

            depositFluidMoments_(model, level, time);
            forEachFacePoint_(model, level,
                              [&](auto const& patch, auto const direction, auto const& amr,
                                  auto const& local, auto const& point) {
                                  constexpr std::size_t d = direction;
                                  auto terms = core::fluidFluxFromMoments<d>(point, gamma_);
                                  if (boundaryFlux_ != BoundaryFlux::moments
                                      and onLevelBorder_<d>(patch.getGlobalId(), amr))
                                      dropCrossingTerms_(terms);
                                  auto const momentum = terms.momentum();
                                  auto f              = fluxOf_<d>(pointFlux_);
                                  f.rho(local)        = terms.mass;
                                  for (std::size_t c = 0; c < 3; ++c)
                                      f.rhoV(components_[c])(local) = momentum[c];
                                  f.Etot(local) = terms.energy();
                              });
        }


        void clearCrossings_()
        {
            for (auto& [_, crossings] : crossings_)
                crossings.clear();
        }


        // the face of normal d and AMR index `face`, of the domain of the patch `id`, is on the
        // border of the level: one of its two cells is in the level, the other is not
        template<std::size_t d>
        bool onLevelBorder_(SAMRAI::hier::GlobalId const& id, auto const& face) const
        {
            auto const& inLevel = inLevelBoxes_.at(id);
            core::Point<int, dimension> above, below;
            for (std::size_t i = 0; i < dimension; ++i)
                above[i] = below[i] = face[i];
            below[d] -= 1;
            return core::isIn(above, inLevel) != core::isIn(below, inLevel);
        }


        // the terms of the fluxes the crossings give (addCrossingFluxes_) set to zero
        void dropCrossingTerms_(core::FluidFluxTerms& terms) const
        {
            terms.mass = 0;
            if (boundaryFlux_ != BoundaryFlux::crossings)
                return;
            terms.momentumBulk        = {};
            terms.momentumIonPressure = {};
            terms.energyKinetic       = 0;
            terms.energyIonEnthalpy   = 0;
        }


        /**
         * @brief Adds to the flux sums, on the border faces of the level, the fluxes of the
         * particles that crossed them during the MHD step: a crossing of m w (w the weight, the
         * density per particle) through a face of normal d moves m w dV, dV the cell volume,
         * through dV / dl_d of face area over the duration dt of the step: m w dl_d / dt for the
         * mass, times v for the momentum, times v^2 / 2 for the energy (crossings only). The
         * kinetic energy of the ions crossing is their bulk kinetic energy, enthalpy and heat
         * flux at once: (m/2) |v|^2 v_d = rho u^2/2 u_d + (P.u)_d + tr(P)/2 u_d + q_d with
         * v = u + c, and tr(P)/2 = Pi/(gamma - 1) at gamma = 5/3, the MHD ion internal energy.
         */
        void addCrossingFluxes_(level_t& level)
        {
            double const dt = afterPushCoarseTime_ - beforePushCoarseTime_;
            auto& sum       = *fluxSum_;
            for (auto& patch : mhdRM_->enumerate(level, sum))
            {
                auto const it = crossings_.find(patch->getGlobalId());
                if (it == crossings_.end())
                    continue;
                auto const layout = layoutFromPatch<MHDLayout>(*patch);
                auto const dl     = layout.meshSize();
                for (auto const& crossing : it->second.crossings)
                    core::for_N<dimension>([&](auto const direction) {
                        constexpr std::size_t d = direction;
                        if (crossing.direction != d)
                            return;
                        auto f           = fluxOf_<d>(sum);
                        auto const local = layout.AMRToLocal(crossing.face);
                        double const m   = crossing.mass * dl[d] / dt;
                        f.rho(local) += m;
                        if (boundaryFlux_ != BoundaryFlux::crossings)
                            return;
                        auto const& v = crossing.v;
                        for (std::size_t c = 0; c < 3; ++c)
                            f.rhoV(components_[c])(local) += m * v[c];
                        f.Etot(local) += 0.5 * m * (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
                    });
            }
        }


        /**
         * @brief Adds to the flux sums the fluxes of the hybrid level at `time`, a substep end,
         * so that at the end of the MHD step they hold the time average of the fluxes over the
         * MHD step: the trapezoid rule over each substep, weighted by its duration over the MHD
         * step's, for the mass, momentum and energy fluxes, and for the Poynting flux the E the
         * substep's Faraday law applied (the hybrid solver's E average) times the mean of B at
         * the substep start and end. The first call of an MHD step, at its start, zeroes the
         * sums.
         */
        void accumulateFluxes_(HybridModel& model, level_t& level, double const time)
        {
            evaluatePointFluxes_(model, level, time);

            if (startOfCoarseStep_)
            {
                for ([[maybe_unused]] auto& patch :
                     mhdRM_->enumerate(level, *fluxSum_, pointFlux_, prevFlux_))
                {
                    fluxSum_->zero();
                    core::operate<core::SetEqual>(prevFlux_, pointFlux_);
                }
                startOfCoarseStep_ = false;
                prevPointTime_     = time;
                return;
            }

            auto const weight
                = (time - prevPointTime_) / (afterPushCoarseTime_ - beforePushCoarseTime_);
            for ([[maybe_unused]] auto& patch :
                 mhdRM_->enumerate(level, *fluxSum_, pointFlux_, prevFlux_))
            {
                core::operate<core::PlusEqualsProduct>(*fluxSum_, prevFlux_, 0.5 * weight);
                core::operate<core::PlusEqualsProduct>(*fluxSum_, pointFlux_, 0.5 * weight);
                core::operate<core::SetEqual>(prevFlux_, pointFlux_);
            }
            if (!fluxInjection_)
                addPoyntingFlux_(model, level, weight);
            prevPointTime_ = time;
        }


        // the energy flux sums += weight (E x (B_start + B_end) / 2), E the E the hybrid Faraday
        // law of the substep applied
        void addPoyntingFlux_(HybridModel& model, level_t& level, double const weight)
        {
            using HQ  = core::HybridQuantity::Scalar;
            auto& B   = model.state.electromag.B;
            auto& E   = *faradayE_;
            auto& sum = *fluxSum_;
            for (auto& patch : hybRM_->enumerate(level, E, B, substepStartB_))
            {
                auto const onPatch   = mhdRM_->setOnPatch(*patch, sum);
                auto const mhdLayout = layoutFromPatch<MHDLayout>(*patch);
                auto const hybLayout = layoutFromPatch<GridLayoutT>(*patch);
                core::for_N<dimension>([&](auto const direction) {
                    constexpr std::size_t d = direction;
                    auto& Etot              = fluxOf_<d>(sum).Etot;
                    mhdLayout.domain_amr_lcl_idx(Etot, [&](auto const& amr, auto const& local) {
                        auto const i  = hybLayout.AMRToLocal(amr).template as<std::size_t>();
                        auto const e  = toFace3_<HQ::Ex, HQ::Ey, HQ::Ez, d>(E, i);
                        auto const b0 = toFace3_<HQ::Bx, HQ::By, HQ::Bz, d>(substepStartB_, i);
                        auto const b1 = toFace3_<HQ::Bx, HQ::By, HQ::Bz, d>(B, i);
                        std::array<double, 3> const b{0.5 * (b0[0] + b1[0]), 0.5 * (b0[1] + b1[1]),
                                                      0.5 * (b0[2] + b1[2])};
                        Etot(local) += weight * core::poyntingFlux<d>(e, b);
                    });
                });
            }
        }


        // the E sum of the hybrid solver, copied into the MHD solver's E sum allocated on this
        // level, which the reflux coarsens (same staggering)
        void copyFaradaySumToMHD_(level_t& level)
        {
            using HQ = core::HybridQuantity::Scalar;
            using MQ = core::MHDQuantity::Scalar;
            static_assert(GridLayoutT::centering(HQ::Ex) == MHDLayout::centering(MQ::Ex)
                          and GridLayoutT::centering(HQ::Ey) == MHDLayout::centering(MQ::Ey)
                          and GridLayoutT::centering(HQ::Ez) == MHDLayout::centering(MQ::Ez));

            for (auto& patch : hybRM_->enumerate(level, *faradaySum_))
            {
                auto const onPatch   = mhdRM_->setOnPatch(*patch, *fluxSumE_);
                auto const hybLayout = layoutFromPatch<GridLayoutT>(*patch);
                auto const mhdLayout = layoutFromPatch<MHDLayout>(*patch);
                for (auto const component : components_)
                {
                    auto const& src = (*faradaySum_)(component);
                    auto& dst       = (*fluxSumE_)(component);
                    hybLayout.ghost_amr_lcl_idx(src, [&](auto const& amr, auto const& local) {
                        dst(mhdLayout.AMRToLocal(amr)) = src(local);
                    });
                }
            }
        }


        void allocateCellMoments_(SAMRAI::hier::Patch& patch, double const time) const
        {
            for (auto* field : {&cellRho_, &cellNe_})
                mhdRM_->allocate(*field, patch, time);
            for (auto* vecfield : {&cellMassFlux_, &cellMomentumX_, &cellMomentumY_})
                mhdRM_->allocate(*vecfield, patch, time);
        }


        /**
         * @brief The cells of mhdLevel under `level` take the state of the hybrid level at
         * `time`. The deposited moments (depositFluidMoments_) are averaged over each cell of
         * the hybrid level (the mean of its corner nodes) then over the hybrid cells of each MHD
         * cell, which gives, in the covered MHD cells, rho, rhoV = sum_s m_s F_s, the momentum
         * flux tensor M and the electron density ne. Then, as the MHD model defines Etot from
         * primitive quantities (core::eosPToEtot, B the mean of the face values of the MHD
         * level, B under the hybrid level being the coarsened hybrid B after the reflux),
         * Etot = rhoV^2 / (2 rho) + (Pi + Pe(ne)) / (gamma - 1) + B^2 / 2, with
         * Pi = tr(M - rhoV rhoV / rho) / 3 the ion pressure.
         */
        void coarsenStateOntoMHD_(HybridModel& model, level_t& level, level_t& mhdLevel,
                                  double const time)
        {
            using HQ = core::HybridQuantity::Scalar;
            using MQ = core::MHDQuantity::Scalar;

            depositFluidMoments_(model, level, time);

            for (auto& patch : hybRM_->enumerate(level, depRho_, depNe_, depMassFlux_,
                                                 depMomentumX_, depMomentumY_))
            {
                auto const onPatch   = mhdRM_->setOnPatch(*patch, cellRho_, cellNe_, cellMassFlux_,
                                                          cellMomentumX_, cellMomentumY_);
                auto const mhdLayout = layoutFromPatch<MHDLayout>(*patch);
                auto const hybLayout = layoutFromPatch<GridLayoutT>(*patch);
                mhdLayout.domain_amr_lcl_idx(cellRho_, [&](auto const& amr, auto const& local) {
                    auto const i    = hybLayout.AMRToLocal(amr).template as<std::size_t>();
                    cellRho_(local) = toCell_<HQ::rho>(depRho_, i);
                    cellNe_(local)  = toCell_<HQ::rho>(depNe_, i);
                    for (auto const c : components_)
                    {
                        cellMassFlux_(c)(local)  = toCell_<HQ::Vx>(depMassFlux_(c), i);
                        cellMomentumX_(c)(local) = toCell_<HQ::Vx>(depMomentumX_(c), i);
                        cellMomentumY_(c)(local) = toCell_<HQ::Vx>(depMomentumY_(c), i);
                    }
                });
            }

            // the cells the coarsening writes are those the hybrid level covers
            for (auto& patch : mhdLevel)
                allocateCellMoments_(*patch, time);
            auto const nan = std::numeric_limits<double>::quiet_NaN();
            for ([[maybe_unused]] auto& patch : mhdRM_->enumerate(
                     mhdLevel, cellRho_, cellNe_, cellMassFlux_, cellMomentumX_, cellMomentumY_))
            {
                for (auto* field : {&cellRho_, &cellNe_})
                    std::fill(field->data(), field->data() + field->size(), nan);
                for (auto* vecfield : {&cellMassFlux_, &cellMomentumX_, &cellMomentumY_})
                    for (auto& field : *vecfield)
                        std::fill(field.data(), field.data() + field.size(), nan);
            }
            syncSchedule_->coarsenData();

            for (auto& patch :
                 mhdRM_->enumerate(mhdLevel, cellRho_, cellNe_, cellMassFlux_, cellMomentumX_,
                                   cellMomentumY_, rho_, rhoV_, Etot_, B_))
            {
                auto const layout = layoutFromPatch<MHDLayout>(*patch);
                layout.domain_amr_lcl_idx(cellRho_, [&](auto const& /*amr*/, auto const& lcl) {
                    if (std::isnan(cellRho_(lcl)))
                        return;
                    auto const index = lcl.template as<std::size_t>();
                    double const r   = cellRho_(lcl);
                    std::array<double, 3> const G{cellMassFlux_(components_[0])(lcl),
                                                  cellMassFlux_(components_[1])(lcl),
                                                  cellMassFlux_(components_[2])(lcl)};
                    double const traceM = cellMomentumX_(components_[0])(lcl)
                                          + cellMomentumY_(components_[0])(lcl)
                                          + cellMomentumY_(components_[2])(lcl);
                    double const Pi = (traceM - (G[0] * G[0] + G[1] * G[1] + G[2] * G[2]) / r) / 3.;
                    double const Pe = electrons_.pressureAt(cellNe_(lcl));
                    auto const bx
                        = MHDLayout::template project<MQ::Bx, MQ::rho>(B_(components_[0]), index);
                    auto const by
                        = MHDLayout::template project<MQ::By, MQ::rho>(B_(components_[1]), index);
                    auto const bz
                        = MHDLayout::template project<MQ::Bz, MQ::rho>(B_(components_[2]), index);

                    rho_(lcl) = r;
                    for (std::size_t c = 0; c < 3; ++c)
                        rhoV_(components_[c])(lcl) = G[c];
                    Etot_(lcl) = core::eosPToEtot(gamma_, r, G[0] / r, G[1] / r, G[2] / r, bx, by,
                                                  bz, Pi + Pe);
                });
            }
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
        core::OhmInfo const hybridOhm_;
        BoundaryFlux const boundaryFlux_;
        core::CrossingVelocity const crossingVelocity_;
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

        double const gamma_; //!< the MHD model's, which coupled runs require to be the particles'
        MHDStateT mhdState_; //!< views of the MHD model's state, for the ghost fills of its level
        VecFieldT mirrorJ_{stratName + "_mirrorJ", core::HybridQuantity::Vector::J};
        FieldT mirrorNe_{stratName + "_mirrorNe", core::HybridQuantity::Scalar::rho};
        VecFieldT mirrorVe_{stratName + "_mirrorVe", core::HybridQuantity::Vector::V};
        VecFieldT mirrorPressureTerm_{stratName + "_mirrorPressureTerm",
                                      core::HybridQuantity::Vector::E};

        /**
         * @brief What a restarted run needs from the messenger that no patch data holds: the
         * two numbers that key the generators of the spawned particles. SAMRAI writes them in
         * the restart files with the hierarchy, and a messenger made in a restarted run starts
         * from them.
         *
         * Nothing else is needed: restarts are written between two steps of the coarsest level,
         * where the rest of the messenger's state is either patch data (the shadow, the mirror,
         * the level ghost particles, the flux sums: all read back), rebuilt from the hierarchy
         * when the level is registered (ownership of the level ghost cells, schedules), or set
         * again by firstStep before it is read (the times of the MHD step, the crossings).
         */
        class RestartState : public SAMRAI::tbox::Serializable
        {
        public:
            RestartState(std::uint64_t& seedBase, std::uint64_t& mhdStateIndex)
                : seedBase_{seedBase}
                , mhdStateIndex_{mhdStateIndex}
            {
                auto* manager = SamraiLifeCycle::getRestartManager();
                if (manager->isFromRestart())
                {
                    auto const root = manager->getRootDatabase();
                    if (!root or !root->isDatabase(name_))
                        throw std::runtime_error(
                            "restart file without the state of the MHD-hybrid messenger: it "
                            "was not written by a run with both models");
                    auto const db  = root->getDatabase(name_);
                    seedBase_      = std::stoull(db->getString(seedBaseKey_));
                    mhdStateIndex_ = std::stoull(db->getString(mhdStateIndexKey_));
                    restored_      = true;
                }
                manager->registerRestartItem(name_, this);
            }

            ~RestartState() { SamraiLifeCycle::getRestartManager()->unregisterRestartItem(name_); }

            RestartState(RestartState const&)            = delete;
            RestartState& operator=(RestartState const&) = delete;

            // as text: a SAMRAI database has no 64-bit integer
            void putToRestart(std::shared_ptr<SAMRAI::tbox::Database> const& db) const override
            {
                db->putString(seedBaseKey_, std::to_string(seedBase_));
                db->putString(mhdStateIndexKey_, std::to_string(mhdStateIndex_));
            }

            bool restored() const { return restored_; }

        private:
            static inline std::string const name_             = stratName + "_messenger";
            static inline std::string const seedBaseKey_      = "seed_base";
            static inline std::string const mhdStateIndexKey_ = "mhd_state_index";

            std::uint64_t& seedBase_;
            std::uint64_t& mhdStateIndex_;
            bool restored_ = false;
        };

        std::uint64_t seedBase_      = 0;
        std::uint64_t mhdStateIndex_ = 0;
        RestartState restartState_{seedBase_, mhdStateIndex_};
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
        //! per patch, its box and the parts of its particle ghost box in the level (the
        //! ion updater's, amr::makeNonLevelGhostBoxFor): a cell outside them is outside the level
        std::map<SAMRAI::hier::GlobalId, std::vector<core::Box<int, dimension>>> inLevelBoxes_;
        //! per patch, the particles crossing the border of the level since the MHD step start
        std::map<SAMRAI::hier::GlobalId, Crossings> crossings_;

        // back to the MHD level
        MHDMessengerT* mhdMessenger_ = nullptr;
        HybridModel* hybridModel_    = nullptr;
        bool levelGhostsSwapped_     = true; //!< the old level ghost particles are of the step end
        bool startOfCoarseStep_      = true; //!< the next flux evaluation is at the MHD step start
        double prevPointTime_        = 0;    //!< time of the last flux evaluation
        FluxInjection fluxInjection_;
        std::function<void(HybridModel&, level_t&)> beforeMomentRefresh_;

        // The work fields of the hybrid diagnostics (diagnostic::ModelView), which the messenger
        // of a hybrid level registers and allocates on its level: under their names, shared with
        // HybridHybridMessengerStrategy, for the first hybrid level.
        FieldT diagnosticsField_{"PHARE_sumField", core::HybridQuantity::Scalar::rho};
        VecFieldT diagnosticsVec_{"PHARE_sumVec", core::HybridQuantity::Vector::V};
        TensorFieldT diagnosticsTensor_{"PHARE_sumTensor", core::HybridQuantity::Tensor::M};

        // the moments deposited from the particles, on the hybrid level (depositFluidMoments_)
        FieldT depRho_{stratName + "_depositRho", core::HybridQuantity::Scalar::rho};
        FieldT depNe_{stratName + "_depositNe", core::HybridQuantity::Scalar::rho};
        VecFieldT depMassFlux_{stratName + "_depositMassFlux", core::HybridQuantity::Vector::V};
        VecFieldT depChargeFlux_{stratName + "_depositChargeFlux", core::HybridQuantity::Vector::V};
        VecFieldT depMomentumX_{stratName + "_depositMomentumX", core::HybridQuantity::Vector::V};
        VecFieldT depMomentumY_{stratName + "_depositMomentumY", core::HybridQuantity::Vector::V};
        VecFieldT depJ_{stratName + "_depositJ", core::HybridQuantity::Vector::J};
        core::MomentumTensorInterpolator<dimension, interpOrder> momentumInterpolate_;
        std::vector<RefinerPool<HybResMan, RefinerType::PatchFieldBorderSum>> depositBorderSums_;
        std::vector<RefinerPool<HybResMan, RefinerType::PatchVecFieldBorderSum>>
            depositVecBorderSums_;

        // fluxes at the last and at the previous evaluation, the MHD solver's flux sums and E
        // sum (on this level, see registerReturnComms_), the hybrid solver's E and E sum
        MHDFluxes pointFlux_{fluxViews_(stratName + "_point")};
        MHDFluxes prevFlux_{fluxViews_(stratName + "_previous")};
        std::optional<MHDFluxes> fluxSum_;
        std::optional<MHDVecField> fluxSumE_;
        std::optional<VecFieldT> faradayE_;
        std::optional<VecFieldT> faradaySum_;

        // cell averages of the deposited moments, on the hybrid level and coarsened onto the
        // MHD level
        MHDField cellRho_{stratName + "_cellRho", core::MHDQuantity::Scalar::rho};
        MHDField cellNe_{stratName + "_cellNe", core::MHDQuantity::Scalar::rho};
        MHDVecField cellMassFlux_{stratName + "_cellMassFlux", core::MHDQuantity::Vector::rhoV};
        MHDVecField cellMomentumX_{stratName + "_cellMomentumX", core::MHDQuantity::Vector::rhoV};
        MHDVecField cellMomentumY_{stratName + "_cellMomentumY", core::MHDQuantity::Vector::rhoV};

        std::shared_ptr<SAMRAI::hier::CoarsenOperator> cellCoarsenOp_{std::make_shared<
            FieldCoarsenOperator<MHDLayout, MHDGrid, DefaultFieldCoarsener<dimension>>>()};
        std::shared_ptr<SAMRAI::hier::CoarsenOperator> cellVecCoarsenOp_{
            std::make_shared<VecFieldCoarsenOperator<
                MHDLayout, MHDGrid, DefaultFieldCoarsener<dimension>, core::MHDQuantity>>()};
        SAMRAI::xfer::CoarsenAlgorithm syncAlgo_{SAMRAI::tbox::Dimension{dimension}};
        std::shared_ptr<SAMRAI::xfer::CoarsenSchedule> refluxSchedule_;
        std::shared_ptr<SAMRAI::xfer::CoarsenSchedule> syncSchedule_;
        RefinerPool<HybResMan, RefinerType::PatchGhostField> chargeDensityPatchGhostsRefiners_{
            hybRM_};

        std::optional<std::vector<std::weak_ptr<level_t>>> sameLevelBuiltOn_;
        std::optional<std::vector<std::weak_ptr<level_t>>> interLevelBuiltOn_;
        hierarchy_ptr hierarchy_;
    };


} // namespace amr
} // namespace PHARE

#endif
