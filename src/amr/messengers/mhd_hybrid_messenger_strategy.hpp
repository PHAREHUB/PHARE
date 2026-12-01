#ifndef PHARE_MHD_HYBRID_MESSENGER_STRATEGY_HPP
#define PHARE_MHD_HYBRID_MESSENGER_STRATEGY_HPP

#include "amr/messengers/hybrid_messenger_info.hpp"
#include "amr/messengers/hybrid_messenger_strategy.hpp"
#include "amr/messengers/mhd_messenger_info.hpp"

#include <string>

namespace PHARE
{
namespace amr
{
    template<typename MHDModel, typename HybridModel>
    class MHDHybridMessengerStrategy : public HybridMessengerStrategy<HybridModel>
    {
        using IonsT          = decltype(std::declval<HybridModel>().state.ions);
        using VecFieldT      = decltype(std::declval<HybridModel>().state.electromag.E);
        using IPhysicalModel = HybridModel::Interface;
        using amr_types      = HybridModel::amr_types;
        using patch_t        = amr_types::patch_t;
        using level_t        = amr_types::level_t;
        using hierarchy_t    = amr_types::hierarchy_t;
        using level_ptr      = amr_types::level_ptr;
        using hierarchy_ptr  = amr_types::hierarchy_ptr;

        using resources_manager_type = HybridModel::resources_manager_type;

    public:
        static inline std::string const stratName = "MHDModel-HybridModel";

        MHDHybridMessengerStrategy(std::shared_ptr<resources_manager_type> const& resourcesManager,
                                   int const firstLevel)
            : HybridMessengerStrategy<HybridModel>{stratName}
            , resourcesManager_{resourcesManager}
            , firstLevel_{firstLevel}
        {
            resourcesManager_->registerResources(EM_old_);
        }

        /**
         * @brief allocate the internal resources to the hybrid and MHD
         * resourcesManagers
         */
        void allocate(patch_t& patch, double const allocateTime) const override
        {
            // hybModel.resourcesManager->allocate(EM_old_.E, patch, allocateTime);
            // hybModel.resourcesManager->allocate(EM_old_.B, patch, allocateTime);
            resourcesManager_->allocate(EM_old_, patch, allocateTime);
        }

        void registerQuantities(
            std::unique_ptr<IMessengerInfo> /*fromCoarserInfo*/,
            [[maybe_unused]] std::unique_ptr<IMessengerInfo> /*fromFinerInfo*/) override
        {
            // COUPLING-M1: keep the quantity names the coupled schedules exchange
        }

        void registerLevel(hierarchy_ptr const& /*hierarchy*/, int const /*levelNumber*/) override
        {
            // COUPLING-M1: same-level schedules of the first hybrid level, as hybrid-hybrid
        }

        void onHierarchyChanged(hierarchy_ptr const& /*hierarchy*/,
                                int const /*levelNumber*/) override
        {
            // COUPLING-M1: schedules from the MHD level below, rebuilt when it changes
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

        void regrid(hierarchy_ptr const& /*hierarchy*/, int const /*levelNumber*/,
                    level_ptr const& /*oldLevel*/, IPhysicalModel& /*model*/,
                    double const /*initDataTime*/) override
        {
            // COUPLING-M1: copy the old level, spawn particles from MHD where the level is new
        }

        std::string fineModelName() const override { return HybridModel::model_name; }

        std::string coarseModelName() const override { return MHDModel::model_name; }

        void initLevel(hierarchy_ptr const& /*hierarchy*/, IPhysicalModel& /*model*/,
                       level_t& /*level*/, double const /*initDataTime*/) override
        {
            // COUPLING-M1: B, E refined from MHD, particles spawned from the prolonged state
        }

        virtual ~MHDHybridMessengerStrategy() = default;

        void fillMagneticGhosts(VecFieldT& /*B*/, level_t const& /*level*/,
                                double const /*fillTime*/) override
        {
            // COUPLING-M1: same-level copy + magnetic refiner from MHD B, linear in time
        }

        void fillElectricGhosts(VecFieldT& /*E*/, level_t const& /*level*/,
                                double const /*fillTime*/) override
        {
            // COUPLING-M1: same-level copy + level ghosts from the MHD side (E option open)
        }

        void fillIonGhostParticles(IonsT& /*ions*/, level_t& /*level*/,
                                   double const /*fillTime*/) override
        {
            // COUPLING-M1: patch ghost particles, level-ghost particles spawned from MHD
        }
        void fillIonPopMomentGhosts(IonsT& /*ions*/, level_t& /*level*/,
                                    double const /*fillTime*/) override
        {
            // COUPLING-M1: moments of the spawned level-ghost particles, old/new weighted
        }
        void depositLevelGhostParticlesOld(IonsT& /*ions*/, level_t& /*level*/) override
        {
            // COUPLING-M1: deposit of the spawned level-ghost particles at the coarse step start
        }


        void fillFluxBorders(IonsT& /*ions*/, level_t& /*level*/,
                             double const /*fillTime*/) override
        {
            // COUPLING-M1: same-level border sum, as hybrid-hybrid
        }
        void fillDensityBorders(IonsT& /*ions*/, level_t& /*level*/,
                                double const /*fillTime*/) override
        {
            // COUPLING-M1: same-level border sum, as hybrid-hybrid
        }



        void firstStep(IPhysicalModel& /*model*/, level_t& /*level*/, double const /*currentTime*/,
                       double const /*prevCoarserTime*/, double const /*newCoarserTime*/) override
        {
            // COUPLING-M1: MHD state bracketing the coarse step, level-ghost particle spawn
        }

        void lastStep(IPhysicalModel& /*model*/, level_t& /*level*/) override
        {
            // COUPLING-M1: rotate the level-ghost particle buckets
        }

        void prepareStep(IPhysicalModel& /*model*/, level_t& /*level*/,
                         double /*currentTime*/) final
        {
            // COUPLING-M1: keep the fields at the substep start for time interpolation
        }

        void fillRootGhosts(IPhysicalModel& /*model*/, level_t& /*level*/,
                            double const /*initDataTime*/) final
        {
        }

        void synchronize(level_t& /*level*/) final
        {
            // COUPLING-M1: hybrid moments and B coarsened onto the covered MHD cells
        }

        void reflux(int const /*coarserLevelNumber*/, int const /*fineLevelNumber*/,
                    double const /*syncTime*/) override
        {
            // COUPLING-M1: hybrid flux sums (with Pe) coarsened onto the MHD flux sums
        }

        void postSynchronize(IPhysicalModel& /*model*/, level_t& /*level*/,
                             double const /*time*/) override
        {
            // COUPLING-M1: refill the first hybrid level's ghosts after a finer level synced
        }

    private:
        using Electromag = decltype(std::declval<HybridModel>().state.electromag);

        std::shared_ptr<resources_manager_type> resourcesManager_;
        int const firstLevel_;
        Electromag EM_old_{stratName + "_EM_old"};
    };


} // namespace amr
} // namespace PHARE

#endif
