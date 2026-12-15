#ifndef PHARE_HYBRID_MESSENGER_STRATEGY_HPP
#define PHARE_HYBRID_MESSENGER_STRATEGY_HPP

#include "phare_mpi.hpp" // IWYU pragma: keep

#include "amr/messengers/messenger_info.hpp"
#include "core/numerics/ion_updater/boundary_crossings.hpp"

#include <SAMRAI/hier/PatchLevel.h>
#include <SAMRAI/hier/PatchHierarchy.h>
#include <SAMRAI/xfer/RefineAlgorithm.h>
#include <SAMRAI/xfer/RefinePatchStrategy.h>


#include <string>
#include <utility>


namespace PHARE
{
namespace amr
{
    /**
     * @brief The B and E of a hybrid level at the start of its substep, which the ghosts of the
     * next finer hybrid level are interpolated from in time. The messenger of the level, whatever
     * the model of the level below it, keeps them under these names.
     */
    struct HybridSubstepStartNames
    {
        static inline std::string const B = "HybridModel-HybridModel_Bold";
        static inline std::string const E = "HybridModel-HybridModel_Eold";
    };


    /**
     * @brief Particles that a run with another model on the coarser levels adds to the level
     * ghost particle fills of one hybrid level.
     *
     * The level ghost particles of a hybrid level L are split from the domain particles of level
     * L-1. Where L-1 does not cover the parents, SAMRAI fills a temporary level at the
     * resolution of L-1 from the levels below, and splits its particles. When the level below
     * L-1 is not hybrid, it holds no particles: the source makes them in that temporary level, in
     * the cells L-1 does not cover, from data of its own that it registers in the same fill.
     * Pure hybrid runs have no source.
     */
    class LevelGhostParticleSource
    {
    public:
        virtual ~LevelGhostParticleSource() = default;

        //! the hybrid level whose level ghost particle fills need the source
        virtual int levelNumber() const = 0;

        //! adds to a level ghost particle fill the data the source reads
        virtual void registerSources(SAMRAI::xfer::RefineAlgorithm& algorithm) const = 0;

        //! the patch strategy of the fill schedules
        virtual SAMRAI::xfer::RefinePatchStrategy* strategy() = 0;

        //! the next fills are those of level `destinationLevel` at `time`, until endFill
        virtual void beginFill(int destinationLevel, double time) = 0;
        virtual void endFill()                                    = 0;
    };

    template<typename HybridModel>
    class HybridMessengerStrategy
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

    public:
        using Crossings = core::BoundaryCrossings<HybridModel::dimension>;

        /**
         * @brief allocate HybridMessengerStrategy internal resources on a given patch for a given
         * allocation time. The method is virtual and is implemented by a concrete
         * HybridMessengerStrategy
         */
        virtual void allocate(patch_t& patch, double const allocateTime) const = 0;


        /**
         * @brief setup prepares the HybridMessengerStrategy to communicate specific data between
         * two levels. The method is called by a HybridMessenger::allocate() and its concrete
         * implementation is found in concrete strategies
         */
        virtual void
        registerQuantities(std::unique_ptr<IMessengerInfo> fromCoarserInfo,
                           [[maybe_unused]] std::unique_ptr<IMessengerInfo> fromFinerInfo)
            = 0;



        virtual std::unique_ptr<IMessengerInfo> emptyInfoFromCoarser() = 0;
        virtual std::unique_ptr<IMessengerInfo> emptyInfoFromFiner()   = 0;


        virtual void registerLevel(hierarchy_ptr const& hierarchy, int const levelNumber) = 0;

        virtual void onHierarchyChanged(hierarchy_ptr const& hierarchy, int const levelNumber) = 0;

        virtual void removeLevel(int const levelNumber) = 0;

        virtual void regrid(hierarchy_ptr const& hierarchy, int const levelNumber,
                            level_ptr const& oldLevel, IPhysicalModel& model,
                            double const initDataTime)
            = 0;

        // domain filling methods
        // used during level creation
        virtual void initLevel(hierarchy_ptr const& hierarchy, IPhysicalModel& model,
                               level_t& level, double const initDataTime)
            = 0;

        // ghost filling

        virtual void fillMagneticGhosts(VecFieldT& B, level_t const& level, double const fillTime)
            = 0;

        virtual void fillElectricGhosts(VecFieldT& E, level_t const& level, double const fillTime)
            = 0;


        virtual void fillIonGhostParticles(IonsT& ions, level_t& level, double const fillTime) = 0;


        virtual void fillIonPopMomentGhosts(IonsT& ions, level_t& level, double const afterPushTime)
            = 0;

        virtual void depositLevelGhostParticlesOld(IonsT& ions, level_t& level) = 0;


        virtual std::string fineModelName() const = 0;

        virtual std::string coarseModelName() const = 0;

        virtual void firstStep(IPhysicalModel& model, level_t& level, double const currentTime,
                               double const prevCoarserTime, double const newCoarserTime)
            = 0;

        virtual void lastStep(IPhysicalModel& model, level_t& level) = 0;



        virtual void prepareStep(IPhysicalModel& model, level_t& level, double currentTime) = 0;


        virtual void fillRootGhosts(IPhysicalModel& model, level_t& level,
                                    double const initDataTime)
            = 0;


        virtual void synchronize(level_t& level) = 0;

        virtual void reflux(int const coarserLevelNumber, int const fineLevelNumber,
                            double const syncTime)
            = 0;

        virtual void postSynchronize(IPhysicalModel& model, level_t& level, double const time) = 0;

        virtual void fillFluxBorders(IonsT& ions, level_t& level, double const fillTime)    = 0;
        virtual void fillDensityBorders(IonsT& ions, level_t& level, double const fillTime) = 0;

        /**
         * @brief Where the ion updater counts the particles crossing the border of the level in
         * the push of `patch` that moves the particles (core::UpdaterMode::all), when the
         * messenger hands quantities built from them back to the coarser level; none otherwise.
         */
        virtual Crossings* boundaryCrossings(patch_t const& /*patch*/) { return nullptr; }


        std::string name() const { return stratname_; }

        virtual ~HybridMessengerStrategy() = default;


    protected:
        explicit HybridMessengerStrategy(std::string stratName)
            : stratname_{stratName}
        {
        }

        std::string stratname_;
    };
} // namespace amr
} // namespace PHARE

#endif
