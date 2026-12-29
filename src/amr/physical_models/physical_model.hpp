


#ifndef PHARE_PHYSICAL_MODEL_HPP
#define PHARE_PHYSICAL_MODEL_HPP

#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "amr/messengers/messenger_info.hpp"

namespace PHARE
{
namespace solver
{
    /**
     * @brief The IPhysicalModel class represents an interface for manipulating physical quantities
     * governed by a set of equations on an AMR patch hierarchy.
     */
    template<typename AMR_Types>
    class IPhysicalModel
    {
    protected:
        IPhysicalModel(std::string modelName)
            : name_{std::move(modelName)}
        {
        }


        std::string name_;

    public:
        using amr_types     = AMR_Types;
        using patch_t       = AMR_Types::patch_t;
        using level_t       = AMR_Types::level_t;
        using hierarchy_t   = AMR_Types::hierarchy_t;
        using level_ptr     = AMR_Types::level_ptr;
        using hierarchy_ptr = AMR_Types::hierarchy_ptr;

        std::string name() const { return name_; }



        /**
         * @brief initialize is used to initialize data
         */
        virtual void initialize(level_t& level) = 0;


        /**
         * @brief allocate must be implemented by concrete subclasses to allocate the model
         * quantities onto the given patch at the given allocateTime.
         *
         * Generally, a concrete IPhysicalModel will hold a concrete PhysicalState and a
         * ResourcesManager, and this method will call the ResourcesManager allocate() method
         * passing it the quantities in the PhysicalState.
         *
         * This method is typically called in the MultiPhysicsIntegrator when initializing level
         * data
         */
        virtual void allocate(patch_t& patch, double const allocateTime) = 0;


        /**
         * @brief restartPatchData returns the name and patch-data id of every resource the model
         * reads back from a restart file, so a restart can check they were all restored on the
         * levels this model owns. The external field is left out: a restart recomputes it from
         * the restarting script, which may declare one the file never held
         */
        virtual std::vector<std::pair<std::string, int>> restartPatchData() const = 0;



        /**
         * @brief fillMessengerInfo mut be implemented by concrete subclasses. The method is called
         * by the MessengerRegistration class to register the quantities the model needs to be
         * initialized, filled on ghosts.
         */
        virtual void fillMessengerInfo(std::unique_ptr<amr::IMessengerInfo> const& info) const = 0;


        /**
         * @brief Compute the external magnetic field B0 on every patch of the level, a no-op
         * when no external field is declared.
         *
         * Always does the work, whether or not the field depends on time: this is what
         * initialization, new level creation, regridding and restarts need, since B0 is not part
         * of the messenger info and is therefore never refined, copied or time interpolated. On
         * restart it is recomputed from the restart's configuration rather than read back.
         *
         * B0 must already be allocated on the level.
         */
        virtual void initializeExternalField(level_t& level, double time) = 0;

        /**
         * @brief Same as initializeExternalField, but a no-op for a time independent field.
         *
         * This is what the solvers call once the level has been advanced to `time`.
         */
        virtual void updateExternalField(level_t& level, double time) = 0;


        virtual ~IPhysicalModel() = default;
    };
} // namespace solver


} // namespace PHARE


#endif
