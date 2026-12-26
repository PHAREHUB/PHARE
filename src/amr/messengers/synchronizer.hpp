#ifndef PHARE_SYNCHRONIZER_HPP
#define PHARE_SYNCHRONIZER_HPP

#include "communicator.hpp"
#include "core/data/vecfield/vecfield.hpp"

namespace PHARE::amr
{
template<typename ResourcesManager>
class Synchronizer : private Communicator<SynchronizerTypes, ResourcesManager::dimension>
{
public:
    Synchronizer(std::string const& name, std::shared_ptr<ResourcesManager> const& rm,
                 std::shared_ptr<SAMRAI::hier::CoarsenOperator> coarsenOp,
                 std::shared_ptr<SAMRAI::xfer::VariableFillPattern> fillPattern = nullptr)
    {
        auto id = rm->getID(name);
        if (id)
        {
            this->add_algorithm()->registerCoarsen(*id, *id, coarsenOp, fillPattern);
        }
    }



    void registerLevel(std::shared_ptr<SAMRAI::hier::PatchHierarchy> const& hierarchy,
                       std::shared_ptr<SAMRAI::hier::PatchLevel> const& level)
    {
        auto levelNumber        = level->getLevelNumber();
        auto const& coarseLevel = hierarchy->getPatchLevel(levelNumber - 1);

        for (auto& algo : this->algos)
            this->add(algo, algo->createSchedule(coarseLevel, level), levelNumber);
    }


    void removeLevel(int const levelNumber)
    {
        Communicator<SynchronizerTypes, ResourcesManager::dimension>::removeLevel(levelNumber);
    }


    void sync(int const levelNumber)
    {
        if (this->algos.size() == 0)
            throw std::runtime_error("Algorithms are not configured");

        for (auto const& algo : this->algos)
            this->findSchedule(algo, levelNumber)->coarsenData();
    }


    /** @brief builds the schedules from a level to the other, uses them once, discards them. */
    void syncTransient(std::shared_ptr<SAMRAI::hier::PatchLevel> const& coarse,
                       std::shared_ptr<SAMRAI::hier::PatchLevel> const& fine)
    {
        for (auto const& algo : this->algos)
            algo->createSchedule(coarse, fine)->coarsenData();
    }
};
} // namespace PHARE::amr

#endif
