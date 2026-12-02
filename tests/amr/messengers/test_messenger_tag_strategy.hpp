#ifndef PHARE_TEST_TAG_STRATEGY_HPP
#define PHARE_TEST_TAG_STRATEGY_HPP

#include "amr/types/amr_types.hpp"
#include "amr/messengers/hybrid_messenger.hpp"
#include "amr/physical_models/hybrid_model.hpp"
#include "amr/solvers/solver.hpp"

#include <SAMRAI/mesh/StandardTagAndInitStrategy.h>

using namespace PHARE::core;
using namespace PHARE::amr;
using namespace PHARE::solver;

template<typename HybridModel>
class TagStrategy : public SAMRAI::mesh::StandardTagAndInitStrategy
{
private:
    std::shared_ptr<HybridModel> model_;
    std::shared_ptr<ISolver<SAMRAI_Types>> solver_;
    std::shared_ptr<HybridMessenger<HybridModel>> messenger_;

public:
    explicit TagStrategy(std::shared_ptr<HybridModel> model,
                         std::shared_ptr<ISolver<SAMRAI_Types>> solver,
                         std::shared_ptr<HybridMessenger<HybridModel>> messenger)
        : model_{std::move(model)}
        , solver_{std::move(solver)}
        , messenger_{std::move(messenger)}
    {
        auto infoFromFiner   = messenger_->emptyInfoFromFiner();
        auto infoFromCoarser = messenger_->emptyInfoFromCoarser();

        model_->fillMessengerInfo(infoFromFiner);
        model_->fillMessengerInfo(infoFromCoarser);
        solver_->fillMessengerInfo(infoFromFiner);

        messenger_->registerQuantities(std::move(infoFromCoarser), std::move(infoFromFiner));
    }

    void initializeLevelData(std::shared_ptr<SAMRAI::hier::PatchHierarchy> const& hierarchy,
                             int const levelNumber, double const initDataTime,
                             bool const /*canBeRefined*/, bool const /*initialTime*/,
                             std::shared_ptr<SAMRAI::hier::PatchLevel> const& oldLevel
                             = std::shared_ptr<SAMRAI::hier::PatchLevel>(),
                             bool const allocateData = true) override
    {
        auto level = hierarchy->getPatchLevel(levelNumber);
        if (allocateData)
        {
            for (auto patch : *level)
            {
                model_->allocate(*patch, initDataTime);
                solver_->allocate(*model_, *patch, initDataTime);
                messenger_->allocate(*patch, initDataTime);
            }
        }

        messenger_->registerLevel(hierarchy, levelNumber);

        if (oldLevel)
        {
            // in case of a regrid we need to make a bunch of temporary regriding schedules
            // using the init algorithms and actually perform the .fillData() for all of them
            messenger_->regrid(hierarchy, levelNumber, oldLevel, *model_, initDataTime);
        }

        else // we're creating a brand new finest level in the hierarchy
        {
            if (levelNumber == 0)
            {
                model_->initialize(*level);
                messenger_->fillRootGhosts(*model_, *level, initDataTime);
            }

            else
            {
                messenger_->initLevel(hierarchy, *model_, *level, initDataTime);
            }
        }

        if (levelNumber == 0)
        {
            messenger_->fillIonGhostParticles(model_->state.ions, *level, initDataTime);
        }
    }

    void resetHierarchyConfiguration(std::shared_ptr<SAMRAI::hier::PatchHierarchy> const& hierarchy,
                                     int const /*coarsestLevel*/,
                                     int const /*finestLevel*/) override
    {
        for (auto ilvl = 0; ilvl <= hierarchy->getFinestLevelNumber(); ++ilvl)
            messenger_->onHierarchyChanged(hierarchy, ilvl);
    }
};

#endif
