#ifndef PHARE_AMR_MHD_LEVEL_INITIALIZER_HPP
#define PHARE_AMR_MHD_LEVEL_INITIALIZER_HPP

#include "amr/level_initializer/level_initializer.hpp"
#include "amr/messengers/messenger.hpp"
#include "amr/physical_models/physical_model.hpp"

#include "core/logger.hpp"

namespace PHARE::solver
{
template<typename MHDModel>
class MHDLevelInitializer : public LevelInitializer<typename MHDModel::amr_types>
{
    using amr_types                 = MHDModel::amr_types;
    using level_ptr                 = amr_types::level_ptr;
    using hierarchy_ptr             = amr_types::hierarchy_ptr;
    using IPhysicalModelT           = IPhysicalModel<amr_types>;
    using GridLayoutT               = MHDModel::gridlayout_type;
    static constexpr auto dimension = GridLayoutT::dimension;

    inline bool isRootLevel(int levelNumber) const { return levelNumber == 0; }

public:
    using model_type = MHDModel;

    MHDLevelInitializer() = default;

    void initialize(hierarchy_ptr const& hierarchy, int levelNumber, level_ptr const& oldLevel,
                    IPhysicalModelT& model, amr::IMessenger<IPhysicalModelT>& messenger,
                    double initDataTime, bool isRegridding, bool initialTime) override
    {
        auto& mhdModel = static_cast<MHDModel&>(model);
        auto& level    = amr_types::getLevel(*hierarchy, levelNumber);

        if (isRegridding)
        {
            PHARE_LOG_LINE_STR("regriding level " + std::to_string(levelNumber));
            PHARE_LOG_START(3, "mhdLevelInitializer::initialize : regriding block");
            messenger.regrid(hierarchy, levelNumber, oldLevel, model, initDataTime);
            PHARE_LOG_STOP(3, "mhdLevelInitializer::initialize : regriding block");
        }
        else if (initialTime)
        {
            PHARE_LOG_START(3, "mhdLevelInitializer::initialize : initial condition");
            model.initialize(level);
            if (isRootLevel(levelNumber))
                messenger.fillRootGhosts(model, level, initDataTime);
            else
                messenger.initLevelGhosts(model, level, initDataTime);
            PHARE_LOG_STOP(3, "mhdLevelInitializer::initialize : initial condition");
        }
        else
        {
            PHARE_LOG_START(3, "mhdLevelInitializer::initialize : initlevel");
            messenger.initLevel(hierarchy, model, level, initDataTime);
            PHARE_LOG_STOP(3, "mhdLevelInitializer::initialize : initlevel");
        }
        mhdModel.initializeExternalField(level, initDataTime);
    }
};

} // namespace PHARE::solver


#endif
