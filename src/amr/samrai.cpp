
#include "core/def/phlop.hpp" // IWYU pragma: keep // scope timing
#include "mpi/mpi_utils.hpp"

#include "initializer/data_provider.hpp"

#include "samrai.hpp"
#include "core/utilities/env.hpp"

#include <SAMRAI/tbox/SAMRAIManager.h>

namespace PHARE
{

SamraiLifeCycle::SamraiLifeCycle(int argc, char** argv)
{
    SAMRAI::tbox::SAMRAI_MPI::init(&argc, &argv);
    SAMRAI::tbox::SAMRAIManager::initialize();
    SAMRAI::tbox::SAMRAIManager::startup();
    // uncomment next line for debugging samrai issues
    // SAMRAI::tbox::SAMRAI_MPI::setCallAbortInParallelInsteadOfMPIAbort();
    std::shared_ptr<SAMRAI::tbox::Logger::Appender> appender
        = std::make_shared<StreamAppender>(StreamAppender{&std::cout});
    SAMRAI::tbox::Logger::getInstance()->setWarningAppender(appender);
    PHARE_WITH_PHLOP({
        if (auto e = core::get_env("PHARE_SCOPE_TIMING", "false"); e == "1" || e == "true")
            phlop::mpi::scope_timer()
                .file_name(".phare/timings/rank." + std::to_string(mpi::rank()) + ".txt")
                .init();
    })
}

SamraiLifeCycle::~SamraiLifeCycle()
{
    // write the scope timer file now, while MPI and phlop's perf config are alive, not from
    //  phlop's static destructor
    PHARE_WITH_PHLOP(if (phlop::mpi::scope_timer().active) phlop::mpi::shutdown_scope_timer();)

    SAMRAI::tbox::SAMRAIManager::shutdown();
    SAMRAI::tbox::SAMRAIManager::finalize();
    SAMRAI::tbox::SAMRAI_MPI::finalize();
}

void SamraiLifeCycle::reset()
{
    PHARE_WITH_PHLOP(phlop::mpi::reset_scope_timer());
    PHARE::initializer::PHAREDictHandler::INSTANCE().stop();
    SAMRAI::tbox::SAMRAIManager::shutdown();
    SAMRAI::tbox::SAMRAIManager::startup();
    getRestartManager()->clearRestartItems();
}


SAMRAI::hier::VariableDatabase* SamraiLifeCycle::getDatabase()
{
    return SAMRAI::hier::VariableDatabase::getDatabase();
}

SAMRAI::hier::PatchDataRestartManager* SamraiLifeCycle::getPatchDataRestartManager()
{
    return SAMRAI::hier::PatchDataRestartManager::getManager();
}


SAMRAI::tbox::RestartManager* SamraiLifeCycle::getRestartManager()
{
    return SAMRAI::tbox::RestartManager::getManager();
}


} // namespace PHARE
