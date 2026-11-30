#ifndef PHARE_SIMULATOR_TIME_STAMPER_RESTART_HPP
#define PHARE_SIMULATOR_TIME_STAMPER_RESTART_HPP

#include "core/utilities/timestamps.hpp"

#include <SAMRAI/tbox/Database.h>
#include <SAMRAI/tbox/RestartManager.h>
#include <SAMRAI/tbox/Serializable.h>

#include <limits>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>

namespace PHARE::simulator
{
// Writes the time stamper's state into each restart file, and reads it back when a run starts
// from one, so that the restarted run computes the times the run it continues would have.
// Restart files written before this have no such entry: read() then gives nothing and the
// stamper counts from the restored time.
class TimeStamperRestart : public SAMRAI::tbox::Serializable
{
public:
    static constexpr auto name = "PHARE_TimeStamper";

    explicit TimeStamperRestart(core::ITimeStamper const& stamper)
        : stamper_{stamper}
    {
        SAMRAI::tbox::RestartManager::getManager()->registerRestartItem(name, this);
    }

    ~TimeStamperRestart() override
    {
        SAMRAI::tbox::RestartManager::getManager()->unregisterRestartItem(name);
    }

    TimeStamperRestart(TimeStamperRestart const&)            = delete;
    TimeStamperRestart& operator=(TimeStamperRestart const&) = delete;

    void putToRestart(std::shared_ptr<SAMRAI::tbox::Database> const& db) const override
    {
        auto const state = stamper_.state();
        if (state.step > static_cast<std::size_t>(std::numeric_limits<int>::max()))
            throw std::runtime_error("TimeStamperRestart: step count does not fit a restart int");
        db->putDouble("origin", state.origin);
        db->putDouble("dt", state.dt);
        db->putInteger("step", static_cast<int>(state.step));
        db->putDouble("time", state.time);
        db->putDouble("compensation", state.compensation);
    }

    // the state saved in the restart file the run starts from, if any
    static std::optional<core::TimeStamperState> read()
    {
        auto* manager = SAMRAI::tbox::RestartManager::getManager();
        if (!manager->isFromRestart())
            return std::nullopt;
        auto const root = manager->getRootDatabase();
        if (!root or !root->isDatabase(name))
            return std::nullopt;
        auto const db = root->getDatabase(name);
        return core::TimeStamperState{
            .origin       = db->getDouble("origin"),
            .dt           = db->getDouble("dt"),
            .step         = static_cast<std::size_t>(db->getInteger("step")),
            .time         = db->getDouble("time"),
            .compensation = db->getDouble("compensation"),
        };
    }

private:
    core::ITimeStamper const& stamper_;
};

} // namespace PHARE::simulator

#endif /* PHARE_SIMULATOR_TIME_STAMPER_RESTART_HPP */
