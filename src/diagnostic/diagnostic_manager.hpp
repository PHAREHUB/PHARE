#ifndef PHARE_DIAGNOSTIC_MANAGER_HPP_
#define PHARE_DIAGNOSTIC_MANAGER_HPP_

#include "amr/physical_models/hybrid_model.hpp"
#include "amr/physical_models/mhd_model.hpp"

#include "core/def.hpp"
#include "core/logger.hpp"
#include "core/utilities/meta/type_meta.hpp"

#include "diagnostic/diagnostic_props.hpp"

#include "initializer/data_provider.hpp"

#include "mpi/mpi_utils.hpp"

#include <map>
#include <memory>
#include <stdexcept>
#include <utility>

namespace PHARE::diagnostic
{
enum class Mode { LIGHT, FULL };



template<typename DiagManager>
void registerDiagnostics(DiagManager& dMan, initializer::PHAREDict const& diagsParams)
{
    auto const diagTypes = []() {
        using Model = DiagManager::Model_t;

        if constexpr (solver::is_hybrid_model_v<Model>)
            return std::vector<std::string>{"fluid", "electromag", "particle", "meta", "info"};

        else if constexpr (solver::is_mhd_model_v<Model>)
            return std::vector<std::string>{"mhd", "meta", "electromag"};

        else
            static_assert(core::dependent_false_v<Model>, "Unsupported model type");

        throw std::runtime_error("registerDiagnostics: Shouldn't happen!");
    }();

    for (auto& diagType : diagTypes)
    {
        // several diags of the same type can be registeroed
        // corresponding to several blocks in user input
        // fluid0, fluid1, electromag0, electromag1, etc.
        std::size_t diagBlockID = 0;
        while (diagsParams.contains(diagType)
               && diagsParams[diagType].contains(diagType + std::to_string(diagBlockID)))
        {
            std::string const diagName = diagType + std::to_string(diagBlockID);
            dMan.addDiagDict(diagsParams[diagType][diagName]);
            ++diagBlockID;
        }
    }
}




class IDiagnosticsManager
{
public:
    virtual bool dump(double timeStamp, double timeStep)         = 0;
    virtual void dump_level(std::size_t level, double timeStamp) = 0;
    virtual void flush()                                         = 0;
    inline virtual ~IDiagnosticsManager();
};
IDiagnosticsManager::~IDiagnosticsManager() {}



template<typename Writer>
class DiagnosticsManager : public IDiagnosticsManager
{
public:
    using Model_t = Writer::Model_t;

    bool dump(double timeStamp, double timeStep) override;


    void dump_level(std::size_t level, double timeStamp) override;


    void flush() override { writer_->flush(); }


    DiagnosticsManager(std::unique_ptr<Writer>&& writer_ptr)
        : writer_{std::move(writer_ptr)}
    {
        if (!writer_)
            throw std::runtime_error("Error: DiagnosticsManager received null Writer");
    }


    template<typename Hierarchy, typename Model>
    NO_DISCARD static std::unique_ptr<DiagnosticsManager>
    make_unique(Hierarchy& hier, Model& model, initializer::PHAREDict const& dict)
    {
        auto dMan = std::make_unique<DiagnosticsManager>(Writer::make_unique(hier, model, dict));
        registerDiagnostics(*dMan, dict);
        return dMan;
    }


    DiagnosticsManager& addDiagDict(initializer::PHAREDict const& dict);


    DiagnosticsManager& addDiagDict(initializer::PHAREDict&& dict) { return addDiagDict(dict); }


    NO_DISCARD auto& diagnostics() const { return diagnostics_; }


    NO_DISCARD Writer& writer() { return *writer_.get(); }


    DiagnosticsManager(DiagnosticsManager const&)            = delete;
    DiagnosticsManager(DiagnosticsManager&&)                 = delete;
    DiagnosticsManager& operator=(DiagnosticsManager const&) = delete;
    DiagnosticsManager& operator=(DiagnosticsManager&&)      = delete;

private:
    // Returns true if nextTime < timeStamp + timeStep
    NO_DISCARD bool needsAction_(double const nextTime, double const timeStamp,
                                 double const timeStep) const
    {
        // casting to float to truncate double to avoid trailing imprecision
        return static_cast<float>(nextTime - timeStamp) < static_cast<float>(timeStep);
    }

    // Advances id such as times[id] is past timeStamp + timeStep. If there is no such time, id =
    // times.size() on return; returned value true if any encountered id needs action.
    NO_DISCARD bool needsActionAndAdvance_(std::vector<double> const& times, std::size_t& id,
                                           double const timeStamp, double const timeStep) const
    {
        bool acted = false;
        while (id < times.size() and needsAction_(times[id], timeStamp, timeStep))
        {
            acted = true;
            ++id;
        }
        return acted;
    }

    NO_DISCARD bool needsElapsedAction_(double const nextTime) const
    {
        return mpi::unix_timestamp_now() > nextTime;
    }

    NO_DISCARD bool needsWrite_(DiagnosticProperties& diag, double timeStamp, double timeStep)
    {
        auto const& diag_key     = diag.type + diag.quantity;
        auto& nextWriteTimestamp = nextWrite_[diag_key];
        auto& nextWriteElapsed   = nextWriteElapsed_[diag_key];

        auto const writeTimestampNow
            = needsActionAndAdvance_(diag.writeTimestamps, nextWriteTimestamp, timeStamp, timeStep);

        auto const writeElapsedNow
            = nextWriteElapsed < diag.elapsedTimestamps.size()
              and needsElapsedAction_(diag.elapsedTimestamps[nextWriteElapsed]);
        if (writeElapsedNow)
            ++nextWriteElapsed;

        return writeTimestampNow || writeElapsedNow;
    }


    NO_DISCARD bool needsCompute_(DiagnosticProperties& diag, double timeStamp, double timeStep)
    {
        return needsActionAndAdvance_(diag.computeTimestamps,
                                      nextCompute_[diag.type + diag.quantity], timeStamp, timeStep);
    }


    std::vector<DiagnosticProperties> diagnostics_;
    std::unique_ptr<Writer> writer_;
    std::map<std::string, std::size_t> nextCompute_;
    std::map<std::string, std::size_t> nextWrite_;
    std::map<std::string, std::size_t> nextWriteElapsed_;
    bool lazySkipLogged_ = false;

    std::time_t const start_time_{mpi::unix_timestamp_now()};
};



template<typename Writer>
DiagnosticsManager<Writer>&
DiagnosticsManager<Writer>::addDiagDict(initializer::PHAREDict const& diagParams)
{
    auto& diagProps           = diagnostics_.emplace_back(DiagnosticProperties{});
    diagProps.type            = diagParams["type"].template to<std::string>();
    diagProps.quantity        = diagParams["quantity"].template to<std::string>();
    diagProps.writeTimestamps = diagParams["write_timestamps"].template to<std::vector<double>>();

    if (diagParams.contains("elapsed_timestamps"))
    {
        diagProps.elapsedTimestamps
            = diagParams["elapsed_timestamps"].template to<std::vector<double>>();
        for (auto& time : diagProps.elapsedTimestamps)
            time += start_time_; // expected for comparison later
    }

    diagProps["flush_every"] = diagParams["flush_every"].template to<std::size_t>();

    diagProps.computeTimestamps
        = diagParams["compute_timestamps"].template to<std::vector<double>>();

    diagProps.nAttributes = diagParams["n_attributes"].template to<std::size_t>();
    for (std::size_t i = 0; i < diagProps.nAttributes; ++i)
    {
        std::string const idx = std::to_string(i);
        std::string const key = diagParams["attribute_" + idx + "_key"];
        diagProps.forward_file_attribute(key, diagParams["attribute_" + idx + "_value"]);
    }

    return *this;
}


// writes one level, at any point of a step (levels may be at different times): the fluid
// quantities computed only when written (isLazyFluidQuantity) cannot be computed there and are
// not written, so their files have no data at that time rather than stale data
template<typename Writer>
void DiagnosticsManager<Writer>::dump_level(std::size_t level, double timeStamp)
{
    std::vector<DiagnosticProperties*> activeDiagnostics;
    std::string skipped;

    for (auto& diag : diagnostics_)
    {
        if (isLazyFluidQuantity(diag))
            skipped += " " + diag.quantity;
        else
            activeDiagnostics.emplace_back(&diag);
    }

    if (!skipped.empty() and !lazySkipLogged_)
    {
        PHARE_LOG_LINE_STR("dump_level at t=" + std::to_string(timeStamp)
                           + " (and later ones): not written, they are computed only when all "
                             "levels are at the same time:"
                           + skipped);
        lazySkipLogged_ = true;
    }

    writer_->dump_level(level, activeDiagnostics, timeStamp);
}


template<typename Writer>
bool DiagnosticsManager<Writer>::dump(double timeStamp, double timeStep)
{
    std::vector<DiagnosticProperties*> activeDiagnostics;
    for (auto& diag : diagnostics_)
    {
        // every write computes first, whatever triggered it (timestamp or elapsed time): some
        // quantities are computed only when written (isLazyFluidQuantity)
        bool const compute = needsCompute_(diag, timeStamp, timeStep);
        bool const write   = needsWrite_(diag, timeStamp, timeStep);
        if (compute or write)
            writer_->getDiagnosticWriterForType(diag.type)->compute(diag);
        if (write)
            activeDiagnostics.emplace_back(&diag);
    }

    if (activeDiagnostics.size() > 0)
    {
        PHARE_LOG_SCOPE(1, "DiagnosticsManager::dump");
        writer_->dump(activeDiagnostics, timeStamp);
    }

    return activeDiagnostics.size() > 0;
}

} // namespace PHARE::diagnostic

#endif /* PHARE_DIAGNOSTIC_MANAGER_HPP_ */
