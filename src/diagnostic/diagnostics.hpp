#ifndef DIAGNOSTIC_DIAGNOSTICS_HPP
#define DIAGNOSTIC_DIAGNOSTICS_HPP

#include "core/def.hpp"
#include <memory>

#if !defined(PHARE_HAS_HIGHFIVE)
#error // PHARE_HAS_HIGHFIVE expected to be defined as bool
#endif

#if !defined(PHARE_DIAG_DOUBLES)
#define PHARE_DIAG_DOUBLES false
#endif


#include "hdf5/phare_hdf5.hpp"


#include "diagnostic_manager.hpp"

#include "dict.hpp"

#include <stdexcept>
#include <string>

namespace PHARE::diagnostic
{
struct NullOpDiagnosticsManager : public IDiagnosticsManager
{
    bool dump(double /*timeStamp*/, double /*timeStep*/) override
    {
        throw std::runtime_error("NOOP");
    }

    void dump_level(std::size_t /*level*/, double /*timestamp*/) override
    {
        throw std::runtime_error("NOOP");
    }

    void flush() override {} // no files
};

template<typename Hierarchy, typename Model>
std::unique_ptr<IDiagnosticsManager>
make_phareh5_diagnostics_manager(Hierarchy& hier, Model& model, initializer::PHAREDict const& dict);

template<typename Hierarchy, typename Model>
std::unique_ptr<IDiagnosticsManager>
make_pharevtkhdf_diagnostics_manager(Hierarchy& hier, Model& model,
                                     initializer::PHAREDict const& dict);

struct DiagnosticsManagerResolver
{
    template<typename Hierarchy, typename Model>
    NO_DISCARD static std::unique_ptr<IDiagnosticsManager>
    make_unique(Hierarchy& hier, Model& model, initializer::PHAREDict const& dict)
    {
#if PHARE_HAS_HIGHFIVE
        auto const format = cppdict::get_value(dict, "format", std::string{"phareh5"});

        if (format == "phareh5")
            return make_phareh5_diagnostics_manager(hier, model, dict);
        if (format == "pharevtkhdf")
            return make_pharevtkhdf_diagnostics_manager(hier, model, dict);
        throw std::runtime_error("DiagnosticsManagerResolver - unknown format " + format);
#else
        return std::make_unique<NullOpDiagnosticsManager>();
#endif
    }
};

} // namespace PHARE::diagnostic

#endif // DIAGNOSTIC_DIAGNOSTICS_HPP
