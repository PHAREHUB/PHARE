#ifndef DIAGNOSTIC_DIAGNOSTICS_IMPL_HPP
#define DIAGNOSTIC_DIAGNOSTICS_IMPL_HPP

#include "diagnostic/diagnostics.hpp"

#if PHARE_HAS_HIGHFIVE

#include "diagnostic/diagnostic_model_view.hpp"

#include "diagnostic/detail/h5writer.hpp"
#include "diagnostic/detail/vtkh5_writer.hpp"

namespace PHARE::diagnostic
{

template<typename Hierarchy, typename Model>
std::unique_ptr<IDiagnosticsManager>
make_phareh5_diagnostics_manager(Hierarchy& hier, Model& model, initializer::PHAREDict const& dict)
{
    using ModelView_t = ModelView<Hierarchy, Model>;
    return DiagnosticsManager<h5::H5Writer<ModelView_t>>::make_unique(hier, model, dict);
}

template<typename Hierarchy, typename Model>
std::unique_ptr<IDiagnosticsManager>
make_pharevtkhdf_diagnostics_manager(Hierarchy& hier, Model& model,
                                     initializer::PHAREDict const& dict)
{
    using ModelView_t = ModelView<Hierarchy, Model>;
    return DiagnosticsManager<vtkh5::H5Writer<ModelView_t>>::make_unique(hier, model, dict);
}

} // namespace PHARE::diagnostic

#endif // PHARE_HAS_HIGHFIVE

#endif // DIAGNOSTIC_DIAGNOSTICS_IMPL_HPP
