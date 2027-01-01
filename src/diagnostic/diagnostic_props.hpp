#ifndef DIAGNOSTIC_DAO_HPP
#define DIAGNOSTIC_DAO_HPP

#include "core/def.hpp"
#include "core/utilities/meta/type_meta.hpp"

#include <string>
#include <type_traits>
#include <vector>
#include <cstddef>

#include "dict.hpp"

namespace PHARE::diagnostic
{
struct DiagnosticProperties
{
    // Types limited to actual need, no harm to modify
    using Params         = cppdict::Dict<std::size_t>;
    using FileAttributes = cppdict::Dict<std::string, double>;

    std::vector<double> writeTimestamps, computeTimestamps, elapsedTimestamps;
    std::string type, quantity;

    Params params{}; // supports arbitrary values for specific diagnostic writers
                     // for instance "flushEvery" for H5 file writers

    NO_DISCARD auto& operator[](std::string const& paramKey) { return params[paramKey]; }

    template<typename T>
    NO_DISCARD auto const& param(std::string const& paramKey) const
    {
        return params[paramKey].template to<T>();
    }

    void forward_file_attribute(std::string const& key, auto& dict_node);

    std::size_t nAttributes = 0, dumpIdx = 0;
    FileAttributes fileAttributes{};
};

template<typename... Ts0>
void forward_to_file_attributes(cppdict::Dict<Ts0...>& dst, std::string const& key, auto& dict_node)
{
    std::visit(
        [&](auto const& val) {
            using Type = std::decay_t<decltype(val)>;
            if constexpr (core::is_any_of<Type, Ts0...>())
                dst[key] = val;
        },
        dict_node.data);
}

void DiagnosticProperties::forward_file_attribute(std::string const& key, auto& dict_node)
{
    forward_to_file_attributes(fileAttributes, key, dict_node);
}


// the ion momentum tensors, which the time loop does not compute: their outputs compute them when
// written, only when all levels are at the same time (amr::HybridLazyMoments)
NO_DISCARD inline bool isLazyFluidQuantity(DiagnosticProperties const& diagnostic)
{
    return diagnostic.type == "fluid" and diagnostic.quantity.ends_with("/momentum_tensor");
}


// the ion moments that the time loop computes from the ions before their redraw under a finer
// level: their outputs compute them again there (amr::HybridLazyMoments). Not the total charge
// density and charge flux, which are coarsened from the finer level
NO_DISCARD inline bool isDepositedBeforeRedraw(DiagnosticProperties const& diagnostic)
{
    auto const& quantity = diagnostic.quantity;
    bool const isOfPopulation
        = quantity.starts_with("/ions/pop/") and not isLazyFluidQuantity(diagnostic);
    return diagnostic.type == "fluid"
           and (isOfPopulation or quantity == "/ions/mass_density"
                or quantity == "/ions/bulkVelocity");
}



} // namespace PHARE::diagnostic

#endif // DIAGNOSTIC_DAO_HPP
