#ifndef PHARE_AMR_DATA_PARTICLES_REFINE_REFINED_PARTICLE_COUNTS_HPP
#define PHARE_AMR_DATA_PARTICLES_REFINE_REFINED_PARTICLE_COUNTS_HPP

#include <array>
#include <cstddef>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <variant>

#include "core/utilities/meta/constexprifier.hpp"

namespace PHARE::amr
{
template<std::size_t dim, std::size_t interp>
constexpr auto refinedParticleCounts()
{
    static_assert(dim >= 1 and dim <= 3 and interp >= 1 and interp <= 3);

    if constexpr (dim == 1)
    {
        if constexpr (interp == 1)
            return std::array<std::size_t, 2>{2, 3};
        else if constexpr (interp == 2)
            return std::array<std::size_t, 3>{2, 3, 4};
        else
            return std::array<std::size_t, 4>{2, 3, 4, 5};
    }
    else if constexpr (dim == 2)
    {
        if constexpr (interp == 1)
            return std::array<std::size_t, 4>{4, 5, 8, 9};
        else if constexpr (interp == 2)
            return std::array<std::size_t, 5>{4, 5, 8, 9, 16};
        else
            return std::array<std::size_t, 5>{4, 5, 8, 9, 25};
    }
    else
        return std::array<std::size_t, 3>{6, 12, 27};
}


constexpr std::size_t defaultNbrRefinedParts(std::size_t const dim,
                                             [[maybe_unused]] std::size_t const interp)
{
    if (dim == 1)
        return refinedParticleCounts<1, 1>().front();
    if (dim == 2)
        return refinedParticleCounts<2, 1>().front();
    return refinedParticleCounts<3, 1>().front();
}


template<std::size_t dim, std::size_t interp>
struct RefinedParticleCount
{
    std::size_t value;
};

} // namespace PHARE::amr


namespace PHARE::core
{
template<std::size_t dim, std::size_t interp>
struct ConstexprLift<amr::RefinedParticleCount<dim, interp>>
{
    static constexpr auto counts = amr::refinedParticleCounts<dim, interp>();

    static auto lift(amr::RefinedParticleCount<dim, interp> const& count)
    {
        return lift_(count.value, std::make_index_sequence<counts.size()>{});
    }

private:
    template<std::size_t... Is>
    using Variant = std::variant<std::integral_constant<std::size_t, counts[Is]>...>;

    template<std::size_t... Is>
    static Variant<Is...> lift_(std::size_t const value, std::index_sequence<Is...>)
    {
        Variant<Is...> result;
        if (((value == counts[Is]
                  ? (result = std::integral_constant<std::size_t, counts[Is]>{}, true)
                  : false)
             or ...))
            return result;

        std::ostringstream allowed;
        for (std::size_t i = 0; i < counts.size(); ++i)
            allowed << (i ? ", " : "") << counts[i];

        throw std::runtime_error("refined particle count " + std::to_string(value)
                                 + " is not implemented for dimension " + std::to_string(dim)
                                 + " and interpolation order " + std::to_string(interp)
                                 + ", allowed: " + allowed.str());
    }
};

} // namespace PHARE::core

#endif
