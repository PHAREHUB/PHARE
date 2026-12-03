#ifndef PHARE_AMR_LEVEL_INITIALIZER_MAKER_IMPL_HPP
#define PHARE_AMR_LEVEL_INITIALIZER_MAKER_IMPL_HPP

#include "amr/level_initializer/hybrid_level_initializer.hpp"
#include "amr/level_initializer/level_initializer_maker.hpp"
#include "amr/level_initializer/mhd_level_initializer.hpp"

#include <memory>
#include <string>
#include <type_traits>

namespace PHARE::solver
{

template<typename Initializer, typename AMRTypes>
std::unique_ptr<LevelInitializer<AMRTypes>>
try_make_level_initializer(std::string const& modelName, initializer::PHAREDict const& dict)
{
    if (modelName != Initializer::model_type::model_name)
        return {};
    if constexpr (std::is_constructible_v<Initializer, initializer::PHAREDict const&>)
        return std::make_unique<Initializer>(dict);
    else
        return std::make_unique<Initializer>();
}

} // namespace PHARE::solver

#endif // PHARE_AMR_LEVEL_INITIALIZER_MAKER_IMPL_HPP
