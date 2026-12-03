#ifndef PHARE_AMR_LEVEL_INITIALIZER_MAKER_HPP
#define PHARE_AMR_LEVEL_INITIALIZER_MAKER_HPP

#include "amr/level_initializer/level_initializer.hpp"

#include "initializer/data_provider.hpp"

#include <memory>
#include <string>

namespace PHARE::solver
{

template<typename HybridModel>
class HybridLevelInitializer;

template<typename MHDModel>
class MHDLevelInitializer;

template<typename Initializer, typename AMRTypes>
std::unique_ptr<LevelInitializer<AMRTypes>>
try_make_level_initializer(std::string const& modelName, initializer::PHAREDict const& dict);

} // namespace PHARE::solver

#endif // PHARE_AMR_LEVEL_INITIALIZER_MAKER_HPP
