#ifndef PHARE_TAGGER_FACTORY_HPP
#define PHARE_TAGGER_FACTORY_HPP

#include "core/def.hpp"

#include "initializer/data_provider.hpp"

#include "tagger.hpp"

#include <memory>

namespace PHARE::amr
{
template<typename Model>
class TaggerFactory
{
public:
    TaggerFactory() = delete;

    NO_DISCARD static std::unique_ptr<Tagger<typename Model::amr_types>>
    make(PHARE::initializer::PHAREDict const& dict);
};

} // namespace PHARE::amr


#endif
