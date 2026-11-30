#ifndef PHARE_TAGGER_FACTORY_HPP
#define PHARE_TAGGER_FACTORY_HPP

#include "core/def.hpp"

#include "amr/physical_models/mhd_model.hpp"
#include "amr/physical_models/hybrid_model.hpp"

#include "initializer/data_provider.hpp"

#include "tagger.hpp"
#include "concrete_tagger.hpp"
#include "default_tagger_strategy.hpp"
#include "gradient_scale_tagger_strategy.hpp"
#include "lohner_per_direction_tagger_strategy.hpp"
#include "lohner_cross_derivatives_tagger_strategy.hpp"

#include <string>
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

template<typename Model>
std::unique_ptr<Tagger<typename Model::amr_types>>
TaggerFactory<Model>::make(PHARE::initializer::PHAREDict const& dict)
{
    using HT  = ConcreteTagger<Model>;
    using HTS = DefaultTaggerStrategy<Model>;
    using LPD = LohnerPerDirectionTaggerStrategy<Model>;
    using LCD = LohnerCrossDerivativesTaggerStrategy<Model>;
    using GS  = GradientScaleTaggerStrategy<Model>;

    if constexpr (solver::is_hybrid_model_v<Model>)
    {
        std::string const methodName = dict["hybrid_method"];
        int const denoise            = cppdict::get_value(dict, "hybrid_denoise", 0);

        if (methodName == "default")
            return std::make_unique<HT>(std::make_unique<HTS>(dict), denoise);
        if (methodName == "lohner-per-direction")
            return std::make_unique<HT>(std::make_unique<LPD>(dict), denoise);
        if (methodName == "lohner-cross-derivatives")
            return std::make_unique<HT>(std::make_unique<LCD>(dict), denoise);
        if (methodName == "gradient-scale")
            return std::make_unique<HT>(std::make_unique<GS>(dict), denoise);
    }
    else if constexpr (solver::is_mhd_model_v<Model>)
    {
        std::string const methodName = dict["mhd_method"];
        int const denoise            = cppdict::get_value(dict, "mhd_denoise", 0);

        if (methodName == "default")
            return std::make_unique<HT>(std::make_unique<HTS>(dict), denoise);
        if (methodName == "lohner-per-direction")
            return std::make_unique<HT>(std::make_unique<LPD>(dict), denoise);
        if (methodName == "lohner-cross-derivatives")
            return std::make_unique<HT>(std::make_unique<LCD>(dict), denoise);
        if (methodName == "gradient-scale")
            return std::make_unique<HT>(std::make_unique<GS>(dict), denoise);
    }
    else
        static_assert(core::dependent_false_v<Model>);

    return nullptr;
}


} // namespace PHARE::amr


#endif
