#ifndef PHARE_REFINEMENT_CONFIG_HPP
#define PHARE_REFINEMENT_CONFIG_HPP

#include "initializer/data_provider.hpp"
#include "amr/data/field/refine/field_refiner_kernel.hpp"
#include "amr/data/field/refine/sweep_field_refiner.hpp"

#include <optional>
#include <stdexcept>
#include <string>

namespace PHARE::amr
{

/**
 * @brief Runtime selection of the field-refinement order and slope limiter.
 *
 * The refine-op members of the messengers are built from the runtime kernels
 * (makeRefineKernel / makeMagneticRefineKernel), whose stencil is selected by this order and
 * limiter. FieldRefinementOrder::Linear (order 2) is the only supported order for now; this struct
 * is the extension point for higher orders. Not to be confused with RefinementParams, the
 * particle split-operator template parameter of MessengerFactory / HybridHybridMessengerStrategy.
 */
struct RefinementConfig
{
    FieldRefinementOrder order = FieldRefinementOrder::Linear;
    RefinementLimiter limiter{};

    //! Read the optional field-refinement selection from the dict. Absent "AMR"/"refinement"/
    //! "order" nodes at any level of the path ⇒ the RefinementConfig default order. Only order 2
    //! (Linear) is supported; this is the one place a raw dict value is validated against it.
    //! "limiter" and "limiter_param" are optional too: absent, the refinement is unlimited. A
    //! parameter the limiter does not accept is rejected here (checkLimiterParameter).
    RefinementConfig static FROM(PHARE::initializer::PHAREDict const& dict)
    {
        PHARE::amr::RefinementConfig config;
        auto const rawOrder = cppdict::get_value(dict, "simulation/AMR/refinement/order", int{2});
        if (rawOrder != 2)
            throw std::runtime_error("unsupported field refinement order: "
                                     + std::to_string(rawOrder) + " (only 2 is supported)");
        config.order = static_cast<FieldRefinementOrder>(rawOrder);

        std::string const root = "simulation/AMR/refinement/";
        if (auto const name = optional_<std::string>(dict, root + "limiter"))
            config.limiter.rule = limiterFromName(*name);
        config.limiter.param = optional_<double>(dict, root + "limiter_param");
        checkLimiterParameter(config.limiter);

        return config;
    }

private:
    template<typename T>
    static std::optional<T> optional_(PHARE::initializer::PHAREDict const& dict,
                                      std::string const& path)
    {
        if (auto leaf = cppdict::get(cppdict::detail::split_string(path), 0, dict))
            return leaf->template to<T>();
        return std::nullopt;
    }
};

} // namespace PHARE::amr

#endif
