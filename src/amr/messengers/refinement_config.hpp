#ifndef PHARE_REFINEMENT_CONFIG_HPP
#define PHARE_REFINEMENT_CONFIG_HPP

#include "initializer/data_provider.hpp"
#include "amr/data/field/refine/field_refiner_kernel.hpp"

#include <string>

namespace PHARE::amr
{

/**
 * @brief The field-refinement order and slope limiter the messengers build their refine-ops with.
 *
 * The refine-op members of the messengers are built from the runtime kernels
 * (makeRefineKernel / makeMagneticRefineKernel), whose stencil is selected by this order and
 * limiter. The order follows the compiled MHD order (refinementConfigFor), it is not an input; the
 * limiter is one (limiterFROM). Not to be confused with RefinementParams, the particle
 * split-operator template parameter of MessengerFactory and HybridHybridMessengerStrategy.
 */
struct RefinementConfig
{
    FieldRefinementOrder order = FieldRefinementOrder::Linear;
    RefinementLimiter limiter{};

    //! The limiter of the dict. "limiter" and "limiter_param" are optional: absent, the refinement
    //! is unlimited. A parameter the limiter does not accept is rejected (RefinementLimiter).
    static RefinementLimiter limiterFROM(PHARE::initializer::PHAREDict const& dict)
    {
        std::string const root = "simulation/AMR/refinement/";
        auto const name        = cppdict::get_optional<std::string>(dict, root + "limiter");
        return RefinementLimiter{name ? limiterFromName(*name) : FieldRefinementLimiter::None,
                                 cppdict::get_optional<double>(dict, root + "limiter_param")};
    }
};

} // namespace PHARE::amr

#endif
