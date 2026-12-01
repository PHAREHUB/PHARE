#ifndef CORE_NUMERICS_RECONSTRUCTION_CONSTANT_HPP
#define CORE_NUMERICS_RECONSTRUCTION_CONSTANT_HPP

#include "core/numerics/reconstructions/stencil.hpp"
#include <utility>

namespace PHARE::core
{
template<typename GridLayout, typename SlopeLimiter = void>
class ConstantReconstruction
{
public:
    static constexpr auto nghosts = 1;

    // lower and upper face values of the centre cell of a 2 * (nghosts - 1) + 1 stencil
    static auto faces_of(auto const& u) { return std::make_pair(u[0], u[0]); }
};

} // namespace PHARE::core
#endif
