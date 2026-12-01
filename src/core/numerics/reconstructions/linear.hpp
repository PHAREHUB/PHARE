#ifndef CORE_NUMERICS_RECONSTRUCTION_LINEAR_HPP
#define CORE_NUMERICS_RECONSTRUCTION_LINEAR_HPP

#include "core/numerics/slope_limiters/van_leer.hpp"
#include "core/numerics/reconstructions/stencil.hpp"
#include <utility>

namespace PHARE::core
{
template<typename GridLayout, typename SlopeLimiter = VanLeerLimiter>
class LinearReconstruction
{
public:
    static constexpr auto nghosts = 2;

    // lower and upper face values of the centre cell of a 2 * (nghosts - 1) + 1 stencil
    static auto faces_of(auto const& u)
    {
        auto const Di = linear_slope_(u[0], u[1], u[2]);

        return std::make_pair(u[1] - 0.5 * Di, u[1] + 0.5 * Di);
    }

private:
    static auto linear_slope_(auto ul, auto u, auto ur)
    {
        auto const Dil = (u - ul);
        auto const Dir = (ur - u);

        return SlopeLimiter::limit(Dil, Dir);
    }
};

} // namespace PHARE::core

#endif
