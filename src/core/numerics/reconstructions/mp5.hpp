#ifndef CORE_NUMERICS_RECONSTRUCTION_MP5_HPP
#define CORE_NUMERICS_RECONSTRUCTION_MP5_HPP

#include "core/def.hpp"
#include "core/numerics/slope_limiters/min_mod.hpp"
#include "core/numerics/reconstructions/stencil.hpp"
#include <algorithm>
#include <utility>

namespace PHARE::core
{
template<typename GridLayout, typename SlopeLimiter = void>
class MP5Reconstruction
{
public:
    static constexpr auto nghosts = 3;

    // lower and upper face values of the centre cell of a 2 * (nghosts - 1) + 1 stencil
    PHARE_ALWAYS_INLINE static auto faces_of(auto const& u)
    {
        return std::make_pair(recons_mp5_R_(u[0], u[1], u[2], u[3], u[4]),
                              recons_mp5_L_(u[0], u[1], u[2], u[3], u[4]));
    }

private:
    PHARE_ALWAYS_INLINE static auto recons_mp5_L_(auto ull, auto ul, auto u, auto ur, auto urr)
    {
        return recons_mp5_impl_(ull, ul, u, ur, urr);
    }

    PHARE_ALWAYS_INLINE static auto recons_mp5_R_(auto ull, auto ul, auto u, auto ur, auto urr)
    {
        return recons_mp5_impl_(urr, ur, u, ul, ull);
    }

    PHARE_ALWAYS_INLINE static auto recons_mp5_impl_(auto const v_m2, auto const v_m1, auto const u,
                                                     auto const v_p1, auto const v_p2)
    {
        static constexpr auto alpha = 4.;
        auto const fi1_2   = (2. * v_m2 - 13. * v_m1 + 47. * u + 27. * v_p1 - 3. * v_p2) / 60.;
        auto const Dil     = u - v_m1;
        auto const Dir     = v_p1 - u;
        auto const fMP     = u + MinModLimiter::limit(Dir, alpha * Dil);
        auto const fUL     = u + alpha * Dil;
        auto const di      = Dir - Dil;
        auto const dir     = (v_p2 - v_p1) - Dir;
        auto const d4i1_2  = MinModLimiter::limit(4. * di - dir, 4. * dir - di, di, dir);
        auto const fMD     = (u + v_p1) / 2. - d4i1_2 / 2.;
        auto const dil     = Dil - (v_m1 - v_m2);
        auto const d4im1_2 = MinModLimiter::limit(4. * dil - di, 4. * di - dil, dil, di);
        auto const fLC     = u + Dil / 2. + (4. / 3.) * d4im1_2;
        auto const fmin
            = std::max(min_(raw(u), raw(v_p1), raw(fMD)), min_(raw(u), raw(fUL), raw(fLC)));
        auto const fmax
            = std::min(max_(raw(u), raw(v_p1), raw(fMD)), max_(raw(u), raw(fUL), raw(fLC)));

        // limited ? clamp(fi1_2, fmin, fmax) : fi1_2. Both bounds are compared whatever `limited`:
        // under a single select GCC moves their computation into its branch, and the loop over the
        // faces does not vectorise.
        bool const limited  = !((fi1_2 - u) * (fi1_2 - fMP) < 0.0); // true for a NaN, unlike >=
        double const value  = raw(fi1_2);
        bool const below    = value < fmin;
        bool const above    = fmax < (below ? fmin : value);
        double const lifted = (below & limited) ? fmin : value;
        return (above & limited) ? fmax : lifted;
    }

    PHARE_ALWAYS_INLINE static double min_(double const a, double const b, double const c)
    {
        double const m = b < a ? b : a;
        return c < m ? c : m;
    }

    PHARE_ALWAYS_INLINE static double max_(double const a, double const b, double const c)
    {
        double const m = a < b ? b : a;
        return m < c ? c : m;
    }
};

} // namespace PHARE::core

#endif
