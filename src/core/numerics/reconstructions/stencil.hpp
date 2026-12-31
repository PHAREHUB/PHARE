#ifndef CORE_NUMERICS_RECONSTRUCTIONS_STENCIL_HPP
#define CORE_NUMERICS_RECONSTRUCTIONS_STENCIL_HPP

#include "core/def.hpp"
#include "core/utilities/fixed_fma.hpp"

#include <array>
#include <cstddef>

namespace PHARE::core
{
// Reconstruction::faces_of for n consecutive cells of a contiguous line, the stencil running
// with `stride` through `u`, in a loop the compiler can vectorise.
// `lower` and `upper` must not overlap `u` or each other. Without the pragma gcc 14 leaves the
// WENO-Z loop scalar, about 4 times slower.
template<typename Reconstruction>
void cell_faces_span(double const* u, std::ptrdiff_t const stride, int const n, double* lower,
                     double* upper)
{
    constexpr int w = Reconstruction::nghosts - 1;
    PHARE_VECTORIZE_IVDEP
    for (int k = 0; k < n; ++k)
    {
        std::array<FixedFma<double>, 2 * w + 1> s;
        for (int m = 0; m < 2 * w + 1; ++m)
            s[m] = fixed_fma(u[k + (m - w) * stride]);
        auto const [l, up] = Reconstruction::faces_of(s);
        lower[k]           = raw(l);
        upper[k]           = raw(up);
    }
}
} // namespace PHARE::core

#endif
