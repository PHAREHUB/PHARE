#ifndef CORE_NUMERICS_RECONSTRUCTIONS_STENCIL_HPP
#define CORE_NUMERICS_RECONSTRUCTIONS_STENCIL_HPP

#include <array>
#include <cstddef>

namespace PHARE::core
{
// distance between two neighbours along dimension d in a C-ordered array of this shape
std::ptrdiff_t stride_along(auto const& shape, std::size_t const d)
{
    std::ptrdiff_t stride = 1;
    for (std::size_t i = d + 1; i < shape.size(); ++i)
        stride *= shape[i];
    return stride;
}

// Reconstruction::faces_of for n consecutive cells of a contiguous line, the stencil running
// with `stride` through `u`, in a loop the compiler can vectorise
template<typename Reconstruction>
void cell_faces_line(double const* u, std::ptrdiff_t const stride, int const n, double* lower,
                     double* upper)
{
    constexpr int w = Reconstruction::nghosts - 1;
    for (int k = 0; k < n; ++k)
    {
        std::array<double, 2 * w + 1> s;
        for (int m = 0; m < 2 * w + 1; ++m)
            s[m] = u[k + (m - w) * stride];
        auto const [l, up] = Reconstruction::faces_of(s);
        lower[k]           = l;
        upper[k]           = up;
    }
}
} // namespace PHARE::core

#endif
