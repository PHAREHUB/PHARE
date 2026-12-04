#ifndef PHARE_CORE_NUMERICS_FINITE_VOLUME_EULER_HPP
#define PHARE_CORE_NUMERICS_FINITE_VOLUME_EULER_HPP


#include "core/def.hpp"
#include "core/utilities/constants.hpp"
#include "core/utilities/meta/for_N.hpp"
#include "core/utilities/index/index.hpp"
#include "core/data/grid/gridlayoutdefs.hpp"

#include <array>
#include <cstdint>
#include <type_traits>


namespace PHARE::core
{


template<typename GridLayout>
class FiniteVolumeEulerPerField
{
    constexpr static auto dimension = GridLayout::dimension;

public:
    FiniteVolumeEulerPerField(GridLayout const& layout, double const dt)
        : layout_{layout}
        , dt_{dt}
    {
    }

    template<typename Field, typename... Fluxes>
    void operator()(Field const& U, Field& Unew, Fluxes const&... fluxes) const
    {
        std::array<std::common_type_t<Fluxes...> const*, sizeof...(Fluxes)> const F{&fluxes...};

        update_(
            U, Unew,
            [&](std::size_t const d, MeshIndex<dimension> const& index) {
                return Line{&(*F[d])(index)};
            },
            fluxes...);
    }

    // as operator(), with the fluxes A_d + w B_d formed face by face (pairs {A_d, B_d})
    template<typename Field, typename... Pairs>
    void weighted(Field const& U, Field& Unew, double const w, Pairs const&... pairs) const
    {
        std::array<Field const*, sizeof...(Pairs)> const A{&pairs.first...};
        std::array<Field const*, sizeof...(Pairs)> const B{&pairs.second...};

        update_(
            U, Unew,
            [&](std::size_t const d, MeshIndex<dimension> const& index) {
                return WeightedLine{&(*A[d])(index), &(*B[d])(index), w};
            },
            pairs.first...);
    }

private:
    // the values of a flux on a line of faces
    struct Line
    {
        double const* F;
        double operator()(std::uint32_t const k) const { return F[k]; }
    };

    struct WeightedLine
    {
        double const* A;
        double const* B;
        double w;
        double operator()(std::uint32_t const k) const { return A[k] + B[k] * w; }
    };

    // Unew = U - dt div(F), lineAt(d, index) being the flux along d on the line starting at index
    // and centred being those fluxes' fields
    template<typename Field, typename... Fluxes>
    void update_(Field const& U, Field& Unew, auto const& lineAt, Fluxes const&... centred) const
    {
        constexpr auto nFluxes = sizeof...(Fluxes);
        std::array<std::array<QtyCentering, dimension>, nFluxes> const centerings{
            layout_.centering(centred.physicalQuantity())...};
        std::array<double, nFluxes> coefs;
        for (std::size_t d = 0; d < nFluxes; ++d)
            coefs[d] = dt_ * layout_.inverseMeshSize(static_cast<Direction>(d));

        // each flux F_d is read at the cell's index and at its next index along d
        layout_.evalOnSpans(Unew, [&](MeshIndex<dimension> const& first, std::uint32_t const n) {
            using FluxLine = decltype(lineAt(std::size_t{0}, first));
            std::array<FluxLine, nFluxes> here, next;
            for (std::size_t d = 0; d < nFluxes; ++d)
            {
                auto shifted = first;
                shifted[d]   = layout_.nextIndex(centerings[d][d], first[d]);
                here[d]      = lineAt(d, first);
                next[d]      = lineAt(d, shifted);
            }
            double const* u = &U(first);
            double* unew    = &Unew(first);

            PHARE_VECTORIZE_IVDEP
            for (std::uint32_t k = 0; k < n; ++k)
            {
                double v = u[k];
                for (std::size_t d = 0; d < nFluxes; ++d)
                    v = v - coefs[d] * (next[d](k) - here[d](k));
                unew[k] = v;
            }
        });
    }

    GridLayout layout_;
    double dt_;
};

} // namespace PHARE::core

#endif
