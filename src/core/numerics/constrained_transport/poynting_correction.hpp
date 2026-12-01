#ifndef PHARE_CORE_NUMERICS_CONSTRAINED_TRANSPORT_POYNTING_CORRECTION_HPP
#define PHARE_CORE_NUMERICS_CONSTRAINED_TRANSPORT_POYNTING_CORRECTION_HPP

#include "core/utilities/meta/for_N.hpp"
#include "core/utilities/index/index.hpp"
#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/data/vecfield/vecfield_component.hpp"
#include "core/numerics/constrained_transport/upwind_edge_b.hpp"

namespace PHARE::core
{
template<typename GridLayout, template<typename> typename Reconstruction>
class PoyntingCorrection
{
    constexpr static auto dimension = GridLayout::dimension;
    using Scalar                    = GridLayout::Scalar;
    using EdgeB_t                   = UpwindEdgeB<GridLayout, Reconstruction>;

public:
    explicit PoyntingCorrection(GridLayout const& layout)
        : layout_{layout}
    {
    }

    void operator()(auto const& ct_state, auto const& state, auto& fluxes) const
    {
        // Apply Poynting flux correction to energy: ∂E/∂t -= ∇·(E×B)
        // Because E from CT includes resistive (ηJ) and hyper-resistive terms, E×B
        // automatically captures the resistive Poynting flux.
        for_N<dimension>([&](auto i) {
            constexpr auto direction = static_cast<Direction>(i());

            layout_.evalOnBox(fluxes.template expose_centering<direction>(), [&](auto&... indices) {
                auto& F_Etot = fluxes.template get_dir<direction>({indices...}).Etot();
                poynting_energy_flux_<direction>(ct_state, state.E, state.B,
                                                 MeshIndex<dimension>{indices...}, F_Etot);
            });
        });
    }

private:
    template<auto direction>
    void poynting_energy_flux_(auto const& ct_state, auto const& E, auto const& B,
                               MeshIndex<dimension> const& index, auto& F_Etot) const
    {
        // Magnetic energy flux through the face: S.n = (E x B).n. Since S_i = eps_ijk E_j B_k,
        // a face never needs its own E component, which leaves exactly two products per face.

        auto const& Ex = E(Component::X);
        auto const& Ey = E(Component::Y);
        auto const& Ez = E(Component::Z);

        if constexpr (direction == Direction::X)
        {
            auto const EzBy = GridLayout::template project<Scalar::Ez, Scalar::Bx>(
                [&](auto const& i) {
                    return Ez(i) * EdgeB_t::template at<Component::Z, Component::Y>(ct_state, B, i);
                },
                index);
            auto const EyBz = GridLayout::template project<Scalar::Ey, Scalar::Bx>(
                [&](auto const& i) {
                    return Ey(i) * EdgeB_t::template at<Component::Y, Component::Z>(ct_state, B, i);
                },
                index);

            F_Etot += EyBz - EzBy;
        }
        else if constexpr (direction == Direction::Y)
        {
            auto const EzBx = GridLayout::template project<Scalar::Ez, Scalar::By>(
                [&](auto const& i) {
                    return Ez(i) * EdgeB_t::template at<Component::Z, Component::X>(ct_state, B, i);
                },
                index);
            auto const ExBz = GridLayout::template project<Scalar::Ex, Scalar::By>(
                [&](auto const& i) {
                    return Ex(i) * EdgeB_t::template at<Component::X, Component::Z>(ct_state, B, i);
                },
                index);

            F_Etot += EzBx - ExBz;
        }
        else if constexpr (direction == Direction::Z)
        {
            auto const ExBy = GridLayout::template project<Scalar::Ex, Scalar::Bz>(
                [&](auto const& i) {
                    return Ex(i) * EdgeB_t::template at<Component::X, Component::Y>(ct_state, B, i);
                },
                index);
            auto const EyBx = GridLayout::template project<Scalar::Ey, Scalar::Bz>(
                [&](auto const& i) {
                    return Ey(i) * EdgeB_t::template at<Component::Y, Component::X>(ct_state, B, i);
                },
                index);

            F_Etot += ExBy - EyBx;
        }
    }

    GridLayout layout_;
};

} // namespace PHARE::core

#endif
