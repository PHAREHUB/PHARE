#ifndef PHARE_CORE_NUMERICS_CONSTRAINED_TRANSPORT_HALL_FACE_PAIR_HPP
#define PHARE_CORE_NUMERICS_CONSTRAINED_TRANSPORT_HALL_FACE_PAIR_HPP

#include "core/utilities/index/index.hpp"
#include "core/utilities/point/point.hpp"
#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/data/vecfield/vecfield_component.hpp"

#include <cstdint>

namespace PHARE::core
{
/**
 * @brief Fourth-order face-pair Hall field "F12", point value on the Yee edges.
 *
 *   W(a,b)  = I4_c[J_a] · B_b / I4_b[ρ]                           (on the face holding B_b)
 *   E_c     = I4_a[W(a,b)] - I4_b[W(b,a)]                         ((c, a, b) cyclic)
 *
 * J, B and ρ are point values, J the current of AmperePV. The two products of a B_b face enter
 * Σ_edges E·J with opposite signs, so the sum vanishes: the Hall field does no work on the
 * discrete magnetic energy (see AmperePV).
 *
 * Reach (ghost layers, G = 6): J is valid on the ghost box shrunk by 2, so E is on the ghost box
 * shrunk by 4: 2 nodes beyond the physical box across its edge and 1.5 cells along it, which is
 * what CT (own axis + 1) and the point-value Etot flux (faces grown 1, 4-point edge -> face) read.
 */
template<typename GridLayout>
class HallFacePairO4
{
    constexpr static auto dimension = GridLayout::dimension;

public:
    static constexpr std::uint32_t field_shrink = 4;

    explicit HallFacePairO4(GridLayout const& layout)
        : layout_{layout}
    {
    }

    void operator()(auto const& J, auto const& B, auto const& rho, auto& E) const
    {
        Point const amount{ConstArray<std::uint32_t, dimension>(field_shrink)};
        layout_.evalOnShrinkedGhostBox(E(Component::X), amount, [&](auto const&... args) {
            E(Component::X)(args...) = edge_<0, 1, 2>(J, B, rho, {args...});
        });
        layout_.evalOnShrinkedGhostBox(E(Component::Y), amount, [&](auto const&... args) {
            E(Component::Y)(args...) = edge_<1, 2, 0>(J, B, rho, {args...});
        });
        layout_.evalOnShrinkedGhostBox(E(Component::Z), amount, [&](auto const&... args) {
            E(Component::Z)(args...) = edge_<2, 0, 1>(J, B, rho, {args...});
        });
    }

private:
    template<std::size_t dir, InterpDir interp>
    static double interp4_(auto&& f, MeshIndex<dimension> const& idx)
    {
        constexpr auto wps = directionalInterp<dimension, dir, interp, 4>();
        double r           = 0.;
        for (auto const& wp : wps)
            r += wp.coef * f(idx + wp.indexes);
        return r;
    }

    // W(a,b) on the face holding B_b: J_a moved along c, times B_b over ρ moved along b
    template<std::size_t c, std::size_t a, std::size_t b>
    static double product_(auto const& J, auto const& B, auto const& rho,
                           MeshIndex<dimension> const& face)
    {
        auto const& Ja       = J(static_cast<Component>(a));
        auto const& Bb       = B(static_cast<Component>(b));
        auto const jOnFace   = interp4_<c, InterpDir::PrimalToDual>(Ja, face);
        auto const rhoOnFace = interp4_<b, InterpDir::DualToPrimal>(rho, face);
        return jOnFace * Bb(face) / rhoOnFace;
    }

    // E_c = I4_a[W(a,b)] - I4_b[W(b,a)], (c, a, b) cyclic
    template<std::size_t c, std::size_t a, std::size_t b>
    static double edge_(auto const& J, auto const& B, auto const& rho,
                        MeshIndex<dimension> const& edge)
    {
        auto const Wab = [&](auto const& face) {
            return product_<c, a, b>(J, B, rho, MeshIndex<dimension>{face});
        };
        auto const Wba = [&](auto const& face) {
            return product_<c, b, a>(J, B, rho, MeshIndex<dimension>{face});
        };
        return interp4_<a, InterpDir::DualToPrimal>(Wab, edge)
               - interp4_<b, InterpDir::DualToPrimal>(Wba, edge);
    }

    GridLayout layout_;
};

} // namespace PHARE::core

#endif
