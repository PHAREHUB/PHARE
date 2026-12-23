#ifndef PHARE_CORE_NUMERICS_AMPERE_AMPERE_HPP
#define PHARE_CORE_NUMERICS_AMPERE_AMPERE_HPP

#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/data/vecfield/vecfield_component.hpp"
#include "core/numerics/differential_operators.hpp"
#include "core/utilities/meta/for_N.hpp"
#include "core/utilities/point/point.hpp"

#include <cstddef>
#include <cstdint>

namespace PHARE::core
{


enum class AmpereMode { ShrinkedGhost, GrownPhysical };

struct AmpereBox // structural type — usable as NTTP
{
    AmpereMode mode      = AmpereMode::ShrinkedGhost;
    std::uint32_t amount = 1;
};


template<typename GridLayout, AmpereBox box = AmpereBox{}>
class Ampere
{
    constexpr static auto dimension = GridLayout::dimension;

public:
    Ampere(GridLayout const& layout)
        : layout_{layout}
    {
    }


    template<typename VecField>
    void operator()(VecField const& B, VecField& J)
    {
        // can't use structured bindings because
        //   "reference to local binding declared in enclosing function"
        auto& Jx = J(Component::X);
        auto& Jy = J(Component::Y);
        auto& Jz = J(Component::Z);

        Point<std::uint32_t, dimension> amount;

        for (size_t i = 0; i < dimension; ++i)
        {
            amount[i] = box.amount;
        }

        auto eval = [&](auto& Jc, auto&& fn) {
            if constexpr (box.mode == AmpereMode::ShrinkedGhost)
                layout_.evalOnShrinkedGhostBox(Jc, amount, fn);
            else
                layout_.evalOnBiggerBox(Jc, amount, fn);
        };

        auto const curlB = curl(layout_, B);

        eval(Jx, [&](auto const&... ijk) { Jx(ijk...) = curlB.x({ijk...}); });
        eval(Jy, [&](auto const&... ijk) { Jy(ijk...) = curlB.y({ijk...}); });
        eval(Jz, [&](auto const&... ijk) { Jz(ijk...) = curlB.z({ijk...}); });
    }


private:
    GridLayout layout_;
};

// AmperePV writes the point-value current on the ghost box shrunk by this many cells
inline constexpr std::uint32_t point_value_current_shrink = 2;

/**
 * @brief Fourth-order point-value current on the Yee edges, from the face averages of B.
 *
 *   B~_b = <B_b> - Σ_{d⊥b} δ²_d <B_b> / 12        (faces)
 *   J~   = curl B~                                 (edges)
 *   J_a  = J~_a + δ²_a J~_a / 24                   (along its edge)
 *
 * The energy ½ Σ_faces <B>·B~ is B²/2 to fourth order. Faraday's law with the edge average
 * <E_a> = E_a + δ²_a E_a / 24 changes it at the rate -Σ_edges E·J, so the field E = eta J
 * dissipates exactly eta Σ_edges J².
 *
 * B~ is computed on the ghost box shrunk by 1, J~ by 1 along its edge and 2 across, J by 2:
 * <B> is read down to its last ghost layer.
 */
template<typename GridLayout>
class AmperePV
{
    constexpr static auto dimension = GridLayout::dimension;

public:
    explicit AmperePV(GridLayout const& layout)
        : layout_{layout}
    {
    }

    template<typename VecField>
    void operator()(VecField const& Bavg, VecField& Btilde, VecField& Jtilde, VecField& J) const
    {
        for_N<3>([&](auto i) { filter_<i()>(Bavg, Btilde); });

        auto const curlB = curl(layout_, Btilde);
        curlOnEdges_<0>(curlB.x, Jtilde);
        curlOnEdges_<1>(curlB.y, Jtilde);
        curlOnEdges_<2>(curlB.z, Jtilde);

        for_N<3>([&](auto i) { sharpen_<i()>(Jtilde, J); });
    }

private:
    template<std::size_t b>
    void filter_(auto const& Bavg, auto& Btilde) const
    {
        Point const amount{ConstArray<std::uint32_t, dimension>(1)};
        auto const& Bb = Bavg[b];
        auto& Btildeb  = Btilde[b];

        layout_.evalOnShrinkedGhostBox(Btildeb, amount, [&](auto const&... ijk) {
            Btildeb(ijk...)
                = Bb(ijk...)
                  - layout_.template transverseLapl<static_cast<Direction>(b)>(Bb, {ijk...}) / 12.;
        });
    }

    template<std::size_t a>
    void curlOnEdges_(auto const& curlBa, auto& Jtilde) const
    {
        Point amount{ConstArray<std::uint32_t, dimension>(2)};
        if constexpr (a < dimension)
            amount[a] = 1;

        auto& Jtildea = Jtilde[a];
        layout_.evalOnShrinkedGhostBox(
            Jtildea, amount, [&](auto const&... ijk) { Jtildea(ijk...) = curlBa({ijk...}); });
    }

    template<std::size_t a>
    void sharpen_(auto const& Jtilde, auto& J) const
    {
        Point const amount{ConstArray<std::uint32_t, dimension>(point_value_current_shrink)};
        auto const& Jtildea = Jtilde[a];
        auto& Ja            = J[a];

        layout_.evalOnShrinkedGhostBox(Ja, amount, [&](auto const&... ijk) {
            Ja(ijk...) = Jtildea(ijk...);
            if constexpr (a < dimension)
                Ja(ijk...) += layout_.template directionalLapl<static_cast<Direction>(a)>(Jtildea,
                                                                                          {ijk...})
                              / 24.;
        });
    }

    GridLayout layout_;
};

} // namespace PHARE::core
#endif
