#ifndef PHARE_CORE_NUMERICS_NOISE_FILTER_NOISE_FILTER_HPP
#define PHARE_CORE_NUMERICS_NOISE_FILTER_NOISE_FILTER_HPP

#include "core/data/field/field.hpp"
#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/data/vecfield/vecfield_component.hpp"
#include "core/data/vecfield/vecfield_traits.hpp"
#include "core/utilities/box/box.hpp"
#include "core/utilities/box/box_spans.hpp"
#include "core/utilities/scratch.hpp"

#include <cassert>
#include <cstddef>
#include <cstdint>


namespace PHARE::core
{
// Removes the particle noise of a grid quantity a, direction by direction:
//
//      (F a)_i = 1/2 a_i + 9/32 (a_{i-1} + a_{i+1}) - 1/32 (a_{i-3} + a_{i+3})
//
// On a wave of wavenumber k, with s = sin^2(k dx/2): F = (1 - s)^2 (1 + 2 s) = 1 - 3/16 (k dx)^4 +
// ... The 2-cell wave is removed, a cubic polynomial is unchanged, so the filter adds a 4th order
// error only: the scheme keeps its 2nd order.
//
// F is symmetric: sum_i (F a)_i b_i = sum_i a_i (F b)_i. Filtering the ion moments Ohm's law reads
// and, with the same F, the fields the particles gather therefore keeps the work of E on the ions
// equal to the work Ohm's law accounts for (#1577). Filtering one side only does not.
template<typename GridLayout>
class NoiseFilter
{
    static constexpr auto dimension = GridLayout::dimension;

    using NodeBox = Box<std::uint32_t, dimension>;

public:
    // the formula reads a up to 3 nodes away
    static constexpr std::uint32_t reach = 3;

    explicit NoiseFilter(GridLayout const& layout)
        : layout_{layout}
    {
    }

    // F a on the domain nodes of a and on nbrGhostLayers layers around them. Reads a `reach` nodes
    // further in every direction. The other nodes of filtered are not written
    template<typename RawField, typename FilteredField>
        requires(not IsVecField<RawField>)
    void operator()(RawField const& a, FilteredField& filtered,
                    std::uint32_t const nbrGhostLayers = 0) const
    {
        static_assert(RawField::is_contiguous and RawField::is_c_ordered);
        assert(nbrGhostLayers + reach <= GridLayout::options.field_ghost_width);
        assert(a.shape() == filtered.shape() and a.data() != filtered.data());

        auto const nodes = grownAlongAll_(layout_.domainBoxFor(a), nbrGhostLayers);

        if constexpr (dimension == 1)
            filterAlong_<Direction::X>(a, filtered, nodes);

        // the first passes also cover the nodes the next ones read
        if constexpr (dimension == 2)
        {
            Scratch<double> buffer{a.size()};
            auto filteredAlongX = viewLike_(a, buffer);
            filterAlong_<Direction::X>(a, filteredAlongX, grownByReachAlong_<Direction::Y>(nodes));
            filterAlong_<Direction::Y>(filteredAlongX, filtered, nodes);
        }

        if constexpr (dimension == 3)
        {
            Scratch<double> bufferX{a.size()}, bufferXY{a.size()};
            auto filteredAlongX  = viewLike_(a, bufferX);
            auto filteredAlongXY = viewLike_(a, bufferXY);
            auto const nodesZ    = grownByReachAlong_<Direction::Z>(nodes);
            filterAlong_<Direction::X>(a, filteredAlongX, grownByReachAlong_<Direction::Y>(nodesZ));
            filterAlong_<Direction::Y>(filteredAlongX, filteredAlongXY, nodesZ);
            filterAlong_<Direction::Z>(filteredAlongXY, filtered, nodes);
        }
    }

    // the three components of a vector field
    template<IsVecField VecField>
    void operator()(VecField const& a, VecField& filtered,
                    std::uint32_t const nbrGhostLayers = 0) const
    {
        for (auto const component : {Component::X, Component::Y, Component::Z})
            (*this)(a(component), filtered(component), nbrGhostLayers);
    }

private:
    template<Direction direction>
    static void filterAlong_(auto const& a, auto& filtered, NodeBox const& nodes)
    {
        auto const next = distanceToNextNode_<direction>(a.shape());

        for_each_span(nodes, [&](auto const& start, std::uint32_t const size) {
            auto const* __restrict const from = &a(start.toArray());
            auto* __restrict const to         = &filtered(start.toArray());

            // same formula as above, 9/32 = 1/4 + 1/32: every factor is a power of two, so FMAs
            // give the same bits on every patch and compiler (#1611)
            for (std::ptrdiff_t i = 0; i < static_cast<std::ptrdiff_t>(size); ++i)
            {
                auto const near = from[i - next] + from[i + next];
                auto const far  = from[i - 3 * next] + from[i + 3 * next];
                to[i]           = .5 * from[i] + .25 * near + .03125 * (near - far);
            }
        });
    }

    // in memory, between two nodes neighbours along direction: the last direction is contiguous
    template<Direction direction>
    static std::ptrdiff_t distanceToNextNode_(auto const& shape)
    {
        std::ptrdiff_t distance = 1;
        for (auto iDir = static_cast<std::size_t>(direction) + 1; iDir < dimension; ++iDir)
            distance *= shape[iDir];
        return distance;
    }

    static NodeBox grownAlongAll_(NodeBox const& nodes, std::uint32_t const nbrLayers)
    {
        return grow(nodes, Point<std::uint32_t, dimension>{
                               ConstArray<std::uint32_t, dimension>(nbrLayers)});
    }

    template<Direction direction>
    static NodeBox grownByReachAlong_(NodeBox const& nodes)
    {
        auto nbrLayers                                 = ConstArray<std::uint32_t, dimension>(0);
        nbrLayers[static_cast<std::size_t>(direction)] = reach;
        return grow(nodes, Point<std::uint32_t, dimension>{nbrLayers});
    }

    template<typename RawField>
    static auto viewLike_(RawField const& a, Scratch<double>& buffer)
    {
        return Field<dimension, typename RawField::physical_quantity_type>{
            "filterPass", a.physicalQuantity(), buffer.data(), a.shape()};
    }

    GridLayout layout_;
};

} // namespace PHARE::core

#endif
