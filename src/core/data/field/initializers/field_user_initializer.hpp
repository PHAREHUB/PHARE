#ifndef _PHARE_CORE_DATA_FIELD_INITIAZILIZERS_FIELD_USER_INITIALIZER_HPP_
#define _PHARE_CORE_DATA_FIELD_INITIAZILIZERS_FIELD_USER_INITIALIZER_HPP_

#include "core/utilities/span.hpp"
#include "initializer/data_provider.hpp"
#include "core/utilities/point/point.hpp"

#include <tuple>
#include <memory>
#include <vector>
#include <cstddef>
#include <cassert>

namespace PHARE::core
{
class FieldUserFunctionInitializer
{
public:
    template<typename Field, typename GridLayout>
    void static initialize(Field& field, GridLayout const& layout,
                           initializer::InitFunction<GridLayout::dimension> const& init)
    {
        auto const indices = layout.indices(layout.AMRGhostBoxFor(field));
        auto const coords  = nodeCoordinates(field, layout, indices);

        assign(field, layout, indices, evaluate<Field::dimension>(init, coords));
    }

    template<typename Field, typename GridLayout>
    void static initializeAsMean(Field& field, GridLayout const& layout,
                                 initializer::InitFunction<GridLayout::dimension> const& init,
                                 std::size_t const dir, std::size_t const m)
    {
        auto const indices = layout.indices(layout.AMRGhostBoxFor(field));
        auto const base    = nodeCoordinates(field, layout, indices);
        auto const dl      = layout.meshSize();

        std::vector<double> sum(indices.size(), 0.);

        for (std::size_t k = 0; k < m; ++k)
        {
            double const shift
                = ((static_cast<double>(k) + 0.5) / static_cast<double>(m) - 0.5) * dl[dir];

            auto shifted = base;
            for_N<Field::dimension>([&](auto i) {
                if (i == dir)
                    for (auto& c : std::get<i>(shifted))
                        c += shift;
            });

            auto const values = evaluate<Field::dimension>(init, shifted);
            for (std::size_t n = 0; n < sum.size(); ++n)
                sum[n] += values[n];
        }

        for (auto& v : sum)
            v /= static_cast<double>(m);

        assign(field, layout, indices, sum);
    }

private:
    template<typename Field, typename GridLayout, typename Indices>
    auto static nodeCoordinates(Field const& field, GridLayout const& layout,
                                Indices const& indices)
    {
        return layout.template indexesToCoordVectors<true>(
            indices, field, [](auto& gridLayout, auto& field_, auto const&... args) {
                return gridLayout.fieldNodeCoordinates(field_, args...);
            });
    }

    template<std::size_t dim, typename Coords>
    auto static evaluate(initializer::InitFunction<dim> const& init, Coords const& coords)
    {
        auto const spans = for_N<dim>([&](auto i) { return make_span(std::get<i>(coords)); });

        std::shared_ptr<Span<double>> gridPtr // keep grid data alive
            = std::apply([&](auto&... args) { return init(args...); }, spans);

        Span<double>& grid = *gridPtr;
        return std::vector<double>(grid.begin(), grid.end());
    }

    template<typename Field, typename GridLayout, typename Indices, typename Values>
    void static assign(Field& field, GridLayout const& layout, Indices const& indices,
                       Values const& values)
    {
        for (std::size_t cell_idx = 0; cell_idx < indices.size(); cell_idx++)
            std::apply(
                [&](auto&... args) { field(layout.AMRToLocal(Point{args...})) = values[cell_idx]; },
                indices[cell_idx]);
    }
};

} // namespace PHARE::core

#endif
