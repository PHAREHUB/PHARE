#ifndef PHARE_TESTS_CORE_DATA_GRIDLAYOUT_GRIDLAYOUT_BASE_PARAMS_HPP
#define PHARE_TESTS_CORE_DATA_GRIDLAYOUT_GRIDLAYOUT_BASE_PARAMS_HPP



#include "core/data/grid/grid.hpp"
#include "core/data/grid/gridlayout.hpp"
#include "core/models/options/hybrid_options.hpp"
#include "core/models/quantities/hybrid_quantities.hpp"
#include "core/utilities/meta/for_N.hpp"
#include "core/utilities/point/point.hpp"

#include "tests/core/data/gridlayout/gridlayout_utilities.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>

using namespace PHARE::core;

template<auto options>
struct GridLayoutTestParam
{
    PHARE::HybridFieldOptions<options> constexpr static field_options{};
    using GridLayout_t                       = GridLayout<PHARE::HybridOptions<field_options>{}>;
    static constexpr std::size_t dim         = options.dimension;
    static constexpr std::size_t interpOrder = options.interp_order;
    using Grid_t = Grid<decltype(getNdArrayVecImpl(SelectorDim<dim>{})), HybridQuantity::Scalar>;


    std::shared_ptr<GridLayout_t> layout;
    std::array<double, dim> dxdydz;
    std::array<std::uint32_t, dim> nbCellXYZ;

    Point<double, dim> origin;

    HybridQuantity::Scalar currentQuantity;

    std::shared_ptr<Grid_t> field;


    template<typename Container>
    auto makeMyField_(Container allocSize)
    {
        return for_N_fold<dim>([&](auto... i) {
            return std::make_shared<Grid_t>("field", currentQuantity, allocSize[i]...);
        });
    }
};


#endif
