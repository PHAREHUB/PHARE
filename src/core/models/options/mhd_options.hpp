#ifndef PHARE_OPTIONS_MHD_OPTIONS_HPP
#define PHARE_OPTIONS_MHD_OPTIONS_HPP

#include "core/models/options/mhd_options_def.hpp"
#include "core/models/quantities/mhd_quantities.hpp"
#include "core/utilities/ghost_width_calculator.hpp"
#include "core/data/grid/impl/yee/gridlayout_mhd_yee.hpp"


namespace PHARE
{

template<auto opts_>
struct MHDFieldOptions
{
    using Quantity = core::MHDQuantity;
    using Scalar   = Quantity::Scalar;
    using Vector   = Quantity::Vector;
    using Tensor   = Quantity::Tensor;

    auto static constexpr opts      = opts_;
    auto static constexpr dimension = opts.dimension;

    static_assert(opts.mhd_ghosts == MHDGhosts::two or opts.mhd_ghosts == MHDGhosts::four,
                  "MHD ghost width must be 2 or 4");

    auto static constexpr field_ghost_width = static_cast<std::uint32_t>(opts.mhd_ghosts);
};


template<MHDFieldOptions opts>
struct MHDOptions
{
    using GridLayoutImpl = core::mhd::GridLayoutImplYee<opts>;
    using FieldOptions   = decltype(opts);

    auto static constexpr field_options     = opts;
    auto static constexpr dimension         = opts.dimension;
    auto static constexpr field_ghost_width = opts.field_ghost_width;
};


} // namespace PHARE

#endif // PHARE_OPTIONS_MHD_OPTIONS_HPP
