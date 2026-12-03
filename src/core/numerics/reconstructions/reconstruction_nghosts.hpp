#ifndef PHARE_RECONSTRUCTION_NGHOSTS_HPP
#define PHARE_RECONSTRUCTION_NGHOSTS_HPP

#include "core/models/options/mhd_options_def.hpp"

#include <cstdint>

namespace PHARE::MHDOpts
{

// Compile-time mapping from ReconstructionScheme enum to stencil width (nghosts).
// These values correspond to the nghosts member in each reconstruction class.
template<ReconstructionScheme S>
struct ReconstructionNghosts;

template<>
struct ReconstructionNghosts<ReconstructionScheme::Constant>
{
    static constexpr std::uint32_t value = 1;
};

template<>
struct ReconstructionNghosts<ReconstructionScheme::LinearVanLeer>
{
    static constexpr std::uint32_t value = 2;
};

template<>
struct ReconstructionNghosts<ReconstructionScheme::LinearMinMod>
{
    static constexpr std::uint32_t value = 2;
};

template<>
struct ReconstructionNghosts<ReconstructionScheme::WENO3>
{
    static constexpr std::uint32_t value = 2;
};

template<>
struct ReconstructionNghosts<ReconstructionScheme::WENOZ>
{
    static constexpr std::uint32_t value = 3;
};

template<>
struct ReconstructionNghosts<ReconstructionScheme::MP5>
{
    static constexpr std::uint32_t value = 3;
};

template<ReconstructionScheme S>
inline constexpr std::uint32_t reconstruction_nghosts_v = ReconstructionNghosts<S>::value;

} // namespace PHARE::MHDOpts

#endif // PHARE_RECONSTRUCTION_NGHOSTS_HPP
