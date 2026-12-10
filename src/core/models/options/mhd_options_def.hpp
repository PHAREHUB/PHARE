#ifndef PHARE_OPTIONS_MHD_OPTIONS_DEF_HPP
#define PHARE_OPTIONS_MHD_OPTIONS_DEF_HPP

#include <cstddef>
#include <cstdint>
#include <stdexcept>

// if mhd is off, SimOpts::mhd_ghosts is MHDGhosts::off, the reconstruction scheme and the Riemann
// solver are runtime choices and have no MHDOff value
namespace PHARE::MHDOpts
{

enum class TimeIntegratorType : uint8_t { MHDOff, Euler, TVDRK2, TVDRK3, SSPRK4_5, count };
enum class ReconstructionScheme : uint8_t {
    Constant,
    LinearVanLeer,
    LinearMinMod,
    WENO3,
    WENOZ,
    MP5,
    count
};
enum class RiemannSolverType : uint8_t { Rusanov, HLL, HLLD, count };

} // namespace PHARE::MHDOpts

namespace PHARE
{

enum class MHDGhosts : std::uint8_t { off = 0, two = 2, four = 4 };

constexpr MHDGhosts mhd_ghosts_from(std::size_t const width)
{
    switch (width)
    {
        case 0: return MHDGhosts::off;
        case 2: return MHDGhosts::two;
        case 4: return MHDGhosts::four;
    }
    throw std::invalid_argument("MHD ghost width must be 0 (MHD off), 2 or 4");
}

} // namespace PHARE

#endif // PHARE_OPTIONS_MHD_OPTIONS_DEF_HPP
