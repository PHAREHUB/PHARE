#ifndef PHARE_OPTIONS_MHD_OPTIONS_DEF_HPP
#define PHARE_OPTIONS_MHD_OPTIONS_DEF_HPP

#include <cstdint>

// if mhd is off, SimOpts::mhd_ghosts is 0, the reconstruction scheme and the Riemann solver are
// runtime choices and have no MHDOff value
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

#endif // PHARE_OPTIONS_MHD_OPTIONS_DEF_HPP
