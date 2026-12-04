#ifndef PHARE_SIMULATOR_SIMULATOR_DEF_HPP
#define PHARE_SIMULATOR_SIMULATOR_DEF_HPP

#include "core/models/options/mhd_options_def.hpp"

#include "initializer/data_provider.hpp"

#include <array>
#include <cassert>
#include <cstddef>
#include <string>
#include <vector>

namespace PHARE
{

class ISimulator
{
public:
    virtual double startTime()   = 0;
    virtual double endTime()     = 0;
    virtual double currentTime() = 0;
    virtual double timeStep()    = 0;
    virtual bool finished()      = 0;

    virtual void initialize() = 0;
    virtual double advance()  = 0;

    virtual std::vector<int> const& domainBox() const    = 0;
    virtual std::vector<double> const& cellWidth() const = 0;
    virtual std::size_t interporder() const              = 0;

    virtual std::string to_str() = 0;

    virtual ~ISimulator() {}

    virtual bool dump_diagnostics(double timestamp, double timestep)
    {
        return false; // overriding optional
    }
    virtual bool dump_restarts(double timestamp, double timestep)
    {
        return false; // overriding optional
    }
    virtual void flush_diagnostics() {} // overriding optional
};

struct SimOpts
{
    std::size_t dimension    = 1;
    std::size_t interp_order = 1;
    std::size_t mhd_ghosts   = 0;

    // derived — two independent axes, never one as the other's negation
    bool hybrid_enabled = interp_order > 0;
    bool mhd_enabled    = mhd_ghosts > 0;

    // MHD is off (0) or on with a field ghost width of 2 or 4; a member fn keeps SimOpts an
    // aggregate
    constexpr bool mhd_ghosts_valid() const
    {
        return mhd_ghosts == 0 or mhd_ghosts == 2 or mhd_ghosts == 4;
    }

    static SimOpts FROM(initializer::PHAREDict const& dict);
};


SimOpts inline SimOpts::FROM(initializer::PHAREDict const& dict)
{
    SimOpts static const defaults{};

    auto const size_from = [&](std::string const& key, std::size_t const default_value) {
        return static_cast<std::size_t>(
            cppdict::get_value(dict, key, static_cast<int>(default_value)));
    };

    return {
        size_from("dimension", defaults.dimension),
        size_from("interp_order", defaults.interp_order),
        size_from("mhd_ghosts", defaults.mhd_ghosts),
    };
}


constexpr bool operator==(SimOpts const& lhs, SimOpts const& rhs)
{
    return lhs.dimension == rhs.dimension           //
           and lhs.interp_order == rhs.interp_order //
           and lhs.mhd_ghosts == rhs.mhd_ghosts;
}


constexpr auto inline possibleSimulators()
{
    auto constexpr opts = [](std::size_t dim, std::size_t interp) {
        return SimOpts{.dimension = dim, .interp_order = interp};
    };

    return std::array{
        opts(1, 1), opts(1, 2), opts(1, 3), opts(2, 1), opts(2, 2),
        opts(2, 3), opts(3, 1), opts(3, 2), opts(3, 3),
    };
}


constexpr auto inline phare_exe_default_simulators()
{
    // feel free to change as you wish
    auto constexpr opts = [](std::size_t dim, std::size_t interp, auto&&... args) {
        return SimOpts{dim, interp, args...};
    };

    return std::array{
        opts(1, 1), opts(1, 2), opts(1, 3), opts(2, 1), opts(2, 2),
        opts(2, 3), opts(3, 1), opts(3, 2), opts(3, 3),
    };
}



} // namespace PHARE

#endif /*PHARE_SIMULATOR_SIMULATOR_DEF_HPP*/
