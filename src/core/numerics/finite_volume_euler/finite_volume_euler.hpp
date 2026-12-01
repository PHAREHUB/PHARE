#ifndef PHARE_CORE_NUMERICS_EULER_HPP
#define PHARE_CORE_NUMERICS_EULER_HPP


#include "core/utilities/meta/for_N.hpp"
#include "core/data/vecfield/vecfield_component.hpp"
#include "core/numerics/finite_volume_euler/finite_volume_euler_per_field.hpp"

#include <tuple>
#include <utility>

namespace PHARE::core
{
template<typename GridLayout>
class FiniteVolumeEuler
{
    constexpr static auto dimension = GridLayout::dimension;


public:
    FiniteVolumeEuler(GridLayout const& layout)
        : layout_{layout}

    {
    }

    template<typename State, typename Fluxes>
    void operator()(State const& state, State& statenew, Fluxes const& fluxes,
                    double const dt) const
    {
        auto const fve = FiniteVolumeEulerPerField{layout_, dt};
        update_(state, statenew, [&](auto const& U, auto& Unew, auto const&... flux) {
            fve(U, Unew, flux(fluxes)...);
        });
    }

    // the update with the fluxes A + w B, their sum formed face by face instead of stored
    template<typename State, typename Fluxes>
    void operator()(State const& state, State& statenew, Fluxes const& A, double const w,
                    Fluxes const& B, double const dt) const
    {
        auto const fve = FiniteVolumeEulerPerField{layout_, dt};
        update_(state, statenew, [&](auto const& U, auto& Unew, auto const&... flux) {
            fve.weighted(U, Unew, w,
                         std::pair<decltype(flux(A)), decltype(flux(B))>{flux(A), flux(B)}...);
        });
    }

private:
    // fn(U, Unew, flux_x[, flux_y[, flux_z]]) for each conserved field U, flux_d(fluxes) being
    // its flux along direction d
    template<typename State>
    void update_(State const& state, State& statenew, auto&& fn) const
    {
        // quantity picks U's flux among those along one direction
        auto const apply = [&](auto const& U, auto& Unew, auto const& quantity) {
            [&]<std::size_t... d>(std::index_sequence<d...>) {
                fn(U, Unew, [&](auto const& F) -> auto const& {
                    return quantity(F.template along<static_cast<Direction>(d)>());
                }...);
            }(std::make_index_sequence<dimension>{});
        };

        apply(state.rho, statenew.rho, [](auto const& F) -> auto const& { return F.rho; });
        for_N<3>([&](auto c) {
            constexpr auto component = static_cast<Component>(c());
            apply(state.rhoV[component], statenew.rhoV[component],
                  [component](auto const& F) -> auto const& { return F.rhoV[component]; });
        });
        apply(state.Etot, statenew.Etot, [](auto const& F) -> auto const& { return F.Etot; });
    }

    GridLayout layout_;
};


} // namespace PHARE::core

#endif
