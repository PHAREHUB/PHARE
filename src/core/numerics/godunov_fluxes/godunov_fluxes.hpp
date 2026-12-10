#ifndef PHARE_CORE_NUMERICS_GODUNOV_FLUXES_HPP
#define PHARE_CORE_NUMERICS_GODUNOV_FLUXES_HPP

#include "core/numerics/ohm/ohm.hpp"
#include "core/utilities/meta/for_N.hpp"
#include "core/utilities/index/index.hpp"
#include "core/utilities/point/point.hpp"
#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/data/vecfield/vecfield_component.hpp"
#include "core/numerics/godunov_fluxes/godunov_utils.hpp"
#include "core/numerics/reconstructions/reconstructor.hpp"

#include "initializer/data_provider.hpp"

#include <limits>
#include <utility>
#include <tuple>
#include <cstddef>
#include <cstdint>

namespace PHARE::core
{
template<size_t dim>
constexpr auto getDirections()
{
    if constexpr (dim == 1)
    {
        return std::make_tuple(Direction::X);
    }
    else if constexpr (dim == 2)
    {
        return std::make_tuple(Direction::X, Direction::Y);
    }
    else if constexpr (dim == 3)
    {
        return std::make_tuple(Direction::X, Direction::Y, Direction::Z);
    }
}

template<auto direction, size_t dim>
auto getGrow(int const nghosts)
{
    Point<std::uint32_t, dim> p{};

    auto dir = static_cast<size_t>(direction);

    for (size_t i = 0; i < dim; ++i)
        if (i != dir)
            p[i] = nghosts;

    return p;
}

struct GodunovInfo
{
    double const gamma;
    bool const poynting_flux_from_ct;

    GodunovInfo static FROM(initializer::PHAREDict const& dict)
    {
        return {dict["heat_capacity_ratio"].template to<double>(),
                cppdict::get_value(dict, "poynting_flux_from_ct", false)};
    }
};


template<typename GridLayout, template<typename> typename Reconstruction, typename RiemannSolver,
         typename Equations>
class Godunov
{
    using Reconstruction_t          = Reconstruction<GridLayout>;
    using Reconstructor_t           = Reconstructor<Reconstruction_t>;
    using RiemannSolver_t           = RiemannSolver;
    constexpr static auto dimension = GridLayout::dimension;
    using Scalar                    = GridLayout::Scalar;

public:
    using Info_t      = GodunovInfo;
    using Equations_t = Equations;

    template<typename T>
    using Rec = Reconstruction<T>;

    constexpr static bool supports_poynting_flux_from_ct
        = RiemannSolver::supports_poynting_flux_from_ct;

    static_assert(GridLayout::options.field_ghost_width >= Reconstruction_t::nghosts,
                  "MHD ghost width too small for the reconstruction stencil");

    explicit Godunov(GodunovInfo const& info, GridLayout const& layout)
        : layout_{layout}
        , poynting_flux_from_ct_{info.poynting_flux_from_ct}
        , equations_{info.gamma}
        , riemann_{info.gamma}
    {
    }

    template<typename State, typename Fluxes>
    void operator()(auto& ct_state, auto const& non_ideal_electric_state, State& state,
                    Fluxes& fluxes)
    {
        if constexpr (supports_poynting_flux_from_ct)
            if (poynting_flux_from_ct_)
                return fluxes_<true>(ct_state, non_ideal_electric_state, state, fluxes);

        fluxes_<false>(ct_state, non_ideal_electric_state, state, fluxes);
    }

private:
    template<bool poynting_flux_from_ct, typename State, typename Fluxes>
    void fluxes_(auto& ct_state, auto const& non_ideal_electric_state, State& state, Fluxes& fluxes)
    {
        constexpr auto directions = getDirections<dimension>();

        constexpr auto num_directions = std::tuple_size_v<std::decay_t<decltype(directions)>>;

        for_N<num_directions>([&](auto i) {
            constexpr Direction direction = std::get<i>(directions);

            layout_.evalOnBiggerBox(
                fluxes.template expose_centering<direction>(),
                getGrow<direction, dimension>(Reconstruction_t::nghosts), [&](auto&... indices) {
                    auto&& [uL, uR]
                        = Reconstructor_t::template reconstruct<direction>(state, {indices...});
                    auto&& u = std::forward_as_tuple(uL, uR);

                    auto const& [fL, fR] = for_N<2, for_N_R_mode::make_tuple>([&](auto i) {
                        return equations_.template compute<direction, poynting_flux_from_ct>(
                            std::get<i>(u));
                    });

                    fluxes.template get_dir<direction>({indices...})
                        = solve_<direction, poynting_flux_from_ct>(uL, uR, fL, fR);

                    ct_state.template save<direction>(riemann_.vt, riemann_.uct_coefs,
                                                      {indices...});
                });

            if constexpr (!poynting_flux_from_ct)
                if (non_ideal_electric_state.active())
                    layout_.evalOnBox(fluxes.template expose_centering<direction>(),
                                      [&](auto&... indices) {
                                          auto F = fluxes.template get_dir<direction>({indices...});
                                          auto const [Et, Bt] = transverse_on_face_<direction>(
                                              non_ideal_electric_state.E(), state.B, {indices...});
                                          equations_.template non_ideal_contributions<direction>(
                                              Et, Bt, F.B, F.Etot());
                                      });
        });
    }

    template<auto direction, bool poynting_flux_from_ct>
    auto solve_(auto&... args)
    {
        if constexpr (poynting_flux_from_ct)
            return riemann_.template solve<direction, true>(args...);
        else
            return riemann_.template solve<direction>(args...);
    }

    template<auto direction>
    auto transverse_on_face_(auto const& E, auto const& B, MeshIndex<dimension> idx) const
    {
        auto constexpr nan = std::numeric_limits<double>::quiet_NaN();

        auto const& Ex = E(Component::X);
        auto const& Ey = E(Component::Y);
        auto const& Ez = E(Component::Z);
        auto const& Bx = B(Component::X);
        auto const& By = B(Component::Y);
        auto const& Bz = B(Component::Z);

        if constexpr (direction == Direction::X)
            return std::make_pair(
                PerIndexVector<double>{
                    nan, GridLayout::template project<Scalar::Ey, Scalar::Bx>(Ey, idx),
                    GridLayout::template project<Scalar::Ez, Scalar::Bx>(Ez, idx)},
                PerIndexVector<double>{
                    nan, GridLayout::template project<Scalar::By, Scalar::Bx>(By, idx),
                    GridLayout::template project<Scalar::Bz, Scalar::Bx>(Bz, idx)});
        else if constexpr (direction == Direction::Y)
            return std::make_pair(
                PerIndexVector<double>{
                    GridLayout::template project<Scalar::Ex, Scalar::By>(Ex, idx), nan,
                    GridLayout::template project<Scalar::Ez, Scalar::By>(Ez, idx)},
                PerIndexVector<double>{
                    GridLayout::template project<Scalar::Bx, Scalar::By>(Bx, idx), nan,
                    GridLayout::template project<Scalar::Bz, Scalar::By>(Bz, idx)});
        else
            return std::make_pair(
                PerIndexVector<double>{
                    GridLayout::template project<Scalar::Ex, Scalar::Bz>(Ex, idx),
                    GridLayout::template project<Scalar::Ey, Scalar::Bz>(Ey, idx), nan},
                PerIndexVector<double>{
                    GridLayout::template project<Scalar::Bx, Scalar::Bz>(Bx, idx),
                    GridLayout::template project<Scalar::By, Scalar::Bz>(By, idx), nan});
    }

    GridLayout layout_;
    bool const poynting_flux_from_ct_;
    Equations equations_;
    RiemannSolver_t riemann_;
};

} // namespace PHARE::core

#endif
