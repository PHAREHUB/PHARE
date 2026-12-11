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

    bool const hall;

    GodunovInfo static FROM(initializer::PHAREDict const& dict)
    {
        return {dict["heat_capacity_ratio"].template to<double>(),
                cppdict::get_value(dict, "hall", false)};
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
    constexpr static std::size_t projectionOrder = Reconstructor_t::pointValues ? 4 : 2;

public:
    using Info_t      = GodunovInfo;
    using Equations_t = Equations;

    template<typename T>
    using Rec = Reconstruction<T>;

    static_assert(GridLayout::options.field_ghost_width >= Reconstruction_t::nghosts,
                  "MHD ghost width too small for the reconstruction stencil");

    // Fourth-order Hall runs damp the dispersive branch with the upwind whistler speed in the
    // wave fan: they accept no hyper-resistivity, a second-order term. Its dissipation scales
    // with the interface jump, so it follows the scheme's order. Second order keeps
    // hyper-resistivity as the Hall damping and runs without the fan.
    explicit Godunov(GodunovInfo const& info, GridLayout const& layout)
        : layout_{layout}
        , equations_{info.gamma}
        , riemann_{info.gamma, info.hall && Reconstructor_t::pointValues}
    {
    }

    template<typename State, typename Fluxes>
    void operator()(auto& ct_state, auto const& non_ideal_electric_state, State& state,
                    Fluxes& fluxes)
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
                        return equations_.template compute<direction>(std::get<i>(u));
                    });

                    fluxes.template get_dir<direction>({indices...})
                        = riemann_.template solve<direction>(uL, uR, fL, fR,
                                                             layout_.inverseMeshSize(direction));

                    ct_state.template save<direction>(riemann_.vt, riemann_.uct_coefs,
                                                      {indices...});
                });

            if (non_ideal_electric_state.active())
            {
                auto const nonIdeal = [&](auto&... indices) {
                    auto F              = fluxes.template get_dir<direction>({indices...});
                    auto const [Et, Bt] = transverse_on_face_<direction>(
                        non_ideal_electric_state.E(), state.B, {indices...});
                    equations_.template non_ideal_contributions<direction>(Et, Bt, F.B, F.Etot());
                };

                // point-value fluxes are averaged over their face afterwards, which reads one
                // more face on each transverse side
                if constexpr (Reconstructor_t::pointValues)
                    layout_.evalOnBiggerBox(fluxes.template expose_centering<direction>(),
                                            getGrow<direction, dimension>(1), nonIdeal);
                else
                    layout_.evalOnBox(fluxes.template expose_centering<direction>(), nonIdeal);
            }
        });
    }

private:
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
                    nan,
                    GridLayout::template project<Scalar::Ey, Scalar::Bx, projectionOrder>(Ey, idx),
                    GridLayout::template project<Scalar::Ez, Scalar::Bx, projectionOrder>(Ez, idx)},
                PerIndexVector<double>{
                    nan,
                    GridLayout::template project<Scalar::By, Scalar::Bx, projectionOrder>(By, idx),
                    GridLayout::template project<Scalar::Bz, Scalar::Bx, projectionOrder>(Bz,
                                                                                          idx)});
        else if constexpr (direction == Direction::Y)
            return std::make_pair(
                PerIndexVector<double>{
                    GridLayout::template project<Scalar::Ex, Scalar::By, projectionOrder>(Ex, idx),
                    nan,
                    GridLayout::template project<Scalar::Ez, Scalar::By, projectionOrder>(Ez, idx)},
                PerIndexVector<double>{
                    GridLayout::template project<Scalar::Bx, Scalar::By, projectionOrder>(Bx, idx),
                    nan,
                    GridLayout::template project<Scalar::Bz, Scalar::By, projectionOrder>(Bz,
                                                                                          idx)});
        else
            return std::make_pair(
                PerIndexVector<double>{
                    GridLayout::template project<Scalar::Ex, Scalar::Bz, projectionOrder>(Ex, idx),
                    GridLayout::template project<Scalar::Ey, Scalar::Bz, projectionOrder>(Ey, idx),
                    nan},
                PerIndexVector<double>{
                    GridLayout::template project<Scalar::Bx, Scalar::Bz, projectionOrder>(Bx, idx),
                    GridLayout::template project<Scalar::By, Scalar::Bz, projectionOrder>(By, idx),
                    nan});
    }

    GridLayout layout_;
    Equations equations_;
    RiemannSolver_t riemann_;
};

} // namespace PHARE::core

#endif
