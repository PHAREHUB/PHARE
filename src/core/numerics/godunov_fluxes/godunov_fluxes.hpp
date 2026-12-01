#ifndef PHARE_CORE_NUMERICS_GODUNOV_FLUXES_HPP
#define PHARE_CORE_NUMERICS_GODUNOV_FLUXES_HPP

#include "core/def.hpp"
#include "core/numerics/ohm/ohm.hpp"
#include "core/utilities/meta/for_N.hpp"
#include "core/utilities/numeric.hpp"
#include "core/utilities/box/box.hpp"
#include "core/data/ndarray/ndarray_vector.hpp"
#include "core/utilities/index/index.hpp"
#include "core/utilities/point/point.hpp"
#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/models/quantities/mhd_quantities.hpp"
#include "core/data/vecfield/vecfield_component.hpp"
#include "core/numerics/godunov_fluxes/godunov_utils.hpp"
#include "core/numerics/reconstructions/stencil.hpp"
#include "core/numerics/riemann_solvers/uct_coefficients.hpp"

#include "initializer/data_provider.hpp"

#include <array>
#include <limits>
#include <vector>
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

struct GodunovInfo : public OhmInfo
{
    double const gamma;

    GodunovInfo static FROM(initializer::PHAREDict const& dict)
    {
        return {{OhmInfo::FROM(dict)}, dict["heat_capacity_ratio"].template to<double>()};
    }
};


template<typename GridLayout, template<typename> typename Reconstruction, typename RiemannSolver,
         typename Equations>
class Godunov : public GodunovInfo
{
    using Super                     = GodunovInfo;
    using Reconstruction_t          = Reconstruction<GridLayout>;
    using RiemannSolver_t           = RiemannSolver;
    constexpr static auto dimension = GridLayout::dimension;
    using Scalar                    = GridLayout::Scalar;

public:
    using Info_t      = Super;
    using Equations_t = Equations;

    template<typename T>
    using Rec = Reconstruction<T>;

    constexpr static auto Hall = Equations::hall;

    // the upwind coefficients the face pass stores for the constrained transport
    constexpr static UCTCoefficients uct_coefficients = RiemannSolver::uct_coefficients;

    static_assert(GridLayout::options.field_ghost_width >= Reconstruction_t::nghosts + 1,
                  "MHD ghost width too small for the reconstruction stencil plus ampere's layer");

    explicit Godunov(GodunovInfo const& info, GridLayout const& layout)
        : Super{info}
        , layout_{layout}
    {
    }

    template<typename State, typename Fluxes>
    void operator()(auto& ct_state, auto const& non_ideal_electric_state, State& state,
                    Fluxes& fluxes)
    {
        constexpr auto directions = getDirections<dimension>();

        constexpr auto num_directions = std::tuple_size_v<std::decay_t<decltype(directions)>>;

        double const* const centred = cell_centred_(state);

        for_N<num_directions>([&](auto i) {
            constexpr Direction direction = std::get<i>(directions);

            riemann_fluxes_<direction>(ct_state, state, fluxes, centred);

            if (non_ideal_electric_state.active())
                non_ideal_energy_flux_<direction>(non_ideal_electric_state.E(), state.B, fluxes);
        });
    }

private:
    constexpr static int nghosts = Reconstruction_t::nghosts;

    // the reconstructed variables, in their order in a line buffer: the cell-centred ones, then
    // the transverse B, read from its projection to cell centres
    struct Var
    {
        enum : std::size_t { rho, Vx, Vy, Vz, P, Bt0, Bt1 };
    };
    constexpr static std::size_t nRec = 7;

    // the face loop's flux outputs, fetched out of line: when GCC sees how these pointers
    // derive from the fluxes, the face loop it builds runs markedly slower (clang is unaffected)
    template<auto direction>
    [[gnu::noinline]] static std::array<double*, 5> flux_pointers_(auto& fluxes,
                                                                   MeshIndex<dimension> f0)
    {
        auto F0 = fluxes.template get_dir<direction>(f0);
        return {&F0.rho, &F0.rhoV.x, &F0.rhoV.y, &F0.rhoV.z, &F0.Etot};
    }

    // B projected to cell centres, one patch-shaped slot per component (Bx By Bz), shared by
    // the directions: each reads its transverse B.
    // The face states of every direction reach the same cells, the physical ones and the
    // reconstruction's ghosts around them (primal and dual indexes start together).
    double const* cell_centred_(auto const& state) const
    {
        constexpr std::size_t nC = 3;

        auto const shape    = state.rho.shape();
        std::size_t const N = product(shape, std::size_t{1});
        static thread_local std::vector<double> buffer;
        if (buffer.size() < nC * N)
            buffer.resize(nC * N);
        double* const scratch = buffer.data(); // one thread_local lookup, not one per access

        auto const cells
            = grow(layout_.domainBoxFor(state.rho), static_cast<std::uint32_t>(nghosts));

        layout_.evalOnLines(cells, [&](MeshIndex<dimension> const& c, std::uint32_t const n) {
            auto const o = NdArrayViewer<dimension>::idx(shape, c);
            auto project = [&]<auto src>(auto const& F, std::size_t const slot) {
                auto const p = GridLayout::template projectLine<src, Scalar::rho>(F, c);
                double* dst  = scratch + slot * N + o;
                PHARE_VECTORIZE_IVDEP
                for (std::uint32_t k = 0; k < n; ++k)
                    dst[k] = p(k);
            };
            for_N<3>([&](auto i) {
                if constexpr (dimension > 1 || i() != 0) // a 1D Bx is normal to every face
                    project.template operator()<MHDQuantity::B()[i()]>(
                        state.B[static_cast<Component>(i())], i());
            });
        });
        return scratch;
    }

    // Face states come from a cell pass: each cell reconstructs the values at both of its faces
    // from one stencil (Reconstruction::faces_of), and the face pass reads its left cell's
    // upper value and its right cell's lower value. The transverse B, not cell-centred, is read
    // from its projection to cell centres (cell_centred_).
    template<auto direction>
    void riemann_fluxes_(auto& ct_state, auto const& state, auto& fluxes,
                         double const* const centred)
    {
        constexpr auto d          = static_cast<std::size_t>(direction);
        constexpr auto transverse = transverseDirections(direction);

        auto const faces = grow(layout_.domainBoxFor(fluxes.template expose_centering<direction>()),
                                getGrow<direction, dimension>(nghosts));
        int const nf     = static_cast<int>(faces.shape()[dimension - 1]);

        auto const shape    = state.rho.shape();
        std::size_t const N = product(shape, std::size_t{1});
        // cells per line along the last dimension, one on each side of its faces; also the
        // variable stride in a line buffer
        int const n = d == dimension - 1 ? nf + 1 : nf;
        // two line buffers of nRec lower and nRec upper face values, so face states stay in
        // cache between the cell and face passes
        static thread_local std::vector<double> buffer;
        if (buffer.size() < 4 * nRec * n)
            buffer.resize(4 * nRec * n);
        double* const scratch = buffer.data(); // one thread_local lookup, not one per access
        std::array<double*, 2> lines{scratch, scratch + 2 * nRec * n};
        auto const lower = [](double* line) { return line; };
        auto const upper = [n](double* line) { return line + nRec * n; };

        // cell pass of one contiguous line (last dimension) starting at cell c, into a line buffer
        std::array<double const*, nRec> src;
        src[Var::rho]     = state.rho.data();
        src[Var::Vx]      = state.V[Component::X].data();
        src[Var::Vy]      = state.V[Component::Y].data();
        src[Var::Vz]      = state.V[Component::Z].data();
        src[Var::P]       = state.P.data();
        src[Var::Bt0]     = centred + static_cast<std::size_t>(transverse[0]) * N;
        src[Var::Bt1]     = centred + static_cast<std::size_t>(transverse[1]) * N;
        auto const stride = stride_along(shape, d); // all arrays share shape
        auto cell_line    = [&](MeshIndex<dimension> const& c, double* line) {
            auto const o = NdArrayViewer<dimension>::idx(shape, c);
            for (std::size_t v = 0; v < nRec; ++v)
                cell_faces_line<Reconstruction_t>(src[v] + o, stride, n, lower(line) + v * n,
                                                     upper(line) + v * n);
        };

        // face pass of one contiguous line (last dimension) starting at face f0, from the upper
        // values of its left cells (up) and the lower values of its right cells (lw). Every array
        // is read and written through a pointer to the line start, so consecutive faces are
        // consecutive elements whatever each array's shape. The Riemann solver is built in each
        // iteration: the per-face state it keeps in members (vt, uct_coefs) lives in registers and
        // no state crosses iterations, as PHARE_VECTORIZE_IVDEP promises. It and the equations are
        // built from one gamma, so that the total energy each of them computes from the same face
        // state is computed once.
        auto const& Bn = state.B[static_cast<Component>(direction)];
        auto const ct  = ct_state.template face<direction>();

        auto face_line = [&](MeshIndex<dimension> const& f0, double const* up, double const* lw) {
            double const* bn = &Bn(f0);

            auto const fp = flux_pointers_<direction>(fluxes, f0);
            double* fRho  = fp[0];
            double* fVx   = fp[1];
            double* fVy   = fp[2];
            double* fVz   = fp[3];
            double* fE    = fp[4];

            double* vtx = &ct.vt[Component::X](f0);
            double* vty = &ct.vt[Component::Y](f0);
            double* vtz = &ct.vt[Component::Z](f0);
            double* aLp = &ct.aL(f0);
            double* aRp = &ct.aR(f0);
            double* dLp = &ct.dL(f0);
            double* dRp = &ct.dR(f0);

            double const g = gamma;
            Equations const equations{g};

            auto state_at = [&](double const* p, int k) PHARE_LAMBDA_ALWAYS_INLINE {
                auto const B = [&]() -> PerIndexVector<double> {
                    if constexpr (direction == Direction::X)
                        return {bn[k], p[Var::Bt0 * n + k], p[Var::Bt1 * n + k]};
                    else if constexpr (direction == Direction::Y)
                        return {p[Var::Bt0 * n + k], bn[k], p[Var::Bt1 * n + k]};
                    else
                        return {p[Var::Bt0 * n + k], p[Var::Bt1 * n + k], bn[k]};
                }();
                return PerIndex{p[Var::rho * n + k],
                                {p[Var::Vx * n + k], p[Var::Vy * n + k], p[Var::Vz * n + k]},
                                B,
                                p[Var::P * n + k]};
            };
            // in 3D the constrained transport reads only the transverse components of the face
            // velocity: the normal one is not stored
            constexpr bool storeX = dimension < 3 || direction != Direction::X;
            constexpr bool storeY = dimension < 3 || direction != Direction::Y;
            constexpr bool storeZ = dimension < 3 || direction != Direction::Z;

            auto store = [&](int k, auto const& riemann, auto const& F) PHARE_LAMBDA_ALWAYS_INLINE {
                fRho[k] = F.rho;
                fVx[k]  = F.V.x;
                fVy[k]  = F.V.y;
                fVz[k]  = F.V.z;
                fE[k]   = F.P;
                if constexpr (storeX)
                    vtx[k] = riemann.vt.x;
                if constexpr (storeY)
                    vty[k] = riemann.vt.y;
                if constexpr (storeZ)
                    vtz[k] = riemann.vt.z;
                if constexpr (!uct_coefficients.halfAdvective)
                {
                    aLp[k] = riemann.uct_coefs[0];
                    aRp[k] = riemann.uct_coefs[1];
                }
                dLp[k] = riemann.uct_coefs[2];
                if constexpr (!uct_coefficients.equalDiffusive)
                    dRp[k] = riemann.uct_coefs[3];
            };

            PHARE_VECTORIZE_IVDEP
            for (int k = 0; k < nf; ++k)
            {
                RiemannSolver_t riemann{g};
                auto uL = state_at(up, k);
                auto uR = state_at(lw, k);

                auto const fL = equations.template compute<direction>(uL);
                auto const fR = equations.template compute<direction>(uR);

                auto const F = riemann.template solve<direction>(uL, uR, fL, fR);
                store(k, riemann, F);
            }
        };

        if constexpr (d == dimension - 1)
        {
            // faces and their two cells share a line: face k sits between cells k and k + 1
            layout_.evalOnLines(faces, [&](MeshIndex<dimension> const& f0, std::uint32_t) {
                cell_line(GridLayout::template previous<direction>(f0), lines[0]);
                face_line(f0, upper(lines[0]), lower(lines[0]) + 1);
            });
        }
        else
        {
            // the lines along direction are walked in order, so a face line reads the upper
            // values of the previous cell line and the lower values of the current one
            auto firstFaces     = faces;
            firstFaces.upper[d] = firstFaces.lower[d];
            layout_.evalOnLines(firstFaces, [&](MeshIndex<dimension> const& f, std::uint32_t) {
                auto c = GridLayout::template previous<direction>(f);
                cell_line(c, lines[0]);
                for (auto i = faces.lower[d]; i <= faces.upper[d]; ++i)
                {
                    c[d] = i;
                    std::swap(lines[0], lines[1]);
                    cell_line(c, lines[0]);
                    face_line(c, upper(lines[1]), lower(lines[0]));
                }
            });
        }
    }

    // the Poynting flux of the non-ideal E added to the energy flux through the faces normal
    // to direction: E and B projected to the faces, as (Et x Bt) along direction with the
    // transverse components a, b in cyclic order
    template<auto direction>
    void non_ideal_energy_flux_(auto const& E, auto const& B, auto& fluxes) const
    {
        constexpr auto d        = static_cast<std::size_t>(direction);
        constexpr std::size_t a = (d + 1) % 3, b = (d + 2) % 3;
        constexpr auto Eqty = MHDQuantity::E();
        constexpr auto Bqty = MHDQuantity::B();
        constexpr auto face = Bqty[d];

        auto const& Ea = E[static_cast<Component>(a)];
        auto const& Eb = E[static_cast<Component>(b)];
        auto const& Ba = B[static_cast<Component>(a)];
        auto const& Bb = B[static_cast<Component>(b)];

        layout_.evalOnLines(
            fluxes.template expose_centering<direction>(),
            [&](MeshIndex<dimension> const& first, std::uint32_t const n) {
                auto F0       = fluxes.template get_dir<direction>(first);
                double* fE    = &F0.Etot;
                auto const ea = GridLayout::template projectLine<Eqty[a], face>(Ea, first);
                auto const eb = GridLayout::template projectLine<Eqty[b], face>(Eb, first);
                auto const ba = GridLayout::template projectLine<Bqty[a], face>(Ba, first);
                auto const bb = GridLayout::template projectLine<Bqty[b], face>(Bb, first);

                PHARE_VECTORIZE_IVDEP
                for (std::uint32_t k = 0; k < n; ++k)
                    fE[k] += ea(k) * bb(k) - eb(k) * ba(k);
            });
    }

    GridLayout layout_;
};

} // namespace PHARE::core

#endif
