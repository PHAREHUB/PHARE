#ifndef PHARE_UPWIND_CONSTRAINED_TRANSPORT_HPP
#define PHARE_UPWIND_CONSTRAINED_TRANSPORT_HPP


#include "core/def.hpp"
#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/data/vecfield/vecfield_component.hpp"
#include "core/numerics/ohm/ohm.hpp"
#include "core/utilities/index/index.hpp"

#include "core/data/ndarray/ndarray_vector.hpp"
#include "core/utilities/meta/for_N.hpp"
#include "core/utilities/fixed_fma.hpp"
#include "core/numerics/reconstructions/stencil.hpp"
#include "core/numerics/riemann_solvers/uct_coefficients.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace PHARE::core
{
using UpwindConstrainedTransportInfo = OhmInfo;

template<typename GridLayout, template<typename> typename Reconstruction, UCTCoefficients uct>
class UpwindConstrainedTransport : UpwindConstrainedTransportInfo
{
    using Super                     = UpwindConstrainedTransportInfo;
    using Reconstruction_t          = Reconstruction<GridLayout>;
    constexpr static auto dimension = GridLayout::dimension;
    using Super::hyper_mode;

public:
    using Info_t = Super;

    UpwindConstrainedTransport(UpwindConstrainedTransportInfo const& info, GridLayout const& layout)
        : Super{info}
        , layout_{layout}
    {
    }

    void operator()(auto& ct_state, auto const& non_ideal_electric_state, auto& mhd_state) const
    {
        auto& E       = mhd_state.E;
        auto const& B = mhd_state.B;
        auto const& V = mhd_state.V;

        for_N<3>([&](auto c) { edge_electric_field_<c()>(ct_state, E, B, V); });

        if (non_ideal_electric_state.active())
        {
            auto const& Enonideal = non_ideal_electric_state.E();
            for_N<3>([&](auto i) {
                constexpr auto c = static_cast<Component>(i());
                auto& Ec         = E(c);
                auto const& Edc  = Enonideal(c);
                layout_.evalOnLines(Ec,
                                    [&](MeshIndex<dimension> const& first, std::uint32_t const n) {
                                        double* ec        = &Ec(first);
                                        double const* edc = &Edc(first);
                                        PHARE_VECTORIZE_IVDEP
                                        for (std::uint32_t k = 0; k < n; ++k)
                                            ec[k] += edc[k];
                                    });
            });
        }
    }

private:
    // edge planes x0..x1 of one E component, and its scratch: a half slot holds N values from
    // the plane before x0 on, so that the edge at flat index i of E is at(i)
    struct Slab
    {
        int x0, x1;
        std::size_t base, N;
        double* scratch;

        double* at(std::size_t i) const { return scratch + (i - base); }
    };

    // the states reconstructed on an edge along one direction, in the order of their scratch
    // slots: slot j holds the states from the cell below the edge at 2 j N, from the cell
    // above N further
    struct Slot
    {
        enum : std::size_t { v, B };
    };
    constexpr static std::size_t perDir = 2;
    constexpr static std::size_t nSlots = dimension == 1 ? perDir : 2 * perDir;

    // The component c of E, on its edges. Its two transverse directions are d1 and d2, the ones
    // after c in cyclic order: E_c = v_d2 B_d1 - v_d1 B_d2, upwinded along those of the two that
    // are simulated.
    template<std::size_t c>
    void edge_electric_field_(auto& ct_state, auto& E, auto const& B, auto const& V) const
    {
        constexpr auto d1   = static_cast<Direction>((c + 1) % 3);
        constexpr auto d2   = static_cast<Direction>((c + 2) % 3);
        constexpr bool has1 = (c + 1) % 3 < dimension;
        constexpr bool has2 = (c + 2) % 3 < dimension;

        auto& Ec = E[static_cast<Component>(c)];

        // edge states from a cell pass (see face_states_), one E component at a time so the
        // scratch holds one component's slots
        if constexpr (has1 && has2)
        {
            for_each_slab_(
                Ec,
                [&](Slab const& slab) {
                    transverse_states_<d1, d2>(ct_state, B, Ec, slab, 0);
                    transverse_states_<d2, d1>(ct_state, B, Ec, slab, perDir);
                },
                [&](MeshIndex<dimension> const& first, std::uint32_t const n, double const* f,
                    std::size_t const N) {
                    two_direction_line_<d1, d2>(ct_state, Ec, first, n, f, N);
                });
        }
        else if constexpr (has1 || has2)
        {
            constexpr auto d = has1 ? d1 : d2;
            constexpr auto e = has1 ? d2 : d1;

            for_each_slab_(
                Ec,
                [&](Slab const& slab) {
                    face_states_<d>(Ec, slab, 0, V[static_cast<Component>(d)],
                                    B[static_cast<Component>(e)]);
                },
                [&](MeshIndex<dimension> const& first, std::uint32_t const n, double const* f,
                    std::size_t const N) {
                    one_direction_line_<d, e>(ct_state, Ec, B, first, n, f, N);
                });
        }
        else // no simulated transverse direction (1D Ex): zeroed before the non-ideal addition
            layout_.evalOnBox(Ec, [&](auto&... args) { Ec(args...) = 0.; });
    }

    static double* scratch_(std::size_t const size)
    {
        static thread_local std::vector<double> buffer;
        if (buffer.size() < size)
            buffer.resize(size);
        return buffer.data();
    }

    // Ec's physical box restricted to the slab's planes
    auto slab_box_(auto const& Ec, Slab const& slab) const
    {
        auto box = layout_.domainBoxFor(Ec);
        if constexpr (dimension > 1)
        {
            box.lower[0] = static_cast<std::uint32_t>(slab.x0);
            box.upper[0] = static_cast<std::uint32_t>(slab.x1);
        }
        return box;
    }

    // Each component goes through the scratch a slab of x-planes at a time: on big patches
    // the whole scratch outgrows the cache and would make a round trip to memory between
    // the cell pass writing it and the edge pass reading it back. A slab of nx edge planes
    // keeps nx + 2 planes of every slot (its X stencils reach one plane either side).
    // states(slab) fills the nSlots slots of a slab, then line(first, n, f, N) is called for
    // each line of n edges of Ec in the slab, f being the line's first edge in slot 0.
    void for_each_slab_(auto const& Ec, auto&& states, auto&& line) const
    {
        constexpr std::size_t slabBytes = std::size_t{4} << 20;

        auto const shape          = Ec.shape();
        auto const plane          = static_cast<std::size_t>(stride_along(shape, 0));
        auto const [xStart, xEnd] = layout_.physicalStartToEnd(Ec, Direction::X);
        int const start = static_cast<int>(xStart), end = static_cast<int>(xEnd);
        int nx = end - start + 1;
        if constexpr (dimension > 1)
            nx = std::clamp(static_cast<int>(slabBytes / (2 * nSlots * plane * sizeof(double))), 1,
                            nx);
        std::size_t const Ns  = static_cast<std::size_t>(nx + 2) * plane; // per half slot
        double* const scratch = scratch_(2 * nSlots * Ns);

        for (int x0 = start; x0 <= end; x0 += nx)
        {
            Slab const slab{x0, std::min(x0 + nx - 1, end),
                            static_cast<std::size_t>(x0 - 1) * plane, Ns, scratch};
            states(slab);
            layout_.evalOnLines(
                slab_box_(Ec, slab), [&](MeshIndex<dimension> const& first, std::uint32_t const n) {
                    line(first, n, slab.at(NdArrayViewer<dimension>::idx(shape, first)), slab.N);
                });
        }
    }

    // The states an edge needs along D, from the faces normal to Dt, into the slots from
    // `first` on: the D component of their velocity and the Dt component of B. Slots sharing a
    // direction go through one cell loop, so their independent stencils overlap instead of each
    // running as its own latency chain.
    template<auto D, auto Dt>
    void transverse_states_(auto& ct_state, auto const& B, auto const& Ec, Slab const& slab,
                            std::size_t const first) const
    {
        constexpr auto along = static_cast<Component>(D);
        auto const& vt       = ct_state.template face<Dt>().vt[along];
        auto const& Bt       = B[static_cast<Component>(Dt)];

        face_states_<D>(Ec, slab, first, vt, Bt);
    }

    // For every index of the slab's part of E's physical box, the reconstructed values of each F
    // on the edge from the cell below it (slot's first half, L) and above it (second half, R)
    // along D. Each cell's stencil is evaluated once and gives both of its faces, instead of once
    // per adjacent edge. Kept out of line: inlined, GCC vectorises it with masked loops, which
    // run slower.
    template<auto D, typename... Fields>
    [[gnu::noinline]] void face_states_(auto const& E, Slab const& slab, std::size_t first,
                                        Fields const&... F) const
    {
        constexpr auto d = static_cast<std::size_t>(D);

        auto cells = slab_box_(E, slab);
        cells.lower[d] -= 1;

        // one contiguous line (last dimension) at a time per field
        auto const shape = E.shape();
        layout_.evalOnLines(cells, [&](MeshIndex<dimension> const& c, std::uint32_t const n) {
            auto const atC = NdArrayViewer<dimension>::idx(shape, c);
            auto const atAbove
                = NdArrayViewer<dimension>::idx(shape, GridLayout::template next<D>(c));
            std::size_t slot = first;
            (
                [&] {
                    auto const fShape = F.shape();
                    cell_faces_line<Reconstruction_t>(
                        F.data() + NdArrayViewer<dimension>::idx(fShape, c),
                        stride_along(fShape, d), static_cast<int>(n),
                        slab.at(atC) + 2 * slot * slab.N + slab.N,
                        slab.at(atAbove) + 2 * slot * slab.N);
                    ++slot;
                }(),
                ...);
        });
    }

    static double const* at_(auto const& F, MeshIndex<dimension> const& index) { return &F(index); }

    // 1/2 at every edge: the advective coefficients of a solver that does not store them
    struct Half
    {
        PHARE_ALWAYS_INLINE double operator[](std::uint32_t) const { return 0.5; }
    };

    // the line of an advective coefficient (aL, aR) and of the right diffusive one (dR), as the
    // Riemann solver stores them (see UCTCoefficients)
    static auto adv_(auto const& a, MeshIndex<dimension> const& index)
    {
        if constexpr (uct.halfAdvective)
            return Half{};
        else
            return at_(a, index);
    }
    static double const* diffR_(auto const& dL, auto const& dR, MeshIndex<dimension> const& index)
    {
        if constexpr (uct.equalDiffusive)
            return at_(dL, index);
        else
            return at_(dR, index);
    }

    // a face coefficient at an edge: its average over the two faces sharing the edge
    template<typename Line>
    struct EdgeAverage
    {
        Line face, neighbour;

        PHARE_ALWAYS_INLINE double operator[](std::uint32_t const k) const
        {
            return 0.5 * (face[k] + neighbour[k]);
        }
    };
    template<typename Line>
    static EdgeAverage<Line> edge_average_(Line const face, Line const neighbour)
    {
        return {face, neighbour};
    }

    // one_direction_line_ and two_direction_line_: the E component on the line of n edges from
    // `first`, f pointing at the line's first edge in slot 0 of the scratch. Every field is read
    // through a pointer to its own line, so that the loop vectorises.

    // d is the only simulated direction transverse to the component, e the other one: the edge
    // sits on the faces normal to d, whose coefficients are used as they are. Each side takes its
    // own v_d and B_e, reconstructed along d from the cell centers as in the Godunov flux (Slot
    // order): with Rusanov and HLL the electric field is then the Riemann flux of B_e.
    template<auto d, auto e>
    void one_direction_line_(auto& ct_state, auto& Ec, auto const& B,
                             MeshIndex<dimension> const& first, std::uint32_t const n,
                             double const* f, std::size_t const N) const
    {
        constexpr auto cd = static_cast<Component>(d);
        constexpr auto ce = static_cast<Component>(e);
        // +1 when (component, d, e) is a cyclic permutation of (x, y, z), -1 otherwise
        constexpr double orientation
            = static_cast<std::size_t>(e) == (static_cast<std::size_t>(d) + 1) % 3 ? 1.0 : -1.0;

        double* ec      = &Ec(first);
        auto const *vdL = f + 2 * Slot::v * N, *vdR = vdL + N;
        auto const *BeL = f + 2 * Slot::B * N, *BeR = BeL + N;
        auto const face = ct_state.template face<d>();
        auto const* ve  = at_(face.vt[ce], first);
        auto const* Bd  = at_(B[cd], first);
        auto const aL   = adv_(face.aL, first);
        auto const aR   = adv_(face.aR, first);
        auto const* dL  = at_(face.dL, first);
        auto const* dR  = diffR_(face.dL, face.dR, first);

        PHARE_VECTORIZE_IVDEP
        for (std::uint32_t k = 0; k < n; ++k)
        {
            auto FL = BeL[k] * vdL[k] - Bd[k] * ve[k];
            auto FR = BeR[k] * vdR[k] - Bd[k] * ve[k];

            double value = -(aL[k] * FL + aR[k] * FR) + (dR[k] * BeR[k] - dL[k] * BeL[k]);

            ec[k] = orientation * value;
        }
    }

    // d1 and d2, the directions after the component in cyclic order, are both simulated: the
    // scratch holds the states reconstructed along d1 then those along d2, in Slot order (see
    // transverse_states_), and the coefficients of the faces normal to each are averaged over
    // the two faces sharing the edge. Suffixes 1, 2: along d1, d2; L, R: from below, above.
    template<auto d1, auto d2>
    void two_direction_line_(auto& ct_state, auto& Ec, MeshIndex<dimension> const& first,
                             std::uint32_t const n, double const* f, std::size_t const N) const
    {
        auto const below = [&](std::size_t along, std::size_t slot) {
            return f + 2 * (along * perDir + slot) * N;
        };
        auto const above = [&](std::size_t along, std::size_t slot) {
            return f + 2 * (along * perDir + slot) * N + N;
        };
        double* ec = &Ec(first);

        auto const p1 = layout_.template previous<d1>(first);
        auto const p2 = layout_.template previous<d2>(first);
        auto const f1 = ct_state.template face<d1>();
        auto const f2 = ct_state.template face<d2>();

        auto const a1L = edge_average_(adv_(f1.aL, first), adv_(f1.aL, p2));
        auto const a1R = edge_average_(adv_(f1.aR, first), adv_(f1.aR, p2));
        auto const d1L = edge_average_(at_(f1.dL, first), at_(f1.dL, p2));
        auto const d1R = edge_average_(diffR_(f1.dL, f1.dR, first), diffR_(f1.dL, f1.dR, p2));
        auto const a2L = edge_average_(adv_(f2.aL, first), adv_(f2.aL, p1));
        auto const a2R = edge_average_(adv_(f2.aR, first), adv_(f2.aR, p1));
        auto const d2L = edge_average_(at_(f2.dL, first), at_(f2.dL, p1));
        auto const d2R = edge_average_(diffR_(f2.dL, f2.dR, first), diffR_(f2.dL, f2.dR, p1));

        auto const *v1L = below(0, Slot::v), *v1R = above(0, Slot::v);
        auto const *B1L = below(0, Slot::B), *B1R = above(0, Slot::B);
        auto const *v2L = below(1, Slot::v), *v2R = above(1, Slot::v);
        auto const *B2L = below(1, Slot::B), *B2R = above(1, Slot::B);

        PHARE_VECTORIZE_IVDEP
        for (std::uint32_t k = 0; k < n; ++k)
        {
            auto const at
                = [k](auto const& line) PHARE_LAMBDA_ALWAYS_INLINE { return fixed_fma(line[k]); };

            ec[k] = raw((at(a2L) * at(v2L) * at(B2L) + at(a2R) * at(v2R) * at(B2R))
                        - (at(a1L) * at(v1L) * at(B1L) + at(a1R) * at(v1R) * at(B1R))
                        - (at(d2R) * at(B2R) - at(d2L) * at(B2L))
                        + (at(d1R) * at(B1R) - at(d1L) * at(B1L)));
        }
    }

    GridLayout layout_;
};
} // namespace PHARE::core

#endif
