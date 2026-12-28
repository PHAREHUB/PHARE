#ifndef PHARE_CORE_NUMERICS_CONSTRAINED_TRANSPORT_NON_IDEAL_ELECTRIC_FIELD_HPP
#define PHARE_CORE_NUMERICS_CONSTRAINED_TRANSPORT_NON_IDEAL_ELECTRIC_FIELD_HPP

#include "core/def.hpp"
#include "core/numerics/ohm/ohm.hpp"
#include "core/numerics/differential_operators.hpp"
#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/utilities/index/index.hpp"
#include "core/utilities/box/box.hpp"
#include "core/utilities/scratch.hpp"
#include "core/utilities/meta/for_N.hpp"
#include "core/data/ndarray/ndarray_vector.hpp"
#include "core/utilities/meta/enum_meta.hpp"
#include "core/models/quantities/mhd_quantities.hpp"
#include "core/data/vecfield/vecfield_component.hpp"

#include <array>
#include <cmath>
#include <vector>
#include <cstddef>
#include <cstdint>
#include <algorithm>

namespace PHARE::core
{

template<typename VecField>
class NonIdealElectricFieldState
{
public:
    NonIdealElectricFieldState() = default;
    explicit NonIdealElectricFieldState(bool const isNonIdeal)
    {
        if (isNonIdeal)
            E_.emplace_back("E_nonideal", MHDQuantity::Vector::E);
    }

    NO_DISCARD std::vector<VecField>& getRunTimeResourcesViewList() { return E_; }
    NO_DISCARD std::vector<VecField> const& getRunTimeResourcesViewList() const { return E_; }

    NO_DISCARD bool active() const { return !E_.empty(); }

    NO_DISCARD auto& E() { return E_[0]; }
    NO_DISCARD auto const& E() const { return E_[0]; }

private:
    std::vector<VecField> E_;
};


template<typename GridLayout>
class NonIdealElectricField : NonIdealInfo // private: the kernel uses its settings, it is not one
{
    constexpr static auto dimension = GridLayout::dimension;

public:
    using Info_t = NonIdealInfo;

    NonIdealElectricField(NonIdealInfo const& info, GridLayout const& layout)
        : NonIdealInfo{info}
        , layout_{layout}
    {
    }

    void operator()(auto& non_ideal_electric_state, auto const& mhd_state) const
    {
        auto& E         = non_ideal_electric_state.E();
        auto const& J   = mhd_state.J;
        auto const& B   = mhd_state.B;
        auto const& rho = mhd_state.rho;

        auto const& meshSize = layout_.meshSize();
        auto const dx        = *std::min_element(meshSize.begin(), meshSize.end());
        auto const nu_dx2    = nu * dx * dx;

        Constexprifier{isResistive, isHyperResistive, hyper_mode}(
            [&]<bool isResistiveV, bool isHyperResistiveV, HyperMode hyper>() {
                for_N<3>([&](auto i) {
                    constexpr auto component = static_cast<Component>(i());
                    auto& Ec                 = E(component);
                    auto const& Jc           = J(component);
                    layout_.evalOnSpans(Ec, [&](MeshIndex<dimension> const& first,
                                                std::uint32_t const n) {
                        double* ec       = &Ec(first);
                        double const* jc = &Jc(first);

                        if constexpr (isHyperResistiveV)
                        {
                            // laplacian(layout_, Jc, .) on the line: Jc one point before and after
                            // along each direction
                            std::array<double const*, dimension> jm, jp;
                            std::array<double, dimension> inv2;
                            for_N<dimension>([&](auto d) {
                                auto before = first, after = first;
                                before[d] -= 1;
                                after[d] += 1;
                                jm[d] = &Jc(before);
                                jp[d] = &Jc(after);
                                auto const inv
                                    = layout_.inverseMeshSize(static_cast<Direction>(d()));
                                inv2[d] = inv * inv;
                            });
                            auto const coef = hyper_coef_<component, hyper>(B, rho, nu_dx2, first);

                            PHARE_VECTORIZE_IVDEP
                            for (std::uint32_t k = 0; k < n; ++k)
                            {
                                double e = 0.;
                                if constexpr (isResistiveV)
                                    e += eta * jc[k];
                                double lap = 0.;
                                for (std::size_t d = 0; d < dimension; ++d)
                                    lap += inv2[d] * (jp[d][k] - 2.0 * jc[k] + jm[d][k]);
                                e -= coef(k) * lap;
                                ec[k] = e;
                            }
                        }
                        else
                        {
                            PHARE_VECTORIZE_IVDEP
                            for (std::uint32_t k = 0; k < n; ++k)
                            {
                                double e = 0.;
                                if constexpr (isResistiveV)
                                    e += eta * jc[k];
                                ec[k] = e;
                            }
                        }
                    });
                });
            });

        if (isHall)
            for_N<3>([&](auto i) {
                constexpr auto c = static_cast<Component>(i());
                constexpr auto a = static_cast<Component>((i() + 1) % 3);
                constexpr auto b = static_cast<Component>((i() + 2) % 3);
                hall_<c, a, b>(E(c), J, B, rho);
            });
    }

private:
    // (J x B)_c / rho added to E_c on its edges, with (c, a, b) cyclic: (X,Y,Z), (Y,Z,X), (Z,X,Y).
    // (J x B)_c = J_a B_b - J_b B_a, each term J_a B_b / rho formed on the face that stores B_b,
    // then averaged to the E_c edge. B_b enters two components of E: E_c with J_a and E_a with
    // J_c. Both terms are formed on the same B_b face with the same B_b / rho, so their
    // contributions to sum_edges J.E cancel: the Hall field does no work.
    // See doc/source/numerics/mhd_finite_volume.rst.
    template<Component c, Component a, Component b>
    void hall_(auto& Ec, auto const& J, auto const& B, auto const& rho) const
    {
        constexpr auto Ba  = MHDQuantity::B()[static_cast<std::size_t>(a)];
        constexpr auto Bb  = MHDQuantity::B()[static_cast<std::size_t>(b)];
        constexpr auto Ec_ = MHDQuantity::E()[static_cast<std::size_t>(c)];

        // a slab of x-planes at a time: on a big patch, terms kept for all the planes would make a
        // round trip to memory between their computation and their average
        constexpr std::size_t slabBytes = std::size_t{512} << 10;

        auto const edges     = layout_.domainBoxFor(Ec);
        auto const planeSize = std::max(planeSize_(B(a)), planeSize_(B(b)));
        std::uint32_t const nx
            = std::max<std::size_t>(1, slabBytes / (2 * planeSize * sizeof(double)));
        std::size_t const size = (std::min(nx, edges.shape()[0]) + 2) * planeSize;
        Scratch<double> abBuffer{size}, baBuffer{size};

        for (auto slab = edges; slab.lower[0] <= edges.upper[0]; slab.lower[0] += nx)
        {
            slab.upper[0] = std::min(slab.lower[0] + nx - 1, edges.upper[0]);

            auto const ab = jbOverRhoOnFaces_<c, a, b>(J, B, rho, slab, abBuffer.data());
            auto const ba = jbOverRhoOnFaces_<c, b, a>(J, B, rho, slab, baBuffer.data());

            GridLayout::evalOnSpans(
                slab, [&](MeshIndex<dimension> const& first, std::uint32_t const n) {
                    double* ec      = &Ec(first);
                    auto const abOn = GridLayout::template projectLine<Bb, Ec_>(ab, first);
                    auto const baOn = GridLayout::template projectLine<Ba, Ec_>(ba, first);

                    PHARE_VECTORIZE_IVDEP
                    for (std::uint32_t k = 0; k < n; ++k)
                        ec[k] += abOn(k) - baOn(k);
                });
        }
    }

    static std::size_t planeSize_(auto const& field) { return field.size() / field.shape()[0]; }

    // the x-planes of a face field from `x0` on
    struct FaceSlab
    {
        double* data;
        std::array<std::uint32_t, dimension> shape;
        std::uint32_t x0;

        double& operator()(MeshIndex<dimension> face) const
        {
            face[0] -= x0;
            return data[NdArrayViewer<dimension>::idx(shape, face)];
        }
    };

    // J_a B_b / rho on the B_b faces that the E_dst edges of `edges` average from, once per face,
    // in `buffer`
    template<Component dst, Component a, Component b>
    static FaceSlab jbOverRhoOnFaces_(auto const& J, auto const& B, auto const& rho,
                                      Box<std::uint32_t, dimension> const& edges, double* buffer)
    {
        constexpr auto Ja   = MHDQuantity::J()[static_cast<std::size_t>(a)];
        constexpr auto Bb   = MHDQuantity::B()[static_cast<std::size_t>(b)];
        constexpr auto Edst = MHDQuantity::E()[static_cast<std::size_t>(dst)];
        constexpr auto Rho  = MHDQuantity::Scalar::rho;

        // the faces: the edges grown by the extent of the face to edge stencil
        auto faces = edges;
        for (auto const& wp : GridLayout::template ProjectionLine<Bb, Edst>::wps)
            for (std::size_t d = 0; d < dimension; ++d)
            {
                auto const lower = static_cast<int>(edges.lower[d]) + wp.indexes[d];
                auto const upper = static_cast<int>(edges.upper[d]) + wp.indexes[d];
                faces.lower[d]   = std::min(faces.lower[d], static_cast<std::uint32_t>(lower));
                faces.upper[d]   = std::max(faces.upper[d], static_cast<std::uint32_t>(upper));
            }

        auto const& Bb_ = B(b);
        auto shape      = Bb_.shape();
        shape[0]        = faces.upper[0] - faces.lower[0] + 1;
        FaceSlab const onFaces{buffer, shape, faces.lower[0]};

        GridLayout::evalOnSpans(
            faces, [&](MeshIndex<dimension> const& first, std::uint32_t const n) {
                double* f         = &onFaces(first);
                double const* bb  = &Bb_(first);
                auto const ja     = GridLayout::template projectLine<Ja, Bb>(J(a), first);
                auto const rhoOnF = GridLayout::template projectLine<Rho, Bb>(rho, first);

                PHARE_VECTORIZE_IVDEP
                for (std::uint32_t k = 0; k < n; ++k)
                    f[k] = ja(k) * bb[k] / rhoOnF(k);
            });
        return onFaces;
    }

    // the hyper-resistive coefficient on the line from `first`, as coef(k);
    // nu_dx2 = nu dx^2, dx the smallest mesh size
    template<auto component, HyperMode hyper>
    auto hyper_coef_(auto const& B, auto const& rho, double const nu_dx2,
                     MeshIndex<dimension> const& first) const
    {
        if constexpr (hyper == HyperMode::constant)
            return [nu = nu](std::uint32_t) PHARE_LAMBDA_ALWAYS_INLINE { return nu; };
        else
        {
            auto coef = [&]<auto dst>() {
                return [bx = GridLayout::template projectLine<MHDQuantity::Scalar::Bx, dst>(
                            B[Component::X], first),
                        by = GridLayout::template projectLine<MHDQuantity::Scalar::By, dst>(
                            B[Component::Y], first),
                        bz = GridLayout::template projectLine<MHDQuantity::Scalar::Bz, dst>(
                            B[Component::Z], first),
                        n = GridLayout::template projectLine<MHDQuantity::Scalar::rho, dst>(rho,
                                                                                            first),
                        nu_dx2](std::uint32_t const k) PHARE_LAMBDA_ALWAYS_INLINE {
                    auto const bxk = bx(k), byk = by(k), bzk = bz(k);
                    auto const b = std::sqrt(bxk * bxk + byk * byk + bzk * bzk);
                    return nu_dx2 * (b / n(k) + 1);
                };
            };

            if constexpr (component == Component::X)
                return coef.template operator()<MHDQuantity::Scalar::Ex>();
            else if constexpr (component == Component::Y)
                return coef.template operator()<MHDQuantity::Scalar::Ey>();
            else
                return coef.template operator()<MHDQuantity::Scalar::Ez>();
        }
    }

    GridLayout layout_;
};

} // namespace PHARE::core

#endif
