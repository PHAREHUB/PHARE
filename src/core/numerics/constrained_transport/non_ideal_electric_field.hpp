#ifndef PHARE_CORE_NUMERICS_CONSTRAINED_TRANSPORT_NON_IDEAL_ELECTRIC_FIELD_HPP
#define PHARE_CORE_NUMERICS_CONSTRAINED_TRANSPORT_NON_IDEAL_ELECTRIC_FIELD_HPP

#include "core/def.hpp"
#include "core/numerics/ohm/ohm.hpp"
#include "core/numerics/differential_operators.hpp"
#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/utilities/index/index.hpp"
#include "core/utilities/meta/enum_meta.hpp"
#include "core/models/quantities/mhd_quantities.hpp"
#include "core/data/vecfield/vecfield_component.hpp"

#include <cmath>
#include <type_traits>
#include <vector>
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


template<typename GridLayout, bool Hall>
class NonIdealElectricField : public OhmInfo
{
    using Super                     = OhmInfo;
    constexpr static auto dimension = GridLayout::dimension;

public:
    using Info_t = Super;

    NonIdealElectricField(OhmInfo const& info, GridLayout const& layout)
        : Super{info}
        , layout_{layout}
    {
    }

    void operator()(auto& non_ideal_electric_state, auto const& mhd_state) const
    {
        auto& E         = non_ideal_electric_state.E();
        auto const& J   = mhd_state.J;
        auto const& B   = mhd_state.B;
        auto const& rho = mhd_state.rho;

        Constexprifier{isResistive(), isHyperResistive(),
                       hyper_mode}([&]<bool isResistive, bool isHyperResistive, HyperMode hyper>() {
            for_N<3>([&](auto i) {
                constexpr auto component = static_cast<Component>(i());
                auto& Ec                 = E(component);
                auto const& Jc           = J(component);
                layout_.evalOnBox(Ec, [&](auto&... args) {
                    MeshIndex<dimension> idx{args...};
                    double e = 0.;
                    if constexpr (isResistive)
                        e += eta * Jc(idx);
                    if constexpr (isHyperResistive)
                        e -= hyper_coef_<component, hyper>(B, rho, idx)
                             * laplacian(layout_, Jc, idx);
                    if constexpr (Hall)
                        e += hall_<component>(J, B, rho, idx);
                    Ec(idx) = e;
                });
            });
        });
    }

private:
    // Lets core::project average a value computed point by point, without storing it.
    template<typename Fn>
    struct OnTheFly
    {
        using type                      = double;
        constexpr static auto dimension = GridLayout::dimension;

        Fn value;

        NO_DISCARD double operator()(MeshIndex<dimension> const& p) const { return value(p); }
    };

    template<auto src, auto face>
    static double toFace_(auto const& field, MeshIndex<dimension> const& p)
    {
        return GridLayout::template project<src, face>(field, p);
    }

    // One term J_a B_b / rho of (J x B)_dst, formed on the face that stores B_b, then
    // averaged to the E_dst edge. B_b enters two components of E: E_dst with J_a and E_a
    // with J_dst. Both terms are formed on the same B_b face with the same B_b / rho, so
    // their contributions to sum_edges J.E cancel: the Hall field does no work.
    // See doc/source/numerics/mhd_finite_volume.rst.
    template<Component dst, Component a, Component b>
    static double jbOverRho_(auto const& J, auto const& B, auto const& rho,
                             MeshIndex<dimension> idx)
    {
        constexpr auto Ja   = MHDQuantity::J()[static_cast<std::size_t>(a)];
        constexpr auto Bb   = MHDQuantity::B()[static_cast<std::size_t>(b)];
        constexpr auto Edst = MHDQuantity::E()[static_cast<std::size_t>(dst)];
        constexpr auto Rho  = MHDQuantity::Scalar::rho;

        auto const onBFace = [&](MeshIndex<dimension> const& p) {
            auto const ja        = toFace_<Ja, Bb>(J(a), p); // J_a averaged onto the B_b face
            auto const rhoOnFace = toFace_<Rho, Bb>(rho, p); // rho averaged onto the B_b face
            return ja * B(b)(p) / rhoOnFace;
        };
        return core::project<GridLayout::centering(Bb), GridLayout::centering(Edst)>(
            OnTheFly<decltype(onBFace)>{onBFace}, idx);
    }

    // Hall field (J x B) / rho on the edges of E_c.
    template<Component c>
    double hall_(auto const& J, auto const& B, auto const& rho, MeshIndex<dimension> idx) const
    {
        using enum Component;
        if constexpr (c == X) // Jy Bz - Jz By
            return jbOverRho_<X, Y, Z>(J, B, rho, idx) - jbOverRho_<X, Z, Y>(J, B, rho, idx);
        else if constexpr (c == Y) // Jz Bx - Jx Bz
            return jbOverRho_<Y, Z, X>(J, B, rho, idx) - jbOverRho_<Y, X, Z>(J, B, rho, idx);
        else // Jx By - Jy Bx
            return jbOverRho_<Z, X, Y>(J, B, rho, idx) - jbOverRho_<Z, Y, X>(J, B, rho, idx);
    }

    template<auto component, HyperMode hyper>
    double hyper_coef_(auto const& B, auto const& rho, MeshIndex<dimension> idx) const
    {
        if constexpr (hyper == HyperMode::constant)
            return nu;
        else
        {
            auto const& meshSize = layout_.meshSize();
            auto const dx        = *std::min_element(meshSize.begin(), meshSize.end());

            auto coef = [&]<auto dst>() {
                auto const bx = GridLayout::template project<MHDQuantity::Scalar::Bx, dst>(
                    B(Component::X), idx);
                auto const by = GridLayout::template project<MHDQuantity::Scalar::By, dst>(
                    B(Component::Y), idx);
                auto const bz = GridLayout::template project<MHDQuantity::Scalar::Bz, dst>(
                    B(Component::Z), idx);
                auto const n
                    = GridLayout::template project<MHDQuantity::Scalar::rho, dst>(rho, idx);
                auto const b = std::sqrt(bx * bx + by * by + bz * bz);
                return nu * dx * dx * (b / n + 1);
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
