#ifndef PHARE_CORE_NUMERICS_CONSTRAINED_TRANSPORT_NON_IDEAL_ELECTRIC_FIELD_HPP
#define PHARE_CORE_NUMERICS_CONSTRAINED_TRANSPORT_NON_IDEAL_ELECTRIC_FIELD_HPP

#include "core/def.hpp"
#include "core/numerics/ohm/ohm.hpp"
#include "core/numerics/differential_operators.hpp"
#include "core/numerics/ampere/ampere.hpp"
#include "core/numerics/constrained_transport/hall_face_pair.hpp"
#include "core/utilities/point/point.hpp"
#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/utilities/index/index.hpp"
#include "core/models/quantities/mhd_quantities.hpp"
#include "core/data/vecfield/vecfield_component.hpp"

#include <cmath>
#include <vector>
#include <algorithm>
#include <stdexcept>

namespace PHARE::core
{

template<typename VecField>
class NonIdealElectricFieldState
{
public:
    NonIdealElectricFieldState() = default;
    // facePairHall: the fourth-order Hall field's scratch, M B on the faces and its curl, plain
    // and sharpened, on the edges (see HallFacePairO4)
    explicit NonIdealElectricFieldState(bool const isNonIdeal, bool const facePairHall = false)
        : facePairHall_{facePairHall}
    {
        if (facePairHall && !isNonIdeal)
            throw std::logic_error{"the face-pair Hall field is a non-ideal field"};
        if (isNonIdeal)
            E_.emplace_back("E_nonideal", MHDQuantity::Vector::E);
        if (facePairHall)
        {
            E_.emplace_back("E_nonideal_hall_MB", MHDQuantity::Vector::B);
            E_.emplace_back("E_nonideal_hall_Jt", MHDQuantity::Vector::J);
            E_.emplace_back("E_nonideal_hall_Js", MHDQuantity::Vector::J);
        }
    }

    NO_DISCARD std::vector<VecField>& getRunTimeResourcesViewList() { return E_; }
    NO_DISCARD std::vector<VecField> const& getRunTimeResourcesViewList() const { return E_; }

    NO_DISCARD bool active() const { return !E_.empty(); }

    NO_DISCARD auto& E() { return E_[0]; }
    NO_DISCARD auto const& E() const { return E_[0]; }

    NO_DISCARD bool facePairHall() const { return facePairHall_; }
    NO_DISCARD auto& hallMB() { return E_[1]; }
    NO_DISCARD auto& hallJt() { return E_[2]; }
    NO_DISCARD auto& hallJs() { return E_[3]; }

private:
    bool facePairHall_ = false;
    std::vector<VecField> E_;
};


template<typename GridLayout>
class NonIdealElectricField : NonIdealInfo // private: the kernel uses its settings, it is not one
{
    constexpr static auto dimension = GridLayout::dimension;

public:
    using Info_t = NonIdealInfo;

    // From point values (fourth order) the field is computed beyond the cell box, where CT and the
    // averaging of Godunov's point-value fluxes read it: wherever the point-value current is
    // valid, or, with the Hall term, wherever the face-pair Hall field is (HallFacePairO4).
    NonIdealElectricField(NonIdealInfo const& info, GridLayout const& layout,
                          bool const pointValues = false)
        : NonIdealInfo{info}
        , layout_{layout}
        , pointValues_{pointValues}
    {
    }

    // second order: the state holds the cell and face averages
    void operator()(auto& non_ideal_electric_state, auto const& mhd_state) const
    {
        if (facePairHall_())
            throw std::runtime_error("NonIdealElectricField: the fourth-order Hall field needs the "
                                     "average state");
        compute_<false>(non_ideal_electric_state, mhd_state);
    }

    // At fourth order mhd_state holds point values. The Hall field is then the face-pair field
    // F12, which also reads the face averages of B in average_state.
    void operator()(auto& non_ideal_electric_state, auto const& mhd_state,
                    auto const& average_state) const
    {
        if (!facePairHall_())
        {
            compute_<false>(non_ideal_electric_state, mhd_state);
            return;
        }

        if (!non_ideal_electric_state.facePairHall())
            throw std::runtime_error("NonIdealElectricField: no scratch for the Hall field");
        HallFacePairO4<GridLayout>{layout_}(
            non_ideal_electric_state.hallMB(), non_ideal_electric_state.hallJt(),
            non_ideal_electric_state.hallJs(), average_state.B, mhd_state.B, mhd_state.rho,
            non_ideal_electric_state.E());
        compute_<true>(non_ideal_electric_state, mhd_state);
    }

private:
    enum class Pass { assign, add };

    bool facePairHall_() const { return isHall && pointValues_; }

    // the terms on the Yee edges; facePairHall: E already holds the face-pair Hall field
    template<bool facePairHall>
    void compute_(auto& non_ideal_electric_state, auto const& mhd_state) const
    {
        auto& E         = non_ideal_electric_state.E();
        auto const& J   = mhd_state.J;
        auto const& B   = mhd_state.B;
        auto const& rho = mhd_state.rho;

        for_N<3>([&](auto i) {
            constexpr auto component = static_cast<Component>(i());
            auto& Ec                 = E(component);
            auto const& Jc           = J(component);

            bool first       = !facePairHall; // the other terms add to the face-pair Hall field
            auto const write = [&](auto const& term) {
                if (first)
                    onBox_<Pass::assign>(Ec, term);
                else
                    onBox_<Pass::add>(Ec, term);
                first = false;
            };

            if (isResistive)
                write([&](auto const& idx) { return eta * Jc(idx); });
            if (isHyperResistive)
                writeHyperResistive_<component>(write, Jc, B, rho);
            if (isHall && !facePairHall)
                write([&](auto const& idx) { return hall_<component>(J, B, rho, idx); });
            if (first)
                evalOnBox_(Ec, [&](auto&... args) { Ec(args...) = 0.; });
        });
    }

    void evalOnBox_(auto& Ec, auto&& fn) const
    {
        if (pointValues_)
        {
            auto const shrink = facePairHall_() ? HallFacePairO4<GridLayout>::field_shrink
                                                : point_value_current_shrink;
            layout_.evalOnShrinkedGhostBox(Ec, Point{ConstArray<std::uint32_t, dimension>(shrink)},
                                           fn);
        }
        else
            layout_.evalOnBox(Ec, fn);
    }

    // one pass over the E_c edges per active term, so each loop is compiled for that term only;
    // the first active term writes E_c, the next ones add to it
    template<Pass pass>
    void onBox_(auto& Ec, auto const& term) const
    {
        evalOnBox_(Ec, [&](auto&... args) {
            MeshIndex<dimension> idx{args...};
            if constexpr (pass == Pass::assign)
                Ec(idx) = term(idx);
            else
                Ec(idx) += term(idx);
        });
    }

    // constant or spatial nu is chosen here, once, so the edge loop is compiled for one mode
    template<auto component>
    void writeHyperResistive_(auto const& write, auto const& Jc, auto const& B,
                              auto const& rho) const
    {
        if (hyper_mode == HyperMode::constant)
            write(hyperResistiveTerm_<component, HyperMode::constant>(Jc, B, rho));
        else if (hyper_mode == HyperMode::spatial)
            write(hyperResistiveTerm_<component, HyperMode::spatial>(Jc, B, rho));
        else
            throw std::runtime_error("Error - NonIdealElectricField - unknown hyper_mode");
    }

    // -nu_eff laplacian(J_c), nu_eff = nu (constant) or nu dx^2 (|B| / rho + 1) (spatial)
    template<auto component, HyperMode hyper>
    auto hyperResistiveTerm_(auto const& Jc, auto const& B, auto const& rho) const
    {
        return [&, this](auto const& idx) {
            return -hyper_coef_<component, hyper>(B, rho, idx) * laplacian(layout_, Jc, idx);
        };
    }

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
        return GridLayout::template project<Bb, Edst>(onBFace, idx);
    }

    // Hall field (J x B) / rho on the edges of E_c:
    // (J x B)_c = J_a B_b - J_b B_a, with (c, a, b) cyclic: (X,Y,Z), (Y,Z,X), (Z,X,Y).
    template<Component c>
    double hall_(auto const& J, auto const& B, auto const& rho, MeshIndex<dimension> idx) const
    {
        constexpr auto a = static_cast<Component>((static_cast<std::size_t>(c) + 1) % 3);
        constexpr auto b = static_cast<Component>((static_cast<std::size_t>(c) + 2) % 3);
        return jbOverRho_<c, a, b>(J, B, rho, idx) - jbOverRho_<c, b, a>(J, B, rho, idx);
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
    bool const pointValues_;
};

} // namespace PHARE::core

#endif
