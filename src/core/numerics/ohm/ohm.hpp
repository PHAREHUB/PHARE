#ifndef PHARE_OHM_HPP
#define PHARE_OHM_HPP


#include "core/utilities/index/index.hpp"
#include "core/utilities/meta/enum_meta.hpp"
#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/data/vecfield/vecfield_component.hpp"
#include "core/numerics/differential_operators.hpp"

#include "initializer/data_provider.hpp"

#include <stdexcept>
#include <type_traits>


namespace PHARE::core
{

// `count` closes the value range, so Constexprifier can fan out every case (see CountedEnum)
enum class HyperMode { constant, spatial, count };

struct OhmInfo
{
    double const eta;
    double const nu;
    HyperMode const hyper_mode;
    bool const isResistive;      // set from eta by the constructor, so it cannot contradict it
    bool const isHyperResistive; // set from nu, likewise

    OhmInfo(double const resistivity, double const hyperResistivity, HyperMode const hyperMode)
        : eta{resistivity}
        , nu{hyperResistivity}
        , hyper_mode{hyperMode}
        , isResistive{resistivity > 0.0}
        , isHyperResistive{hyperResistivity > 0.0}
    {
    }

    OhmInfo static FROM(initializer::PHAREDict const& dict)
    {
        return {dict["resistivity"].template to<double>(),
                dict["hyper_resistivity"].template to<double>(),
                cppdict::get_value(dict, "hyper_mode", HyperMode::constant)};
    }
};


// the MHD non-ideal terms: the resistive ones of OhmInfo, plus Hall, which hybrid always has
struct NonIdealInfo : public OhmInfo
{
    bool const isHall;
    bool const isNonIdeal; // at least one term is on, so the non-ideal field must be computed

    NonIdealInfo(OhmInfo const& resistiveTerms, bool const hall)
        : OhmInfo{resistiveTerms}
        , isHall{hall}
        , isNonIdeal{hall or isResistive or isHyperResistive}
    {
        // hyper-resistivity is only meaningful alongside the Hall term
        if (isHyperResistive and not isHall)
            throw std::runtime_error(
                "Error - hyper-resistivity (nu > 0) requires the Hall term to be enabled");
    }

    NonIdealInfo static FROM(initializer::PHAREDict const& dict)
    {
        return {OhmInfo::FROM(dict), cppdict::get_value(dict, "hall", false)};
    }
};


template<typename GridLayout>
class Ohm : OhmInfo // private: Ohm uses its settings, it is not one
{
    constexpr static auto dimension = GridLayout::dimension;
    using Scalar                    = GridLayout::Scalar;
    // the layout's quantities (HybridQuantity: only the hybrid model runs Ohm; MHD includes this
    // header for OhmInfo and NonIdealInfo only)
    using Quantity = std::remove_cvref_t<decltype(GridLayout::options)>::FieldOptions::Quantity;

public:
    explicit Ohm(OhmInfo const& info, GridLayout const& layout)
        : OhmInfo{info}
        , layout_{layout}
    {
    }

    // The electron momentum equation without electron inertia, solved for E:
    // E = -(n Ve) x B / n + pressureTerm + resistive terms.
    // n: ion charge density. Ge: electron flux n Ve = Ji - J on the E nodes (Electrons::flux),
    // with Ji the moment-node flux averaged to the E nodes (Ions::computeChargeFluxOnENodes).
    // pressureTerm: -grad(Pe)/n on the E edges, from the electron pressure closure
    // (see pressure_term.hpp). J: total current, for the resistive terms.
    template<typename VecField, typename Field>
    void operator()(Field const& n, VecField const& Ge, VecField const& pressureTerm,
                    VecField const& B, VecField const& J, VecField& Enew)
    {
        for (auto const c : {Component::X, Component::Y, Component::Z})
        {
            if (layout_.centering(pressureTerm(c)) != layout_.centering(Enew(c)))
                throw std::runtime_error("Error - Ohm - the pressure term must be E-centred");
            if (layout_.centering(Ge(c)) != layout_.centering(Enew(c)))
                throw std::runtime_error("Error - Ohm - the electron flux must be E-centred");
        }

        // lift the resistive / hyper-resistive runtime flags into compile-time tags: the per-cell
        // E_Eq_ branches only via if constexpr, skipping the projection / laplacian when eta or
        // nu is zero without ever testing the flags inside the evalOnBox loop.
        Constexprifier{isResistive,
                       isHyperResistive}([&]<bool withResistivity, bool withHyperResistivity>() {
            solve_<withResistivity, withHyperResistivity>(n, Ge, pressureTerm, B, J, Enew);
        });
    }

private:
    GridLayout layout_;

    template<bool withResistivity, bool withHyperResistivity, typename VecField, typename Field>
    void solve_(Field const& n, VecField const& Ge, VecField const& pressureTerm, VecField const& B,
                VecField const& J, VecField& Enew) const
    {
        using Pack = OhmPack<VecField, Field>;

        auto const& [Exnew, Eynew, Eznew] = Enew();

        layout_.evalOnBox(Exnew, [&](auto&... args) {
            this->template E_Eq_<Component::X, withResistivity, withHyperResistivity>(
                Pack{Enew, n, Ge, B, J}, pressureTerm(Component::X), args...);
        });
        layout_.evalOnBox(Eynew, [&](auto&... args) {
            this->template E_Eq_<Component::Y, withResistivity, withHyperResistivity>(
                Pack{Enew, n, Ge, B, J}, pressureTerm(Component::Y), args...);
        });
        layout_.evalOnBox(Eznew, [&](auto&... args) {
            this->template E_Eq_<Component::Z, withResistivity, withHyperResistivity>(
                Pack{Enew, n, Ge, B, J}, pressureTerm(Component::Z), args...);
        });
    }

    template<typename VecField, typename Field>
    struct OhmPack
    {
        VecField& Exyz;
        Field const& n;
        VecField const &Ge, &B, &J;
    };


    template<auto Tag, bool withResistivity, bool withHyperResistivity, typename OhmPack,
             typename PressureTerm, typename... IDXs>
    void E_Eq_(OhmPack&& pack, PressureTerm const& pressureTerm, IDXs const&... ijk) const
    {
        auto const& [E, n, Ge, B, J] = pack;
        auto& Exyz                   = E(Tag);

        static_assert(Components::check<Tag>());

        auto E_ = ideal_<Tag>(n, Ge, B, {ijk...}) + pressureTerm(ijk...);

        if constexpr (withResistivity)
            E_ += resistive_<Tag>(J, {ijk...});
        if constexpr (withHyperResistivity)
            E_ += hyperresistive_<Tag>(J, B, n, {ijk...});

        Exyz(ijk...) = E_;
    }



    // The ideal term -Ve x B = -G x B / n, with G = n Ve = Ji - J the electron flux, written so
    // that it does no work on the electrons: sum_i G_i E_i = 0 over the periodic grid (#1577).
    // G lives on the E nodes, B/n on the B nodes, and each product is averaged to the B node and
    // back: E_x = -P_{Bz->Ex}(wz P_{Ey->Bz} Gy) + P_{By->Ex}(wy P_{Ez->By} Gz), w = B/n.
    // The averages P_{a->b} and P_{b->a} (2-point along each direction where a and b differ in
    // centering, a copy along the others) are transposes of each other, so the operator
    // G -> E is antisymmetric. Averaging Ve and B separately to the E node and multiplying there
    // (the former form) is not, and heats the plasma from particle noise. Ji is the moment-node
    // flux averaged to the E nodes, and the particles gather E with the transpose of that average
    // (Interpolator): the work of E on the ions is then exactly sum Ji.E, and Ji has the shape of
    // the n that w divides by. With E gathered from the E nodes directly, Ji would have to be
    // deposited with those narrower weights, and the density behind a strong shock empties. In a
    // cold plasma without resistivity the ions + B energy is then conserved up to time
    // integration error; the pressure and resistive terms still do their own, physical, work on
    // the electrons.
    // Reads G and n one node beyond the box E is computed on.
    template<auto component, typename VecField, typename Field>
    auto ideal_(Field const& n, VecField const& G, VecField const& B,
                MeshIndex<dimension> index) const
    {
        using enum Component;
        if constexpr (component == X)
            return -throughB_<Z, Y, X>(n, G, B, index) + throughB_<Y, Z, X>(n, G, B, index);
        if constexpr (component == Y)
            return throughB_<Z, X, Y>(n, G, B, index) - throughB_<X, Z, Y>(n, G, B, index);
        if constexpr (component == Z)
            return -throughB_<Y, X, Z>(n, G, B, index) + throughB_<X, Y, Z>(n, G, B, index);
    }


    // P_{B->E}(B / n P_{E->B} G): the electron flux component along fluxAxis averaged from its
    // E node to the node of the B component along bAxis, times B / n there, averaged back to the
    // node of the E component along eAxis
    template<auto bAxis, auto fluxAxis, auto eAxis, typename VecField, typename Field>
    auto throughB_(Field const& n, VecField const& G, VecField const& B,
                   MeshIndex<dimension> index) const
    {
        constexpr auto bQty    = Quantity::B()[static_cast<std::size_t>(bAxis)];
        constexpr auto fluxQty = Quantity::E()[static_cast<std::size_t>(fluxAxis)]; // E nodes
        constexpr auto eQty    = Quantity::E()[static_cast<std::size_t>(eAxis)];

        // no fixed_fma here (#1611): every product that feeds a sum is scaled by an average
        // weight (1/2, 1/4, 1/8), exact as a power of two, so however the compiler fuses
        // products into FMAs the result is the same
        auto const& Bcomp          = B(bAxis);
        auto const& fluxComp       = G(fluxAxis);
        auto const fluxTimesBOverN = [&](auto const& bNode) {
            return Bcomp(bNode) / GridLayout::template project<Scalar::rho, bQty>(n, bNode)
                   * GridLayout::template project<fluxQty, bQty>(fluxComp, bNode);
        };
        return GridLayout::template project<bQty, eQty>(fluxTimesBOverN, index);
    }


    template<auto component, typename VecField>
    auto resistive_(VecField const& J, MeshIndex<VecField::dimension> index) const
    {
        auto const& Jxyx = J(component);

        if constexpr (component == Component::X)
        {
            auto const jxOnEx = GridLayout::template project<Scalar::Jx, Scalar::Ex>(Jxyx, index);
            return eta * jxOnEx;
        }

        if constexpr (component == Component::Y)
        {
            auto const jyOnEy = GridLayout::template project<Scalar::Jy, Scalar::Ey>(Jxyx, index);
            return eta * jyOnEy;
        }

        if constexpr (component == Component::Z)
        {
            auto const jzOnEz = GridLayout::template project<Scalar::Jz, Scalar::Ez>(Jxyx, index);
            return eta * jzOnEz;
        }
    }

    template<auto component, typename VecField, typename Field>
    auto hyperresistive_(VecField const& J, VecField const& B, Field const& n,
                         MeshIndex<VecField::dimension> index) const
    {
        if (hyper_mode == HyperMode::constant)
            return constant_hyperresistive_<component>(J, index);
        else if (hyper_mode == HyperMode::spatial)
            return spatial_hyperresistive_<component>(J, B, n, index);
        else // should not happen but otherwise -Wreturn-type fails with Werror
            throw std::runtime_error("Error - Ohm - unknown hyper_mode");
    }


    template<auto component, typename VecField>
    auto constant_hyperresistive_(VecField const& J, MeshIndex<VecField::dimension> index) const
    { // TODO : https://github.com/PHAREHUB/PHARE/issues/3
        return -nu * laplacian(layout_, J(component), index);
    }


    template<auto component, typename VecField, typename Field>
    auto spatial_hyperresistive_(VecField const& J, VecField const& B, Field const& n,
                                 MeshIndex<VecField::dimension> index) const
    {
        auto const lvlCoeff        = 1. / std::pow(4, layout_.levelNumber());
        auto constexpr min_density = 0.1;
        auto computeHR             = [&]<auto dst>() {
            auto const BxOnE
                = GridLayout::template project<Scalar::Bx, dst>(B(Component::X), index);
            auto const ByOnE
                = GridLayout::template project<Scalar::By, dst>(B(Component::Y), index);
            auto const BzOnE
                = GridLayout::template project<Scalar::Bz, dst>(B(Component::Z), index);
            auto const nOnE = GridLayout::template project<Scalar::rho, dst>(n, index);
            auto b          = std::sqrt(BxOnE * BxOnE + ByOnE * ByOnE + BzOnE * BzOnE);
            return -nu * (b / (nOnE + min_density) + 1) * lvlCoeff
                   * laplacian(layout_, J(component), index);
        };
        if constexpr (component == Component::X)
        {
            return computeHR.template operator()<Scalar::Ex>();
        }
        if constexpr (component == Component::Y)
        {
            return computeHR.template operator()<Scalar::Ey>();
        }
        if constexpr (component == Component::Z)
        {
            return computeHR.template operator()<Scalar::Ez>();
        }
    }
};


} // namespace PHARE::core
#endif
