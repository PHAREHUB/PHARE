#ifndef PHARE_OHM_HPP
#define PHARE_OHM_HPP


#include "core/def.hpp"
#include "core/utilities/fixed_fma.hpp"
#include "core/utilities/index/index.hpp"
#include "core/utilities/meta/enum_meta.hpp"
#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/data/vecfield/vecfield_component.hpp"
#include "core/numerics/differential_operators.hpp"

#include "initializer/data_provider.hpp"

#include <stdexcept>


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

public:
    explicit Ohm(OhmInfo const& info, GridLayout const& layout)
        : OhmInfo{info}
        , layout_{layout}
    {
    }

    // pressureTerm: -grad(Pe)/n on the E edges, from the electron pressure closure (see
    // pressure_term.hpp). n is only read by spatial hyper-resistivity.
    template<typename VecField, typename Field>
    void operator()(Field const& n, VecField const& Ve, VecField const& pressureTerm,
                    VecField const& B, VecField const& J, VecField& Enew)
    {
        for (auto const c : {Component::X, Component::Y, Component::Z})
            if (layout_.centering(pressureTerm(c)) != layout_.centering(Enew(c)))
                throw std::runtime_error("Error - Ohm - the pressure term must be E-centred");

        // checked once per call, not per cell
        if (!isUsable(n, Ve, pressureTerm, B, J, Enew))
            throw std::runtime_error("Error - Ohm - not all parameters are usable");

        // lift the resistive / hyper-resistive runtime flags into compile-time tags: the per-cell
        // E_Eq_ branches only via if constexpr, skipping the projection / laplacian when eta or
        // nu is zero without ever testing the flags inside the evalOnBox loop.
        Constexprifier{isResistive, isHyperResistive, hyper_mode}(
            [&]<bool withResistivity, bool withHyperResistivity, HyperMode hyperModeV>() {
                solve_<withResistivity, withHyperResistivity, hyperModeV>(n, Ve, pressureTerm, B, J,
                                                                          Enew);
            });
    }

private:
    GridLayout layout_;

    template<bool withResistivity, bool withHyperResistivity, HyperMode hyperMode,
             typename VecField, typename Field>
    void solve_(Field const& n, VecField const& Ve, VecField const& pressureTerm, VecField const& B,
                VecField const& J, VecField& Enew) const
    {
        using Pack = OhmPack<VecField, Field>;

        auto const& [Exnew, Eynew, Eznew] = Enew();

        layout_.evalOnBox(Exnew, [&](auto&... args) PHARE_LAMBDA_ALWAYS_INLINE {
            this->template E_Eq_<Component::X, withResistivity, withHyperResistivity, hyperMode>(
                Pack{Enew, n, Ve, B, J}, pressureTerm(Component::X), args...);
        });
        layout_.evalOnBox(Eynew, [&](auto&... args) PHARE_LAMBDA_ALWAYS_INLINE {
            this->template E_Eq_<Component::Y, withResistivity, withHyperResistivity, hyperMode>(
                Pack{Enew, n, Ve, B, J}, pressureTerm(Component::Y), args...);
        });
        layout_.evalOnBox(Eznew, [&](auto&... args) PHARE_LAMBDA_ALWAYS_INLINE {
            this->template E_Eq_<Component::Z, withResistivity, withHyperResistivity, hyperMode>(
                Pack{Enew, n, Ve, B, J}, pressureTerm(Component::Z), args...);
        });
    }

    template<typename VecField, typename Field>
    struct OhmPack
    {
        VecField& Exyz;
        Field const& n;
        VecField const &Ve, &B, &J;
    };


    template<auto Tag, bool withResistivity, bool withHyperResistivity, HyperMode hyperMode,
             typename OhmPack, typename PressureTerm, typename... IDXs>
    PHARE_ALWAYS_INLINE void E_Eq_(OhmPack&& pack, PressureTerm const& pressureTerm,
                                   IDXs const&... ijk) const
    {
        auto const& [E, n, Ve, B, J] = pack;
        auto& Exyz                   = E(Tag);

        static_assert(Components::check<Tag>());

        auto E_ = ideal_<Tag>(Ve, B, {ijk...}) + pressureTerm(ijk...);

        // each term adds its product to E_ with fixed_fma: gcc may otherwise fuse it differently in
        // the vectorized loop and its scalar remainder (#1611)
        if constexpr (withResistivity)
            E_ = resistive_<Tag>(E_, J, {ijk...});
        if constexpr (withHyperResistivity)
            E_ = hyperresistive_<Tag, hyperMode>(E_, J, B, n, {ijk...});

        Exyz(ijk...) = E_;
    }



    template<auto component, typename VecField>
    PHARE_ALWAYS_INLINE auto ideal_(VecField const& Ve, VecField const& B,
                                    MeshIndex<dimension> index) const
    {
        if constexpr (component == Component::X)
        {
            auto const& Vy = Ve(Component::Y);
            auto const& Vz = Ve(Component::Z);

            auto const& By = B(Component::Y);
            auto const& Bz = B(Component::Z);

            auto const vyOnEx
                = fixed_fma(GridLayout::template project<Scalar::Vy, Scalar::Ex>(Vy, index));
            auto const vzOnEx
                = fixed_fma(GridLayout::template project<Scalar::Vz, Scalar::Ex>(Vz, index));
            auto const byOnEx
                = fixed_fma(GridLayout::template project<Scalar::By, Scalar::Ex>(By, index));
            auto const bzOnEx
                = fixed_fma(GridLayout::template project<Scalar::Bz, Scalar::Ex>(Bz, index));

            return -vyOnEx * bzOnEx + vzOnEx * byOnEx;
        }

        if constexpr (component == Component::Y)
        {
            auto const& Vx = Ve(Component::X);
            auto const& Vz = Ve(Component::Z);
            auto const& Bx = B(Component::X);
            auto const& Bz = B(Component::Z);

            auto const vxOnEy
                = fixed_fma(GridLayout::template project<Scalar::Vx, Scalar::Ey>(Vx, index));
            auto const vzOnEy
                = fixed_fma(GridLayout::template project<Scalar::Vz, Scalar::Ey>(Vz, index));
            auto const bxOnEy
                = fixed_fma(GridLayout::template project<Scalar::Bx, Scalar::Ey>(Bx, index));
            auto const bzOnEy
                = fixed_fma(GridLayout::template project<Scalar::Bz, Scalar::Ey>(Bz, index));

            return -vzOnEy * bxOnEy + vxOnEy * bzOnEy;
        }

        if constexpr (component == Component::Z)
        {
            auto const& Vx = Ve(Component::X);
            auto const& Vy = Ve(Component::Y);
            auto const& Bx = B(Component::X);
            auto const& By = B(Component::Y);

            auto const vxOnEz
                = fixed_fma(GridLayout::template project<Scalar::Vx, Scalar::Ez>(Vx, index));
            auto const vyOnEz
                = fixed_fma(GridLayout::template project<Scalar::Vy, Scalar::Ez>(Vy, index));
            auto const bxOnEz
                = fixed_fma(GridLayout::template project<Scalar::Bx, Scalar::Ez>(Bx, index));
            auto const byOnEz
                = fixed_fma(GridLayout::template project<Scalar::By, Scalar::Ez>(By, index));

            return -vxOnEz * byOnEz + vyOnEz * bxOnEz;
        }
    }


    template<auto component, typename VecField>
    PHARE_ALWAYS_INLINE auto resistive_(double const E, VecField const& J,
                                        MeshIndex<VecField::dimension> index) const
    {
        auto const& Jxyx = J(component);

        if constexpr (component == Component::X)
        {
            auto const jxOnEx = GridLayout::template project<Scalar::Jx, Scalar::Ex>(Jxyx, index);
            return fixed_fma(eta, jxOnEx, E);
        }

        if constexpr (component == Component::Y)
        {
            auto const jyOnEy = GridLayout::template project<Scalar::Jy, Scalar::Ey>(Jxyx, index);
            return fixed_fma(eta, jyOnEy, E);
        }

        if constexpr (component == Component::Z)
        {
            auto const jzOnEz = GridLayout::template project<Scalar::Jz, Scalar::Ez>(Jxyx, index);
            return fixed_fma(eta, jzOnEz, E);
        }
    }

    template<auto component, HyperMode hyperMode, typename VecField, typename Field>
    PHARE_ALWAYS_INLINE auto hyperresistive_(double const E, VecField const& J, VecField const& B,
                                             Field const& n,
                                             MeshIndex<VecField::dimension> index) const
    {
        if constexpr (hyperMode == HyperMode::constant)
            return constant_hyperresistive_<component>(E, J, index);
        else
            return spatial_hyperresistive_<component>(E, J, B, n, index);
    }


    template<auto component, typename VecField>
    PHARE_ALWAYS_INLINE auto constant_hyperresistive_(double const E, VecField const& J,
                                                      MeshIndex<VecField::dimension> index) const
    { // TODO : https://github.com/PHAREHUB/PHARE/issues/3
        return fixed_fma(-nu, laplacian(layout_, J(component), index), E);
    }


    template<auto component, typename VecField, typename Field>
    PHARE_ALWAYS_INLINE auto spatial_hyperresistive_(double const E, VecField const& J,
                                                     VecField const& B, Field const& n,
                                                     MeshIndex<VecField::dimension> index) const
    {
        // 1 / 4^level without pow: a libcall the loop vectoriser cannot hoist (errno)
        auto const lvlCoeff
            = 1. / static_cast<double>(std::size_t{1} << (2 * layout_.levelNumber()));
        auto constexpr min_density = 0.1;
        auto computeHR             = [&]<auto dst>() PHARE_LAMBDA_ALWAYS_INLINE {
            auto const BxOnE
                = GridLayout::template project<Scalar::Bx, dst>(B(Component::X), index);
            auto const ByOnE
                = GridLayout::template project<Scalar::By, dst>(B(Component::Y), index);
            auto const BzOnE
                = GridLayout::template project<Scalar::Bz, dst>(B(Component::Z), index);
            auto const nOnE = GridLayout::template project<Scalar::rho, dst>(n, index);
            auto b = std::sqrt(fixed_fma(BzOnE, BzOnE, fixed_fma(ByOnE, ByOnE, BxOnE * BxOnE)));
            return fixed_fma(-nu * (b / (nOnE + min_density) + 1) * lvlCoeff,
                                         laplacian(layout_, J(component), index), E);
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
