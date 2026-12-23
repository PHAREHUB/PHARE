#ifndef PHARE_CORE_NUMERICS_TO_PRIMITIVE_CONVERTER_HPP
#define PHARE_CORE_NUMERICS_TO_PRIMITIVE_CONVERTER_HPP


#include "core/utilities/index/index.hpp"
#include "core/utilities/point/point.hpp"
#include "core/data/vecfield/vecfield_component.hpp"

#include <cstdint>

namespace PHARE::core
{
static auto const min_value = std::sqrt(1024 * std::numeric_limits<double>::min());

auto rhoVToV(auto& rho, auto const& rhoVx, auto const& rhoVy, auto const& rhoVz)
{
    auto const vx = rhoVx / rho;
    auto const vy = rhoVy / rho;
    auto const vz = rhoVz / rho;

    return std::make_tuple(vx, vy, vz);
}

auto eosEtotToP(double const gamma, auto const& rho, auto const& vx, auto const& vy, auto const& vz,
                auto const& bx, auto const& by, auto const& bz, auto& etot)
{
    auto const v2 = vx * vx + vy * vy + vz * vz;
    auto const b2 = bx * bx + by * by + bz * bz;

    auto p = (gamma - 1.0) * (etot - 0.5 * rho * v2 - 0.5 * b2);
    // p      = (p < 0.) ? 1.0e-5 : p; //tbd maybe not needed
    // etot = p / (gamma - 1.0) + 0.5 * rho * v2 + 0.5 * b2;

    return p;
}



template<typename GridLayout>
class ToPrimitiveConverter
{
    constexpr static auto dimension = GridLayout::dimension;
    using Scalar                    = GridLayout::Scalar;

public:
    ToPrimitiveConverter(GridLayout const& layout)
        : layout_{layout}
    {
    }

    template<typename Field, typename VecField>
    void operator()(double const gamma, Field& rho, VecField const& rhoV, VecField const& B,
                    Field& Etot, VecField& V, Field& P) const
    {
        rhoVToVOnGhostBox(rho, rhoV, V);

        eosEtotToPOnGhostBox(gamma, rho, rhoV, B, Etot, P);
    }

    template<typename Field, typename VecField>
    void pointValuesOnShrinkedGhostBox(double const gamma, Field& rho, VecField const& rhoV,
                                       VecField const& B, Field& Etot, VecField& V, Field& P,
                                       std::uint32_t const shrink) const
    {
        Point const amount{ConstArray<std::uint32_t, dimension>(shrink)};

        layout_.evalOnShrinkedGhostBox(
            rho, amount, [&](auto&... args) mutable { rhoVToV_(rho, rhoV, V, {args...}); });
        layout_.evalOnShrinkedGhostBox(rho, amount, [&](auto&... args) mutable {
            eosEtotToP_<4>(gamma, rho, rhoV, B, Etot, P, {args...});
        });
    }

    // used for diagnostics
    template<typename Field, typename VecField>
    void rhoVToVOnGhostBox(Field& rho, VecField const& rhoV, VecField& V) const
    {
        layout_.evalOnGhostBox(rho,
                               [&](auto&... args) mutable { rhoVToV_(rho, rhoV, V, {args...}); });
    }

    template<typename Field, typename VecField>
    void eosEtotToPOnGhostBox(double const gamma, Field const& rho, VecField const& rhoV,
                              VecField const& B, Field& Etot, Field& P) const
    {
        layout_.evalOnGhostBox(rho, [&](auto&... args) mutable {
            eosEtotToP_(gamma, rho, rhoV, B, Etot, P, {args...});
        });
    }

private:
    template<typename Field, typename VecField>
    static void rhoVToV_(Field& rho, VecField const& rhoV, VecField& V,
                         MeshIndex<Field::dimension> index)
    {
        auto const& rhoVx = rhoV(Component::X);
        auto const& rhoVy = rhoV(Component::Y);
        auto const& rhoVz = rhoV(Component::Z);

        auto& Vx = V(Component::X);
        auto& Vy = V(Component::Y);
        auto& Vz = V(Component::Z);

        auto&& [x, y, z] = rhoVToV(rho(index), rhoVx(index), rhoVy(index), rhoVz(index));
        Vx(index)        = x;
        Vy(index)        = y;
        Vz(index)        = z;
    }

    template<std::uint8_t order = 2, typename Field, typename VecField>
    static void eosEtotToP_(double const gamma, Field const& rho, VecField const& rhoV,
                            VecField const& B, Field& Etot, Field& P,
                            MeshIndex<Field::dimension> index)
    {
        auto const& rhoVx = rhoV(Component::X);
        auto const& rhoVy = rhoV(Component::Y);
        auto const& rhoVz = rhoV(Component::Z);

        auto const& Bx = B(Component::X);
        auto const& By = B(Component::Y);
        auto const& Bz = B(Component::Z);

        auto const vx = rhoVx(index) / rho(index);
        auto const vy = rhoVy(index) / rho(index);
        auto const vz = rhoVz(index) / rho(index);
        auto const bx = GridLayout::template project<Scalar::Bx, Scalar::rho, order>(Bx, index);
        auto const by = GridLayout::template project<Scalar::By, Scalar::rho, order>(By, index);
        auto const bz = GridLayout::template project<Scalar::Bz, Scalar::rho, order>(Bz, index);
        P(index)      = eosEtotToP(gamma, rho(index), vx, vy, vz, bx, by, bz, Etot(index));
    }


private:
    GridLayout layout_;
};

} // namespace PHARE::core

#endif
