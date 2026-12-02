#ifndef PHARE_CORE_NUMERICS_TO_PRIMITIVE_CONVERTER_HPP
#define PHARE_CORE_NUMERICS_TO_PRIMITIVE_CONVERTER_HPP


#include <cmath>

#include "core/utilities/index/index.hpp"
#include "core/data/vecfield/vecfield_component.hpp"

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

// ion pressure from the total energy: the electron internal energy, te * rho * log(rho),
// is removed before the ideal ion relation is inverted. With te = 0 this is exactly the
// cold-ion expression.
auto eosEtotToP(double const gamma, double const te, auto const& rho, auto const& vx,
                auto const& vy, auto const& vz, auto const& bx, auto const& by, auto const& bz,
                auto& etot)
{
    auto const v2 = vx * vx + vy * vy + vz * vz;
    auto const b2 = bx * bx + by * by + bz * bz;

    auto const p = (gamma - 1.0) * (etot - 0.5 * rho * v2 - 0.5 * b2);

    return te > 0 ? p - (gamma - 1.0) * te * rho * std::log(rho) : p;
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
    void operator()(double const gamma, double const te, Field& rho, VecField const& rhoV,
                    VecField const& B, Field& Etot, VecField& V, Field& P) const
    {
        rhoVToVOnGhostBox(rho, rhoV, V);

        eosEtotToPOnGhostBox(gamma, te, rho, rhoV, B, Etot, P);
    }

    // used for diagnostics
    template<typename Field, typename VecField>
    void rhoVToVOnGhostBox(Field& rho, VecField const& rhoV, VecField& V) const
    {
        layout_.evalOnGhostBox(rho,
                               [&](auto&... args) mutable { rhoVToV_(rho, rhoV, V, {args...}); });
    }

    template<typename Field, typename VecField>
    void eosEtotToPOnGhostBox(double const gamma, double const te, Field const& rho,
                              VecField const& rhoV, VecField const& B, Field& Etot, Field& P) const
    {
        layout_.evalOnGhostBox(rho, [&](auto&... args) mutable {
            eosEtotToP_(gamma, te, rho, rhoV, B, Etot, P, {args...});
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

    template<typename Field, typename VecField>
    static void eosEtotToP_(double const gamma, double const te, Field const& rho,
                            VecField const& rhoV, VecField const& B, Field const& Etot, Field& P,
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
        auto const bx = GridLayout::template project<Scalar::Bx, Scalar::rho>(Bx, index);
        auto const by = GridLayout::template project<Scalar::By, Scalar::rho>(By, index);
        auto const bz = GridLayout::template project<Scalar::Bz, Scalar::rho>(Bz, index);
        P(index)      = eosEtotToP(gamma, te, rho(index), vx, vy, vz, bx, by, bz, Etot(index));
    }


private:
    GridLayout layout_;
};

} // namespace PHARE::core

#endif
