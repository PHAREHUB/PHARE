#ifndef PHARE_CORE_NUMERICS_PRIMITIVE_CONSERVATIVE_CONVERTER_HPP
#define PHARE_CORE_NUMERICS_PRIMITIVE_CONSERVATIVE_CONVERTER_HPP


#include <array>
#include <cmath>

#include "core/utilities/index/index.hpp"
#include "core/data/vecfield/vecfield_component.hpp"

namespace PHARE::core
{
inline auto vToRhoV(auto const& rho, auto const& Vx, auto const& Vy, auto const& Vz)
{
    auto const rhoVx = rho * Vx;
    auto const rhoVy = rho * Vy;
    auto const rhoVz = rho * Vz;

    return std::array{rhoVx, rhoVy, rhoVz};
}

inline auto vToRhoV(auto const& rho, auto const& V)
{
    return vToRhoV(rho, V[0], V[1], V[2]);
}

// total energy of the ions plus the isothermal electrons: the electrons add the pressure
// Pe = te * rho and the internal energy te * rho * log(rho). With te = 0 this is exactly
// the cold-ion expression.
inline auto eosPToEtot(double const gamma, double const te, auto const& rho, auto const& vx,
                       auto const& vy, auto const& vz, auto const& bx, auto const& by,
                       auto const& bz, auto const& p)
{
    auto const v2   = vx * vx + vy * vy + vz * vz;
    auto const b2   = bx * bx + by * by + bz * bz;
    auto const etot = p / (gamma - 1.0) + 0.5 * rho * v2 + 0.5 * b2;
    return te > 0 ? etot + te * rho * std::log(rho) : etot;
}


template<typename GridLayout>
class ToConservativeConverter
{
    constexpr static auto dimension = GridLayout::dimension;
    using Scalar                    = GridLayout::Scalar;

public:
    ToConservativeConverter(GridLayout const& layout, double const gamma, double const te)
        : layout_{layout}
        , gamma_{gamma}
        , te_{te}
    {
    }

    template<typename Field, typename VecField>
    void operator()(Field const& rho, VecField const& V, VecField const& B, Field const& P,
                    VecField& rhoV, Field& Etot) const
    {
        layout_.evalOnGhostBox(rho,
                               [&](auto&... args) mutable { vToRhoV_(rho, V, rhoV, {args...}); });

        layout_.evalOnGhostBox(rho, [&](auto&... args) mutable {
            eosPToEtot_(gamma_, te_, rho, V, B, P, Etot, {args...});
        });
    }

private:
    template<typename Field, typename VecField>
    static void vToRhoV_(Field const& rho, VecField const& V, VecField& rhoV,
                         MeshIndex<Field::dimension> index)
    {
        auto const& Vx = V(Component::X);
        auto const& Vy = V(Component::Y);
        auto const& Vz = V(Component::Z);

        auto& rhoVx = rhoV(Component::X);
        auto& rhoVy = rhoV(Component::Y);
        auto& rhoVz = rhoV(Component::Z);

        auto&& [x, y, z] = vToRhoV(rho(index), Vx(index), Vy(index), Vz(index));
        rhoVx(index)     = x;
        rhoVy(index)     = y;
        rhoVz(index)     = z;
    }

    template<typename Field, typename VecField>
    static void eosPToEtot_(double const gamma, double const te, Field const& rho,
                            VecField const& V, VecField const& B, Field const& P, Field& Etot,
                            MeshIndex<Field::dimension> index)
    {
        auto const& Vx = V(Component::X);
        auto const& Vy = V(Component::Y);
        auto const& Vz = V(Component::Z);

        auto const& Bx = B(Component::X);
        auto const& By = B(Component::Y);
        auto const& Bz = B(Component::Z);



        auto const bx = GridLayout::template project<Scalar::Bx, Scalar::rho>(Bx, index);
        auto const by = GridLayout::template project<Scalar::By, Scalar::rho>(By, index);
        auto const bz = GridLayout::template project<Scalar::Bz, Scalar::rho>(Bz, index);

        Etot(index) = eosPToEtot(gamma, te, rho(index), Vx(index), Vy(index), Vz(index), bx, by, bz,
                                 P(index));
    }

private:
    GridLayout layout_;

    double const gamma_;
    double const te_;
};

} // namespace PHARE::core

#endif
