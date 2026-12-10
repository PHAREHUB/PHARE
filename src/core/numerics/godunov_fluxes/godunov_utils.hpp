#ifndef CORE_NUMERICS_GODUNOV_GODUNOV_UTILS_HPP
#define CORE_NUMERICS_GODUNOV_GODUNOV_UTILS_HPP

#include "core/data/field/field.hpp"
#include "core/data/tensorfield/tensorfield.hpp"
#include "core/data/tensorfield/tensorfield_traits.hpp"
#include "core/data/vecfield/vecfield_component.hpp"
#include "core/models/quantities/mhd_quantities.hpp"
#include "core/numerics/primite_conservative_converter/to_conservative_converter.hpp"
#include "core/utilities/algorithm.hpp"
#include "core/utilities/index/index.hpp"

#include <array>
#include <cassert>
#include <cstddef>

namespace PHARE::core
{
template<typename Float = double>
struct PerIndexVector
{
    // macOS compiler does not support template deduction for aggregates
    PerIndexVector() = default;

    PerIndexVector(Float x, Float y, Float z)
        : x{x}
        , y{y}
        , z{z}
    {
    }

    auto& operator()(auto xyz)
    {
        // could have some better static checks here
        auto const i = static_cast<std::size_t>(xyz);

        if (i == 0)
            return x;
        else if (i == 1)
            return y;
        else
            return z;
    }

    auto operator()(auto xyz) const
    {
        // could have some better static checks here
        auto const i = static_cast<std::size_t>(xyz);

        if (i == 0)
            return x;
        else if (i == 1)
            return y;
        else
            return z;
    }

    Float x = 0, y = 0, z = 0;
};

template<typename Field>
PerIndexVector<typename Field::value_type&> toPerIndexVector(Field& field,
                                                             MeshIndex<Field::dimension> idx)
{
    return PerIndexVector<typename Field::value_type&>{
        field(Component::X)(idx), field(Component::Y)(idx), field(Component::Z)(idx)};
}


template<typename Float>
struct PerIndex
{
    PerIndex(Float rho, PerIndexVector<Float> V, PerIndexVector<Float> B, Float P)
        : rho{rho}
        , V{V}
        , B{B}
        , P{P}
    {
    }

    auto as_tuple() const { return std::make_tuple(rho, V.x, V.y, V.z, B.x, B.y, B.z, P); }

    void to_conservative(auto const& gamma)
    {
        auto const [rhoVx, rhoVy, rhoVz] = vToRhoV(rho, V.x, V.y, V.z);
        Float Etot                       = eosPToEtot(gamma, rho, V.x, V.y, V.z, B.x, B.y, B.z, P);

        V.x = rhoVx;
        V.y = rhoVy;
        V.z = rhoVz;
        P   = Etot;
    }

    template<typename T>
    PerIndex& operator=(PerIndex<T> const& other)
    {
        rho = other.rho;
        V.x = other.V.x;
        V.y = other.V.y;
        V.z = other.V.z;
        B.x = other.B.x;
        B.y = other.B.y;
        B.z = other.B.z;
        P   = other.P;
        return *this;
    }

    auto& rhoV() { return V; }

    auto& rhoV() const { return V; }

    auto& Etot() { return P; }

    auto& Etot() const { return P; }

    Float rho;
    PerIndexVector<Float> V;
    PerIndexVector<Float> B;
    Float P;

#ifndef NDEBUG
    bool isConservative{
        true}; // does nothing, we need a better system if we want to enforce this (because the we
               // also create already conservative versions of this structure)
#endif
};

template<typename T>
concept ViewVector = requires(T t) {
    typename T::value_type;
    t[0];
} && not IsScalarOrTensorField<T>;

template<typename T>
struct get_value_type
{
    using type = T;
};

template<ViewVector T>
struct get_value_type<T>
{
    using type = T::value_type;
};

template<typename T>
using value_type_t = get_value_type<T>::type;

// one face's flux values, by reference
template<typename Float>
struct FaceFlux
{
    Float& rho;
    PerIndexVector<Float&> rhoV;
    Float& Etot;
};

// the fluxes through the faces normal to one direction, by reference
template<typename Field, typename VecField>
struct DirectionFluxes
{
    Field& rho;
    VecField& rhoV;
    Field& Etot;
};

// the Godunov face fluxes of the hydro variables; B has none, it evolves through the
// constrained-transport electric field
template<typename Field, typename VecField>
struct AllFluxes
{
    using Float                     = Field::value_type;
    static constexpr auto dimension = Field::dimension;

    AllFluxes<value_type_t<Field>, value_type_t<VecField>> operator[](std::size_t i)
        requires((ViewVector<Field>) && (ViewVector<VecField>))
    {
        return AllFluxes<value_type_t<Field>, value_type_t<VecField>>{
            rho_fx[i],  rhoV_fx[i], Etot_fx[i], rho_fy[i], rhoV_fy[i],
            Etot_fy[i], rho_fz[i],  rhoV_fz[i], Etot_fz[i]};
    }

    template<auto direction>
    auto along()
    {
        return along_<direction, Field, VecField>(*this);
    }

    template<auto direction>
    auto along() const
    {
        return along_<direction, Field const, VecField const>(*this);
    }

    template<auto direction, typename F, typename V>
    static DirectionFluxes<F, V> along_(auto& self)
    {
        if constexpr (direction == Direction::X)
            return {self.rho_fx, self.rhoV_fx, self.Etot_fx};
        else if constexpr (direction == Direction::Y)
            return {self.rho_fy, self.rhoV_fy, self.Etot_fy};
        else
            return {self.rho_fz, self.rhoV_fz, self.Etot_fz};
    }

    template<auto direction>
    auto get_dir(MeshIndex<Field::dimension> index)
        requires((!ViewVector<Field>) && (!ViewVector<VecField>))
    {
        auto const f = along<direction>();
        return FaceFlux<Float>{
            f.rho(index),
            {f.rhoV[Component::X](index), f.rhoV[Component::Y](index), f.rhoV[Component::Z](index)},
            f.Etot(index)};
    }

    template<auto direction>
    auto& expose_centering() const
        requires((!ViewVector<Field>) && (!ViewVector<VecField>))
    {
        return along<direction>().rho;
    }

    NO_DISCARD auto getCompileTimeResourcesViewList()
    {
        if constexpr (dimension == 1)
            return std::forward_as_tuple(rho_fx, rhoV_fx, Etot_fx);
        else if constexpr (dimension == 2)
            return std::forward_as_tuple(rho_fx, rhoV_fx, Etot_fx, rho_fy, rhoV_fy, Etot_fy);
        else if constexpr (dimension == 3)
            return std::forward_as_tuple(rho_fx, rhoV_fx, Etot_fx, rho_fy, rhoV_fy, Etot_fy, rho_fz,
                                         rhoV_fz, Etot_fz);
        else
            throw std::runtime_error("Error - AllFluxes - dimension not supported");
    }

    NO_DISCARD auto getCompileTimeResourcesViewList() const
    {
        if constexpr (dimension == 1)
            return std::forward_as_tuple(rho_fx, rhoV_fx, Etot_fx);
        else if constexpr (dimension == 2)
            return std::forward_as_tuple(rho_fx, rhoV_fx, Etot_fx, rho_fy, rhoV_fy, Etot_fy);
        else if constexpr (dimension == 3)
            return std::forward_as_tuple(rho_fx, rhoV_fx, Etot_fx, rho_fy, rhoV_fy, Etot_fy, rho_fz,
                                         rhoV_fz, Etot_fz);
        else
            throw std::runtime_error("Error - AllFluxes - dimension not supported");
    }

    void zero()
    {
        rho_fx.zero();
        rhoV_fx.zero();
        Etot_fx.zero();
        if constexpr (dimension >= 2)
        {
            rho_fy.zero();
            rhoV_fy.zero();
            Etot_fy.zero();
        }
        if constexpr (dimension == 3)
        {
            rho_fz.zero();
            rhoV_fz.zero();
            Etot_fz.zero();
        }
    }

    Field rho_fx;
    VecField rhoV_fx;
    Field Etot_fx;

    Field rho_fy;
    VecField rhoV_fy;
    Field Etot_fy;

    Field rho_fz;
    VecField rhoV_fz;
    Field Etot_fz;
};

struct AllFluxesNames
{
    std::string rho_fx;
    std::string rhoV_fx;
    std::string Etot_fx;

    std::string rho_fy;
    std::string rhoV_fy;
    std::string Etot_fy;

    std::string rho_fz;
    std::string rhoV_fz;
    std::string Etot_fz;

    AllFluxesNames() = default;

    template<typename AllFluxesT>
    explicit AllFluxesNames(AllFluxesT const& f)
        : rho_fx{f.rho_fx.name()}
        , rhoV_fx{f.rhoV_fx.name()}
        , Etot_fx{f.Etot_fx.name()}
        , rho_fy{f.rho_fy.name()}
        , rhoV_fy{f.rhoV_fy.name()}
        , Etot_fy{f.Etot_fy.name()}
        , rho_fz{f.rho_fz.name()}
        , rhoV_fz{f.rhoV_fz.name()}
        , Etot_fz{f.Etot_fz.name()}
    {
    }
};


template<template<typename> typename Op, typename Field, typename VecField>
void operate(AllFluxes<Field, VecField>& dst, AllFluxes<Field, VecField> const& src, auto&&... args)
{
    operate<Op>(dst.rho_fx, src.rho_fx, args...);
    operate<Op>(dst.rhoV_fx, src.rhoV_fx, args...);
    operate<Op>(dst.Etot_fx, src.Etot_fx, args...);

    if constexpr (AllFluxes<Field, VecField>::dimension >= 2)
    {
        operate<Op>(dst.rho_fy, src.rho_fy, args...);
        operate<Op>(dst.rhoV_fy, src.rhoV_fy, args...);
        operate<Op>(dst.Etot_fy, src.Etot_fy, args...);
    }
    if constexpr (AllFluxes<Field, VecField>::dimension == 3)
    {
        operate<Op>(dst.rho_fz, src.rho_fz, args...);
        operate<Op>(dst.rhoV_fz, src.rhoV_fz, args...);
        operate<Op>(dst.Etot_fz, src.Etot_fz, args...);
    }
}

} // namespace PHARE::core

#endif
