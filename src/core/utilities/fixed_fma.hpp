#ifndef PHARE_CORE_UTILITIES_FIXED_FMA_HPP
#define PHARE_CORE_UTILITIES_FIXED_FMA_HPP

#include "core/def.hpp"

#include <algorithm>
#include <cmath>
#include <concepts>
#include <type_traits>

namespace PHARE::core
{
// A value whose products are rounded by one fixed rule instead of being left to the compiler.
// With gcc's default -ffp-contract=fast, `a*b + c*d` may fuse either product into an FMA, and gcc
// picks differently in a vectorized loop and its scalar remainder, so two copies of a node shared
// between patches differ by 1 ulp (#1611). A single product can differ too: gcc may fuse it in the
// vector loop, and not in the remainder, which has branches.
//
// Wrap the values a formula reads with fixed_fma() and write the formula as usual. In a sum, a
// product is always fused; of two products the right one is, and the left one is rounded first.
// raw() gives the result back.
template<typename T>
struct FixedFma
{
    T v;
};

// a*b, not yet rounded. Deliberately not convertible to T: mixed with a plain T, the compiler
// would be free to fuse it again.
template<typename T>
struct FixedProduct
{
    T a, b;
};

namespace detail
{
#if defined(__FP_FAST_FMA) || defined(FP_FAST_FMA) || defined(__FMA__)
    constexpr bool has_fma = true;
#else
    // no FMA hardware: nothing to fuse, and std::fma would be a slow libm call
    constexpr bool has_fma = false;
#endif

    template<typename T>
    PHARE_ALWAYS_INLINE T multiply_add(T const a, T const b, T const c)
    {
        if constexpr (has_fma)
            return std::fma(a, b, c);
        else
            return c + a * b;
    }

    // as an FMA, so that the compiler does not see a product that it could fuse in a later sum
    template<typename T>
    PHARE_ALWAYS_INLINE T rounded(FixedProduct<T> const p)
    {
        if constexpr (has_fma)
            return std::fma(p.a, p.b, T{0});
        else
            return p.a * p.b;
    }

    template<typename T>
    PHARE_ALWAYS_INLINE T rounded(FixedFma<T> const x)
    {
        return x.v;
    }

    template<typename X>
    struct is_fixed : std::false_type
    {
    };
    template<typename T>
    struct is_fixed<FixedFma<T>> : std::true_type
    {
    };
    template<typename T>
    struct is_fixed<FixedProduct<T>> : std::true_type
    {
    };
} // namespace detail

template<typename X>
concept Fixed = detail::is_fixed<X>::value;

template<std::floating_point T>
PHARE_ALWAYS_INLINE auto fixed_fma(T const v)
{
    return FixedFma<T>{v};
}

template<Fixed X>
PHARE_ALWAYS_INLINE auto fixed_fma(X const x)
{
    return FixedFma{detail::rounded(x)};
}

template<std::floating_point T>
PHARE_ALWAYS_INLINE T raw(T const v)
{
    return v;
}

template<Fixed X>
PHARE_ALWAYS_INLINE auto raw(X const x)
{
    return detail::rounded(x);
}

// a product used several times, rounded once for all of them; a plain number stays as it is
template<std::floating_point T>
PHARE_ALWAYS_INLINE T round_once(T const v)
{
    return v;
}

template<Fixed X>
PHARE_ALWAYS_INLINE auto round_once(X const x)
{
    return fixed_fma(x);
}

// at least one of the two is fixed, the other one may be a plain number
template<typename L, typename R>
concept FixedOperands
    = (Fixed<L> and (Fixed<R> or std::floating_point<R>)) or (std::floating_point<L> and Fixed<R>);


template<typename T>
PHARE_ALWAYS_INLINE auto operator-(FixedFma<T> const x)
{
    return FixedFma<T>{-x.v};
}

template<typename T>
PHARE_ALWAYS_INLINE auto operator-(FixedProduct<T> const x)
{
    return FixedProduct<T>{-x.a, x.b};
}

template<typename L, typename R>
    requires FixedOperands<L, R>
PHARE_ALWAYS_INLINE auto operator*(L const l, R const r)
{
    return FixedProduct{raw(l), raw(r)};
}

template<typename L, typename R>
    requires FixedOperands<L, R>
PHARE_ALWAYS_INLINE auto operator/(L const l, R const r)
{
    return FixedFma{raw(l) / raw(r)};
}

template<typename L, typename R>
    requires FixedOperands<L, R>
PHARE_ALWAYS_INLINE auto operator+(L const l, R const r)
{
    if constexpr (requires {
                      l.b;
                      r.b;
                  })
        return FixedFma{detail::multiply_add(r.a, r.b, l.a * l.b)};
    else if constexpr (requires { r.b; })
        return FixedFma{detail::multiply_add(r.a, r.b, raw(l))};
    else if constexpr (requires { l.b; })
        return FixedFma{detail::multiply_add(l.a, l.b, raw(r))};
    else
        return FixedFma{raw(l) + raw(r)};
}

template<typename L, typename R>
    requires FixedOperands<L, R>
PHARE_ALWAYS_INLINE auto operator-(L const l, R const r)
{
    return l + (-r);
}

template<typename L, typename R>
    requires FixedOperands<L, R>
PHARE_ALWAYS_INLINE bool operator<(L const l, R const r)
{
    return raw(l) < raw(r);
}

template<typename L, typename R>
    requires FixedOperands<L, R>
PHARE_ALWAYS_INLINE bool operator>(L const l, R const r)
{
    return raw(l) > raw(r);
}

template<Fixed X>
PHARE_ALWAYS_INLINE auto sqrt(X const x)
{
    return FixedFma{std::sqrt(raw(x))};
}

template<Fixed X>
PHARE_ALWAYS_INLINE auto abs(X const x)
{
    return FixedFma{std::abs(raw(x))};
}

template<typename L, typename R>
    requires FixedOperands<L, R>
PHARE_ALWAYS_INLINE auto min(L const l, R const r)
{
    return FixedFma{std::min(raw(l), raw(r))};
}

template<typename L, typename R>
    requires FixedOperands<L, R>
PHARE_ALWAYS_INLINE auto max(L const l, R const r)
{
    return FixedFma{std::max(raw(l), raw(r))};
}

} // namespace PHARE::core

#endif
