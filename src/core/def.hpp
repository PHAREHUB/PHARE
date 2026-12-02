#ifndef PHARE_CORE_DEF_HPP
#define PHARE_CORE_DEF_HPP

#include <type_traits>

#define NO_DISCARD [[nodiscard]]

// inline regardless of the compiler's heuristics, for small hot kernels whose inlining
//  otherwise flips with unrelated changes elsewhere in the translation unit
//  PHARE_LAMBDA_ALWAYS_INLINE goes after a lambda's parameter list
#if defined(__GNUC__) || defined(__clang__)
#define PHARE_LAMBDA_ALWAYS_INLINE __attribute__((always_inline))
#define PHARE_ALWAYS_INLINE __attribute__((always_inline)) inline
#else
#define PHARE_LAMBDA_ALWAYS_INLINE
#define PHARE_ALWAYS_INLINE inline
#endif

// on a loop that must vectorise, whose iterations are independent but which reads and writes
// more arrays than the compiler checks for overlap at run time: lets it vectorise without those
// checks. clang's only way to state the independence also requires vectorisation, so there a loop
// it cannot vectorise is a -Wpass-failed warning.
#if defined(__INTEL_LLVM_COMPILER)
#define PHARE_VECTORIZE_IVDEP _Pragma("ivdep") _Pragma("clang loop vectorize(assume_safety)")
#elif defined(__clang__)
#define PHARE_VECTORIZE_IVDEP _Pragma("clang loop vectorize(assume_safety)")
#elif defined(__GNUC__)
#define PHARE_VECTORIZE_IVDEP _Pragma("GCC ivdep")
#else
#define PHARE_VECTORIZE_IVDEP
#endif

#if !defined(NDEBUG) || defined(PHARE_FORCE_DEBUG_DO)
#define PHARE_DEBUG_DO(...) __VA_ARGS__
#else
#define PHARE_DEBUG_DO(...)
#endif

#define _PHARE_TO_STR(x) #x // convert macro text to string
#define PHARE_TO_STR(x) _PHARE_TO_STR(x)

#define PHARE_TOKEN_PASTE(x, y) x##y
#define PHARE_STR_CAT(x, y) PHARE_TOKEN_PASTE(x, y)


namespace PHARE::core
{


template<typename T>
concept FloatingPoint = std::is_floating_point_v<T>;



NO_DISCARD bool isUsable(auto const&... args)
{
    auto check = [](auto const& arg) {
        if constexpr (std::is_pointer_v<std::decay_t<decltype(arg)>>)
            return arg != nullptr;
        else
            return arg.isUsable();
    };
    return (check(args) && ...);
}


NO_DISCARD bool isSettable(auto const&... args)
{
    auto check = [](auto const& arg) {
        if constexpr (std::is_pointer_v<std::decay_t<decltype(arg)>>)
            return arg == nullptr;
        else
            return arg.isSettable();
    };
    return (check(args) && ...);
}

} // namespace PHARE::core

#endif // PHARE_CORE_DEF_HPP
