#ifndef PHARE_DIAGNOSTIC_DIAGNOSTIC_DOUBLES_HPP
#define PHARE_DIAGNOSTIC_DIAGNOSTIC_DOUBLES_HPP

#include <type_traits>

// diagnostics are written as float unless built with -DPHARE_DIAG_DOUBLES=1
#if !defined(PHARE_DIAG_DOUBLES)
#define PHARE_DIAG_DOUBLES false
#endif

namespace PHARE::diagnostic
{
using DiagnosticFloat_t = std::conditional_t<PHARE_DIAG_DOUBLES, double, float>;
} // namespace PHARE::diagnostic

#endif /* PHARE_DIAGNOSTIC_DIAGNOSTIC_DOUBLES_HPP */
