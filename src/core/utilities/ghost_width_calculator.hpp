#ifndef PHARE_CORE_UTILITIES_GHOST_WIDTH_CALCULATOR_HPP
#define PHARE_CORE_UTILITIES_GHOST_WIDTH_CALCULATOR_HPP

#include <algorithm>
#include <cstdint>

namespace PHARE::core
{

// ============================================================================
// Utility: Round up to nearest even number
// ============================================================================

constexpr inline std::uint32_t roundUpToEven(std::uint32_t n)
{
    return (n % 2 == 0) ? n : n + 1;
}


// ============================================================================
// Ghost Width Computation Functions
// ============================================================================

/**
 * @brief Ghost width of the Hybrid PIC fields, the larger need of the two that read furthest:
 *
 * - the gather of E and B by the outermost ghost particles, whose stencil is one node wider than
 *   the deposit one (Interpolator::computeGatherWeights_)
 * - the noise filter: Ohm's law reads the filtered ion moments on the first ghost layer, and the
 *   filter reads NoiseFilter::reach nodes further
 *
 * Rounded to even so that the ghost box stays a whole-coarse-cell union (lower even / upper odd) at
 * refinement ratio 2 — the invariant the magnetic touch-up's fill-box round-out clips against
 * (see coarse_cell_round_out.hpp and MagneticRefinePatchStrategy::reconstructionRegion)
 */
template<std::uint32_t interp_order>
constexpr std::uint32_t nbrGhostsFromInterpOrder()
{
    static_assert(interp_order >= 1 and interp_order <= 3);
    std::uint32_t constexpr particleGhostWidth = interp_order == 1 ? 1 : 2;
    std::uint32_t constexpr gatherNeeds        = particleGhostWidth + interp_order / 2 + 1;
    std::uint32_t constexpr noiseFilterNeeds   = 1 + 3;
    return roundUpToEven(std::max(gatherNeeds, noiseFilterNeeds));
}


/**
 * @brief Compute ghost width for MHD model based on reconstruction stencil.
 *
 * Ghost cells are needed for:
 * - Reconstruction stencil width
 * - Rounded to even so the ghost box stays a whole-coarse-cell union (lower even / upper odd) at
 *   refinement ratio 2 — the invariant the magnetic touch-up's fill-box round-out clips
 *   against (see coarse_cell_round_out.hpp and
 *   MagneticRefinePatchStrategy::reconstructionRegion)
 *
 * There is no layer for J: ampere computes it on the ghost box shrinked by one, and only the
 * non-ideal electric field reads it, on the domain edges: resistivity at the edge, Hall and the
 * hyper-resistive Laplacian one cell away. The flux contributions project that field to the face,
 * so they stay within the domain. See NonIdealElectricField and Godunov::transverse_on_face_.
 */
template<std::uint32_t reconstruction_nghosts>
constexpr std::uint32_t nbrGhostsFromReconstruction()
{
    return roundUpToEven(reconstruction_nghosts);
}


} // namespace PHARE::core

#endif // PHARE_CORE_UTILITIES_GHOST_WIDTH_CALCULATOR_HPP
