#ifndef PHARE_FIELD_REFINER_KERNEL_HPP
#define PHARE_FIELD_REFINER_KERNEL_HPP


#include "phare_mpi.hpp" // IWYU pragma: keep

#include "core/def.hpp"
#include "core/data/grid/gridlayoutdefs.hpp"

#include <SAMRAI/hier/Box.h>
#include <SAMRAI/hier/IntVector.h>

#include <array>
#include <cstddef>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>


namespace PHARE::amr
{

/**
 * @brief Supported field-refinement orders, shared by RefinementConfig and the kernel factories.
 *
 * Linear (order 2) is the only supported value for now. A raw dict int is validated against this
 * enum in exactly one place, RefinementConfig::FROM; the factories below take the enum and so need
 * no order check of their own.
 */
enum class FieldRefinementOrder { Linear = 2 };


//! Slope rule limiting the refinement along the dual directions of a quantity, see
//! core/numerics/refinement/slope_rules.hpp. None is the unlimited refinement.
enum class FieldRefinementLimiter { None, MCGate, AO5Z };

//! Name of a limiter in the simulation input ("none", "mc_gate", "ao5z").
NO_DISCARD inline std::string limiterName(FieldRefinementLimiter const rule)
{
    switch (rule)
    {
        case FieldRefinementLimiter::None: return "none";
        case FieldRefinementLimiter::MCGate: return "mc_gate";
        case FieldRefinementLimiter::AO5Z: return "ao5z";
    }
    throw std::logic_error("unknown FieldRefinementLimiter");
}

//! Every limiter: what limiterFromName accepts. A new enumerator is added here too.
inline constexpr std::array refinementLimiters{
    FieldRefinementLimiter::None, FieldRefinementLimiter::MCGate, FieldRefinementLimiter::AO5Z};

//! Limiter named `name` in the simulation input (inverse of limiterName); throws when unknown.
NO_DISCARD inline FieldRefinementLimiter limiterFromName(std::string const& name)
{
    std::string known;
    for (auto const rule : refinementLimiters)
    {
        if (name == limiterName(rule))
            return rule;
        known += (known.empty() ? "" : ", ") + limiterName(rule);
    }
    throw std::runtime_error("unknown refinement limiter: " + name + " (" + known + ")");
}

/**
 * @brief Slope limiter of the field refinement and its optional parameter.
 *
 * An empty `param` means the rule's default. A parameter given to a rule that takes none is an
 * error (ruleParameter, sweep_field_refiner.hpp).
 */
struct RefinementLimiter
{
    FieldRefinementLimiter rule = FieldRefinementLimiter::None;
    std::optional<double> param = std::nullopt;

    bool operator==(RefinementLimiter const&) const = default;
};

/**
 * @brief Runtime-dispatched field-refinement seam.
 *
 * The refinement order is a runtime dict value, so it must not become a template parameter of the
 * refine operators and messengers: that would carry it into the build permutation id and multiply
 * the compiled permutations. This seam is what keeps it runtime — operators and messengers depend
 * on the interface, never on the stencil tables.
 *
 * refineBox() takes one overlap box and loops over its fine indices internally, so the virtual
 * call is paid once per box rather than once per index.
 */
template<typename GridLayoutT, typename FieldT>
struct IFieldRefineKernel
{
    static constexpr std::size_t dimension = GridLayoutT::dimension;

    virtual void refineBox(FieldT const& sourceField, FieldT& destinationField,
                           SAMRAI::hier::Box const& intersectionBox,
                           std::array<core::QtyCentering, dimension> const& centering,
                           SAMRAI::hier::Box const& destFieldBox,
                           SAMRAI::hier::Box const& sourceFieldBox,
                           SAMRAI::hier::IntVector const& ratio) const
        = 0;

    /**
     * @brief Coarse-cell stencil half-width this kernel reads around each anchor.
     *
     * SAMRAI provisions coarse (source) ghost layers from RefineOperator::getStencilWidth before
     * prolongation. order 2 reads ±1 coarse cell (both the dual ±¼ ladder and the primal
     * midpoint), so it is order/2. Reported up through the holding operator.
     */
    virtual int coarseStencilWidth() const = 0;

    virtual ~IFieldRefineKernel() = default;
};


/**
 * @brief Build the field-refinement kernel of an order and limiter: the unlimited compile-time
 * table (CompositeFieldRefiner) without a limiter, the sweep kernel of the selected rule
 * (SweepFieldRefiner) otherwise.
 *
 * Defined with the concrete kernels (sweep_field_refiner.hpp); declared here so the refine
 * operators and the messengers depend only on the seam.
 */
template<typename GridLayoutT, typename FieldT>
std::unique_ptr<IFieldRefineKernel<GridLayoutT, FieldT>>
makeRefineKernel(FieldRefinementOrder order, RefinementLimiter const& limiter = {});

/**
 * @brief Build the stage-1 magnetic refinement kernel of the div-free magnetic prolongation.
 *
 * Fills every fine face per component with the kernel of makeRefineKernel, and makes no ∇·B claim:
 * ∇·B-freeness comes from the stage-2 touch-up (magnetic_refine_patch_strategy.hpp).
 */
template<typename GridLayoutT, typename FieldT>
std::unique_ptr<IFieldRefineKernel<GridLayoutT, FieldT>>
makeMagneticRefineKernel(FieldRefinementOrder order, RefinementLimiter const& limiter = {});


} // namespace PHARE::amr


#endif
