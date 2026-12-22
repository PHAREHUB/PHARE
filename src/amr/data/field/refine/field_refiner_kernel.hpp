#ifndef PHARE_FIELD_REFINER_KERNEL_HPP
#define PHARE_FIELD_REFINER_KERNEL_HPP


#include "phare_mpi.hpp" // IWYU pragma: keep

#include "core/def.hpp"
#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/numerics/refinement/slope_rules.hpp"
#include "core/utilities/strings.hpp"

#include <SAMRAI/hier/Box.h>
#include <SAMRAI/hier/IntVector.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>


namespace PHARE::amr
{

/**
 * @brief Supported field-refinement orders, shared by RefinementConfig and the kernel factories,
 * which dispatch the value to the corresponding compile-time stencil.
 */
enum class FieldRefinementOrder { Linear = 2, Cubic = 4 };


//! Slope rule limiting the refinement along the dual directions of a quantity, see
//! core/numerics/refinement/slope_rules.hpp. None is the unlimited refinement.
enum class FieldRefinementLimiter { None, MCGate, WENOAO };

//! Name of each limiter in the simulation input.
using LimiterName = std::pair<FieldRefinementLimiter, std::string_view>;
inline constexpr std::array<LimiterName, 3> limiterNames{{
    {FieldRefinementLimiter::None, "none"},
    {FieldRefinementLimiter::MCGate, "mc_gate"},
    {FieldRefinementLimiter::WENOAO, "weno_ao"},
}};

NO_DISCARD inline std::string limiterName(FieldRefinementLimiter const rule)
{
    return std::string{std::ranges::find(limiterNames, rule, &LimiterName::first)->second};
}

//! Limiter named `name` in the simulation input (inverse of limiterName); throws when unknown.
NO_DISCARD inline FieldRefinementLimiter limiterFromName(std::string const& name)
{
    auto const named = std::ranges::find(limiterNames, name, &LimiterName::second);
    if (named != limiterNames.end())
        return named->first;

    std::string known;
    for (auto const& entry : limiterNames)
        known += (known.empty() ? "" : ", ") + std::string{entry.second};
    throw std::runtime_error("unknown refinement limiter: " + name + " (" + known + ")");
}

/**
 * @brief Call `fn` with `std::type_identity<Rule>` for the slope rule of `limiter`.
 *
 * The one place mapping the runtime choice to a rule type: a new rule is a type in
 * slope_rules.hpp, an enumerator with its name (limiterNames) and a case here.
 * FieldRefinementLimiter::None has no rule type (it is CompositeFieldRefiner): callers handle it
 * first.
 */
template<typename Fn>
decltype(auto) withRule(FieldRefinementLimiter const limiter, Fn&& fn)
{
    switch (limiter)
    {
        case FieldRefinementLimiter::None: break;
        case FieldRefinementLimiter::MCGate:
            return fn(std::type_identity<core::refinement::MCGateRule>{});
        case FieldRefinementLimiter::WENOAO:
            return fn(std::type_identity<core::refinement::WENOAORule>{});
    }
    throw std::logic_error("no slope rule for this FieldRefinementLimiter: the unlimited "
                           "refinement is CompositeFieldRefiner");
}

/**
 * @brief withRule for the kernels of a refinement order: throws when the rule of `limiter` is not
 * one of that order.
 */
template<typename Fn>
decltype(auto) withRule(FieldRefinementOrder const order, FieldRefinementLimiter const limiter,
                        Fn&& fn)
{
    return withRule(limiter, [&]<typename Rule>(std::type_identity<Rule> const rule) {
        if (static_cast<std::size_t>(order) != Rule::order)
            throw std::runtime_error("refinement limiter '" + limiterName(limiter)
                                     + "' is a limiter of the refinement of order "
                                     + std::to_string(Rule::order) + ", not "
                                     + std::to_string(static_cast<int>(order)));
        return fn(rule);
    });
}

/**
 * @brief Slope limiter of the field refinement and the parameter its rule runs with.
 *
 * Checked at construction: only a rule with a parameter takes one, a finite non-negative number,
 * and an absent one is the rule's default.
 */
class RefinementLimiter
{
public:
    RefinementLimiter() = default;

    explicit RefinementLimiter(FieldRefinementLimiter const rule,
                               std::optional<double> const param = std::nullopt)
        : rule_{rule}
    {
        bool const takesParameter = rule != FieldRefinementLimiter::None
                                    and withRule(rule, []<typename Rule>(std::type_identity<Rule>) {
                                            return Rule::hasParameter;
                                        });
        if (!takesParameter)
        {
            if (param)
                throw std::runtime_error("refinement limiter '" + limiterName(rule)
                                         + "' takes no parameter (refinement_limiter_param given: "
                                         + core::to_string_exact(*param) + ")");
            return;
        }

        if (param and (!std::isfinite(*param) or *param < 0.))
            throw std::runtime_error("refinement_limiter_param of '" + limiterName(rule)
                                     + "' must be a finite non-negative number (given: "
                                     + core::to_string_exact(*param) + ")");

        param_ = param ? *param : withRule(rule, []<typename Rule>(std::type_identity<Rule>) {
            return Rule::defaultParam;
        });
    }

    NO_DISCARD FieldRefinementLimiter rule() const { return rule_; }

    //! the parameter of the rule; 0 for a rule without one and for None
    NO_DISCARD double param() const { return param_; }

    bool operator==(RefinementLimiter const&) const = default;

private:
    FieldRefinementLimiter rule_ = FieldRefinementLimiter::None;
    double param_                = 0.;
};

/**
 * @brief Runtime-dispatched field-refinement seam.
 *
 * The order is passed as a value so it adds no instantiations of the refine operators and
 * messengers, which depend on this interface rather than on the stencil tables.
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
