#ifndef PHARE_SWEEP_FIELD_REFINER_HPP
#define PHARE_SWEEP_FIELD_REFINER_HPP


#include "phare_mpi.hpp" // IWYU pragma: keep

#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/data/ndarray/ndarray_vector.hpp"
#include "core/numerics/refinement/slope_rules.hpp"
#include "core/utilities/box/box.hpp"
#include "core/utilities/box/box_spans.hpp"
#include "core/utilities/point/point.hpp"

#include "amr/resources_manager/amr_utils.hpp"
#include "amr/utilities/box/amr_box.hpp"
#include "coarse_cell_round_out.hpp"
#include "composite_field_refiner.hpp"
#include "field_refiner_kernel.hpp"

#include <SAMRAI/hier/Box.h>
#include <SAMRAI/hier/IntVector.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <numeric>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>


namespace PHARE::amr
{

/**
 * @brief Call `fn` with `std::type_identity<Rule>` for the slope rule of `limiter`.
 *
 * The one place mapping the runtime choice to a rule type: a new rule is a type in
 * slope_rules.hpp, an enumerator with its name (FieldRefinementLimiter, limiterName,
 * refinementLimiters) and a case here.
 * FieldRefinementLimiter::None has no rule type (it is CompositeFieldRefiner): callers handle it
 * first.
 */
template<typename Fn>
decltype(auto) withRule(FieldRefinementLimiter const limiter, Fn&& fn)
{
    using namespace core::refinement;
    using enum FieldRefinementLimiter;

    switch (limiter)
    {
        case None: break;
        case MCGate: return fn(std::type_identity<MCGateRule>{});
        case AO5Z: return fn(std::type_identity<AO5ZRule>{});
    }
    throw std::logic_error("no slope rule for this FieldRefinementLimiter: the unlimited "
                           "refinement is CompositeFieldRefiner");
}


/**
 * @brief The parameter a rule runs with: `param`, or the rule's default when empty.
 *
 * Throws when a parameter is given to a rule that takes none, or is negative or not finite.
 * `ruleName` is the name used in the message.
 */
template<core::refinement::SlopeRule Rule>
NO_DISCARD double ruleParameter(std::optional<double> const& param,
                                std::string const& ruleName = "unnamed")
{
    if (!param)
        return Rule::defaultParam;

    std::ostringstream given;
    given << *param;

    if (!Rule::hasParameter)
        throw std::runtime_error("refinement limiter '" + ruleName
                                 + "' takes no parameter (refinement_limiter_param given: "
                                 + given.str() + ")");

    if (!std::isfinite(*param) or *param < 0.)
        throw std::runtime_error("refinement_limiter_param of '" + ruleName
                                 + "' must be a finite non-negative number (given: " + given.str()
                                 + ")");
    return *param;
}


/**
 * @brief Throw when the parameter of `limiter` is not one its rule accepts (see ruleParameter;
 * "none" takes no parameter). The one check shared by the input parsing and the kernel factories.
 */
inline void checkLimiterParameter(RefinementLimiter const& limiter)
{
    if (limiter.rule == FieldRefinementLimiter::None)
    {
        if (limiter.param)
        {
            std::ostringstream given;
            given << *limiter.param;
            throw std::runtime_error(
                "refinement limiter 'none' takes no parameter (refinement_limiter_param given: "
                + given.str() + ")");
        }
        return;
    }

    withRule(limiter.rule, [&]<typename Rule>(std::type_identity<Rule>) {
        (void)ruleParameter<Rule>(limiter.param, limiterName(limiter.rule));
    });
}


//! Coarse stencil half-width read when refining with `limiter` (1 without a limiter).
NO_DISCARD inline int limiterStencilWidth(RefinementLimiter const& limiter)
{
    if (limiter.rule == FieldRefinementLimiter::None)
        return 1;

    return withRule(limiter.rule,
                    []<typename Rule>(std::type_identity<Rule>) -> int { return Rule::width; });
}


/**
 * @brief Throw when fields with `fieldGhostWidth` ghost layers cannot be refined with `limiter`.
 *
 * The divergence-free magnetic prolongation runs over fill boxes rounded out to whole coarse
 * cells, which stay inside the allocation only if the field ghost width is at least the coarse
 * stencil width plus one (MagneticRefinePatchStrategy::reconstructionRegion). The unlimited
 * refinement and the 3-point rules fit every layout; a 5-point rule does not fit the layouts
 * with 2 ghost layers (hybrid at interpolation order 1, MHD with constant reconstruction).
 */
inline void checkLimiterFitsGhostWidth(RefinementLimiter const& limiter,
                                       std::uint32_t const fieldGhostWidth)
{
    auto const needed = static_cast<std::uint32_t>(limiterStencilWidth(limiter)) + 1;
    if (fieldGhostWidth < needed)
        throw std::runtime_error(
            "refinement limiter '" + limiterName(limiter.rule) + "' needs at least "
            + std::to_string(needed) + " field ghost layers, this model has "
            + std::to_string(fieldGhostWidth)
            + " (hybrid at interpolation order 1 and MHD with constant reconstruction have 2)");
}


namespace detail
{
    //! Values on a box of AMR indices, NaN until written.
    template<std::size_t dim>
    struct BoxValues
    {
        using Point_t = core::Point<int, dim>;

        explicit BoxValues(core::Box<int, dim> const& box_)
            : box{box_}
            , values{shape_(box_), std::numeric_limits<double>::quiet_NaN()}
        {
        }

        core::Box<int, dim> box;
        core::NdArrayVector<dim, double> values;

        NO_DISCARD double& operator()(Point_t const& amr) { return values(local_(amr)); }
        NO_DISCARD double operator()(Point_t const& amr) const { return values(local_(amr)); }

        NO_DISCARD bool empty() const
        {
            for (std::size_t d = 0; d < dim; ++d)
                if (box.upper[d] < box.lower[d])
                    return true;
            return false;
        }

    private:
        static std::array<std::uint32_t, dim> shape_(core::Box<int, dim> const& b)
        {
            std::array<std::uint32_t, dim> shape{};
            for (std::size_t d = 0; d < dim; ++d)
                shape[d] = b.upper[d] < b.lower[d]
                               ? 0u
                               : static_cast<std::uint32_t>(b.upper[d] - b.lower[d] + 1);
            return shape;
        }

        std::array<std::uint32_t, dim> local_(Point_t const& amr) const
        {
            std::array<std::uint32_t, dim> local{};
            for (std::size_t d = 0; d < dim; ++d)
                local[d] = static_cast<std::uint32_t>(amr[d] - box.lower[d]);
            return local;
        }
    };

    //! Children of a fine region, before they are written to a field.
    template<std::size_t dim>
    using FineBlock = BoxValues<dim>;


    /**
     * @brief Slope-limited refinement fill: sequential 1D refinements, one direction at a time,
     * the slope along a dual direction chosen by `Rule`.
     *
     * For a direction order (d1, d2[, d3]) the fill refines along d1 every coarse line of the
     * anchors grown by the stencil in the other directions, then along d2 the lines of that
     * half-refined block, one per fine index of d1, then along d3. Slopes of later sweeps are
     * taken from already refined values. Along a direction:
     *   - dual: at the coarse anchor I the rule reads the line u(I + k), k = -width..width, and
     *     returns a slope s from it and the unlimited slope c = (u(I + 1) - u(I - 1)) / 2; the
     *     children are u(I) -+ s / 4;
     *   - primal: copy of node I, midpoint of the nodes I and I+1.
     *
     * The result is the mean over all direction orders, so that no direction is favoured. Every
     * sweep conserves the coarse value (the two children of a dual row average to it), hence so
     * does the mean. With a rule returning the unlimited slope every sweep is linear and the
     * result is the tensor product of CompositeFieldRefiner.
     */
    template<std::size_t dim, std::size_t order, core::refinement::SlopeRule Rule>
    struct SweepFill
    {
        static_assert(order == 2, "slope-limited refinement is order 2 (Linear)");

        static constexpr int width = Rule::width;

        static constexpr int coarseStencilWidth() { return Rule::width; }

        /**
         * @brief Children on `fineRegion` (AMR fine indices of the quantity's centering) from
         * `coarse`, a callable Point<int, dim> (AMR coarse index) -> double defined on the anchors
         * of the region grown by `width`. `param` is the rule's parameter.
         *
         * A non-finite coarse value read beyond the 3-point stencil of the unlimited refinement
         * (more than 1 coarse cell from every anchor along a dual direction) throws, checked once
         * on entry: a rule never falls back silently to a narrower one. Within that stencil a NaN
         * propagates into the children as in the unlimited refinement; one that a 5-point line of
         * another anchor reads at offset 2 throws too.
         */
        template<typename CoarseFn>
        static FineBlock<dim>
        refineRegion(CoarseFn const& coarse, core::Box<int, dim> const& fineRegion,
                     std::array<core::QtyCentering, dim> const& centering, double const param)
        {
            return sweeps_(coarse, fineRegion, centering, param);
        }

        /**
         * @brief refineRegion on `region`, then write the fine indices still NaN, anchored as
         * CompositeFill::fill.
         */
        template<typename FieldT>
        static void
        fill(FieldT const& sourceField, FieldT& destinationField, SAMRAI::hier::Box const& region,
             std::array<core::QtyCentering, dim> const& centering,
             SAMRAI::hier::Box const& destFieldBox, SAMRAI::hier::Box const& sourceFieldBox,
             SAMRAI::hier::IntVector const& ratio, double const param)
        {
            for (std::size_t d = 0; d < dim; ++d)
                if (ratio(d) != 2)
                    throw std::runtime_error(
                        "slope-limited field refinement supports refinement ratio 2 only");

            if (region.empty())
                return;

            auto const sourceBox = phare_box_from<dim>(sourceFieldBox);
            auto const coarse    = [&](core::Point<int, dim> const& coarseAMR) -> double {
                if (!core::isIn(coarseAMR, sourceBox))
                    throw std::runtime_error("slope-limited field refinement reads coarse index "
                                                + pointStr_(coarseAMR)
                                                + " outside the source field box");
                return sourceField(AMRToLocal(coarseAMR, sourceFieldBox));
            };

            auto const block = refineRegion(coarse, phare_box_from<dim>(region), centering, param);

            core::for_each_point(block.box, [&](auto const& fineIndex) {
                if (auto& dst = destinationField(AMRToLocal(fineIndex, destFieldBox));
                    std::isnan(dst))
                    dst = block(fineIndex);
            });
        }

    private:
        using Point_t = core::Point<int, dim>;

        /**
         * @brief The anchors whose lines a region reads: the anchors of the region, and
         * in a primal direction also node I+1 of the last anchor when the region ends
         * between nodes.
         */
        static core::Box<int, dim>
        lineAnchors_(core::Box<int, dim> const& fineRegion,
                     std::array<core::QtyCentering, dim> const& centering)
        {
            core::Box<int, dim> box{toCoarseIndex<dim>(fineRegion.lower),
                                    toCoarseIndex<dim>(fineRegion.upper)};
            for (std::size_t d = 0; d < dim; ++d)
                if (centering[d] == core::QtyCentering::primal and isOddIndex(fineRegion.upper[d]))
                    box.upper[d] += 1;
            return box;
        }

        /**
         * @brief Throw on a non-finite coarse value the region reads only through the rule's
         * extension of the stencil, i.e. outside the line anchors grown by 1 in the dual
         * directions (the 3-point stencil of the unlimited refinement). The sweeps read the line
         * anchors grown by the rule's width.
         */
        template<typename CoarseFn>
        static void
        checkBeyondUnlimitedStencil_(CoarseFn const& coarse, core::Box<int, dim> const& fineRegion,
                                     std::array<core::QtyCentering, dim> const& centering)
        {
            if constexpr (width > 1)
            {
                auto const lines = lineAnchors_(fineRegion, centering);

                auto const check = [&](core::Box<int, dim> const& readBox) {
                    core::for_each_point(readBox, [&](auto const& p) {
                        Point_t const I{p};
                        for (std::size_t d = 0; d < dim; ++d)
                        {
                            if (centering[d] != core::QtyCentering::dual)
                                continue;
                            int const offset = I[d] < lines.lower[d]   ? I[d] - lines.lower[d]
                                               : I[d] > lines.upper[d] ? I[d] - lines.upper[d]
                                                                       : 0;
                            if (std::abs(offset) > 1 and !std::isfinite(coarse(I)))
                                throw nonFiniteCoarse_(I, d, offset, fineRegion, centering);
                        }
                    });
                };

                auto readBox = lines;
                for (std::size_t d = 0; d < dim; ++d)
                    if (centering[d] == core::QtyCentering::dual)
                    {
                        readBox.lower[d] -= width;
                        readBox.upper[d] += width;
                    }
                check(readBox);
            }
        }

        //! every order in which the directions can be swept
        static std::vector<std::array<std::size_t, dim>> directionOrders_()
        {
            std::array<std::size_t, dim> first{};
            std::iota(first.begin(), first.end(), std::size_t{0});

            std::vector<std::array<std::size_t, dim>> result{first};
            auto sequence = first;
            while (std::next_permutation(sequence.begin(), sequence.end()))
                result.push_back(sequence);
            return result;
        }


        template<typename CoarseFn>
        static FineBlock<dim> sweeps_(CoarseFn const& coarse, core::Box<int, dim> const& fineRegion,
                                      std::array<core::QtyCentering, dim> const& centering,
                                      double const param)
        {
            FineBlock<dim> result{fineRegion};
            if (result.empty())
                return result;

            checkBeyondUnlimitedStencil_(coarse, fineRegion, centering);

            // every coarse value a sweep reads, whatever the order: per direction, the anchors
            // grown by the rule's width (dual) or the nodes I .. I+1 of the anchors (primal)
            core::Box<int, dim> coarseBox = lineAnchors_(fineRegion, centering);
            for (std::size_t d = 0; d < dim; ++d)
                if (centering[d] == core::QtyCentering::dual)
                {
                    coarseBox.lower[d] -= width;
                    coarseBox.upper[d] += width;
                }

            BoxValues<dim> coarseBlock{coarseBox};
            core::for_each_point(
                coarseBox, [&](auto const& I) { coarseBlock(Point_t{I}) = coarse(Point_t{I}); });

            auto const orders = directionOrders_();
            core::for_each_point(fineRegion, [&](auto const& f) { result(Point_t{f}) = 0.; });

            for (auto const& sequence : orders)
            {
                std::array<bool, dim> refined{};
                FineBlock<dim> block = coarseBlock;
                for (std::size_t const dir : sequence)
                {
                    block        = sweepAlong_(block, dir, fineRegion, centering, refined, param);
                    refined[dir] = true;
                }
                core::for_each_point(
                    fineRegion, [&](auto const& f) { result(Point_t{f}) += block(Point_t{f}); });
            }

            double const nOrders = static_cast<double>(orders.size());
            core::for_each_point(fineRegion, [&](auto const& f) { result(Point_t{f}) /= nOrders; });

            return result;
        }


        /**
         * @brief One 1D refinement along `dir` of every line of `in`, whose indices are fine in
         * the directions `refined` and coarse in the others. The output spans the fine region
         * along `dir`.
         */
        static FineBlock<dim> sweepAlong_(BoxValues<dim> const& in, std::size_t const dir,
                                          core::Box<int, dim> const& fineRegion,
                                          std::array<core::QtyCentering, dim> const& centering,
                                          std::array<bool, dim> const& refined, double const param)
        {
            core::Box<int, dim> outBox{in.box};
            outBox.lower[dir] = fineRegion.lower[dir];
            outBox.upper[dir] = fineRegion.upper[dir];
            FineBlock<dim> out{outBox};

            if (centering[dir] == core::QtyCentering::primal)
            {
                core::for_each_point(outBox, [&](auto const& f) {
                    Point_t node{f};
                    node[dir] = toCoarseIndex<dim>(Point_t{f})[dir];
                    if (!isOddIndex(f[dir]))
                        out(Point_t{f}) = in(node);
                    else
                    {
                        Point_t next{node};
                        next[dir] += 1;
                        out(Point_t{f}) = 0.5 * (in(node) + in(next));
                    }
                });
                return out;
            }

            // dual: one rule evaluation per line and anchor, writing the children in the region
            core::Box<int, dim> lineAnchors{outBox};
            lineAnchors.lower[dir] = in.box.lower[dir] + width;
            lineAnchors.upper[dir] = in.box.upper[dir] - width;

            core::for_each_point(lineAnchors, [&](auto const& a) {
                Point_t const anchor{a};
                std::array<double, 2 * width + 1> line;
                Point_t at{anchor};
                for (int k = -width; k <= width; ++k)
                {
                    at[dir]        = anchor[dir] + k;
                    double const u = in(at);
                    if (std::abs(k) > 1 and !std::isfinite(u))
                        throw nonFinite_(coarseAnchorOf_(anchor, refined), dir, k, fineRegion,
                                         centering,
                                         std::any_of(refined.begin(), refined.end(),
                                                     [](bool const r) { return r; }));
                    line[k + width] = u;
                }

                // a non-finite neighbour propagates into the children, as in the unlimited
                // refinement, whatever slope the rule would return
                bool const finiteNeighbours
                    = std::isfinite(line[width - 1]) and std::isfinite(line[width + 1]);
                double const c = (line[width + 1] - line[width - 1]) / 2.;
                double const s = finiteNeighbours ? Rule::slope(line, c, param)
                                                  : std::numeric_limits<double>::quiet_NaN();

                Point_t child{anchor};
                for (int const sigma : {-1, 1})
                {
                    child[dir] = 2 * anchor[dir] + (sigma + 1) / 2;
                    if (child[dir] >= fineRegion.lower[dir] and child[dir] <= fineRegion.upper[dir])
                        out(child) = line[width] + sigma * s / 4.;
                }
            });

            return out;
        }

        //! the coarse anchor of a point of a partly refined block, for error messages
        static Point_t coarseAnchorOf_(Point_t const& p, std::array<bool, dim> const& refined)
        {
            auto const coarsened = toCoarseIndex<dim>(p);
            Point_t anchor{p};
            for (std::size_t d = 0; d < dim; ++d)
                if (refined[d])
                    anchor[d] = coarsened[d];
            return anchor;
        }

        static std::string pointStr_(Point_t const& p)
        {
            std::ostringstream os;
            os << "(";
            for (std::size_t d = 0; d < dim; ++d)
                os << p[d] << (d + 1 < dim ? "," : ")");
            return os.str();
        }

        static std::string centeringStr_(std::array<core::QtyCentering, dim> const& centering)
        {
            std::string str = "(";
            for (std::size_t d = 0; d < dim; ++d)
                str += std::string{centering[d] == core::QtyCentering::primal ? "primal" : "dual"}
                       + (d + 1 < dim ? "," : ")");
            return str;
        }

        //! a non-finite coarse value only the rule's extension of the 3-point stencil reads
        static std::runtime_error
        nonFiniteCoarse_(Point_t const& coarseIndex, std::size_t const dir, int const offset,
                         core::Box<int, dim> const& fineRegion,
                         std::array<core::QtyCentering, dim> const& centering)
        {
            std::ostringstream os;
            os << "slope-limited field refinement: non-finite coarse value at coarse index "
               << pointStr_(coarseIndex) << ", offset " << offset << " along direction " << dir
               << " from the nearest anchor, beyond the 3-point stencil of the unlimited "
                  "refinement (fine region "
               << pointStr_(fineRegion.lower) << " .. " << pointStr_(fineRegion.upper)
               << ", centering " << centeringStr_(centering) << "); the rule reads " << width
               << " coarse cells and does not fall back";
            return std::runtime_error(os.str());
        }

        /**
         * @brief A non-finite value at offset `offset` of the line of `anchor`, within the
         * 3-point stencil of another anchor; `halfRefined`: a value of a partly refined block,
         * i.e. a non-finite coarse value that an earlier sweep propagated.
         */
        static std::runtime_error nonFinite_(Point_t const& anchor, std::size_t const dir,
                                             int const offset,
                                             core::Box<int, dim> const& fineRegion,
                                             std::array<core::QtyCentering, dim> const& centering,
                                             bool const halfRefined)
        {
            // first fine index of the region refined from this anchor
            Point_t fine{};
            for (std::size_t d = 0; d < dim; ++d)
                fine[d]
                    = std::min(std::max(2 * anchor[d], fineRegion.lower[d]), fineRegion.upper[d]);

            std::ostringstream os;
            os << "slope-limited field refinement: non-finite "
               << (halfRefined ? "half-refined value (propagated by an earlier sweep from a "
                                 "non-finite coarse value within the 3-point stencil of the "
                                 "unlimited refinement)"
                               : "coarse value")
               << " at offset " << offset << " along direction " << dir << " of anchor "
               << pointStr_(anchor) << " (fine index " << pointStr_(fine) << ", centering "
               << centeringStr_(centering) << "); the rule reads " << width
               << " coarse cells and does not fall back";
            return std::runtime_error(os.str());
        }
    };

} // namespace detail


/**
 * @brief Runtime field-refinement kernel: the sweep fill of `Rule` over exactly the overlap
 * SAMRAI hands it.
 */
template<typename GridLayoutT, typename FieldT, std::size_t order, core::refinement::SlopeRule Rule>
class SweepFieldRefiner final : public IFieldRefineKernel<GridLayoutT, FieldT>
{
    static constexpr std::size_t dimension = GridLayoutT::dimension;

    using Fill = detail::SweepFill<dimension, order, Rule>;

public:
    //! param: the rule's parameter (ruleParameter)
    explicit SweepFieldRefiner(double const param)
        : param_{param}
    {
    }

    void refineBox(FieldT const& sourceField, FieldT& destinationField,
                   SAMRAI::hier::Box const& intersectionBox,
                   std::array<core::QtyCentering, dimension> const& centering,
                   SAMRAI::hier::Box const& destFieldBox, SAMRAI::hier::Box const& sourceFieldBox,
                   SAMRAI::hier::IntVector const& ratio) const override
    {
        Fill::fill(sourceField, destinationField, intersectionBox, centering, destFieldBox,
                   sourceFieldBox, ratio, param_);
    }

    int coarseStencilWidth() const override { return Fill::coarseStencilWidth(); }

private:
    double param_;
};


// ---- factory (declared in field_refiner_kernel.hpp) ---------------------------------------------

// FieldRefinementOrder has a single enumerator and RefinementConfig::FROM is the only place a
// dict value is validated into it, so there is nothing to branch on. A second order adds a switch
// here, one case per compile-time stencil.
template<typename GridLayoutT, typename FieldT>
std::unique_ptr<IFieldRefineKernel<GridLayoutT, FieldT>>
makeRefineKernel([[maybe_unused]] FieldRefinementOrder const order,
                 RefinementLimiter const& limiter)
{
    using Kernel_ptr             = std::unique_ptr<IFieldRefineKernel<GridLayoutT, FieldT>>;
    constexpr std::size_t linear = static_cast<std::size_t>(FieldRefinementOrder::Linear);

    checkLimiterParameter(limiter);

    if (limiter.rule == FieldRefinementLimiter::None)
        return std::make_unique<CompositeFieldRefiner<GridLayoutT, FieldT, linear>>();

    return withRule(limiter.rule, [&]<typename Rule>(std::type_identity<Rule>) -> Kernel_ptr {
        return std::make_unique<SweepFieldRefiner<GridLayoutT, FieldT, linear, Rule>>(
            ruleParameter<Rule>(limiter.param, limiterName(limiter.rule)));
    });
}


} // namespace PHARE::amr


#endif
