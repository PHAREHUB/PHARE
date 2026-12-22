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
#include <ranges>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>


namespace PHARE::amr
{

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

        double& operator()(Point_t const& amr) { return values(local_(amr)); }
        NO_DISCARD double operator()(Point_t const& amr) const { return values(local_(amr)); }

        NO_DISCARD bool empty() const
        {
            return std::ranges::any_of(std::views::iota(std::size_t{0}, dim),
                                       [&](auto const d) { return box.upper[d] < box.lower[d]; });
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


    /**
     * @brief The values of `field`, a coarse field on `sourceFieldBox`, on `box` (AMR coarse
     * indices), copied a row at a time; throws on an index of `box` outside the source field box.
     */
    template<std::size_t dim, typename FieldT>
    BoxValues<dim> gatherBlock(FieldT const& field, SAMRAI::hier::Box const& sourceFieldBox,
                               core::Box<int, dim> const& box)
    {
        static_assert(FieldT::is_c_ordered, "a row of the box is contiguous in the field");

        auto const sourceBox = phare_box_from<dim>(sourceFieldBox);
        for (std::size_t d = 0; d < dim; ++d)
            if (box.lower[d] < sourceBox.lower[d] or box.upper[d] > sourceBox.upper[d])
                core::for_each_point(box, [&](auto const& I) {
                    if (core::Point<int, dim> const coarseAMR{I}; !core::isIn(coarseAMR, sourceBox))
                    {
                        std::ostringstream what;
                        what << "slope-limited field refinement reads coarse index " << coarseAMR
                             << " outside the source field box";
                        throw std::runtime_error(what.str());
                    }
                });

        BoxValues<dim> block{box};
        double* out = block.values.data();
        core::for_each_span(box, [&](auto const& start, std::uint32_t const size) {
            double const* const row
                = &field(AMRToLocal(core::Point<int, dim>{start}, sourceFieldBox));
            out = std::copy(row, row + size, out);
        });
        return block;
    }


    /**
     * @brief Slope-limited refinement fill: sequential 1D refinements, one direction at a time,
     * the slope along a dual direction chosen by `Rule`.
     *
     * For a direction order (d1, d2[, d3]) the fill refines along d1 every coarse line of the
     * anchors grown by the stencil in the other directions, then along d2 the lines of that
     * half-refined block, one per fine index of d1, then along d3. Slopes of later sweeps are
     * taken from already refined values. Along a direction:
     *   - dual: at the coarse anchor I the rule reads the line u(I + k), k = -width..width, and
     *     returns a slope s from it and the unlimited slope of the order (unlimitedSlope); the
     *     children are u(I) -+ s / 4;
     *   - primal: copy of node I, or value halfway between the nodes I and I+1, their mean at
     *     order 2, the cubic through the nodes I-1 .. I+2 at order 4.
     *
     * The result is the mean over all direction orders, so that no direction is favoured. Every
     * sweep conserves the coarse value (the two children of a dual row average to it), hence so
     * does the mean. With a rule returning the unlimited slope every sweep is linear and the
     * result is the tensor product of CompositeFieldRefiner.
     */
    template<std::size_t dim, std::size_t order, core::refinement::SlopeRule Rule>
    struct SweepFill
    {
        static_assert(order == 2 || order == 4,
                      "slope-limited refinement is order 2 (Linear) or 4 (Cubic)");
        static_assert(order == Rule::order, "the rule limits another refinement order");

        static constexpr int width = Rule::width;

        // coarse nodes read on each side of a fine node halfway between two of them
        static constexpr int halfPointReach = order / 2;

        static constexpr int coarseStencilWidth() { return std::max(width, halfPointReach); }

        /**
         * @brief Children on `fineRegion` (AMR fine indices of the quantity's centering) from
         * `coarse`, a callable Point<int, dim> (AMR coarse index) -> double defined on the anchors
         * of the region grown by `width`. `param` is the rule's parameter.
         *
         * A non-finite coarse value propagates into the children whose stencil reads it, as in
         * the unlimited refinement.
         */
        template<typename CoarseFn>
        static BoxValues<dim>
        refineRegion(CoarseFn const& coarse, core::Box<int, dim> const& fineRegion,
                     std::array<core::QtyCentering, dim> const& centering, double const param)
        {
            if (BoxValues<dim> empty{fineRegion}; empty.empty())
                return empty;

            BoxValues<dim> coarseBlock{coarseReach(fineRegion, centering)};
            core::for_each_point(coarseBlock.box, [&](auto const& I) {
                coarseBlock(Point_t{I}) = coarse(Point_t{I});
            });
            return refineBlock(coarseBlock, fineRegion, centering, param);
        }

        /**
         * @brief refineRegion from the coarse values already gathered on
         * coarseReach(fineRegion, centering).
         */
        static BoxValues<dim> refineBlock(BoxValues<dim> const& coarseBlock,
                                          core::Box<int, dim> const& fineRegion,
                                          std::array<core::QtyCentering, dim> const& centering,
                                          double const param)
        {
            BoxValues<dim> result{fineRegion};
            if (result.empty())
                return result;

            // one order's sweeps alternate between two buffers, each sized for the largest block
            // a sweep can produce: per direction, the larger of the coarse and fine extents
            std::size_t largest = 1;
            for (std::size_t d = 0; d < dim; ++d)
                largest *= std::max(extent_(coarseBlock.box, d), extent_(fineRegion, d));
            std::vector<double> buffers(2 * largest);

            double* const sum       = result.values.data();
            std::size_t const nFine = result.values.size();
            std::fill(sum, sum + nFine, 0.);

            for (auto const& sequence : directionOrders_)
            {
                double const* in = coarseBlock.values.data();
                auto inBox       = coarseBlock.box;
                for (std::size_t k = 0; std::size_t const dir : sequence)
                {
                    double* const out = buffers.data() + (k++ % 2) * largest;
                    auto outBox       = inBox;
                    outBox.lower[dir] = fineRegion.lower[dir];
                    outBox.upper[dir] = fineRegion.upper[dir];
                    sweep_(in, inBox, out, outBox, dir, centering[dir], param);
                    in    = out;
                    inBox = outBox;
                }
                for (std::size_t i = 0; i < nFine; ++i)
                    sum[i] += in[i];
            }

            double const nOrders = static_cast<double>(directionOrders_.size());
            for (std::size_t i = 0; i < nFine; ++i)
                sum[i] /= nOrders;

            return result;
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

            auto const fineRegion = phare_box_from<dim>(region);
            auto const block      = refineBlock(
                gatherBlock(sourceField, sourceFieldBox, coarseReach(fineRegion, centering)),
                fineRegion, centering, param);

            double const* value = block.values.data();
            core::for_each_span(block.box, [&](auto const& start, std::uint32_t const size) {
                double* const row = &destinationField(AMRToLocal(Point_t{start}, destFieldBox));
                for (std::uint32_t i = 0; i < size; ++i, ++value)
                    if (std::isnan(row[i]))
                        row[i] = *value;
            });
        }

        //! every coarse value a sweep reads, whatever the order: per direction, the anchors grown
        //! by the rule's width (dual) or the nodes the copies and half points use (primal)
        static core::Box<int, dim> coarseReach(core::Box<int, dim> const& fineRegion,
                                               std::array<core::QtyCentering, dim> const& centering)
        {
            auto box = lineAnchors_(fineRegion, centering);
            for (std::size_t d = 0; d < dim; ++d)
                if (centering[d] == core::QtyCentering::dual)
                {
                    box.lower[d] -= width;
                    box.upper[d] += width;
                }
            return box;
        }

    private:
        using Point_t = core::Point<int, dim>;

        /**
         * @brief The anchors whose lines a region reads: the anchors of the region, and in a
         * primal direction also the nodes around its first and last half points, if it has any.
         */
        static core::Box<int, dim>
        lineAnchors_(core::Box<int, dim> const& fineRegion,
                     std::array<core::QtyCentering, dim> const& centering)
        {
            auto box = coarsen(fineRegion);
            for (std::size_t d = 0; d < dim; ++d)
                if (centering[d] == core::QtyCentering::primal)
                {
                    int const first
                        = fineRegion.lower[d] + (isOddIndex(fineRegion.lower[d]) ? 0 : 1);
                    int const last
                        = fineRegion.upper[d] - (isOddIndex(fineRegion.upper[d]) ? 0 : 1);
                    if (first > last)
                        continue;
                    box.lower[d] = std::min(box.lower[d], coarseIndex_(first) + 1 - halfPointReach);
                    box.upper[d] = std::max(box.upper[d], coarseIndex_(last) + halfPointReach);
                }
            return box;
        }

        //! every order in which the directions can be swept
        static constexpr auto directionOrders_ = [] {
            constexpr std::size_t nOrders = dim == 1 ? 1 : (dim == 2 ? 2 : 6);
            std::array<std::array<std::size_t, dim>, nOrders> orders{};
            std::array<std::size_t, dim> sequence{};
            std::iota(sequence.begin(), sequence.end(), std::size_t{0});
            std::size_t k = 0;
            do
                orders[k++] = sequence;
            while (std::next_permutation(sequence.begin(), sequence.end()));
            return orders;
        }();

        static std::size_t extent_(core::Box<int, dim> const& box, std::size_t const d)
        {
            return static_cast<std::size_t>(box.upper[d] - box.lower[d] + 1);
        }

        /**
         * @brief One 1D refinement along `dir` of every line of `in`, a row-major block on `inBox`
         * whose indices are fine in the directions already swept and coarse in the others, into
         * `out`, the row-major block on `outBox`: `inBox` with the fine region's range along `dir`.
         *
         * A row-major block is seen as [outer][dir][inner]: each step along `dir` is a contiguous
         * run of `inner` values, one per line.
         */
        static void sweep_(double const* const in, core::Box<int, dim> const& inBox,
                           double* const out, core::Box<int, dim> const& outBox,
                           std::size_t const dir, core::QtyCentering const centering,
                           double const param)
        {
            std::size_t outer = 1, inner = 1;
            for (std::size_t d = 0; d < dir; ++d)
                outer *= extent_(inBox, d);
            for (std::size_t d = dir + 1; d < dim; ++d)
                inner *= extent_(inBox, d);
            std::size_t const inSlab  = extent_(inBox, dir) * inner;
            std::size_t const outSlab = extent_(outBox, dir) * inner;

            for (std::size_t o = 0; o < outer; ++o)
            {
                if (centering == core::QtyCentering::primal)
                    sweepPrimal_(in + o * inSlab, inBox.lower[dir], out + o * outSlab,
                                 outBox.lower[dir], outBox.upper[dir], inner);
                else
                    sweepDual_(in + o * inSlab, inBox.lower[dir], inBox.upper[dir],
                               out + o * outSlab, outBox.lower[dir], outBox.upper[dir], inner,
                               param);
            }
        }

        //! node I copied to fine node 2I, the value halfway between nodes I and I+1 to 2I+1
        static void sweepPrimal_(double const* const in, int const inLower, double* const out,
                                 int const fineLower, int const fineUpper, std::size_t const inner)
        {
            for (int f = fineLower; f <= fineUpper; ++f)
            {
                auto const node          = static_cast<std::size_t>(coarseIndex_(f) - inLower);
                double const* const here = in + node * inner;
                double* const child      = out + static_cast<std::size_t>(f - fineLower) * inner;
                if (!isOddIndex(f))
                    for (std::size_t j = 0; j < inner; ++j)
                        child[j] = here[j];
                else if constexpr (order == 2)
                    for (std::size_t j = 0; j < inner; ++j)
                        child[j] = 0.5 * (here[j] + here[j + inner]);
                else
                {
                    double const* const before = here - inner;
                    for (std::size_t j = 0; j < inner; ++j)
                        child[j] = (9. * (here[j] + here[j + inner])
                                    - (before[j] + before[j + 3 * inner]))
                                   / 16.;
                }
            }
        }

        //! one rule evaluation per line and anchor, writing the children inside the fine range
        static void sweepDual_(double const* const in, int const inLower, int const inUpper,
                               double* const out, int const fineLower, int const fineUpper,
                               std::size_t const inner, double const param)
        {
            for (int anchor = inLower + width; anchor <= inUpper - width; ++anchor)
            {
                double const* const centre
                    = in + static_cast<std::size_t>(anchor - inLower) * inner;
                std::array<double*, 2> children{};
                for (int const sigma : {-1, 1})
                {
                    int const child = 2 * anchor + (sigma + 1) / 2;
                    if (child >= fineLower and child <= fineUpper)
                        children[(sigma + 1) / 2]
                            = out + static_cast<std::size_t>(child - fineLower) * inner;
                }

                for (std::size_t j = 0; j < inner; ++j)
                {
                    std::array<double, 2 * width + 1> line;
                    for (int k = -width; k <= width; ++k)
                        line[k + width] = centre[static_cast<std::ptrdiff_t>(j)
                                                 + k * static_cast<std::ptrdiff_t>(inner)];
                    double const s = slope_(line, param);
                    for (int const sigma : {-1, 1})
                        if (auto* const child = children[(sigma + 1) / 2])
                            child[j] = line[width] + sigma * s / 4.;
                }
            }
        }

        //! the coarse index of fine index f, floor(f / 2) as toCoarseIndex
        static int coarseIndex_(int const f) { return f >= 0 ? f / 2 : f / 2 + f % 2; }

        //! the rule's slope of `line`; NaN when a value the unlimited refinement reads is not
        //! finite, so that it propagates into the children as there, whatever slope the rule
        //! returns
        static double slope_(std::array<double, 2 * width + 1> const& line, double const param)
        {
            double const unlimited = core::refinement::unlimitedSlope<order>(line);
            if (!std::isfinite(unlimited))
                return std::numeric_limits<double>::quiet_NaN();
            return Rule::slope(line, unlimited, param);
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
    //! param: the rule's parameter (RefinementLimiter::param)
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

template<typename GridLayoutT, typename FieldT>
std::unique_ptr<IFieldRefineKernel<GridLayoutT, FieldT>>
makeRefineKernel(FieldRefinementOrder const order, RefinementLimiter const& limiter)
{
    using Kernel_ptr = std::unique_ptr<IFieldRefineKernel<GridLayoutT, FieldT>>;

    if (limiter.rule() == FieldRefinementLimiter::None)
    {
        switch (order)
        {
            case FieldRefinementOrder::Linear:
                return std::make_unique<CompositeFieldRefiner<
                    GridLayoutT, FieldT, static_cast<std::size_t>(FieldRefinementOrder::Linear)>>();
            case FieldRefinementOrder::Cubic:
                return std::make_unique<CompositeFieldRefiner<
                    GridLayoutT, FieldT, static_cast<std::size_t>(FieldRefinementOrder::Cubic)>>();
        }
        throw std::logic_error("invalid field-refinement order");
    }

    return withRule(
        order, limiter.rule(), [&]<typename Rule>(std::type_identity<Rule>) -> Kernel_ptr {
            return std::make_unique<SweepFieldRefiner<GridLayoutT, FieldT, Rule::order, Rule>>(
                limiter.param());
        });
}


} // namespace PHARE::amr


#endif
