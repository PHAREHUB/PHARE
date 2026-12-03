#ifndef PHARE_TOTAL_ENERGY_REFINER_HPP
#define PHARE_TOTAL_ENERGY_REFINER_HPP


#include "phare_mpi.hpp" // IWYU pragma: keep

#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/numerics/refinement/slope_rules.hpp"
#include "core/utilities/box/box.hpp"
#include "core/utilities/box/box_spans.hpp"
#include "core/utilities/point/point.hpp"

#include "amr/resources_manager/amr_utils.hpp"
#include "amr/utilities/box/amr_box.hpp"
#include "coarse_cell_round_out.hpp"
#include "field_refiner_kernel.hpp"
#include "sweep_field_refiner.hpp"

#include <SAMRAI/hier/Box.h>
#include <SAMRAI/hier/IntVector.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>


namespace PHARE::amr
{

/**
 * @brief Interface of the total-energy refinement kernels: the fine Etot from the coarse Etot,
 * density and momentum.
 *
 * Specific to the MHD state (rho, rhoV, Etot); no other model uses it. The density, the three
 * momentum components and Etot are cell-centred with the same ghost box, so one source box
 * serves them.
 */
template<typename GridLayoutT, typename FieldT>
struct ITotalEnergyRefineKernel
{
    static constexpr std::size_t dimension = GridLayoutT::dimension;

    virtual void
    refineBox(FieldT const& coarseRho, std::array<FieldT const*, 3> const& coarseRhoV,
              FieldT const& coarseEtot, FieldT& fineEtot, SAMRAI::hier::Box const& intersectionBox,
              SAMRAI::hier::Box const& destFieldBox, SAMRAI::hier::Box const& sourceFieldBox,
              SAMRAI::hier::IntVector const& ratio) const
        = 0;

    virtual int coarseStencilWidth() const = 0;

    virtual ~ITotalEnergyRefineKernel() = default;
};


/**
 * @brief Total energy of the MHD state (rho, rhoV, Etot), refined as q = Etot - |rhoV|^2 / (2 rho)
 * plus the kinetic energy of the refined density and momentum. Specific to that state.
 *
 * Limiting rho, rhoV and Etot independently lets the internal energy of a child, the difference
 * of independently refined profiles, undershoot. Here rho, rhoV and q are refined with the sweep
 * fill of `Rule` (sweep_field_refiner.hpp), and the child k of coarse cell I gets
 *   E_k = E_I + (q_k - q_I) + KE_k - mean_siblings KE,   KE_k = |m_k|^2 / (2 rho_k),
 * the siblings being the 2^dim children of I. The children mean back to E_I since the fill
 * conserves q, and the internal energy of each child follows q's profile.
 *
 * rho and rhoV are recomputed here from coarse data, the same way their own operators compute
 * them, so a child set is always complete and self-consistent: the region is rounded out to whole
 * coarse cells before refining, and only the fine cells of the overlap still unset are written.
 *
 * The kinetic energy needs positive densities: a coarse density read by the stencil, or a child
 * density of a coarse cell with children to write, that is not positive or not finite is an error.
 */
template<typename GridLayoutT, typename FieldT, std::size_t order, core::refinement::SlopeRule Rule>
class TotalEnergyRefiner final : public ITotalEnergyRefineKernel<GridLayoutT, FieldT>
{
    static constexpr std::size_t dimension = GridLayoutT::dimension;
    static constexpr std::size_t nChildren = std::size_t{1} << dimension;

    using Fill      = detail::SweepFill<dimension, order, Rule>;
    using FineBlock = detail::FineBlock<dimension>;
    using Point_t   = core::Point<int, dimension>;
    using Box_t     = core::Box<int, dimension>;

public:
    //! param: the rule's parameter (ruleParameter)
    explicit TotalEnergyRefiner(double const param)
        : param_{param}
    {
    }

    void refineBox(FieldT const& coarseRho, std::array<FieldT const*, 3> const& coarseRhoV,
                   FieldT const& coarseEtot, FieldT& fineEtot,
                   SAMRAI::hier::Box const& intersectionBox, SAMRAI::hier::Box const& destFieldBox,
                   SAMRAI::hier::Box const& sourceFieldBox,
                   SAMRAI::hier::IntVector const& ratio) const override
    {
        for (std::size_t d = 0; d < dimension; ++d)
            if (ratio(d) != 2)
                throw std::runtime_error(
                    "total-energy refinement supports refinement ratio 2 only");

        if (intersectionBox.empty())
            return;

        std::array<core::QtyCentering, dimension> centering;
        centering.fill(core::QtyCentering::dual);

        auto const sourceBox = phare_box_from<dimension>(sourceFieldBox);
        auto const reader    = [&](FieldT const& field) {
            return [&field, &sourceBox, &sourceFieldBox](Point_t const& coarseAMR) -> double {
                if (!core::isIn(coarseAMR, sourceBox))
                    throw std::runtime_error("total-energy refinement reads a coarse index "
                                                   "outside the source field box");
                return field(AMRToLocal(coarseAMR, sourceFieldBox));
            };
        };

        auto const rho  = reader(coarseRho);
        auto const mx   = reader(*coarseRhoV[0]);
        auto const my   = reader(*coarseRhoV[1]);
        auto const mz   = reader(*coarseRhoV[2]);
        auto const Etot = reader(coarseEtot);
        auto const q    = [&](Point_t const& I) {
            double const r = rho(I);
            if (!positive_(r))
                throw std::runtime_error("total-energy refinement: coarse density " + toString_(r)
                                            + " at coarse cell " + toString_(I) + " is not positive");
            return Etot(I) - kinetic_(r, mx(I), my(I), mz(I));
        };

        // whole coarse cells: the anchors, hence the coarse reach, are those of the overlap
        auto const region = phare_box_from<dimension>(
            roundFieldBoxOutToCoarseCells<dimension>(intersectionBox, centering));
        auto const overlap = phare_box_from<dimension>(intersectionBox);

        auto const rhoF = Fill::refineRegion(rho, region, centering, param_);
        auto const mxF  = Fill::refineRegion(mx, region, centering, param_);
        auto const myF  = Fill::refineRegion(my, region, centering, param_);
        auto const mzF  = Fill::refineRegion(mz, region, centering, param_);
        auto const qF   = Fill::refineRegion(q, region, centering, param_);

        auto const isUnset = [&](Point_t const& f) {
            return core::isIn(f, overlap) and std::isnan(fineEtot(AMRToLocal(f, destFieldBox)));
        };

        Box_t const anchors{toCoarseIndex<dimension>(region.lower),
                            toCoarseIndex<dimension>(region.upper)};

        core::for_each_point(anchors, [&](auto const& anchor) {
            Point_t const I{anchor};
            Box_t const children{I * 2, I * 2 + 1};

            std::array<double, nChildren> childRho{};
            std::size_t k = 0;
            core::for_each_point(children,
                                 [&](auto const& child) { childRho[k++] = rhoF(Point_t{child}); });

            // a coarse cell of the rounded-out region may have nothing to write: its refined
            // density is then not used, and not checked
            bool writes = false;
            core::for_each_point(children,
                                 [&](auto const& child) { writes |= isUnset(Point_t{child}); });
            if (!writes)
                return;

            for (auto const r : childRho)
                if (!positive_(r))
                    throw std::runtime_error("total-energy refinement: refined density "
                                             + toString_(r) + " in coarse cell " + toString_(I)
                                             + " is not positive");

            std::array<double, nChildren> ke{};
            double meanKE = 0.;
            k             = 0;
            core::for_each_point(children, [&](auto const& child) {
                Point_t const f{child};
                ke[k] = kinetic_(childRho[k], mxF(f), myF(f), mzF(f));
                meanKE += ke[k++];
            });
            meanKE /= static_cast<double>(nChildren);

            double const E0 = Etot(I);
            double const q0 = q(I);

            k = 0;
            core::for_each_point(children, [&](auto const& child) {
                Point_t const f{child};
                double const value = E0 + (qF(f) - q0) + ke[k++] - meanKE;
                if (isUnset(f))
                    fineEtot(AMRToLocal(f, destFieldBox)) = value;
            });
        });
    }

    int coarseStencilWidth() const override { return Fill::coarseStencilWidth(); }

private:
    static bool positive_(double const rho) { return std::isfinite(rho) and rho > 0.; }

    //! shortest decimal form: std::to_string would print 1e-9 as 0.000000
    static std::string toString_(double const value)
    {
        std::ostringstream text;
        text << value;
        return text.str();
    }

    static std::string toString_(Point_t const& I)
    {
        std::string s = "(";
        for (std::size_t d = 0; d < dimension; ++d)
            s += (d ? ", " : "") + std::to_string(I[d]);
        return s + ")";
    }

    static double kinetic_(double const rho, double const mx, double const my, double const mz)
    {
        return (mx * mx + my * my + mz * mz) / (2. * rho);
    }

    double param_;
};


//! The total-energy kernel of the rule of `limiter` (order 2, Linear, only). There is none
//! without a limiter: Etot is then refined by the plain field kernel (makeRefineKernel).
template<typename GridLayoutT, typename FieldT>
std::unique_ptr<ITotalEnergyRefineKernel<GridLayoutT, FieldT>>
makeTotalEnergyRefineKernel([[maybe_unused]] FieldRefinementOrder const order,
                            RefinementLimiter const& limiter)
{
    using Kernel_ptr             = std::unique_ptr<ITotalEnergyRefineKernel<GridLayoutT, FieldT>>;
    constexpr std::size_t linear = static_cast<std::size_t>(FieldRefinementOrder::Linear);

    checkLimiterParameter(limiter);

    return withRule(limiter.rule, [&]<typename Rule>(std::type_identity<Rule>) -> Kernel_ptr {
        return std::make_unique<TotalEnergyRefiner<GridLayoutT, FieldT, linear, Rule>>(
            ruleParameter<Rule>(limiter.param, limiterName(limiter.rule)));
    });
}


} // namespace PHARE::amr


#endif
