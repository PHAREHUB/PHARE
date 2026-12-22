#ifndef PHARE_TOTAL_ENERGY_REFINER_HPP
#define PHARE_TOTAL_ENERGY_REFINER_HPP


#include "phare_mpi.hpp" // IWYU pragma: keep

#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/numerics/refinement/slope_rules.hpp"
#include "core/utilities/box/box.hpp"
#include "core/utilities/box/box_spans.hpp"
#include "core/utilities/point/point.hpp"
#include "core/utilities/strings.hpp"

#include "amr/resources_manager/amr_utils.hpp"
#include "amr/utilities/box/amr_box.hpp"
#include "coarse_cell_round_out.hpp"
#include "field_refiner_kernel.hpp"
#include "sweep_field_refiner.hpp"

#include <SAMRAI/hier/Box.h>
#include <SAMRAI/hier/IntVector.h>

#include <algorithm>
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
 * At order 4 the kinetic energy of the cell averages differs from the average kinetic energy by
 *   T = rho / 24 sum_d |(v(I+1) - v(I-1)) / 2|^2 + O(dx^4),
 * d the directions, v = rhoV / rho. T is four times smaller on the children, so E_k also gets
 *   -(3/16) sum_d sigma_d sT_d,
 * sigma_d = -1 or +1 the side of the child along d and sT_d the monotonized central slope of T.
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

    using Fill    = detail::SweepFill<dimension, order, Rule>;
    using Block   = detail::BoxValues<dimension>;
    using Point_t = core::Point<int, dimension>;
    using Box_t   = core::Box<int, dimension>;

public:
    //! param: the rule's parameter (RefinementLimiter::param)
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

        // whole coarse cells: the anchors, hence the coarse reach, are those of the overlap
        auto const region = phare_box_from<dimension>(
            roundFieldBoxOutToCoarseCells<dimension>(intersectionBox, centering));
        auto const overlap = phare_box_from<dimension>(intersectionBox);
        auto const reach   = Fill::coarseReach(region, centering);

        // every coarse value the five fills read, each gathered once
        auto const rho  = detail::gatherBlock(coarseRho, sourceFieldBox, reach);
        auto const mx   = detail::gatherBlock(*coarseRhoV[0], sourceFieldBox, reach);
        auto const my   = detail::gatherBlock(*coarseRhoV[1], sourceFieldBox, reach);
        auto const mz   = detail::gatherBlock(*coarseRhoV[2], sourceFieldBox, reach);
        auto const Etot = detail::gatherBlock(coarseEtot, sourceFieldBox, reach);
        Block q{reach};
        std::size_t i = 0;
        core::for_each_point(reach, [&](auto const& I) {
            double const r = rho.values.data()[i];
            if (!positive_(r))
            {
                std::ostringstream what;
                what << "total-energy refinement: coarse density " << core::to_string_exact(r)
                     << " at coarse cell " << Point_t{I} << " is not positive";
                throw std::runtime_error(what.str());
            }
            q.values.data()[i]
                = Etot.values.data()[i]
                  - kinetic_(r, mx.values.data()[i], my.values.data()[i], mz.values.data()[i]);
            ++i;
        });

        Refined const refined{
            .rho = Fill::refineBlock(rho, region, centering, param_),
            .mx  = Fill::refineBlock(mx, region, centering, param_),
            .my  = Fill::refineBlock(my, region, centering, param_),
            .mz  = Fill::refineBlock(mz, region, centering, param_),
            .q   = Fill::refineBlock(q, region, centering, param_),
        };

        auto const isUnset = [&](Point_t const& f) {
            return core::isIn(f, overlap) and std::isnan(fineEtot(AMRToLocal(f, destFieldBox)));
        };

        core::for_each_point(coarsen(region), [&](auto const& anchor) {
            Point_t const I{anchor};
            Box_t const children{I * 2, I * 2 + 1};

            // a coarse cell of the rounded-out region may have nothing to write: its refined
            // density is then not used, and not checked
            if (!anyOf_(children, isUnset))
                return;

            auto energies = childEnergies_(I, children, refined, Etot(I), q(I));
            if constexpr (order == 4)
            {
                auto const slopes = subCellKineticSlopes_(I, rho, mx, my, mz);
                std::size_t c     = 0;
                core::for_each_point(children, [&](auto const& child) {
                    double variation = 0.;
                    for (std::size_t d = 0; d < dimension; ++d)
                        variation += child[d] == children.upper[d] ? slopes[d] : -slopes[d];
                    energies[c++] -= 3. / 16. * variation;
                });
            }

            std::size_t k = 0;
            core::for_each_point(children, [&](auto const& child) {
                Point_t const f{child};
                if (core::isIn(f, overlap))
                    detail::assignIfUnset(fineEtot, AMRToLocal(f, destFieldBox), energies[k]);
                ++k;
            });
        });
    }

    int coarseStencilWidth() const override { return Fill::coarseStencilWidth(); }

private:
    //! rho, rhoV and q refined by the sweep fill
    struct Refined
    {
        Block rho, mx, my, mz, q;
    };

    /**
     * @brief The total energies of the children of coarse cell I, in the order of
     * core::for_each_point over `children`: E_k = E0 + (q_k - q0) + KE_k - mean KE.
     */
    static std::array<double, nChildren> childEnergies_(Point_t const& I, Box_t const& children,
                                                        Refined const& refined, double const E0,
                                                        double const q0)
    {
        std::array<double, nChildren> childRho{};
        std::size_t k = 0;
        core::for_each_point(
            children, [&](auto const& child) { childRho[k++] = refined.rho(Point_t{child}); });

        if (!std::ranges::all_of(childRho, positive_))
        {
            auto const bad = *std::ranges::find_if_not(childRho, positive_);
            std::ostringstream what;
            what << "total-energy refinement: refined density " << core::to_string_exact(bad)
                 << " in coarse cell " << I << " is not positive";
            throw std::runtime_error(what.str());
        }

        std::array<double, nChildren> ke{};
        double meanKE = 0.;
        k             = 0;
        core::for_each_point(children, [&](auto const& child) {
            Point_t const f{child};
            ke[k] = kinetic_(childRho[k], refined.mx(f), refined.my(f), refined.mz(f));
            meanKE += ke[k++];
        });
        meanKE /= static_cast<double>(nChildren);

        std::array<double, nChildren> energies{};
        k = 0;
        core::for_each_point(children, [&](auto const& child) {
            energies[k] = E0 + (refined.q(Point_t{child}) - q0) + ke[k] - meanKE;
            ++k;
        });
        return energies;
    }

    /**
     * @brief The monotonized central slopes at coarse cell I, one per direction, of the part T of
     * the average kinetic energy that the averages of rho and rhoV do not hold (see the class).
     */
    static std::array<double, dimension> subCellKineticSlopes_(Point_t const& I, Block const& rho,
                                                               Block const& mx, Block const& my,
                                                               Block const& mz)
    {
        auto const shifted = [](Point_t p, std::size_t const d, int const by) {
            p[d] += by;
            return p;
        };
        auto const T = [&](Point_t const& J) {
            double sum = 0.;
            for (std::size_t d = 0; d < dimension; ++d)
            {
                auto const up = shifted(J, d, 1), down = shifted(J, d, -1);
                for (auto const* const m : {&mx, &my, &mz})
                {
                    double const dv = ((*m)(up) / rho(up) - (*m)(down) / rho(down)) / 2.;
                    sum += dv * dv;
                }
            }
            return rho(J) * sum / 24.;
        };

        double const here = T(I);
        std::array<double, dimension> slopes{};
        for (std::size_t d = 0; d < dimension; ++d)
        {
            double const down = T(shifted(I, d, -1)), up = T(shifted(I, d, 1));
            slopes[d]
                = core::refinement::monotonizedCentral(here - down, (up - down) / 2., up - here);
        }
        return slopes;
    }

    //! whether `predicate` holds at some point of `box`
    template<typename Predicate>
    static bool anyOf_(Box_t const& box, Predicate const& predicate)
    {
        bool any = false;
        core::for_each_point(box, [&](auto const& p) { any = any or predicate(Point_t{p}); });
        return any;
    }

    static bool positive_(double const rho) { return std::isfinite(rho) and rho > 0.; }

    static double kinetic_(double const rho, double const mx, double const my, double const mz)
    {
        return (mx * mx + my * my + mz * mz) / (2. * rho);
    }

    double param_;
};


//! The total-energy kernel of the rule of `limiter`. There is none without a limiter: Etot is then
//! refined by the plain field kernel (makeRefineKernel).
template<typename GridLayoutT, typename FieldT>
std::unique_ptr<ITotalEnergyRefineKernel<GridLayoutT, FieldT>>
makeTotalEnergyRefineKernel(FieldRefinementOrder const order, RefinementLimiter const& limiter)
{
    using Kernel_ptr = std::unique_ptr<ITotalEnergyRefineKernel<GridLayoutT, FieldT>>;

    return withRule(
        order, limiter.rule(), [&]<typename Rule>(std::type_identity<Rule>) -> Kernel_ptr {
            return std::make_unique<TotalEnergyRefiner<GridLayoutT, FieldT, Rule::order, Rule>>(
                limiter.param());
        });
}


} // namespace PHARE::amr


#endif
