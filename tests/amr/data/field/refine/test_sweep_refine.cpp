
#include "phare_mpi.hpp"
#include "phare_core.hpp"
#include "simulator/simulator_def.hpp"

#include "core/data/grid/grid.hpp"
#include "core/data/grid/gridlayout.hpp"
#include "core/data/grid/gridlayoutimplyee.hpp"
#include "core/numerics/refinement/slope_rules.hpp"
#include "core/utilities/box/box.hpp"
#include "core/utilities/box/box_spans.hpp"

#include "amr/data/field/refine/sweep_field_refiner.hpp"

#include <SAMRAI/tbox/SAMRAI_MPI.h>
#include <SAMRAI/tbox/SAMRAIManager.h>

#include "gtest/gtest.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <numeric>
#include <random>
#include <optional>
#include <stdexcept>
#include <string>
#include <tuple>
#include <type_traits>


using namespace PHARE::core;
using namespace PHARE::amr;


namespace
{
constexpr double NaN = std::numeric_limits<double>::quiet_NaN();

template<std::size_t dim>
using GridLayout_t =
    typename PHARE::core::PHARE_Types<PHARE::SimOpts{dim, 1}>::Hybrid::GridLayout_t;

template<std::size_t dim>
using Grid_t = Grid<NdArrayVector<dim>, HybridQuantity::Scalar>;

template<std::size_t dim>
using Point_t = Point<int, dim>;

template<std::size_t dim>
using IBox = PHARE::core::Box<int, dim>;

template<std::size_t dim, typename Rule>
using Fill_t = PHARE::amr::detail::SweepFill<dim, 2, Rule>;

// the identity on the unlimited slope: the sweeps then reproduce the unlimited compile-time table
struct CentralRule
{
    static constexpr int width           = 1;
    static constexpr bool hasParameter   = false;
    static constexpr double defaultParam = 0.;

    static double slope(std::array<double, 3> const&, double unlimited, double) noexcept
    {
        return unlimited;
    }
};

using AllRules = std::tuple<refinement::MCGateRule, refinement::AO5ZRule>;

template<typename Rule>
constexpr FieldRefinementLimiter limiterOf
    = std::is_same_v<Rule, refinement::MCGateRule> ? FieldRefinementLimiter::MCGate
                                                   : FieldRefinementLimiter::AO5Z;

template<typename Fn>
void forEachRule(Fn&& fn)
{
    std::apply([&](auto... rule) { (fn(rule), ...); }, AllRules{});
}

template<std::size_t dim>
SAMRAI::hier::Box samraiBox(IBox<dim> const& box)
{
    SAMRAI::tbox::Dimension d{static_cast<unsigned short>(dim)};
    SAMRAI::hier::Index lo{d, 0}, up{d, 0};
    for (std::size_t k = 0; k < dim; ++k)
    {
        lo(k) = box.lower[k];
        up(k) = box.upper[k];
    }
    return SAMRAI::hier::Box{lo, up, SAMRAI::hier::BlockId{0}};
}

SAMRAI::hier::IntVector ratio2(std::size_t dim)
{
    return SAMRAI::hier::IntVector{SAMRAI::tbox::Dimension{static_cast<unsigned short>(dim)}, 2};
}

template<std::size_t dim>
IBox<dim> cube(int lo, int up)
{
    Point_t<dim> l, u;
    for (std::size_t d = 0; d < dim; ++d)
    {
        l[d] = lo;
        u[d] = up;
    }
    return {l, u};
}

template<std::size_t dim>
std::array<std::uint32_t, dim> cubeShape(std::uint32_t n)
{
    std::array<std::uint32_t, dim> shape{};
    shape.fill(n);
    return shape;
}

// coarse cells per direction, so that every 5-point line of the tested anchors is inside
template<std::size_t dim>
constexpr int nCoarse = dim == 1 ? 24 : (dim == 2 ? 12 : 8);

// random positive values plus a step of height 3 across the middle of direction 0: smooth,
// noisy and discontinuous lines for every rule
template<std::size_t dim>
Grid_t<dim> coarseData(unsigned seed)
{
    constexpr int n = nCoarse<dim>;
    Grid_t<dim> u{"coarse", HybridQuantity::Scalar::rho, cubeShape<dim>(n)};
    std::mt19937 gen{seed};
    std::uniform_real_distribution<double> dist{0.5, 2.};
    for_each_point(cube<dim>(0, n - 1),
                   [&](auto const& p) { u(p) = dist(gen) + (p[0] >= n / 2 ? 3. : 0.); });
    return u;
}

template<std::size_t dim>
auto reader(Grid_t<dim> const& u)
{
    return [&u](Point_t<dim> const& p) { return u(p); };
}

template<std::size_t dim>
double maxAbs(Grid_t<dim> const& u)
{
    double m = 0.;
    for (auto const v : u)
        m = std::max(m, std::abs(v));
    return m;
}

// fine region whose anchors are the coarse cells 2 .. n-3 of every direction
template<std::size_t dim>
IBox<dim> interiorFineRegion()
{
    return cube<dim>(4, 2 * (nCoarse<dim> - 3) + 1);
}

template<std::size_t dim>
std::array<QtyCentering, dim> centeringOf(unsigned mask)
{
    std::array<QtyCentering, dim> c{};
    for (std::size_t d = 0; d < dim; ++d)
        c[d] = ((mask >> d) & 1u) ? QtyCentering::primal : QtyCentering::dual;
    return c;
}

template<std::size_t dim>
auto allDual()
{
    return centeringOf<dim>(0u);
}

template<std::size_t dim>
Point_t<dim> toCoarse(Point_t<dim> const& fine)
{
    return toCoarseIndex<dim>(fine);
}

template<typename Kernel>
bool isA(auto const& kernel)
{
    return dynamic_cast<Kernel const*>(kernel.get()) != nullptr;
}

} // namespace




// with the identity rule the sweeps reproduce the unlimited compile-time table, every centering
template<std::size_t dim>
void centralRuleEqualsCompositeFill()
{
    auto const coarse = coarseData<dim>(11 + dim);
    auto const scale  = maxAbs(coarse);
    auto const region = interiorFineRegion<dim>();
    constexpr int nf  = 2 * nCoarse<dim>;

    using Composite = PHARE::amr::detail::CompositeFill<GridLayout_t<dim>, Grid_t<dim>, 2>;
    using Sweep     = Fill_t<dim, CentralRule>;

    for (unsigned mask = 0; mask < (1u << dim); ++mask)
    {
        auto const centering = centeringOf<dim>(mask);

        Grid_t<dim> table{"fine", HybridQuantity::Scalar::rho, cubeShape<dim>(nf), NaN};
        Composite::fill(coarse, table, samraiBox(region), centering,
                        samraiBox(cube<dim>(0, nf - 1)), samraiBox(cube<dim>(0, nCoarse<dim> - 1)),
                        ratio2(dim));

        auto const sweeps
            = Sweep::refineRegion(reader(coarse), region, centering, CentralRule::defaultParam);

        std::size_t compared = 0;
        for_each_point(region, [&](auto const& f) {
            ASSERT_FALSE(std::isnan(table(f)));
            EXPECT_LE(std::abs(sweeps(f) - table(f)), 1e-14 * scale)
                << "dim " << dim << " centering mask " << mask;
            ++compared;
        });
        EXPECT_EQ(compared, region.size());
    }
}

TEST(SweepFill, unlimitedSlopeEqualsTheCompileTimeTable1D)
{
    centralRuleEqualsCompositeFill<1>();
}
TEST(SweepFill, unlimitedSlopeEqualsTheCompileTimeTable2D)
{
    centralRuleEqualsCompositeFill<2>();
}
TEST(SweepFill, unlimitedSlopeEqualsTheCompileTimeTable3D)
{
    centralRuleEqualsCompositeFill<3>();
}



// the 2^dim children of a coarse cell mean back to it, every rule
template<std::size_t dim>
void childrenConserveTheCoarseCell()
{
    auto const coarse = coarseData<dim>(23 + dim);
    auto const scale  = maxAbs(coarse);
    auto const region = interiorFineRegion<dim>();

    forEachRule([&]<typename Rule>(Rule) {
        auto const block = Fill_t<dim, Rule>::refineRegion(reader(coarse), region, allDual<dim>(),
                                                           Rule::defaultParam);

        IBox<dim> const anchors{toCoarse<dim>(region.lower), toCoarse<dim>(region.upper)};
        double worst = 0.;
        for_each_point(anchors, [&](auto const& I) {
            double sum = 0.;
            for_each_point(IBox<dim>{Point_t<dim>{I} * 2, Point_t<dim>{I} * 2 + 1},
                           [&](auto const& f) { sum += block(f); });
            worst = std::max(worst, std::abs(sum / (1 << dim) - coarse(I)));
        });
        EXPECT_LE(worst, 1e-13 * scale) << "dim " << dim << " width " << Rule::width;
    });
}

TEST(SweepFill, childrenConserveTheCoarseCellForEveryRule1D)
{
    childrenConserveTheCoarseCell<1>();
}
TEST(SweepFill, childrenConserveTheCoarseCellForEveryRule2D)
{
    childrenConserveTheCoarseCell<2>();
}
TEST(SweepFill, childrenConserveTheCoarseCellForEveryRule3D)
{
    childrenConserveTheCoarseCell<3>();
}



// 1D: the children are u0 -+ s/4 with s the rule's slope of the anchor's line
TEST(SweepFill, childrenAreTheRuleSlopeLadder1D)
{
    auto const coarse = coarseData<1>(5);
    auto const scale  = maxAbs(coarse);
    auto const region = interiorFineRegion<1>();

    forEachRule([&]<typename Rule>(Rule) {
        constexpr int w  = Rule::width;
        auto const block = Fill_t<1, Rule>::refineRegion(reader(coarse), region, allDual<1>(),
                                                         Rule::defaultParam);

        std::size_t limited = 0;
        for (int I = region.lower[0] / 2; I <= region.upper[0] / 2; ++I)
        {
            std::array<double, 2 * w + 1> line;
            for (int k = -w; k <= w; ++k)
                line[k + w] = coarse(I + k);
            double const c = (line[w + 1] - line[w - 1]) / 2.;
            double const s = Rule::slope(line, c, Rule::defaultParam);
            limited += s != c;

            EXPECT_NEAR(block(Point_t<1>{2 * I}), coarse(I) - s / 4., 1e-14 * scale);
            EXPECT_NEAR(block(Point_t<1>{2 * I + 1}), coarse(I) + s / 4., 1e-14 * scale);
        }
        EXPECT_GT(limited, 0u) << "the data must exercise the limiter";
    });
}



// a non-finite value at offset +-2 of the anchor is an error for the 5-point rule; at offset +-1 it
// propagates into the children of every rule
TEST(SweepFill, nonFiniteFivePointReadThrowsAndThreePointReadPropagates)
{
    auto run = [&]<typename Rule>(Rule, int const offset) {
        auto coarse      = coarseData<1>(7);
        constexpr int J  = 12;
        coarse(J)        = NaN;
        int const anchor = J - offset;
        IBox<1> const fr = {Point_t<1>{2 * anchor}, Point_t<1>{2 * anchor + 1}};
        return Fill_t<1, Rule>::refineRegion(reader(coarse), fr, allDual<1>(), Rule::defaultParam);
    };

    for (int const offset : {-2, 2})
        EXPECT_THROW(run(refinement::AO5ZRule{}, offset), std::runtime_error);

    for (int const offset : {-1, 1})
    {
        forEachRule([&]<typename Rule>(Rule) {
            EXPECT_NO_THROW({
                auto const block = run(Rule{}, offset);
                EXPECT_TRUE(std::isnan(block(block.box.lower)));
                EXPECT_TRUE(std::isnan(block(block.box.upper)));
            });
        });
    }
}



// through the kernel with real fields, non-zero box origins: already-set fine values are kept,
// the others are the conservative children
template<typename Rule>
void kernelWritesUnsetChildrenOnlyAndConserves()
{
    constexpr std::size_t dim = 2;
    constexpr int n           = nCoarse<dim>;
    constexpr double kept     = 42.;

    auto const coarse = coarseData<dim>(3);
    auto const scale  = maxAbs(coarse);

    // AMR boxes: the coarse field starts at -2, the fine one at -4 (same physical origin)
    auto const sourceFieldBox = cube<dim>(-2, n - 3);
    auto const destFieldBox   = cube<dim>(-4, 2 * n - 5);
    auto const region         = cube<dim>(0, 2 * (n - 5) + 1); // anchors 0 .. n-5 in AMR

    Grid_t<dim> fine{"fine", HybridQuantity::Scalar::rho, cubeShape<dim>(2 * n), NaN};
    auto const toLocalFine = [&](Point_t<dim> const& f) { return f - destFieldBox.lower; };
    for_each_point(region, [&](auto const& f) {
        if ((f[0] + 3 * f[1]) % 7 == 0)
            fine(toLocalFine(f)) = kept;
    });

    auto const kernel = makeRefineKernel<GridLayout_t<dim>, Grid_t<dim>>(
        FieldRefinementOrder::Linear, RefinementLimiter{.rule = limiterOf<Rule>});
    using Kernel = SweepFieldRefiner<GridLayout_t<dim>, Grid_t<dim>, 2, Rule>;
    ASSERT_TRUE(isA<Kernel>(kernel));
    EXPECT_EQ(kernel->coarseStencilWidth(), Rule::width);

    kernel->refineBox(coarse, fine, samraiBox(region), allDual<dim>(), samraiBox(destFieldBox),
                      samraiBox(sourceFieldBox), ratio2(dim));

    // the same children from refineRegion on the AMR coarse reader
    auto const coarseAMR = [&](Point_t<dim> const& I) { return coarse(I - sourceFieldBox.lower); };
    auto const block
        = Fill_t<dim, Rule>::refineRegion(coarseAMR, region, allDual<dim>(), Rule::defaultParam);

    std::size_t nKept = 0;
    for_each_point(region, [&](auto const& f) {
        double const v = fine(toLocalFine(f));
        if ((f[0] + 3 * f[1]) % 7 == 0)
        {
            EXPECT_EQ(v, kept);
            ++nKept;
        }
        else
        {
            EXPECT_EQ(v, block(f));
        }
    });
    EXPECT_GT(nKept, 0u);

    IBox<dim> const anchors{toCoarse<dim>(region.lower), toCoarse<dim>(region.upper)};
    for_each_point(anchors, [&](auto const& I) {
        double sum = 0.;
        for_each_point(IBox<dim>{Point_t<dim>{I} * 2, Point_t<dim>{I} * 2 + 1},
                       [&](auto const& f) { sum += block(f); });
        EXPECT_LE(std::abs(sum / 4. - coarseAMR(I)), 1e-13 * scale);
    });

    // nothing outside the region is written
    std::size_t written = 0;
    for (auto const v : fine)
        written += !std::isnan(v);
    EXPECT_EQ(written, region.size());
}

TEST(SweepFieldRefiner2D, mcGateWritesUnsetChildrenOnlyAndConserves)
{
    kernelWritesUnsetChildrenOnlyAndConserves<refinement::MCGateRule>();
}
TEST(SweepFieldRefiner2D, ao5zWritesUnsetChildrenOnlyAndConserves)
{
    kernelWritesUnsetChildrenOnlyAndConserves<refinement::AO5ZRule>();
}



// values growing by a different constant per coarse cell along each direction
template<std::size_t dim>
Grid_t<dim> affineData()
{
    constexpr int n = nCoarse<dim>;
    Grid_t<dim> u{"coarse", HybridQuantity::Scalar::rho, cubeShape<dim>(n)};
    for_each_point(cube<dim>(0, n - 1), [&](auto const& p) {
        double v = 1.;
        for (std::size_t d = 0; d < dim; ++d)
            v += (0.3 + 0.2 * static_cast<double>(d)) * p[d];
        u(p) = v;
    });
    return u;
}

// Through the kernels of the factory, for every centering, with field boxes that start at
// negative AMR indices: where its rule returns the unlimited slope, a limited kernel writes the
// values of the unlimited kernel, at the same indices and nowhere else.
template<std::size_t dim>
void limitedKernelEqualsTheUnlimitedOne(RefinementLimiter const& limiter, Grid_t<dim> const& coarse)
{
    constexpr int n  = nCoarse<dim>;
    auto const scale = maxAbs(coarse);

    // the coarse and fine fields cover the same physical box, centred on the AMR origin
    auto const sourceFieldBox = cube<dim>(-n / 2, n / 2 - 1);
    auto const destFieldBox   = cube<dim>(-n, n - 1);
    // anchors: every coarse cell with its 5-point lines inside the coarse field
    auto const region = cube<dim>(4 - n, n - 5);

    using Layout = GridLayout_t<dim>;
    using G      = Grid_t<dim>;

    auto const unlimited = makeRefineKernel<Layout, G>(FieldRefinementOrder::Linear);
    auto const limited   = makeRefineKernel<Layout, G>(FieldRefinementOrder::Linear, limiter);
    ASSERT_TRUE((isA<CompositeFieldRefiner<Layout, G, 2>>(unlimited)));
    ASSERT_FALSE((isA<CompositeFieldRefiner<Layout, G, 2>>(limited)));

    for (unsigned mask = 0; mask < (1u << dim); ++mask)
    {
        auto const centering = centeringOf<dim>(mask);

        G expected{"expected", HybridQuantity::Scalar::rho, cubeShape<dim>(2 * n), NaN};
        G fine{"fine", HybridQuantity::Scalar::rho, cubeShape<dim>(2 * n), NaN};
        unlimited->refineBox(coarse, expected, samraiBox(region), centering,
                             samraiBox(destFieldBox), samraiBox(sourceFieldBox), ratio2(dim));
        limited->refineBox(coarse, fine, samraiBox(region), centering, samraiBox(destFieldBox),
                           samraiBox(sourceFieldBox), ratio2(dim));

        std::size_t compared = 0;
        for_each_point(region, [&](auto const& f) {
            auto const local = f - destFieldBox.lower;
            ASSERT_FALSE(std::isnan(expected(local)));
            EXPECT_LE(std::abs(fine(local) - expected(local)), 1e-13 * scale)
                << "dim " << dim << " centering mask " << mask;
            ++compared;
        });
        EXPECT_EQ(compared, region.size());

        std::size_t written = 0, writtenByUnlimited = 0;
        for (auto const v : fine)
            written += !std::isnan(v);
        for (auto const v : expected)
            writtenByUnlimited += !std::isnan(v);
        EXPECT_EQ(written, writtenByUnlimited) << "dim " << dim << " centering mask " << mask;
    }
}

// a gate that never closes: mc_gate keeps the unlimited slope on any data
template<std::size_t dim>
void openGateEqualsTheUnlimitedKernel()
{
    limitedKernelEqualsTheUnlimitedOne<dim>(
        RefinementLimiter{.rule = FieldRefinementLimiter::MCGate, .param = 1e300},
        coarseData<dim>(21 + dim));
}

TEST(SweepFieldRefiner, openGateEqualsTheUnlimitedKernelForEveryCentering1D)
{
    openGateEqualsTheUnlimitedKernel<1>();
}
TEST(SweepFieldRefiner, openGateEqualsTheUnlimitedKernelForEveryCentering2D)
{
    openGateEqualsTheUnlimitedKernel<2>();
}
TEST(SweepFieldRefiner, openGateEqualsTheUnlimitedKernelForEveryCentering3D)
{
    openGateEqualsTheUnlimitedKernel<3>();
}

// on affine data every candidate slope of ao5z is the unlimited one
TEST(SweepFieldRefiner, ao5zEqualsTheUnlimitedKernelOnAffineDataForEveryCentering1D)
{
    limitedKernelEqualsTheUnlimitedOne<1>({.rule = FieldRefinementLimiter::AO5Z}, affineData<1>());
}
TEST(SweepFieldRefiner, ao5zEqualsTheUnlimitedKernelOnAffineDataForEveryCentering2D)
{
    limitedKernelEqualsTheUnlimitedOne<2>({.rule = FieldRefinementLimiter::AO5Z}, affineData<2>());
}
TEST(SweepFieldRefiner, ao5zEqualsTheUnlimitedKernelOnAffineDataForEveryCentering3D)
{
    limitedKernelEqualsTheUnlimitedOne<3>({.rule = FieldRefinementLimiter::AO5Z}, affineData<3>());
}



// averaged over every direction order, the sweeps commute with a permutation of the axes:
// refining v(q) = u(Pq), (Pq)[d] = q[perm[d]], gives the refinement of u at Pf
template<std::size_t dim>
void sweepsCommuteWithAxisPermutations()
{
    auto const coarse = coarseData<dim>(53 + dim);
    auto const scale  = maxAbs(coarse);
    auto const region = interiorFineRegion<dim>();

    std::array<std::size_t, dim> perm{};
    std::iota(perm.begin(), perm.end(), std::size_t{0});
    auto const permuted = [&](Point_t<dim> const& q) {
        Point_t<dim> p;
        for (std::size_t d = 0; d < dim; ++d)
            p[d] = q[perm[d]];
        return p;
    };

    forEachRule([&]<typename Rule>(Rule) {
        using Fill = Fill_t<dim, Rule>;
        auto const ref
            = Fill::refineRegion(reader(coarse), region, allDual<dim>(), Rule::defaultParam);

        std::sort(perm.begin(), perm.end());
        while (std::next_permutation(perm.begin(), perm.end()))
        {
            auto const v     = [&](Point_t<dim> const& q) { return coarse(permuted(q)); };
            auto const block = Fill::refineRegion(v, region, allDual<dim>(), Rule::defaultParam);

            double worst = 0.;
            for_each_point(region, [&](auto const& f) {
                worst = std::max(worst, std::abs(block(f) - ref(permuted(Point_t<dim>{f}))));
            });
            EXPECT_LE(worst, 1e-14 * scale) << "dim " << dim << " width " << Rule::width;
        }
    });
}

TEST(SweepFill, sweepsCommuteWithTranspose2D)
{
    sweepsCommuteWithAxisPermutations<2>();
}
TEST(SweepFill, sweepsCommuteWithAxisPermutations3D)
{
    sweepsCommuteWithAxisPermutations<3>();
}



// a step corner: 1 on one quadrant, 0.1 elsewhere. The slopes of the sweeps (mc_gate with a closed
// gate, i.e. the monotonized central slope) keep every child within the coarse 3x3 neighbourhood
// of its anchor
TEST(SweepFill, childrenStayBoundedAtAStepCorner)
{
    constexpr std::size_t dim = 2;
    constexpr int n           = nCoarse<dim>;
    using Fill                = Fill_t<dim, refinement::MCGateRule>;

    Grid_t<dim> coarse{"coarse", HybridQuantity::Scalar::rho, cubeShape<dim>(n)};
    for_each_point(cube<dim>(0, n - 1), [&](auto const& p) {
        coarse(p) = (p[0] >= n / 2 and p[1] >= n / 2) ? 1. : 0.1;
    });
    auto const region = interiorFineRegion<dim>();
    IBox<dim> const anchors{toCoarse<dim>(region.lower), toCoarse<dim>(region.upper)};

    auto const block = Fill::refineRegion(reader(coarse), region, allDual<dim>(), 0.);

    std::size_t outside = 0;
    for_each_point(anchors, [&](auto const& a) {
        Point_t<dim> const I{a};
        double lo = 1., hi = 0.;
        for_each_point(IBox<dim>{I - 1, I + 1}, [&](auto const& J) {
            lo = std::min(lo, coarse(J));
            hi = std::max(hi, coarse(J));
        });
        for_each_point(IBox<dim>{I * 2, I * 2 + 1}, [&](auto const& f) {
            outside += block(f) < lo - 1e-15 or block(f) > hi + 1e-15;
        });
    });
    EXPECT_EQ(outside, 0u);
}



// the rules at negative AMR indices: the same data shifted to positive indices gives the same
// children, every centering
template<std::size_t dim>
void sweepsAreShiftInvariant()
{
    constexpr int shift = 6; // coarse cells; fine region -8 .. -1 <-> 4 .. 11
    auto const coarse   = coarseData<dim>(83 + dim);
    auto const shifted  = [&](Point_t<dim> const& I) { return coarse(I + shift); };
    auto const negative = cube<dim>(-8, -1);
    auto const positive = cube<dim>(-8 + 2 * shift, -1 + 2 * shift);

    forEachRule([&]<typename Rule>(Rule) {
        using Fill = Fill_t<dim, Rule>;
        for (unsigned mask = 0; mask < (1u << dim); ++mask)
        {
            auto const centering = centeringOf<dim>(mask);
            auto const neg = Fill::refineRegion(shifted, negative, centering, Rule::defaultParam);
            auto const pos
                = Fill::refineRegion(reader(coarse), positive, centering, Rule::defaultParam);
            std::size_t differ = 0;
            for_each_point(negative, [&](auto const& f) {
                differ += neg(f) != pos(Point_t<dim>{f} + 2 * shift);
            });
            EXPECT_EQ(differ, 0u) << "dim " << dim << " width " << Rule::width << " centering mask "
                                  << mask;
        }
    });
}

TEST(SweepFill, sweepsAreShiftInvariantAtNegativeIndices2D)
{
    sweepsAreShiftInvariant<2>();
}
TEST(SweepFill, sweepsAreShiftInvariantAtNegativeIndices3D)
{
    sweepsAreShiftInvariant<3>();
}



// a non-finite coarse value that only the 5-point extension reads is reported once, on entry, at
// its coarse index
TEST(SweepFill, nonFiniteBeyondTheThreePointReachIsReportedAtItsCoarseIndex)
{
    constexpr std::size_t dim = 2;
    using Fill                = Fill_t<dim, refinement::AO5ZRule>;
    auto const region         = cube<dim>(4, 11); // anchors 2 .. 5

    auto message = [&](Point_t<dim> const& nanAt) {
        auto coarse   = coarseData<dim>(97);
        coarse(nanAt) = NaN;
        try
        {
            auto const block = Fill::refineRegion(reader(coarse), region, allDual<dim>(),
                                                  refinement::AO5ZRule::defaultParam);
            for_each_point(region, [&](auto const& f) { EXPECT_TRUE(std::isfinite(block(f))); });
        }
        catch (std::runtime_error const& e)
        {
            return std::string{e.what()};
        }
        return std::string{};
    };

    for (auto const& [at, text] :
         std::array<std::pair<Point_t<dim>, std::string>, 3>{{{Point_t<dim>{7, 3}, "(7,3)"},
                                                              {Point_t<dim>{4, 0}, "(4,0)"},
                                                              {Point_t<dim>{7, 7}, "(7,7)"}}})
    {
        auto const what = message(at);
        EXPECT_NE(what.find("non-finite"), std::string::npos) << what;
        EXPECT_NE(what.find(text), std::string::npos) << what;
    }
}



TEST(SweepFieldRefiner, factoryMapsEverySettingToItsKernel)
{
    using Layout = GridLayout_t<1>;
    using G      = Grid_t<1>;
    using Table  = CompositeFieldRefiner<Layout, G, 2>;

    auto const unlimited = makeRefineKernel<Layout, G>(FieldRefinementOrder::Linear);
    EXPECT_TRUE(isA<Table>(unlimited));
    EXPECT_EQ(unlimited->coarseStencilWidth(), 1);

    auto const none = makeRefineKernel<Layout, G>(
        FieldRefinementOrder::Linear, RefinementLimiter{.rule = FieldRefinementLimiter::None});
    EXPECT_TRUE(isA<Table>(none));
    EXPECT_EQ(none->coarseStencilWidth(), 1);

    auto const gate = makeRefineKernel<Layout, G>(
        FieldRefinementOrder::Linear, RefinementLimiter{.rule = FieldRefinementLimiter::MCGate});
    EXPECT_TRUE((isA<SweepFieldRefiner<Layout, G, 2, refinement::MCGateRule>>(gate)));
    EXPECT_EQ(gate->coarseStencilWidth(), 1);

    auto const ao5z = makeRefineKernel<Layout, G>(
        FieldRefinementOrder::Linear, RefinementLimiter{.rule = FieldRefinementLimiter::AO5Z});
    EXPECT_TRUE((isA<SweepFieldRefiner<Layout, G, 2, refinement::AO5ZRule>>(ao5z)));
    EXPECT_EQ(ao5z->coarseStencilWidth(), 2);

    EXPECT_EQ(limiterStencilWidth(RefinementLimiter{}), 1);
    EXPECT_EQ(limiterStencilWidth(RefinementLimiter{.rule = FieldRefinementLimiter::MCGate}), 1);
    EXPECT_EQ(limiterStencilWidth(RefinementLimiter{.rule = FieldRefinementLimiter::AO5Z}), 2);
}


TEST(SweepFieldRefiner, fivePointRuleIsRejectedWithTwoFieldGhostLayers)
{
    RefinementLimiter const none{}, gate{.rule = FieldRefinementLimiter::MCGate},
        ao5z{.rule = FieldRefinementLimiter::AO5Z};

    for (auto const& limiter : {none, gate})
        EXPECT_NO_THROW(checkLimiterFitsGhostWidth(limiter, 2));
    EXPECT_THROW(checkLimiterFitsGhostWidth(ao5z, 2), std::runtime_error);
    EXPECT_NO_THROW(checkLimiterFitsGhostWidth(ao5z, 3));
    EXPECT_NO_THROW(checkLimiterFitsGhostWidth(ao5z, 4));
}


TEST(SweepFieldRefiner, invalidRuleParametersThrow)
{
    using Layout = GridLayout_t<1>;
    using G      = Grid_t<1>;

    // a rule without a parameter rejects one
    EXPECT_THROW((makeRefineKernel<Layout, G>(
                     FieldRefinementOrder::Linear,
                     RefinementLimiter{.rule = FieldRefinementLimiter::AO5Z, .param = 0.1})),
                 std::runtime_error);
    EXPECT_THROW((makeRefineKernel<Layout, G>(
                     FieldRefinementOrder::Linear,
                     RefinementLimiter{.rule = FieldRefinementLimiter::None, .param = 0.1})),
                 std::runtime_error);
    // a negative parameter is rejected
    EXPECT_THROW((makeRefineKernel<Layout, G>(
                     FieldRefinementOrder::Linear,
                     RefinementLimiter{.rule = FieldRefinementLimiter::MCGate, .param = -0.1})),
                 std::runtime_error);
    EXPECT_NO_THROW((makeRefineKernel<Layout, G>(
        FieldRefinementOrder::Linear,
        RefinementLimiter{.rule = FieldRefinementLimiter::MCGate, .param = 0.05})));
}



int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);

    SAMRAI::tbox::SAMRAI_MPI::init(&argc, &argv);
    SAMRAI::tbox::SAMRAIManager::initialize();
    SAMRAI::tbox::SAMRAIManager::startup();

    int testResult = RUN_ALL_TESTS();

    SAMRAI::tbox::SAMRAIManager::shutdown();
    SAMRAI::tbox::SAMRAIManager::finalize();
    SAMRAI::tbox::SAMRAI_MPI::finalize();

    return testResult;
}
