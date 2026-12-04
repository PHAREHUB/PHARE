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
#include "amr/data/field/refine/total_energy_refiner.hpp"

#include <SAMRAI/tbox/SAMRAI_MPI.h>
#include <SAMRAI/tbox/SAMRAIManager.h>

#include "gtest/gtest.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <limits>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>
#include <tuple>
#include <type_traits>


using namespace PHARE::core;
using namespace PHARE::amr;


// The total-energy operator is specific to the MHD model: Etot is refined through q = Etot - KE and
// the kinetic energy of the refined rho and rhoV.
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

using AllRules = std::tuple<refinement::MCGateRule, refinement::AO5ZRule>;

template<typename Fn>
void forEachRule(Fn&& fn)
{
    std::apply([&](auto... rule) { (fn(rule), ...); }, AllRules{});
}

template<typename Rule>
constexpr FieldRefinementLimiter limiterOf
    = std::is_same_v<Rule, refinement::MCGateRule> ? FieldRefinementLimiter::MCGate
                                                   : FieldRefinementLimiter::AO5Z;

template<typename Rule>
std::string nameOf()
{
    return std::is_same_v<Rule, refinement::MCGateRule> ? "mc_gate" : "ao5z";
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

template<std::size_t dim>
constexpr int nCoarse = dim == 1 ? 24 : (dim == 2 ? 12 : 8);

template<std::size_t dim>
Grid_t<dim> coarseGrid(std::string const& name)
{
    return Grid_t<dim>{name, HybridQuantity::Scalar::rho, cubeShape<dim>(nCoarse<dim>)};
}

template<std::size_t dim>
Grid_t<dim> fineGrid()
{
    return Grid_t<dim>{"fine", HybridQuantity::Scalar::rho, cubeShape<dim>(2 * nCoarse<dim>), NaN};
}

// fine region whose anchors are the coarse cells 2 .. n-3: every 5-point line inside
template<std::size_t dim>
IBox<dim> interiorFineRegion()
{
    return cube<dim>(4, 2 * (nCoarse<dim> - 3) + 1);
}

template<std::size_t dim>
std::array<QtyCentering, dim> allDual()
{
    std::array<QtyCentering, dim> c;
    c.fill(QtyCentering::dual);
    return c;
}

double kinetic(double rho, double mx, double my, double mz)
{
    return (mx * mx + my * my + mz * mz) / (2. * rho);
}


// a hydro state on the coarse grid (AMR box = local box, origin 0)
template<std::size_t dim>
struct CoarseState
{
    Grid_t<dim> rho = coarseGrid<dim>("rho");
    Grid_t<dim> mx  = coarseGrid<dim>("mx");
    Grid_t<dim> my  = coarseGrid<dim>("my");
    Grid_t<dim> mz  = coarseGrid<dim>("mz");
    Grid_t<dim> E   = coarseGrid<dim>("E");

    double q(Point_t<dim> const& I) const { return E(I) - kinetic(rho(I), mx(I), my(I), mz(I)); }

    // the total-energy kernel of `limiter` on `region` into `fine`; the coarse grid's AMR box
    // starts at `origin` (the fine grid's at 2 origin), `region` is in AMR fine indices
    void totalEnergy(RefinementLimiter const& limiter, IBox<dim> const& region, Grid_t<dim>& fine,
                     int origin = 0) const
    {
        auto const kernel = makeTotalEnergyRefineKernel<GridLayout_t<dim>, Grid_t<dim>>(
            FieldRefinementOrder::Linear, limiter);
        kernel->refineBox(rho,
                          std::array<Grid_t<dim> const*, 3>{std::addressof(mx), std::addressof(my),
                                                            std::addressof(mz)},
                          E, fine, samraiBox(region),
                          samraiBox(cube<dim>(2 * origin, 2 * origin + 2 * nCoarse<dim> - 1)),
                          samraiBox(cube<dim>(origin, origin + nCoarse<dim> - 1)), ratio2(dim));
    }

    template<typename Rule>
    void totalEnergy(IBox<dim> const& region, Grid_t<dim>& fine, int origin = 0) const
    {
        totalEnergy(RefinementLimiter{.rule = limiterOf<Rule>}, region, fine, origin);
    }
};

template<std::size_t dim>
auto reader(Grid_t<dim> const& u)
{
    return [&u](Point_t<dim> const& p) { return u(p); };
}

template<std::size_t dim>
IBox<dim> childrenOf(Point_t<dim> const& I)
{
    return {I * 2, I * 2 + 1};
}

template<std::size_t dim>
IBox<dim> anchorsOf(IBox<dim> const& fineRegion)
{
    return {toCoarseIndex<dim>(fineRegion.lower), toCoarseIndex<dim>(fineRegion.upper)};
}

// the per-variable sweep fill of `Rule`
template<std::size_t dim, typename Rule, typename CoarseFn>
auto sweepRefine(CoarseFn const& coarse, IBox<dim> const& region, double param = Rule::defaultParam)
{
    using Fill = PHARE::amr::detail::SweepFill<dim, 2, Rule>;
    return Fill::refineRegion(coarse, region, allDual<dim>(), param);
}

} // namespace



// the 2^dim children mean back to the coarse Etot, every rule
template<std::size_t dim>
void totalEnergyConservesEtot()
{
    CoarseState<dim> s;
    std::mt19937 gen{17 + dim};
    std::uniform_real_distribution<double> pos{0.5, 2.}, sgn{-3., 3.};
    for_each_point(cube<dim>(0, nCoarse<dim> - 1), [&](auto const& p) {
        s.rho(p) = pos(gen) + (p[0] >= nCoarse<dim> / 2 ? 4. : 0.);
        s.mx(p)  = sgn(gen);
        s.my(p)  = sgn(gen);
        s.mz(p)  = sgn(gen);
        s.E(p)   = pos(gen) + kinetic(s.rho(p), s.mx(p), s.my(p), s.mz(p));
    });
    double scale = 0.;
    for (auto const v : s.E)
        scale = std::max(scale, std::abs(v));

    auto const region = interiorFineRegion<dim>();
    forEachRule([&]<typename Rule>(Rule) {
        auto fine = fineGrid<dim>();
        s.template totalEnergy<Rule>(region, fine);

        double worst = 0.;
        for_each_point(anchorsOf<dim>(region), [&](auto const& anchor) {
            Point_t<dim> const I{anchor};
            double sum = 0.;
            for_each_point(childrenOf<dim>(I), [&](auto const& f) {
                ASSERT_FALSE(std::isnan(fine(f)));
                sum += fine(f);
            });
            worst = std::max(worst, std::abs(sum / (1 << dim) - s.E(I)));
        });
        EXPECT_LE(worst, 1e-13 * scale) << "dim " << dim << " rule " << nameOf<Rule>();
    });
}

TEST(totalEnergyRefiner, childrenConserveEtotForEveryRule1D)
{
    totalEnergyConservesEtot<1>();
}
TEST(totalEnergyRefiner, childrenConserveEtotForEveryRule2D)
{
    totalEnergyConservesEtot<2>();
}
TEST(totalEnergyRefiner, childrenConserveEtotForEveryRule3D)
{
    totalEnergyConservesEtot<3>();
}



// uniform density and velocity: the kinetic energy is uniform, so E_k - E_0 = q_k - q_0
template<std::size_t dim>
void uniformFlowFollowsQ()
{
    CoarseState<dim> s;
    std::mt19937 gen{5 + dim};
    std::uniform_real_distribution<double> pres{0.1, 3.};
    double const rho = 1.7, vx = 0.6, vy = -1.3, vz = 2.1;
    for_each_point(cube<dim>(0, nCoarse<dim> - 1), [&](auto const& p) {
        s.rho(p) = rho;
        s.mx(p)  = rho * vx;
        s.my(p)  = rho * vy;
        s.mz(p)  = rho * vz;
        s.E(p)   = pres(gen) + kinetic(rho, rho * vx, rho * vy, rho * vz);
    });
    double scale = 0.;
    for (auto const v : s.E)
        scale = std::max(scale, std::abs(v));

    auto const region = interiorFineRegion<dim>();
    forEachRule([&]<typename Rule>(Rule) {
        auto fine = fineGrid<dim>();
        s.template totalEnergy<Rule>(region, fine);

        auto const qF
            = sweepRefine<dim, Rule>([&](Point_t<dim> const& I) { return s.q(I); }, region);

        double worst = 0.;
        for_each_point(region, [&](auto const& f) {
            Point_t<dim> const fp{f};
            auto const I = toCoarseIndex<dim>(fp);
            worst        = std::max(worst, std::abs((fine(fp) - s.E(I)) - (qF(fp) - s.q(I))));
        });
        EXPECT_LE(worst, 1e-13 * scale) << "dim " << dim << " rule " << nameOf<Rule>();
    });
}

TEST(totalEnergyRefiner, uniformFlowChildrenFollowQ1D)
{
    uniformFlowFollowsQ<1>();
}
TEST(totalEnergyRefiner, uniformFlowChildrenFollowQ2D)
{
    uniformFlowFollowsQ<2>();
}
TEST(totalEnergyRefiner, uniformFlowChildrenFollowQ3D)
{
    uniformFlowFollowsQ<3>();
}



// only the overlap's unset fine cells are written, and they are the children of the whole
// coarse cells: an overlap cutting coarse cells in half gives the same values as the full one
TEST(totalEnergyRefiner, writesUnsetCellsOfTheOverlapOnly2D)
{
    constexpr std::size_t dim = 2;
    constexpr double kept     = 42.;

    CoarseState<dim> s;
    std::mt19937 gen{29};
    std::uniform_real_distribution<double> pos{0.5, 2.}, sgn{-3., 3.};
    for_each_point(cube<dim>(0, nCoarse<dim> - 1), [&](auto const& p) {
        s.rho(p) = pos(gen);
        s.mx(p)  = sgn(gen);
        s.my(p)  = sgn(gen);
        s.mz(p)  = sgn(gen);
        s.E(p)   = pos(gen) + kinetic(s.rho(p), s.mx(p), s.my(p), s.mz(p));
    });

    auto full = fineGrid<dim>();
    s.totalEnergy<refinement::MCGateRule>(interiorFineRegion<dim>(), full);

    // odd lower and even upper bounds: every edge cuts coarse cells
    IBox<dim> const overlap = cube<dim>(5, 2 * (nCoarse<dim> - 3));
    auto part               = fineGrid<dim>();
    for_each_point(overlap, [&](auto const& f) {
        if ((f[0] + 2 * f[1]) % 5 == 0)
            part(f) = kept;
    });
    s.totalEnergy<refinement::MCGateRule>(overlap, part);

    std::size_t nKept = 0, nWritten = 0;
    for_each_point(cube<dim>(0, 2 * nCoarse<dim> - 1), [&](auto const& f) {
        Point_t<dim> const fp{f};
        if (!isIn(fp, overlap))
            EXPECT_TRUE(std::isnan(part(fp)));
        else if ((f[0] + 2 * f[1]) % 5 == 0)
        {
            EXPECT_EQ(part(fp), kept);
            ++nKept;
        }
        else
        {
            EXPECT_EQ(part(fp), full(fp));
            ++nWritten;
        }
    });
    EXPECT_GT(nKept, 0u);
    EXPECT_GT(nWritten, 0u);
}



// rotor-like cells, kinetic energy >> pressure across a density and velocity jump: with mc_gate
// the children's pressure stays positive (ao5z does not guarantee it). The Etot refined on its
// own with the same rule is printed for comparison, not asserted.
template<std::size_t dim>
void rotorChildrenPressure()
{
    constexpr int n    = nCoarse<dim>;
    double const p0    = 0.1;
    double const r0    = 0.1;
    double const r1    = 0.115;
    auto const centre  = [](int i) { return (i + 0.5) / n - 0.5; };
    auto const profile = [&](double r) { return std::clamp((r1 - r) / (r1 - r0), 0., 1.); };

    CoarseState<dim> s;
    double maxKE = 0.;
    for_each_point(cube<dim>(0, n - 1), [&](auto const& p) {
        double const x = centre(p[0]);
        double vx = 0., vy = 0.;
        double r = std::abs(x);
        if constexpr (dim == 1)
            vy = 2. * (x < 0 ? -1. : 1.) * profile(r);
        else
        {
            double const y = centre(p[1]);
            r              = std::sqrt(x * x + y * y);
            double const w = 20. * profile(r);
            vx             = -w * y;
            vy             = w * x;
        }
        double const rho = 1. + 9. * profile(r);
        s.rho(p)         = rho;
        s.mx(p)          = rho * vx;
        s.my(p)          = rho * vy;
        s.mz(p)          = 0.;
        double const ke  = kinetic(rho, rho * vx, rho * vy, 0.);
        s.E(p)           = p0 + ke;
        maxKE            = std::max(maxKE, ke);
    });
    ASSERT_GT(maxKE, 10. * p0);

    using Rule        = refinement::MCGateRule;
    auto const region = interiorFineRegion<dim>();

    auto const rhoF = sweepRefine<dim, Rule>(reader(s.rho), region);
    auto const mxF  = sweepRefine<dim, Rule>(reader(s.mx), region);
    auto const myF  = sweepRefine<dim, Rule>(reader(s.my), region);
    auto const mzF  = sweepRefine<dim, Rule>(reader(s.mz), region);
    auto const EF   = sweepRefine<dim, Rule>(reader(s.E), region);

    auto fine = fineGrid<dim>();
    s.template totalEnergy<Rule>(region, fine);

    double minTotalEnergy = std::numeric_limits<double>::max();
    double minPlain       = std::numeric_limits<double>::max();
    for_each_point(region, [&](auto const& f) {
        Point_t<dim> const fp{f};
        double const ke = kinetic(rhoF(fp), mxF(fp), myF(fp), mzF(fp));
        minTotalEnergy  = std::min(minTotalEnergy, fine(fp) - ke);
        minPlain        = std::min(minPlain, EF(fp) - ke);
    });

    std::cout << "rotor " << dim
              << "D mc_gate, min (Etot - KE) of the children: total-energy operator "
              << minTotalEnergy << ", per-variable Etot " << minPlain << " (coarse p = " << p0
              << ")\n";
    EXPECT_GT(minTotalEnergy, 0.) << "dim " << dim;
}

TEST(totalEnergyRefiner, rotorMCGateKeepsChildPressurePositive1D)
{
    rotorChildrenPressure<1>();
}
TEST(totalEnergyRefiner, rotorMCGateKeepsChildPressurePositive2D)
{
    rotorChildrenPressure<2>();
}
TEST(totalEnergyRefiner, rotorMCGateKeepsChildPressurePositive3D)
{
    rotorChildrenPressure<3>();
}



// a density that is not positive is an error: a coarse one read by the stencil, or a refined
// one in a coarse cell with children to write; not when those children are already set
TEST(totalEnergyRefiner, nonPositiveDensityThrows2D)
{
    constexpr std::size_t dim = 2;
    constexpr int n           = nCoarse<dim>;
    // a gate that is always open: the unlimited slope, for which a coarse density of 0.1 next to
    // 3 gives a negative child
    RefinementLimiter const unlimited{.rule = FieldRefinementLimiter::MCGate, .param = 10.};
    Point_t<dim> const bad{5, 5};

    auto const state = [&](double const badRho) {
        CoarseState<dim> s;
        for_each_point(cube<dim>(0, n - 1), [&](auto const& p) {
            s.rho(p) = 1.;
            s.mx(p)  = 0.3 + 0.1 * ((p[0] + 2 * p[1]) % 3);
            s.my(p)  = 0.1 - 0.2 * ((2 * p[0] + p[1]) % 4);
            s.mz(p)  = 0.05 * (p[0] % 2);
        });
        s.rho(bad)                = badRho;
        s.rho(Point_t<dim>{6, 5}) = 3.;
        for_each_point(cube<dim>(0, n - 1), [&](auto const& p) {
            s.E(p) = 2. + 0.25 * ((p[0] + p[1]) % 3) + kinetic(s.rho(p), s.mx(p), s.my(p), s.mz(p));
        });
        return s;
    };
    auto const region = interiorFineRegion<dim>();

    auto const message = [&](double const badRho, bool const childrenSet) -> std::string {
        auto s    = state(badRho);
        auto fine = fineGrid<dim>();
        if (childrenSet)
            for_each_point(childrenOf<dim>(bad), [&](auto const& f) { fine(f) = 1.; });
        try
        {
            s.totalEnergy(unlimited, region, fine);
        }
        catch (std::runtime_error const& e)
        {
            return e.what();
        }
        return "";
    };

    // coarse rho 0.1 next to 3: positive, a child negative with the unlimited slope
    {
        auto s          = state(0.1);
        auto const rhoF = sweepRefine<dim, refinement::MCGateRule>(reader(s.rho), region, 10.);
        double minChild = std::numeric_limits<double>::max();
        for_each_point(childrenOf<dim>(bad),
                       [&](auto const& f) { minChild = std::min(minChild, rhoF(f)); });
        ASSERT_LT(minChild, 0.);
    }
    EXPECT_NE(message(0.1, false).find("refined density"), std::string::npos)
        << message(0.1, false);
    EXPECT_NE(message(0.1, false).find("coarse cell (5, 5)"), std::string::npos);
    EXPECT_EQ(message(0.1, true), "");

    EXPECT_NE(message(-0.5, false).find("coarse density"), std::string::npos)
        << message(-0.5, false);
    EXPECT_NE(message(-0.5, true).find("coarse cell (5, 5)"), std::string::npos);
}



// non-uniform density and momentum: children against tabulated values of the operator's formulas
// (rho, rhoV and q refined by the rule's sweeps, E_k = q_k + KE_k - mean KE, KE from the refined
// rho and rhoV), evaluated independently of this code, so a wrong sign or factor in
// KE_k - mean KE fails. Fine region x 8..13, y 8..11; expected[fx - 8][fy - 8].
TEST(totalEnergyRefiner, nonUniformFlowMatchesReference2D)
{
    constexpr std::size_t dim = 2;

    CoarseState<dim> s;
    for_each_point(cube<dim>(0, nCoarse<dim> - 1), [&](auto const& p) {
        int const i = p[0], j = p[1];
        s.rho(p) = 1. + 0.25 * ((3 * i + 5 * j) % 7);
        s.mx(p)  = 0.5 * ((i * i + 2 * j) % 5) - 1.;
        s.my(p)  = 0.375 * ((2 * i + j * j) % 6) - 0.75;
        s.mz(p)  = 0.125 * ((i + 3 * j) % 4);
        s.E(p)   = 1.5 + 0.25 * ((5 * i + j) % 4)
                 + (s.mx(p) * s.mx(p) + s.my(p) * s.my(p) + s.mz(p) * s.mz(p)) / (2. * s.rho(p));
    });

    using Expected = std::array<std::array<double, 4>, 6>;
    // mc_gate, default parameter
    Expected const mcGate{{
        {2.0086906982056991, 1.8765176389873572, 1.6768634782894023, 1.7805199575870962},
        {1.8559531968537628, 1.8213384659531811, 2.013071402644286, 2.2378784948125481},
        {1.788445585517473, 1.8260876309720186, 2.3711585040134242, 2.495915792022787},
        {1.849613432077835, 2.0671033514326735, 2.5531209531242021, 2.5936936397284764},
        {2.3315569924711919, 2.5758842813576153, 2.5640288876059549, 2.5698166851980275},
        {2.4180859296074675, 2.5316156537065839, 2.2847391489921769, 2.2314152782038414},
    }};
    Expected const ao5z{{
        {1.6934090985731589, 1.9849706046303135, 1.660674048724867, 1.7969870950567115},
        {1.7699381037171444, 2.1141821930793827, 2.0250037136437045, 2.2256684759080501},
        {1.8228340535616585, 1.8364860814220207, 2.3287520625723319, 2.4086841714532672},
        {1.8627846168474875, 2.0091452481688332, 2.5829826076727445, 2.6934700471905457},
        {2.2677500462759963, 2.6127194747325242, 2.3135236556897496, 2.6568886363458351},
        {2.3679311992108385, 2.6087421369234978, 2.2343918298246148, 2.4451958781398013},
    }};

    IBox<dim> const region{Point_t<dim>{8, 8}, Point_t<dim>{13, 11}};
    auto check = [&]<typename Rule>(Expected const& expected) {
        auto fine = fineGrid<dim>();
        s.totalEnergy<Rule>(region, fine);
        for_each_point(region, [&](auto const& f) {
            double const e = expected[f[0] - 8][f[1] - 8];
            EXPECT_NEAR(fine(f), e, 1e-13 * std::abs(e))
                << nameOf<Rule>() << " at " << f[0] << "," << f[1];
        });
    };
    check.template operator()<refinement::MCGateRule>(mcGate);
    check.template operator()<refinement::AO5ZRule>(ao5z);
}



// the same data on a box at negative AMR indices (odd origin) gives the same children, for 3- and
// 5-point rules, with an overlap cutting coarse cells
template<std::size_t dim>
void shiftedOriginSameChildren()
{
    constexpr int n      = nCoarse<dim>;
    constexpr int origin = -7;

    CoarseState<dim> s;
    std::mt19937 gen{53 + dim};
    std::uniform_real_distribution<double> pos{0.5, 2.}, sgn{-3., 3.};
    for_each_point(cube<dim>(0, n - 1), [&](auto const& p) {
        s.rho(p) = pos(gen);
        s.mx(p)  = sgn(gen);
        s.my(p)  = sgn(gen);
        s.mz(p)  = sgn(gen);
        s.E(p)   = pos(gen) + kinetic(s.rho(p), s.mx(p), s.my(p), s.mz(p));
    });

    auto const region = cube<dim>(5, 2 * n - 6);
    IBox<dim> const shifted{region.lower + 2 * origin, region.upper + 2 * origin};

    forEachRule([&]<typename Rule>(Rule) {
        auto atZero = fineGrid<dim>();
        auto atNeg  = fineGrid<dim>();
        s.template totalEnergy<Rule>(region, atZero, 0);
        s.template totalEnergy<Rule>(shifted, atNeg, origin);

        std::size_t nSet = 0;
        for_each_point(cube<dim>(0, 2 * n - 1), [&](auto const& f) {
            if (std::isnan(atZero(f)))
            {
                EXPECT_TRUE(std::isnan(atNeg(f)));
            }
            else
            {
                EXPECT_EQ(atNeg(f), atZero(f)) << nameOf<Rule>();
                ++nSet;
            }
        });
        EXPECT_EQ(nSet, region.size());
    });
}

TEST(totalEnergyRefiner, negativeAMRIndicesSameChildren2D)
{
    shiftedOriginSameChildren<2>();
}
TEST(totalEnergyRefiner, negativeAMRIndicesSameChildren3D)
{
    shiftedOriginSameChildren<3>();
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
