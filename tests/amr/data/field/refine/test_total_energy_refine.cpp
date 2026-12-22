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

using Rule = refinement::MCGateRule;

RefinementLimiter const mcGate{FieldRefinementLimiter::MCGate};
RefinementLimiter const wenoAO{FieldRefinementLimiter::WENOAO};

FieldRefinementOrder orderOf(RefinementLimiter const& limiter)
{
    return limiter.rule() == FieldRefinementLimiter::WENOAO ? FieldRefinementOrder::Cubic
                                                            : FieldRefinementOrder::Linear;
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

// fine region whose anchors are the coarse cells 2 .. n-3: every line inside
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
            orderOf(limiter), limiter);
        kernel->refineBox(rho,
                          std::array<Grid_t<dim> const*, 3>{std::addressof(mx), std::addressof(my),
                                                            std::addressof(mz)},
                          E, fine, samraiBox(region),
                          samraiBox(cube<dim>(2 * origin, 2 * origin + 2 * nCoarse<dim> - 1)),
                          samraiBox(cube<dim>(origin, origin + nCoarse<dim> - 1)), ratio2(dim));
    }

    void totalEnergy(IBox<dim> const& region, Grid_t<dim>& fine, int origin = 0) const
    {
        totalEnergy(mcGate, region, fine, origin);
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

// std::max / std::min, except that a NaN, either one, is kept: a non-finite value then fails the
// comparison that follows
double maxKeepingNaN(double const worst, double const value)
{
    return std::isnan(worst) or value <= worst ? worst : value;
}

double minKeepingNaN(double const best, double const value)
{
    return std::isnan(best) or value >= best ? best : value;
}

// the per-variable sweep fill of the rule
template<std::size_t dim, typename R = Rule, typename CoarseFn>
auto sweepRefine(CoarseFn const& coarse, IBox<dim> const& region, double param = R::defaultParam)
{
    using Fill = PHARE::amr::detail::SweepFill<dim, R::order, R>;
    return Fill::refineRegion(coarse, region, allDual<dim>(), param);
}

template<typename Dim>
struct TotalEnergyRefinerDim : public ::testing::Test
{
};
using Dimensions = ::testing::Types<std::integral_constant<std::size_t, 1>,
                                    std::integral_constant<std::size_t, 2>,
                                    std::integral_constant<std::size_t, 3>>;
TYPED_TEST_SUITE(TotalEnergyRefinerDim, Dimensions);

template<typename Dim>
struct TotalEnergyRefinerMultiDim : public ::testing::Test
{
};
using MultiDimensions = ::testing::Types<std::integral_constant<std::size_t, 2>,
                                         std::integral_constant<std::size_t, 3>>;
TYPED_TEST_SUITE(TotalEnergyRefinerMultiDim, MultiDimensions);

} // namespace



// the 2^dim children mean back to the coarse Etot
TYPED_TEST(TotalEnergyRefinerDim, childrenConserveEtot)
{
    constexpr std::size_t dim = TypeParam::value;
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
    for (auto const& limiter : {mcGate, wenoAO})
    {
        auto fine = fineGrid<dim>();
        s.totalEnergy(limiter, region, fine);

        double worst = 0.;
        for_each_point(coarsen(region), [&](auto const& anchor) {
            Point_t<dim> const I{anchor};
            double sum = 0.;
            for_each_point(childrenOf<dim>(I), [&](auto const& f) {
                ASSERT_FALSE(std::isnan(fine(f)));
                sum += fine(f);
            });
            worst = maxKeepingNaN(worst, std::abs(sum / (1 << dim) - s.E(I)));
        });
        EXPECT_LE(worst, 1e-13 * scale) << "dim " << dim << " " << limiterName(limiter.rule());
    }
}



// uniform density and velocity: the kinetic energy is uniform, so E_k - E_0 = q_k - q_0
TYPED_TEST(TotalEnergyRefinerDim, uniformFlowChildrenFollowQ)
{
    constexpr std::size_t dim = TypeParam::value;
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
    auto fine         = fineGrid<dim>();
    s.totalEnergy(region, fine);

    auto const qF = sweepRefine<dim>([&](Point_t<dim> const& I) { return s.q(I); }, region);

    double worst = 0.;
    for_each_point(region, [&](auto const& f) {
        Point_t<dim> const fp{f};
        auto const I = toCoarseIndex<dim>(fp);
        worst        = maxKeepingNaN(worst, std::abs((fine(fp) - s.E(I)) - (qF(fp) - s.q(I))));
    });
    EXPECT_LE(worst, 1e-13 * scale) << "dim " << dim;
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
    s.totalEnergy(interiorFineRegion<dim>(), full);

    // odd lower and even upper bounds: every edge cuts coarse cells
    IBox<dim> const overlap = cube<dim>(5, 2 * (nCoarse<dim> - 3));
    auto part               = fineGrid<dim>();
    for_each_point(overlap, [&](auto const& f) {
        if ((f[0] + 2 * f[1]) % 5 == 0)
            part(f) = kept;
    });
    s.totalEnergy(overlap, part);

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
// the children's pressure stays positive. The Etot refined on its
// own with the same rule is printed for comparison, not asserted.
TYPED_TEST(TotalEnergyRefinerDim, rotorMCGateKeepsChildPressurePositive)
{
    constexpr std::size_t dim = TypeParam::value;
    constexpr int n           = nCoarse<dim>;
    double const p0           = 0.1;
    double const r0           = 0.1;
    double const r1           = 0.115;
    auto const centre         = [](int i) { return (i + 0.5) / n - 0.5; };
    auto const profile        = [&](double r) { return std::clamp((r1 - r) / (r1 - r0), 0., 1.); };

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

    auto const region = interiorFineRegion<dim>();

    auto const rhoF = sweepRefine<dim>(reader(s.rho), region);
    auto const mxF  = sweepRefine<dim>(reader(s.mx), region);
    auto const myF  = sweepRefine<dim>(reader(s.my), region);
    auto const mzF  = sweepRefine<dim>(reader(s.mz), region);
    auto const EF   = sweepRefine<dim>(reader(s.E), region);

    auto fine = fineGrid<dim>();
    s.totalEnergy(region, fine);

    double minTotalEnergy = std::numeric_limits<double>::max();
    double minPlain       = std::numeric_limits<double>::max();
    for_each_point(region, [&](auto const& f) {
        Point_t<dim> const fp{f};
        double const ke = kinetic(rhoF(fp), mxF(fp), myF(fp), mzF(fp));
        minTotalEnergy  = minKeepingNaN(minTotalEnergy, fine(fp) - ke);
        minPlain        = minKeepingNaN(minPlain, EF(fp) - ke);
    });

    std::cout << "rotor " << dim
              << "D mc_gate, min (Etot - KE) of the children: total-energy operator "
              << minTotalEnergy << ", per-variable Etot " << minPlain << " (coarse p = " << p0
              << ")\n";
    EXPECT_GT(minTotalEnergy, 0.) << "dim " << dim;
}




// a density that is not positive is an error: a coarse one read by the stencil, or a refined
// one in a coarse cell with children to write; not when those children are already set
TEST(totalEnergyRefiner, nonPositiveDensityThrows2D)
{
    constexpr std::size_t dim = 2;
    constexpr int n           = nCoarse<dim>;
    // a gate that is always open: the unlimited slope, for which a coarse density of 0.1 next to
    // 3 gives a negative child
    RefinementLimiter const unlimited{FieldRefinementLimiter::MCGate, 10.};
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
        auto const rhoF = sweepRefine<dim>(reader(s.rho), region, 10.);
        double minChild = std::numeric_limits<double>::max();
        for_each_point(childrenOf<dim>(bad),
                       [&](auto const& f) { minChild = std::min(minChild, rhoF(f)); });
        ASSERT_LT(minChild, 0.);
    }
    EXPECT_NE(message(0.1, false).find("refined density"), std::string::npos)
        << message(0.1, false);
    EXPECT_NE(message(0.1, false).find("coarse cell ( 5 5 )"), std::string::npos);
    EXPECT_EQ(message(0.1, true), "");

    EXPECT_NE(message(-0.5, false).find("coarse density"), std::string::npos)
        << message(-0.5, false);
    EXPECT_NE(message(-0.5, true).find("coarse cell ( 5 5 )"), std::string::npos);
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
    Expected const expected{{
        {2.0086906982056991, 1.8765176389873572, 1.6768634782894023, 1.7805199575870962},
        {1.8559531968537628, 1.8213384659531811, 2.013071402644286, 2.2378784948125481},
        {1.788445585517473, 1.8260876309720186, 2.3711585040134242, 2.495915792022787},
        {1.849613432077835, 2.0671033514326735, 2.5531209531242021, 2.5936936397284764},
        {2.3315569924711919, 2.5758842813576153, 2.5640288876059549, 2.5698166851980275},
        {2.4180859296074675, 2.5316156537065839, 2.2847391489921769, 2.2314152782038414},
    }};
    IBox<dim> const region{Point_t<dim>{8, 8}, Point_t<dim>{13, 11}};
    auto fine = fineGrid<dim>();
    s.totalEnergy(region, fine);
    for_each_point(region, [&](auto const& f) {
        double const e = expected[f[0] - 8][f[1] - 8];
        EXPECT_NEAR(fine(f), e, 1e-13 * std::abs(e)) << "at " << f[0] << "," << f[1];
    });
}



// the same data on a box at negative AMR indices (odd origin) gives the same children, with an
// overlap cutting coarse cells
TYPED_TEST(TotalEnergyRefinerMultiDim, negativeAMRIndicesSameChildren)
{
    constexpr std::size_t dim = TypeParam::value;
    constexpr int n           = nCoarse<dim>;
    constexpr int origin      = -7;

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

    auto atZero = fineGrid<dim>();
    auto atNeg  = fineGrid<dim>();
    s.totalEnergy(region, atZero, 0);
    s.totalEnergy(shifted, atNeg, origin);

    std::size_t nSet = 0;
    for_each_point(cube<dim>(0, 2 * n - 1), [&](auto const& f) {
        if (std::isnan(atZero(f)))
        {
            EXPECT_TRUE(std::isnan(atNeg(f)));
        }
        else
        {
            EXPECT_EQ(atNeg(f), atZero(f));
            ++nSet;
        }
    });
    EXPECT_EQ(nSet, region.size());
}



// averages of a smooth flow: the error of the children of Etot keeps the order of the limited
// refinement of the other fields, which the kinetic energy of the averages alone would lower to 3
TEST(totalEnergyRefiner, wenoAOIsFourthOrderOnASmoothFlow2D)
{
    constexpr std::size_t dim = 2;
    constexpr int n           = nCoarse<dim>;

    // average over [x, x+h] x [y, y+h], 4-point Gauss rule per direction
    auto const average = [](auto const& f, double const x, double const y, double const h) {
        constexpr std::array<double, 4> nodes{-0.8611363115940526, -0.3399810435848563,
                                              0.3399810435848563, 0.8611363115940526};
        constexpr std::array<double, 4> weights{0.3478548451374538, 0.6521451548625461,
                                                0.6521451548625461, 0.3478548451374538};
        double sum = 0.;
        for (std::size_t i = 0; i < 4; ++i)
            for (std::size_t j = 0; j < 4; ++j)
                sum += weights[i] * weights[j] / 4.
                       * f(x + (nodes[i] + 1.) / 2. * h, y + (nodes[j] + 1.) / 2. * h);
        return sum;
    };
    auto const rho  = [](double x, double y) { return 2. + 0.3 * std::sin(x + 0.5 * y); };
    auto const mx   = [&](double x, double y) { return rho(x, y) * std::sin(y + 0.3 * x); };
    auto const my   = [&](double x, double y) { return rho(x, y) * std::cos(0.8 * x + 0.2); };
    auto const mz   = [&](double x, double y) { return rho(x, y) * 0.5 * std::sin(x - y); };
    auto const Etot = [&](double x, double y) {
        return 1.5 + 0.2 * std::cos(x - 0.4 * y) + kinetic(rho(x, y), mx(x, y), my(x, y), mz(x, y));
    };

    // mean error over the unit square, tiled by the interior of the coarse grid
    auto const region      = interiorFineRegion<dim>();
    constexpr int interior = n - 4;
    auto const error       = [&](int const tiles) {
        double const dx = 1. / (tiles * interior);
        double sum      = 0.;
        for_each_point(cube<dim>(0, tiles - 1), [&](auto const& tile) {
            double const x0 = (tile[0] * interior - 2) * dx, y0 = (tile[1] * interior - 2) * dx;
            CoarseState<dim> s;
            for_each_point(cube<dim>(0, n - 1), [&](auto const& p) {
                double const x = x0 + p[0] * dx, y = y0 + p[1] * dx;
                s.rho(p) = average(rho, x, y, dx);
                s.mx(p)  = average(mx, x, y, dx);
                s.my(p)  = average(my, x, y, dx);
                s.mz(p)  = average(mz, x, y, dx);
                s.E(p)   = average(Etot, x, y, dx);
            });
            auto fine = fineGrid<dim>();
            s.totalEnergy(wenoAO, region, fine);
            for_each_point(region, [&](auto const& f) {
                double const h = dx / 2.;
                sum += std::abs(fine(f) - average(Etot, x0 + f[0] * h, y0 + f[1] * h, h));
            });
        });
        return sum / (tiles * tiles * region.size());
    };
    double const order = std::log2(error(4) / error(8));
    std::cout << "smooth flow, weno_ao, order of the Etot children: " << order << "\n";
    EXPECT_GT(order, 3.8);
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
