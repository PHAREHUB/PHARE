// The hybrid Ohm's law evaluated from a fluid (MHD) state (ohm_from_fluid.hpp), 2D, on one patch
// of an analytic state: each of its terms (ideal, Hall, electron pressure) equals the discrete
// formula written out below to round-off, and the whole converges to the continuous E at
// second order.

#include "phare_core.hpp"
#include "simulator/simulator_def.hpp"

#include "core/numerics/ohm/ohm_from_fluid.hpp"
#include "core/numerics/pressure_term/pressure_term.hpp"

#include "tests/core/data/vecfield/test_vecfield_fixtures.hpp"
#include "tests/core/data/vecfield/test_vecfield_fixtures_mhd.hpp"

#include "gtest/gtest.h"

#include <array>
#include <cmath>
#include <cstdint>
#include <vector>

using namespace PHARE::core;

namespace
{
constexpr PHARE::SimOpts opts{2,
                              1,
                              4,
                              PHARE::MHDOpts::ReconstructionType::WENOZ,
                              PHARE::MHDOpts::SlopeLimiterType::None,
                              PHARE::MHDOpts::RiemannSolverType::Rusanov,
                              true};
using HybridLayout = PHARE_Types<opts>::Hybrid::GridLayout_t;
using FluidLayout  = PHARE_Types<opts>::MHD::GridLayout_t;
using HybridGrid   = Grid<NdArrayVector<2>, HybridQuantity::Scalar>;
using FluidGrid    = Grid<NdArrayVector<2>, MHDQuantity::Scalar>;

constexpr double chargePerMass = 0.8;
constexpr double Te            = 0.15;

// the state, at (x, y)
double rho(double x, double y)
{
    return 1. + 0.3 * std::sin(x) * std::cos(0.7 * y);
}
std::array<double, 3> V(double x, double y)
{
    return {0.3 * std::cos(0.7 * y), 0.2 * std::sin(x), 0.1 * std::sin(x + 0.7 * y)};
}
std::array<double, 3> B(double x, double y)
{
    return {1. + 0.2 * std::cos(0.7 * y), 0.3 * std::sin(x),
            0.25 * std::cos(x) * std::sin(0.7 * y)};
}
// J = curl B
std::array<double, 3> J(double x, double y)
{
    return {0.25 * 0.7 * std::cos(x) * std::cos(0.7 * y), 0.25 * std::sin(x) * std::sin(0.7 * y),
            0.3 * std::cos(x) + 0.2 * 0.7 * std::sin(0.7 * y)};
}

std::array<double, 3> cross(std::array<double, 3> const& a, std::array<double, 3> const& b)
{
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

// the continuous E: -(V - J/ne) x B - Te grad(ln ne)
std::array<double, 3> exactE(double x, double y, bool hall, bool pressure)
{
    double const ne = chargePerMass * rho(x, y);
    auto v          = V(x, y);
    if (hall)
        for (int c = 0; c < 3; ++c)
            v[c] -= J(x, y)[c] / ne;
    auto E = cross(v, B(x, y));
    for (auto& e : E)
        e = -e;
    if (pressure)
    {
        double const r = rho(x, y);
        E[0] -= Te * 0.3 * std::cos(x) * std::cos(0.7 * y) / r;
        E[1] -= Te * -0.3 * 0.7 * std::sin(x) * std::sin(0.7 * y) / r;
    }
    return E;
}


struct Patch
{
    explicit Patch(double const dx)
        : nCells{static_cast<std::uint32_t>(std::lround(4. / dx)),
                 static_cast<std::uint32_t>(std::lround(3. / dx))}
        , hybrid{{dx, dx}, nCells, {0., 0.}}
        , fluid{{dx, dx}, nCells, {0., 0.}}
        , rho{"rho", MHDQuantity::Scalar::rho, fluid.allocSize(MHDQuantity::Scalar::rho)}
        , rhoV{"rhoV", fluid, MHDQuantity::Vector::rhoV}
        , Bf{"Bf", fluid, MHDQuantity::Vector::B}
        , Bh{"Bh", hybrid, HybridQuantity::Vector::B}
        , Jh{"Jh", hybrid, HybridQuantity::Vector::J}
        , ne{"ne", HybridQuantity::Scalar::rho, hybrid.allocSize(HybridQuantity::Scalar::rho)}
        , Ve{"Ve", hybrid, HybridQuantity::Vector::V}
        , pressureTerm{"pressureTerm", hybrid, HybridQuantity::Vector::E}
        , E{"E", hybrid, HybridQuantity::Vector::E}
    {
        double const h = dx;
        auto const set = [&](auto& field, auto&& fn) {
            auto const centering = fluid.centering(field.physicalQuantity());
            fluid.ghost_amr_lcl_idx(field, [&](auto const& amr, auto const& lcl) {
                double const x = (amr[0] + (centering[0] == QtyCentering::dual ? .5 : 0.)) * h;
                double const y = (amr[1] + (centering[1] == QtyCentering::dual ? .5 : 0.)) * h;
                field(lcl)     = fn(x, y);
            });
        };
        set(rho, [](double x, double y) { return ::rho(x, y); });
        for (int c = 0; c < 3; ++c)
        {
            set(rhoV[c], [c](double x, double y) { return ::rho(x, y) * V(x, y)[c]; });
            set(Bf[c], [c](double x, double y) { return ::B(x, y)[c]; });
        }
    }

    void evaluate(bool const hall, bool const pressure)
    {
        auto const pressureFn = [pressure](auto const& layout, auto const& n, auto& term) {
            if (pressure)
                IsothermalPressureTerm<HybridLayout>{Te}(layout, n, term);
            else
                for (auto& component : term)
                    std::fill(component.data(), component.data() + component.size(), 0.);
        };
        OhmFromFluid<HybridLayout, FluidLayout>{hybrid, fluid, chargePerMass, hall}(
            rho, rhoV.super(), Bf.super(), Bh.super(), Jh.super(), ne, Ve.super(),
            pressureTerm.super(), pressureFn, E.super());
    }

    // fluid values by AMR index
    double r(int i, int j) const { return rho(fluid.AMRToLocal(Point{i, j})); }
    double mom(int c, int i, int j) const { return rhoV[c](fluid.AMRToLocal(Point{i, j})); }
    double b(int c, int i, int j) const { return Bf[c](fluid.AMRToLocal(Point{i, j})); }
    double e(int c, int i, int j) const { return E[c](hybrid.AMRToLocal(Point{i, j})); }

    // the discrete formula, at node (i, j): ne, V and J
    double neAt(int i, int j) const
    {
        return chargePerMass * 0.25 * (r(i - 1, j - 1) + r(i, j - 1) + r(i - 1, j) + r(i, j));
    }
    std::array<double, 3> VAt(int i, int j) const
    {
        double const rn = r(i - 1, j - 1) + r(i, j - 1) + r(i - 1, j) + r(i, j);
        std::array<double, 3> v;
        for (int c = 0; c < 3; ++c)
            v[c] = (mom(c, i - 1, j - 1) + mom(c, i, j - 1) + mom(c, i - 1, j) + mom(c, i, j)) / rn;
        return v;
    }
    // J on its edges, from the faces: Jx(i,j) at (cell i, node j), Jy at (node i, cell j), Jz at
    // node (i, j)
    double jx(int i, int j) const { return (b(2, i, j) - b(2, i, j - 1)) / h(); }
    double jy(int i, int j) const { return -(b(2, i, j) - b(2, i - 1, j)) / h(); }
    double jz(int i, int j) const
    {
        return (b(1, i, j) - b(1, i - 1, j)) / h() - (b(0, i, j) - b(0, i, j - 1)) / h();
    }
    std::array<double, 3> JAt(int i, int j) const
    {
        return {0.5 * (jx(i - 1, j) + jx(i, j)), 0.5 * (jy(i, j - 1) + jy(i, j)), jz(i, j)};
    }
    std::array<double, 3> velocityAt(int i, int j, bool hall) const
    {
        auto v = VAt(i, j);
        if (hall)
            for (int c = 0; c < 3; ++c)
                v[c] -= JAt(i, j)[c] / neAt(i, j);
        return v;
    }
    double h() const { return hybrid.meshSize()[0]; }

    // E at the edge of component c with AMR index (i, j)
    double formula(int c, int i, int j, bool hall, bool pressure) const
    {
        auto const mean = [](auto const& a, auto const& b) {
            return std::array{0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2])};
        };
        double ideal = 0, pe = 0;
        if (c == 0) // (cell i, node j)
        {
            auto const v    = mean(velocityAt(i, j, hall), velocityAt(i + 1, j, hall));
            double const by = b(1, i, j), bz = 0.5 * (b(2, i, j - 1) + b(2, i, j));
            ideal = -v[1] * bz + v[2] * by;
            pe    = -Te * (std::log(neAt(i + 1, j)) - std::log(neAt(i, j))) / h();
        }
        else if (c == 1) // (node i, cell j)
        {
            auto const v    = mean(velocityAt(i, j, hall), velocityAt(i, j + 1, hall));
            double const bx = b(0, i, j), bz = 0.5 * (b(2, i - 1, j) + b(2, i, j));
            ideal = -v[2] * bx + v[0] * bz;
            pe    = -Te * (std::log(neAt(i, j + 1)) - std::log(neAt(i, j))) / h();
        }
        else // node (i, j)
        {
            auto const v    = velocityAt(i, j, hall);
            double const bx = 0.5 * (b(0, i, j - 1) + b(0, i, j));
            double const by = 0.5 * (b(1, i - 1, j) + b(1, i, j));
            ideal           = -v[0] * by + v[1] * bx;
        }
        return ideal + (pressure ? pe : 0.);
    }

    // max over the domain edges of |E - expected(c, i, j, x, y)|, and of |E|
    template<typename Expected>
    std::array<double, 2> maxDiff(Expected&& expected) const
    {
        double diff = 0, norm = 0;
        for (int c = 0; c < 3; ++c)
        {
            auto const centering = hybrid.centering(E[c].physicalQuantity());
            hybrid.domain_amr_lcl_idx(E[c], [&](auto const& amr, auto const& lcl) {
                double const x = (amr[0] + (centering[0] == QtyCentering::dual ? .5 : 0.)) * h();
                double const y = (amr[1] + (centering[1] == QtyCentering::dual ? .5 : 0.)) * h();
                double const value = E[c](lcl);
                diff = std::max(diff, std::abs(value - expected(c, amr[0], amr[1], x, y)));
                norm = std::max(norm, std::abs(value));
            });
        }
        return {diff, norm};
    }

    std::array<std::uint32_t, 2> nCells;
    HybridLayout hybrid;
    FluidLayout fluid;
    FluidGrid rho;
    UsableVecFieldMHD<2> rhoV, Bf;
    UsableVecField<2> Bh, Jh;
    HybridGrid ne;
    UsableVecField<2> Ve, pressureTerm, E;
};

} // namespace


// each term against the discrete formula: ideal, ideal + Hall, ideal + electron pressure
TEST(OhmFromFluid, EachTermIsTheDiscreteFormula)
{
    Patch patch{0.1};
    for (auto const [hall, pressure] : {std::array{false, false}, std::array{true, false},
                                        std::array{false, true}, std::array{true, true}})
    {
        patch.evaluate(hall, pressure);
        auto const [diff, norm] = patch.maxDiff([&](int c, int i, int j, double, double) {
            return patch.formula(c, i, j, hall, pressure);
        });
        EXPECT_GT(norm, 0.1);
        EXPECT_LT(diff, 1e-13) << "hall " << hall << " pressure " << pressure;
    }

    // the Hall and pressure terms are not small next to the ideal one
    patch.evaluate(false, false);
    std::array<std::vector<double>, 3> ideal;
    for (int c = 0; c < 3; ++c)
        ideal[c].assign(patch.E[c].data(), patch.E[c].data() + patch.E[c].size());
    for (auto const [hall, pressure] : {std::array{true, false}, std::array{false, true}})
    {
        patch.evaluate(hall, pressure);
        double change = 0;
        for (int c = 0; c < 3; ++c)
            patch.hybrid.domain_amr_lcl_idx(patch.E[c], [&](auto const&, auto const& lcl) {
                auto const flat = &patch.E[c](lcl) - patch.E[c].data();
                change          = std::max(change, std::abs(patch.E[c](lcl) - ideal[c][flat]));
            });
        EXPECT_GT(change, 0.01) << "hall " << hall << " pressure " << pressure;
    }
}


// all terms against the continuous E, at dx and dx / 2
TEST(OhmFromFluid, ConvergesToTheContinuousFieldAtSecondOrder)
{
    std::array<double, 2> errors;
    std::size_t k = 0;
    for (double const dx : {0.1, 0.05})
    {
        Patch patch{dx};
        patch.evaluate(true, true);
        errors[k++] = patch.maxDiff(
            [](int c, int, int, double x, double y) { return exactE(x, y, true, true)[c]; })[0];
    }
    double const order = std::log2(errors[0] / errors[1]);
    EXPECT_GT(order, 1.8) << errors[0] << " " << errors[1];
    EXPECT_LT(order, 2.2) << errors[0] << " " << errors[1];
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
