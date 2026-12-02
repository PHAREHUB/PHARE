#include "phare_mpi.hpp"

#include "tests/simulator/per_test.hpp"

#include "amr/messengers/hybrid_messenger.hpp"
#include "amr/messengers/mhd_hybrid_messenger_strategy.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <vector>

/*
 * One coarse step of MHD level 0 and hybrid level 1 (job_return_steps.py), level 1 made of two
 * patches:
 * - the fluxes the hybrid level hands back are the trapezoid rule over its substeps: with
 *   injected fluxes linear in time, the exact mean over the MHD step; quadratic, the mean with
 *   the error of the trapezoid rule;
 * - with injected fluxes, the mass, momentum and energy of the cells of level 0 not under
 *   level 1 change by the injected fluxes through the border of level 1, to round-off;
 * - after the step, the B of level 0 on and under the border of level 1 is the coarsened B of
 *   level 1, and B of level 0 is divergence free to round-off.
 */

using CoupledSimulator = SimulatorTestParam<SimOpts{2, 1, 4, MHDOpts::ReconstructionType::WENOZ,
                                                    MHDOpts::SlopeLimiterType::None,
                                                    MHDOpts::RiemannSolverType::Rusanov, true}>;

using HybridModel  = CoupledSimulator::HybridModel;
using MHDModel     = CoupledSimulator::MHDModel;
using MHDLayout    = MHDModel::gridlayout_type;
using MHDField     = MHDModel::field_type;
using MHDVecField  = MHDModel::vecfield_type;
using HybridLayout = HybridModel::gridlayout_type;
using HybMessenger = PHARE::amr::HybridMessenger<HybridModel>;
using Strategy     = PHARE::amr::MHDHybridMessengerStrategy<MHDModel, HybridModel>;
using PHARE::core::Component;
using MQ = PHARE::core::MHDQuantity;

constexpr std::array components{Component::X, Component::Y, Component::Z};

// level 1, in its AMR cells: the refinement of the level 0 boxes (8, 8) - (23, 23)
int const lo = 16, hi = 47;
double const dx = 0.5, dy = 0.5;

using Index = std::array<int, 2>;

auto& coupledStrategy(CoupledSimulator& sim)
{
    return dynamic_cast<Strategy&>(
        dynamic_cast<HybMessenger&>(sim.getMultiPhysicsIntegrator()->messengerWithCoarser(1))
            .strategy());
}

// the injected fluxes of a face before their time factor: smooth along the faces, different
// for each quantity
std::array<double, 5> baseFlux(std::size_t const d, auto const& face)
{
    std::array<double, 5> v;
    for (std::size_t k = 0; k < 5; ++k)
        v[k] = 0.01 * (1. + 0.2 * k) * (1. + 0.3 * std::sin(0.7 * face[0] + 1.3 * face[1] + d));
    return v;
}


// the flux sums of level 1, (direction, face, quantity) -> value
std::map<std::array<int, 4>, double> fluxSums(CoupledSimulator& sim)
{
    auto& mhd = *sim.getMHDModel();
    auto& rm  = *mhd.resourcesManager;
    MHDField rx{"sumRho_fx", MQ::Scalar::ScalarFlux_x}, ry{"sumRho_fy", MQ::Scalar::ScalarFlux_y};
    MHDVecField vx{"sumRhoV_fx", MQ::Vector::VecFlux_x}, vy{"sumRhoV_fy", MQ::Vector::VecFlux_y};
    MHDField ex{"sumEtot_fx", MQ::Scalar::ScalarFlux_x}, ey{"sumEtot_fy", MQ::Scalar::ScalarFlux_y};

    std::map<std::array<int, 4>, double> sums;
    for (auto& patch : rm.enumerate(*sim.hierarchy->getPatchLevel(1), rx, ry, vx, vy, ex, ey))
    {
        auto const layout = PHARE::amr::layoutFromPatch<MHDLayout>(*patch);
        for (int d = 0; d < 2; ++d)
        {
            auto& r = d == 0 ? rx : ry;
            auto& v = d == 0 ? vx : vy;
            auto& e = d == 0 ? ex : ey;
            layout.domain_amr_lcl_idx(r, [&](auto const& amr, auto const& l) {
                sums[{d, amr[0], amr[1], 0}] = r(l);
                for (int c = 0; c < 3; ++c)
                    sums[{d, amr[0], amr[1], 1 + c}] = v(components[c])(l);
                sums[{d, amr[0], amr[1], 4}] = e(l);
            });
        }
    }
    return sums;
}


// the fluxes of level 1 at time t are baseFlux * timeFactor((t - t0) / dt) over one MHD step;
// the flux sums are then baseFlux times the composite trapezoid mean of timeFactor over the
// times the fluxes were evaluated at, the substep ends. Returns those times, in units of dt.
std::vector<double> checkTimeWeights(std::function<double(double)> timeFactor)
{
    CoupledSimulator sim{PHARE_TEST_JOB};
    double const t0 = sim.currentTime();
    double const dt = sim.timeStep();
    std::set<double> times;
    coupledStrategy(sim).setFluxInjection(
        [&](std::size_t const d, auto const& face, double const t) {
            times.insert((t - t0) / dt);
            auto v           = baseFlux(d, face);
            auto const scale = timeFactor((t - t0) / dt);
            for (auto& x : v)
                x *= scale;
            return v;
        });
    sim.advance();

    std::vector<double> const tau(times.begin(), times.end());
    double trapezoid = 0;
    for (std::size_t k = 0; k + 1 < tau.size(); ++k)
        trapezoid += 0.5 * (tau[k + 1] - tau[k]) * (timeFactor(tau[k]) + timeFactor(tau[k + 1]));

    auto const sums = fluxSums(sim);
    EXPECT_GT(sums.size(), 0u);
    double maxRelative = 0;
    for (auto const& [key, value] : sums)
    {
        auto const base = baseFlux(key[0], std::array{key[1], key[2]})[key[3]];
        maxRelative     = std::max(maxRelative, std::abs(value - base * trapezoid) / base);
    }
    EXPECT_LT(maxRelative, 1e-13);
    return tau;
}


TEST(MHDHybridReflux, FluxesLinearInTimeSumToTheirExactMean)
{
    auto const linear = [](double const tau) { return 1. + 0.6 * tau; };
    auto const tau    = checkTimeWeights(linear);
    // from the start to the end of the MHD step, at each substep end
    ASSERT_GE(tau.size(), 3u);
    EXPECT_NEAR(tau.front(), 0., 1e-12);
    EXPECT_NEAR(tau.back(), 1., 1e-12);
    // the trapezoid rule is exact: the sums are the mean 1.3
    double trapezoid = 0;
    for (std::size_t k = 0; k + 1 < tau.size(); ++k)
        trapezoid += 0.5 * (tau[k + 1] - tau[k]) * (linear(tau[k]) + linear(tau[k + 1]));
    EXPECT_NEAR(trapezoid, 1.3, 1e-14);
}

TEST(MHDHybridReflux, FluxesQuadraticInTimeSumToTheTrapezoidRule)
{
    auto const quadratic = [](double const tau) { return 1. + tau * tau; };
    auto const tau       = checkTimeWeights(quadratic);
    // equal substeps h: the trapezoid mean exceeds the exact one, 1 + 1/3, by h^2 / 6
    double const h   = 1. / static_cast<double>(tau.size() - 1);
    double trapezoid = 0;
    for (std::size_t k = 0; k + 1 < tau.size(); ++k)
    {
        EXPECT_NEAR(tau[k + 1] - tau[k], h, 1e-12);
        trapezoid += 0.5 * (tau[k + 1] - tau[k]) * (quadratic(tau[k]) + quadratic(tau[k + 1]));
    }
    EXPECT_NEAR(trapezoid - (1. + 1. / 3.), h * h / 6., 1e-12);
}


// per cell of level 0, rho, rhoV and Etot
std::map<Index, std::array<double, 5>> level0State(CoupledSimulator& sim)
{
    auto& mhd = *sim.getMHDModel();
    auto& s   = mhd.state;
    std::map<Index, std::array<double, 5>> cells;
    for (auto& patch :
         mhd.resourcesManager->enumerate(*sim.hierarchy->getPatchLevel(0), s.rho, s.rhoV, s.Etot))
    {
        auto const layout = PHARE::amr::layoutFromPatch<MHDLayout>(*patch);
        layout.domain_amr_lcl_idx(s.rho, [&](auto const& amr, auto const& l) {
            cells[{amr[0], amr[1]}] = {s.rho(l), s.rhoV(components[0])(l), s.rhoV(components[1])(l),
                                       s.rhoV(components[2])(l), s.Etot(l)};
        });
    }
    return cells;
}

bool underLevel1(Index const& cell)
{
    return cell[0] >= lo / 2 and cell[0] <= hi / 2 and cell[1] >= lo / 2 and cell[1] <= hi / 2;
}


TEST(MHDHybridReflux, UncoveredCellsChangeByTheInjectedBorderFluxes)
{
    CoupledSimulator sim{PHARE_TEST_JOB};
    double const dt = sim.timeStep();
    coupledStrategy(sim).setFluxInjection(
        [](std::size_t const d, auto const& face, double) { return baseFlux(d, face); });

    auto const before = level0State(sim);
    sim.advance();
    auto const after = level0State(sim);

    std::array<double, 5> change{}, scale{};
    for (auto const& [cell, u] : after)
        if (!underLevel1(cell))
            for (std::size_t k = 0; k < 5; ++k)
            {
                change[k] += (u[k] - before.at(cell)[k]) * dx * dy;
                scale[k] += std::abs(u[k]) * dx * dy;
            }

    // through each coarse face of the border, the mean of its two fine faces, leaving the
    // uncovered cells at the lower border of level 1, entering them at the upper one
    std::array<double, 5> expected{};
    for (int J = lo / 2; J <= hi / 2; ++J)
        for (auto const& border : {std::pair{lo, -1.}, std::pair{hi + 1, 1.}})
            for (std::size_t d = 0; d < 2; ++d)
            {
                int const fine    = border.first;
                double const sign = border.second;
                auto const face   = [&](int along) {
                    return d == 0 ? std::array{fine, along} : std::array{along, fine};
                };
                auto const a = baseFlux(d, face(2 * J)), b = baseFlux(d, face(2 * J + 1));
                double const area = d == 0 ? dy : dx;
                for (std::size_t k = 0; k < 5; ++k)
                    expected[k] += sign * dt * 0.5 * (a[k] + b[k]) * area;
            }

    for (std::size_t k = 0; k < 5; ++k)
    {
        EXPECT_GT(std::abs(expected[k]), 1e-8);
        EXPECT_NEAR(change[k], expected[k], 1e-15 * scale[k])
            << "quantity " << k << ": change " << change[k] << " expected " << expected[k];
    }
}


// the B faces of a level, (component, AMR index) -> value
std::map<std::array<int, 3>, double> faces(CoupledSimulator& sim, int const ln)
{
    std::map<std::array<int, 3>, double> values;
    auto const collect = [&](auto& rm, auto& B, auto layoutOf) {
        for (auto& patch : rm.enumerate(*sim.hierarchy->getPatchLevel(ln), B))
        {
            auto const layout = layoutOf(*patch);
            for (int c = 0; c < 2; ++c)
                layout.domain_amr_lcl_idx(B(components[c]), [&](auto const& amr, auto const& l) {
                    values[{c, amr[0], amr[1]}] = B(components[c])(l);
                });
        }
    };
    if (ln == 0)
        collect(*sim.getMHDModel()->resourcesManager, sim.getMHDModel()->state.B,
                [](auto& p) { return PHARE::amr::layoutFromPatch<MHDLayout>(p); });
    else
        collect(*sim.getHybridModel()->resourcesManager, sim.getHybridModel()->state.electromag.B,
                [](auto& p) { return PHARE::amr::layoutFromPatch<HybridLayout>(p); });
    return values;
}

/*
 * The round-off bound of the div B of a face B whose divergence is zero in exact arithmetic
 * (constrained transport on level 0, the coarsened Faraday law of level 1 under it): each face
 * value carries a relative error of at most c eps, and the divergence of a cell takes the
 * differences of two pairs of faces, so |div B| <= (2 / dx + 2 / dy) c eps max|B|. c = 8: the
 * three stages of TVDRK3, the redone step of the reflux and the coarsening each round once or
 * twice per face.
 */
double divBRoundOff(std::map<std::array<int, 3>, double> const& B)
{
    double maxB = 0;
    for (auto const& [_, value] : B)
        maxB = std::max(maxB, std::abs(value));
    double constexpr c = 8;
    return (2. / dx + 2. / dy) * c * std::numeric_limits<double>::epsilon() * maxB;
}

double maxDivB(std::map<std::array<int, 3>, double> const& B)
{
    double maxDiv = 0;
    for (auto const& [key, bx] : B)
    {
        if (key[0] != 0)
            continue;
        int const i = key[1], j = key[2];
        auto const bx1 = B.find({0, i + 1, j}), by0 = B.find({1, i, j}),
                   by1 = B.find({1, i, j + 1});
        if (bx1 == B.end() or by0 == B.end() or by1 == B.end())
            continue;
        maxDiv = std::max(maxDiv,
                          std::abs((bx1->second - bx) / dx + (by1->second - by0->second) / dy));
    }
    return maxDiv;
}


TEST(MHDHybridReflux, Level0BUnderLevel1IsTheCoarsenedHybridBAndDivergenceFree)
{
    CoupledSimulator sim{PHARE_TEST_JOB};
    auto const initial = faces(sim, 0);
    std::cout << "level 0 max |div B| at the start " << maxDivB(initial) << ", round-off bound "
              << divBRoundOff(initial) << "\n";
    EXPECT_LE(maxDivB(initial), divBRoundOff(initial));

    sim.advance();
    auto const coarse = faces(sim, 0);
    auto const fine   = faces(sim, 1);

    // the faces on and under the border of level 1
    std::size_t checked = 0;
    double maxDiff      = 0;
    for (auto const& [key, value] : coarse)
    {
        int const c = key[0], I = key[1], J = key[2];
        int const normal = c == 0 ? I : J, along = c == 0 ? J : I;
        if (normal < lo / 2 or normal > (hi + 1) / 2 or along < lo / 2 or along > hi / 2)
            continue;
        auto const fineFace = [&](int k) {
            return c == 0 ? std::array{0, 2 * I, 2 * J + k} : std::array{1, 2 * I + k, 2 * J};
        };
        double const coarsened = 0.5 * (fine.at(fineFace(0)) + fine.at(fineFace(1)));
        maxDiff                = std::max(maxDiff, std::abs(value - coarsened));
        ++checked;
    }
    EXPECT_EQ(checked, 2u * 17 * 16);
    EXPECT_LT(maxDiff, 1e-13);
    std::cout << "level 0 max |div B| after the step " << maxDivB(coarse) << ", round-off bound "
              << divBRoundOff(coarse) << "\n";
    EXPECT_LE(maxDivB(coarse), divBRoundOff(coarse));
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    PHARE::SamraiLifeCycle samsam(argc, argv);
    return RUN_ALL_TESTS();
}
