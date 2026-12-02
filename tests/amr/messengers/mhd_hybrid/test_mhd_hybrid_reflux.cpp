#include "phare_mpi.hpp"

#include "tests/simulator/per_test.hpp"

#include "amr/messengers/hybrid_messenger.hpp"
#include "amr/messengers/mhd_hybrid_messenger_strategy.hpp"
#include "amr/messengers/mhd_messenger.hpp"
#include "core/numerics/MHD_equations/MHD_equations.hpp"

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
 *   level 1, and B of level 0 is divergence free to round-off;
 * - the Poynting flux added to the energy flux sums, with the B of level 1 and the E of its
 *   Faraday law set over the substeps: (E x B)_d for uniform fields, the midpoint rule in time,
 *   exact at the face centres for fields linear in space, and the Poynting part of the MHD
 *   energy flux for the ideal E of a uniform state.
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


// ---------------------------------------------------------------------------------------------
// the Poynting flux of the energy flux sums (MHDHybridMessengerStrategy::addPoyntingFlux_),
// driven through the messenger of level 1 as the integrator drives it over one MHD step, with
// the B of level 1 and the E its Faraday law applies set by the test
// ---------------------------------------------------------------------------------------------

using HybVecField   = HybridModel::vecfield_type;
using MHDMessengerT = PHARE::amr::MHDMessenger<MHDModel>;
using Vec3          = std::array<double, 3>;
using Position      = std::array<double, 2>;
// B at the end of substep k (k = 0: the start of the MHD step), or the E substep k applied
// (k = 1..n), at a position
using History = std::function<Vec3(int, Position const&)>;

Vec3 cross(Vec3 const& a, Vec3 const& b)
{
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

History uniform(Vec3 const& v)
{
    return [v](int, Position const&) { return v; };
}

// the position of the AMR index `amr` of a field of the layout
Position positionOf(auto const& layout, auto const& field, auto const& amr)
{
    auto const centering = layout.centering(field);
    auto const h         = layout.meshSize();
    Position x;
    for (std::size_t d = 0; d < 2; ++d)
        x[d] = (amr[d] + (centering[d] == PHARE::core::QtyCentering::dual ? 0.5 : 0.)) * h[d];
    return x;
}

// the number of substeps of level 1 per MHD step, those of a run
int substepsPerMHDStep()
{
    static int const n = [] {
        CoupledSimulator sim{PHARE_TEST_JOB};
        std::set<double> times;
        coupledStrategy(sim).setFluxInjection([&](std::size_t, auto const&, double const t) {
            times.insert(t);
            return std::array<double, 5>{};
        });
        sim.advance();
        return static_cast<int>(times.size()) - 1;
    }();
    return n;
}

// the MHD old state := the state, stamped at t0, and the state stamped at t1: level 0 made its
// step (as the MHD messenger keeps it)
void stampMHDStep(CoupledSimulator& sim, double const t0, double const t1)
{
    auto& mhd = *sim.getMHDModel();
    auto& rm  = *mhd.resourcesManager;
    auto& s   = mhd.state;
    MHDField rhoOld{MHDMessengerT::rhoOldName, MQ::Scalar::rho};
    MHDField EtotOld{MHDMessengerT::EtotOldName, MQ::Scalar::Etot};
    MHDVecField rhoVOld{MHDMessengerT::rhoVOldName, MQ::Vector::rhoV};
    MHDVecField BOld{MHDMessengerT::BOldName, MQ::Vector::B};
    for (auto& patch : rm.enumerate(*sim.hierarchy->getPatchLevel(0), s.rho, s.rhoV, s.Etot, s.B,
                                    rhoOld, rhoVOld, EtotOld, BOld))
    {
        auto const copy = [](auto const& src, auto& dst) {
            std::copy(src.data(), src.data() + src.size(), dst.data());
        };
        copy(s.rho, rhoOld);
        copy(s.Etot, EtotOld);
        for (auto const c : components)
        {
            copy(s.rhoV(c), rhoVOld(c));
            copy(s.B(c), BOld(c));
        }
        rm.setTime(rhoOld, *patch, t0);
        rm.setTime(EtotOld, *patch, t0);
        rm.setTime(rhoVOld, *patch, t0);
        rm.setTime(BOld, *patch, t0);
        rm.setTime(s.rho, *patch, t1);
        rm.setTime(s.Etot, *patch, t1);
        rm.setTime(s.rhoV, *patch, t1);
        rm.setTime(s.B, *patch, t1);
    }
}

struct Face
{
    std::size_t d;
    std::array<int, 2> amr;
    Position x;
    double value; // the energy flux sum: the time average of the flux over the MHD step
};

/*
 * The energy flux sums of the faces of level 1 after one MHD step of n substeps driven as the
 * integrator does: firstStep, prepareStep at the start of the step and at the end of each
 * substep but the last, reflux at the end of the step, with B of level 1 := B(k) at the end of
 * substep k and the E of the Faraday law of level 1 := E(k) during substep k.
 */
std::vector<Face> energyFluxSums(int const n, History const& E, History const& B)
{
    CoupledSimulator sim{PHARE_TEST_JOB};
    auto& hyb = *sim.getHybridModel();
    auto& rm  = *hyb.resourcesManager;
    auto& l1  = *sim.hierarchy->getPatchLevel(1);
    auto& messenger
        = dynamic_cast<HybMessenger&>(sim.getMultiPhysicsIntegrator()->messengerWithCoarser(1));
    // the E the Faraday law of SolverPPC applies (its hybridInfo.refluxElectric)
    HybVecField Eavg{"EMAvg_E", PHARE::core::HybridQuantity::Vector::E};
    auto& Bh        = hyb.state.electromag.B;
    double const t0 = sim.currentTime();
    double const t1 = t0 + sim.timeStep();

    auto const set = [&](HybVecField& vf, History const& f, int const k) {
        for (auto& patch : rm.enumerate(l1, vf))
        {
            auto const layout = PHARE::amr::layoutFromPatch<HybridLayout>(*patch);
            for (std::size_t c = 0; c < 3; ++c)
            {
                auto& field = vf(components[c]);
                layout.ghost_amr_lcl_idx(field, [&](auto const& amr, auto const& lcl) {
                    field(lcl) = f(k, positionOf(layout, field, amr))[c];
                });
            }
        }
    };

    stampMHDStep(sim, t0, t1);
    messenger.firstStep(hyb, l1, t0, t0, t1);
    set(Bh, B, 0);
    messenger.prepareStep(hyb, l1, t0);
    for (int k = 1; k <= n; ++k)
    {
        set(Bh, B, k);
        set(Eavg, E, k);
        if (k < n)
            messenger.prepareStep(hyb, l1, t0 + k * (t1 - t0) / n);
        else
            messenger.reflux(0, 1, t1);
    }

    std::vector<Face> faces;
    MHDField ex{"sumEtot_fx", MQ::Scalar::ScalarFlux_x}, ey{"sumEtot_fy", MQ::Scalar::ScalarFlux_y};
    for (auto& patch : sim.getMHDModel()->resourcesManager->enumerate(l1, ex, ey))
    {
        auto const layout = PHARE::amr::layoutFromPatch<MHDLayout>(*patch);
        for (std::size_t d = 0; d < 2; ++d)
        {
            auto& e = d == 0 ? ex : ey;
            layout.domain_amr_lcl_idx(e, [&](auto const& amr, auto const& l) {
                faces.push_back({d, {amr[0], amr[1]}, positionOf(layout, e, amr), e(l)});
            });
        }
    }
    return faces;
}

// the Poynting part of the energy flux sums: those with E less those with E = 0, the other
// terms not depending on E
std::vector<Face> poyntingSums(int const n, History const& E, History const& B)
{
    auto faces         = energyFluxSums(n, E, B);
    auto const without = energyFluxSums(n, uniform({0., 0., 0.}), B);
    EXPECT_EQ(faces.size(), without.size());
    for (std::size_t i = 0; i < faces.size(); ++i)
    {
        EXPECT_TRUE(faces[i].d == without[i].d and faces[i].amr == without[i].amr);
        faces[i].value -= without[i].value;
    }
    // faces of both orientations, those of the border of level 1 among them
    std::array<std::size_t, 2> count{}, border{};
    for (auto const& f : faces)
    {
        ++count[f.d];
        if (f.amr[f.d] == lo or f.amr[f.d] == hi + 1)
            ++border[f.d];
    }
    for (std::size_t d = 0; d < 2; ++d)
    {
        EXPECT_GT(count[d], 0u);
        EXPECT_GE(border[d], 2u * (hi - lo + 1));
    }
    return faces;
}


TEST(MHDHybridReflux, PoyntingFluxOfUniformFieldsIsExBThroughEveryFace)
{
    int const n = substepsPerMHDStep();
    std::cout << "substeps of level 1 per MHD step: " << n << "\n";
    EXPECT_GE(n, 2);

    Vec3 const E{0.3, -0.7, 0.45}, B{1.1, 0.35, -0.6};
    auto const S = cross(E, B);

    // the convention of the MHD energy flux for a given E (MHD_equations.hpp:88-108): the flux
    // along d gains (E x B)_d
    PHARE::core::MHDEquations<false> const equations{5. / 3.};
    PHARE::core::PerIndexVector<double> const Et{E[0], E[1], E[2]}, Bt{B[0], B[1], B[2]};
    std::array<double, 2> mhd{};
    {
        PHARE::core::PerIndexVector<double> FB{0., 0., 0.};
        equations.dissipative_contributions<PHARE::core::Direction::X>(Et, Bt, FB, mhd[0]);
        equations.dissipative_contributions<PHARE::core::Direction::Y>(Et, Bt, FB, mhd[1]);
    }

    // the time integral over the MHD step of the flux through a face of area A is the sum
    // times dt A: the sum is (E x B)_d, the integral (E x B)_d dt A
    double maxError = 0;
    for (auto const& f : poyntingSums(n, uniform(E), uniform(B)))
    {
        maxError = std::max(maxError, std::abs(f.value - S[f.d]));
        EXPECT_NEAR(f.value, mhd[f.d], 1e-14) << "direction " << f.d;
    }
    std::cout << "uniform E, B: max |Poynting sum - (E x B)_d| " << maxError << "\n";
    EXPECT_LT(maxError, 1e-14);
}


/*
 * E and B linear in time, E(tau) = E0 + tau E1, B(tau) = B0 + tau B1 over the MHD step, tau in
 * [0, 1]: substep k of n applies the E of its middle and B is known at the substep ends, so
 * that (B(k - 1) + B(k)) / 2 = B at the middle too. The rule is the midpoint rule on the
 * quadratic (E x B)(tau), second order: it falls short of the exact mean
 * E0 x B0 + (E0 x B1 + E1 x B0) / 2 + E1 x B1 / 3 by (E1 x B1) h^2 / 12, h = 1 / n.
 */
TEST(MHDHybridReflux, PoyntingFluxIsTheMidpointRuleInTime)
{
    int const n    = substepsPerMHDStep();
    double const h = 1. / n;
    Vec3 const E0{0.3, -0.7, 0.45}, E1{0.5, 0.2, -0.4};
    Vec3 const B0{1.1, 0.35, -0.6}, B1{-0.3, 0.6, 0.25};
    auto const at = [](Vec3 const& v0, Vec3 const& v1, double const tau) {
        return Vec3{v0[0] + tau * v1[0], v0[1] + tau * v1[1], v0[2] + tau * v1[2]};
    };
    History const E = [&](int const k, Position const&) { return at(E0, E1, (k - 0.5) * h); };
    History const B = [&](int const k, Position const&) { return at(B0, B1, k * h); };

    // the rule, from the values the substeps see
    Vec3 rule{};
    for (int k = 1; k <= n; ++k)
    {
        auto const b0 = B(k - 1, {}), b1 = B(k, {});
        auto const s = cross(E(k, {}),
                             {0.5 * (b0[0] + b1[0]), 0.5 * (b0[1] + b1[1]), 0.5 * (b0[2] + b1[2])});
        for (std::size_t c = 0; c < 3; ++c)
            rule[c] += h * s[c];
    }
    auto const s00 = cross(E0, B0), s01 = cross(E0, B1), s10 = cross(E1, B0), s11 = cross(E1, B1);
    Vec3 exact, remainder;
    for (std::size_t c = 0; c < 3; ++c)
    {
        exact[c]     = s00[c] + 0.5 * (s01[c] + s10[c]) + s11[c] / 3.;
        remainder[c] = -s11[c] * h * h / 12.;
        EXPECT_NEAR(rule[c] - exact[c], remainder[c], 1e-15);
    }

    double maxError = 0, maxRemainderError = 0;
    for (auto const& f : poyntingSums(n, E, B))
    {
        maxError = std::max(maxError, std::abs(f.value - rule[f.d]));
        maxRemainderError
            = std::max(maxRemainderError, std::abs((f.value - exact[f.d]) - remainder[f.d]));
    }
    std::cout << "linear in time: max |sum - rule| " << maxError
              << ", remainder (E1 x B1) h^2 / 12 " << -remainder[0] << " " << -remainder[1]
              << ", max |sum - exact - remainder| " << maxRemainderError << "\n";
    EXPECT_LT(maxError, 1e-14);
    EXPECT_LT(maxRemainderError, 1e-14);
    EXPECT_GT(std::abs(remainder[0]), 1e-4); // the remainder is seen
}


// E and B linear in space: the face values are the linear interpolations of the Yee values
// (toFace_), exact, so that the sum on a face is E x B at its centre
TEST(MHDHybridReflux, PoyntingFluxOfFieldsLinearInSpaceIsExBAtTheFaceCentres)
{
    int const n       = substepsPerMHDStep();
    auto const linear = [](Vec3 const& v0, Vec3 const& gx, Vec3 const& gy) -> History {
        return [=](int, Position const& x) {
            return Vec3{v0[0] + gx[0] * x[0] + gy[0] * x[1], v0[1] + gx[1] * x[0] + gy[1] * x[1],
                        v0[2] + gx[2] * x[0] + gy[2] * x[1]};
        };
    };
    auto const E = linear({0.3, -0.7, 0.45}, {0.05, -0.02, 0.03}, {-0.04, 0.06, 0.01});
    auto const B = linear({1.1, 0.35, -0.6}, {-0.03, 0.04, 0.02}, {0.05, -0.01, -0.03});

    double maxError = 0, spread = 0;
    std::array<double, 2> lowest{1e300, 1e300}, highest{-1e300, -1e300};
    for (auto const& f : poyntingSums(n, E, B))
    {
        auto const s = cross(E(0, f.x), B(0, f.x))[f.d];
        maxError     = std::max(maxError, std::abs(f.value - s));
        lowest[f.d]  = std::min(lowest[f.d], s);
        highest[f.d] = std::max(highest[f.d], s);
    }
    for (std::size_t d = 0; d < 2; ++d)
        spread = std::max(spread, highest[d] - lowest[d]);
    std::cout << "linear in space: max |sum - (E x B)_d at the face centre| " << maxError
              << ", spread of (E x B)_d over the faces " << spread << "\n";
    EXPECT_LT(maxError, 1e-13);
    EXPECT_GT(spread, 0.1); // the fields do vary over the faces
}


/*
 * Sign and centring: for a uniform state and its ideal E = -V x B, the Poynting flux the hybrid
 * level hands back through a face of normal d is the Poynting part of the MHD energy flux along
 * d (MHD_equations.hpp:41-42, 55-56: (Etot + P + B^2 / 2) V_d - B_d V.B, less the fluid part
 * (rho V^2 / 2 + gamma P / (gamma - 1)) V_d), the flux of level 0 on the other side of the
 * border.
 */
TEST(MHDHybridReflux, PoyntingFluxIsThePoyntingPartOfTheMHDEnergyFlux)
{
    int const n      = substepsPerMHDStep();
    double const rho = 1.2, P = 0.8, gamma = 5. / 3.;
    Vec3 const V{0.3, -0.2, 0.25}, B{0.6, 0.4, -0.5};
    auto const VxB = cross(V, B);
    Vec3 const E{-VxB[0], -VxB[1], -VxB[2]};

    PHARE::core::MHDEquations<false> const equations{gamma};
    PHARE::core::PerIndex<double> const u{rho, {V[0], V[1], V[2]}, {B[0], B[1], B[2]}, P};
    double const fluid
        = 0.5 * rho * (V[0] * V[0] + V[1] * V[1] + V[2] * V[2]) + gamma / (gamma - 1.) * P;
    std::array<double, 2> const mhd{
        equations.compute<PHARE::core::Direction::X>(u).P - fluid * V[0],
        equations.compute<PHARE::core::Direction::Y>(u).P - fluid * V[1]};

    double maxError = 0;
    for (auto const& f : poyntingSums(n, uniform(E), uniform(B)))
        maxError = std::max(maxError, std::abs(f.value - mhd[f.d]));
    std::cout << "ideal E: MHD Poynting flux x " << mhd[0] << " y " << mhd[1]
              << ", max |hybrid - MHD| " << maxError << "\n";
    EXPECT_GT(std::abs(mhd[0]), 1e-2);
    EXPECT_GT(std::abs(mhd[1]), 1e-2);
    EXPECT_LT(maxError, 1e-14);
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    PHARE::SamraiLifeCycle samsam(argc, argv);
    return RUN_ALL_TESTS();
}
