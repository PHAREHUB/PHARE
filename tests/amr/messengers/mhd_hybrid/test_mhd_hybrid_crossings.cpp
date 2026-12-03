#include "phare_mpi.hpp"

#include "tests/simulator/per_test.hpp"

#include "amr/messengers/hybrid_messenger.hpp"
#include "amr/messengers/mhd_hybrid_messenger_strategy.hpp"
#include "core/numerics/MHD_equations/MHD_equations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>

/*
 * The fluxes the first hybrid level hands back to the MHD level from the particles crossing its
 * border (simulation/algo/coupling/boundary_flux "crossings_mass" or "crossings"):
 *
 * PHARE_TEST_FLUXES not defined (job_crossings.py.in, the case of PHARE_TEST_CASE): the
 * composite mass, that of the cells of level 0 level 1 does not cover plus that of the particles
 * of level 1, does not change over the steps beyond round-off; with the moments it does (printed).
 *
 * PHARE_TEST_FLUXES (job_crossings_drift.py, a uniform drifting Maxwellian on level 1): the
 * crossing fluxes of mass, momentum and energy of each coarse face of the border of level 1 and
 * each MHD step are those of the drifting Maxwellian (rho u, rho u u + Pi I, (rho u^2 / 2 + 5/2
 * Pi) u) within the particle noise, no bias beyond 4 sigma, for both velocities a crossing can
 * carry (core::CrossingVelocity), with an error falling as 1/sqrt(ppc). The noise of the fluxes
 * handed back with the crossings and with the moments is written to m7_crossings_noise.csv with
 * their ratio.
 */

namespace MHDOpts = PHARE::MHDOpts;

#ifndef PHARE_TEST_INTERP
#define PHARE_TEST_INTERP 1
#endif

using CoupledSimulator = SimulatorTestParam<SimOpts{
    2, PHARE_TEST_INTERP, 4, MHDOpts::ReconstructionType::WENOZ, MHDOpts::SlopeLimiterType::None,
    MHDOpts::RiemannSolverType::Rusanov, true}>;

using HybridModel  = CoupledSimulator::HybridModel;
using MHDModel     = CoupledSimulator::MHDModel;
using MHDLayout    = MHDModel::gridlayout_type;
using HybridLayout = HybridModel::gridlayout_type;
using HybMessenger = PHARE::amr::HybridMessenger<HybridModel>;
using Strategy     = PHARE::amr::MHDHybridMessengerStrategy<MHDModel, HybridModel>;
using PHARE::amr::BoundaryFlux;

// level 1 in its AMR cells, both directions: the refinement of the level 0 box (8, 8) - (23, 23)
int const lo = 16, hi = 47;


auto& coupledStrategy(CoupledSimulator& sim)
{
    return dynamic_cast<Strategy&>(
        dynamic_cast<HybMessenger&>(sim.getMultiPhysicsIntegrator()->messengerWithCoarser(1))
            .strategy());
}

auto& dict()
{
    return PHARE::initializer::PHAREDictHandler::INSTANCE().dict();
}

// the next simulation's boundary flux and crossing velocity; the first one reads the job, whose
// boundary flux is the default one
void setCoupling(std::string const& boundaryFlux, std::string const& velocity = "held")
{
    if (!dict().contains("simulation"))
    {
        ASSERT_EQ(boundaryFlux, "moments");
        return;
    }
    dict()["simulation"]["algo"]["coupling"]["boundary_flux"]     = boundaryFlux;
    dict()["simulation"]["algo"]["coupling"]["crossing_velocity"] = velocity;
}

void setNbrPartPerCell(int const ppc)
{
    if (!dict().contains("simulation"))
        return;
    for (std::string const pop : {"pop0", "pop1"})
        dict()["simulation"]["ions"][pop]["particle_initializer"]["nbr_part_per_cell"] = ppc;
}

double mpiSum(double const local)
{
    double global = 0;
    MPI_Allreduce(&local, &global, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    return global;
}


#if !defined(PHARE_TEST_FLUXES)

// the mass of the cells of level 0 that level 1 does not cover, and of the particles of level 1
std::array<double, 2> compositeMass(CoupledSimulator& sim)
{
    auto& mhd = *sim.getMHDModel();
    auto& hyb = *sim.getHybridModel();

    double cells = 0;
    for (auto& patch :
         mhd.resourcesManager->enumerate(*sim.hierarchy->getPatchLevel(0), mhd.state.rho))
    {
        auto const layout = PHARE::amr::layoutFromPatch<MHDLayout>(*patch);
        auto const dl     = layout.meshSize();
        layout.domain_amr_lcl_idx(mhd.state.rho, [&](auto const& amr, auto const& l) {
            bool const covered
                = amr[0] >= lo / 2 and amr[0] <= hi / 2 and amr[1] >= lo / 2 and amr[1] <= hi / 2;
            if (!covered)
                cells += mhd.state.rho(l) * dl[0] * dl[1];
        });
    }

    double particles = 0;
    for (auto& patch :
         hyb.resourcesManager->enumerate(*sim.hierarchy->getPatchLevel(1), hyb.state.ions))
    {
        auto const dl = PHARE::amr::layoutFromPatch<HybridLayout>(*patch).meshSize();
        for (auto const& pop : hyb.state.ions)
            for (auto const& particle : pop.domainParticles())
                particles += pop.mass() * particle.weight * dl[0] * dl[1];
    }
    return {mpiSum(cells), mpiSum(particles)};
}


TEST(MHDHybridCrossings, TheCompositeMassIsConservedWithTheCrossingFluxes)
{
    char const* testCase = std::getenv("PHARE_TEST_CASE");
    std::string const name{testCase ? testCase : "drift"};
    int const nbrSteps = 8;

    for (auto const& [mode, expected] : {std::pair{"moments", BoundaryFlux::moments},
                                         std::pair{"crossings_mass", BoundaryFlux::crossingsMass},
                                         std::pair{"crossings", BoundaryFlux::crossings}})
    {
        setCoupling(mode);
        CoupledSimulator sim{PHARE_TEST_JOB};
        auto& strategy = coupledStrategy(sim);
        ASSERT_EQ(strategy.boundaryFlux(), expected);

        auto const start      = compositeMass(sim);
        double const initial  = start[0] + start[1];
        double maxChange      = 0;
        double crossingsCount = 0;
        for (int step = 0; step < nbrSteps; ++step)
        {
            sim.advance();
            auto const now = compositeMass(sim);
            maxChange      = std::max(maxChange, std::abs(now[0] + now[1] - initial) / initial);

            double count = 0;
            strategy.forEachBoundaryCrossing([&](auto const&) { count += 1; });
            crossingsCount += mpiSum(count);
            EXPECT_EQ(mpiSum(strategy.unattributedCrossingMass()), 0.) << mode;
        }

        if (PHARE::mpi::rank() == 0)
            std::cout << "case " << name << " interp " << PHARE_TEST_INTERP << " levels "
                      << sim.hierarchy->getNumberOfLevels() << " ranks " << PHARE::mpi::size()
                      << " " << mode << ": largest relative change of the composite mass "
                      << maxChange << ", crossings counted " << crossingsCount << "\n";

        if (expected == BoundaryFlux::moments)
            continue;
        EXPECT_GT(crossingsCount, 0.) << mode;
        EXPECT_LT(maxChange, 1e-13) << mode;
    }
}


#else // PHARE_TEST_FLUXES

// the state of job_crossings_drift.py
double const rho0 = 1.0;
std::array<double, 3> const V0{0.3, -0.2, 0.25};
std::array<double, 3> const B0{0.6, 0.4, -0.5};
double const P0 = 1.2;
double const Te = 0.2;
std::array<double, 2> const fraction{0.8, 0.2}, mass{1., 4.}, charge{1., 2.};
double const n0  = rho0 / (fraction[0] * mass[0] + fraction[1] * mass[1]);
double const ne0 = n0 * (fraction[0] * charge[0] + fraction[1] * charge[1]);
double const Pi0 = P0 - ne0 * Te;

int const nbrSteps = 12;

std::array<std::string, 5> const quantities{"mass", "momentum x", "momentum y", "momentum z",
                                            "energy"};

// the ion fluxes of the drifting Maxwellian through a face of normal d
std::array<double, 5> ionFlux(std::size_t const d)
{
    double const V2 = V0[0] * V0[0] + V0[1] * V0[1] + V0[2] * V0[2];
    std::array<double, 5> f;
    f[0] = rho0 * V0[d];
    for (std::size_t j = 0; j < 3; ++j)
        f[1 + j] = rho0 * V0[d] * V0[j] + (j == d ? Pi0 : 0.);
    f[4] = (0.5 * rho0 * V2 + 2.5 * Pi0) * V0[d];
    return f;
}

// the MHD flux function of the code on the uniform state, what the hand-back should give
std::array<double, 5> mhdFlux(std::size_t const d, double const gamma)
{
    PHARE::core::MHDEquations<false> equations{gamma};
    PHARE::core::PerIndex<double> const state{
        rho0, {V0[0], V0[1], V0[2]}, {B0[0], B0[1], B0[2]}, P0};
    auto const f = d == 0 ? equations.template compute<PHARE::core::Direction::X>(state)
                          : equations.template compute<PHARE::core::Direction::Y>(state);
    return {f.rho, f.V(0), f.V(1), f.V(2), f.P};
}

using FaceKey = std::array<int, 3>; // direction, coarse face index along it, coarse index along

// the coarse faces of the border of level 1, each with zero
std::map<FaceKey, std::array<double, 5>> borderFaces()
{
    std::map<FaceKey, std::array<double, 5>> faces;
    for (int d = 0; d < 2; ++d)
        for (int const at : {lo / 2, (hi + 1) / 2})
            for (int along = lo / 2; along <= hi / 2; ++along)
                faces[{d, at, along}] = {};
    return faces;
}

// the ion fluxes of the last MHD step from the crossings, per coarse face of the border: the
// mean of those of its two fine faces
std::map<FaceKey, std::array<double, 5>> crossingFluxes(CoupledSimulator& sim)
{
    double const dt    = sim.timeStep();
    double const dFine = 0.25;
    auto faces         = borderFaces();
    coupledStrategy(sim).forEachBoundaryCrossing([&](auto const& crossing) {
        auto const d = crossing.direction;
        FaceKey const key{static_cast<int>(d), crossing.face[d] / 2, crossing.face[1 - d] / 2};
        ASSERT_TRUE(faces.count(key)) << "crossing off the border";
        auto& f        = faces[key];
        double const m = 0.5 * crossing.mass * dFine / dt;
        auto const& v  = crossing.v;
        f[0] += m;
        for (std::size_t c = 0; c < 3; ++c)
            f[1 + c] += m * v[c];
        f[4] += 0.5 * m * (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
    });
    return faces;
}

// the fluxes handed back for the last MHD step, per coarse face of the border
std::map<FaceKey, std::array<double, 5>> handedFluxes(CoupledSimulator& sim)
{
    auto faces = borderFaces();
    coupledStrategy(sim).forEachHandedFlux(
        *sim.hierarchy->getPatchLevel(1), [&](std::size_t const d, auto const& face, double const m,
                                              auto const& momentum, double const energy) {
            if (face[d] != lo and face[d] != hi + 1)
                return;
            auto& f = faces.at({static_cast<int>(d), face[d] / 2, face[1 - d] / 2});
            f[0] += 0.5 * m;
            for (std::size_t c = 0; c < 3; ++c)
                f[1 + c] += 0.5 * momentum[c];
            f[4] += 0.5 * energy;
        });
    return faces;
}


// mean, standard error of the mean from batches of consecutive values, root mean square
struct Stats
{
    double mean, sigma, rms;
};

Stats statsOf(std::vector<double> const& errors, std::size_t const batch)
{
    auto const n = errors.size();
    double mean = 0, ms = 0;
    for (auto e : errors)
        mean += e / n, ms += e * e / n;
    std::vector<double> batches;
    for (std::size_t i = 0; i + batch <= n; i += batch)
    {
        double b = 0;
        for (std::size_t k = i; k < i + batch; ++k)
            b += errors[k] / batch;
        batches.push_back(b);
    }
    double bm = 0, bv = 0;
    for (auto b : batches)
        bm += b / batches.size();
    for (auto b : batches)
        bv += (b - bm) * (b - bm) / (batches.size() - 1);
    return {mean, std::sqrt(bv / batches.size()), std::sqrt(ms)};
}


struct FluxRun
{
    std::string boundaryFlux, velocity;
    int ppc;
};

// per direction and quantity, the errors per coarse face and MHD step of the crossing fluxes
// against the drifting Maxwellian, and of the handed fluxes against the MHD flux
struct Errors
{
    std::array<std::array<std::vector<double>, 5>, 2> crossing, handed;
};

Errors runOf(FluxRun const& run)
{
    setCoupling(run.boundaryFlux, run.velocity);
    setNbrPartPerCell(run.ppc);
    CoupledSimulator sim{PHARE_TEST_JOB};
    double const gamma = coupledStrategy(sim).gamma();

    Errors errors;
    for (int step = 0; step < nbrSteps; ++step)
    {
        sim.advance();
        EXPECT_EQ(coupledStrategy(sim).unattributedCrossingMass(), 0.);
        auto const handed   = handedFluxes(sim);
        auto const crossing = crossingFluxes(sim);
        for (auto const& [key, f] : handed)
        {
            auto const d   = static_cast<std::size_t>(key[0]);
            auto const ref = mhdFlux(d, gamma);
            auto const ion = ionFlux(d);
            for (std::size_t q = 0; q < 5; ++q)
            {
                errors.handed[d][q].push_back(f[q] - ref[q]);
                if (run.boundaryFlux == "crossings")
                    errors.crossing[d][q].push_back(crossing.at(key)[q] - ion[q]);
            }
        }
    }
    return errors;
}


std::ofstream& csv()
{
    static std::ofstream file{"m7_crossings_noise.csv"};
    static bool header = [] {
        file << "check,boundary_flux,velocity,ppc,direction,quantity,rms,mean,sigma\n";
        return true;
    }();
    (void)header;
    return file;
}


TEST(MHDHybridCrossings, TheCrossingFluxesAreThoseOfTheDriftingMaxwellian)
{
    // the first run reads the job: moments, 25 particles per cell
    std::vector<FluxRun> const runs{{"moments", "held", 25},       {"crossings", "held", 25},
                                    {"moments", "held", 100},      {"crossings", "held", 100},
                                    {"crossings", "centred", 100}, {"crossings", "held", 400}};

    // the batch of the statistics: the faces of one side in one step
    std::size_t const batch = (hi - lo + 1) / 2;
    std::map<std::string, std::array<std::array<double, 5>, 2>> handedRms;
    std::array<std::array<std::vector<double>, 5>, 2> heldRms; // per ppc

    for (auto const& run : runs)
    {
        auto const errors = runOf(run);
        auto const label  = run.boundaryFlux + " " + run.velocity + " " + std::to_string(run.ppc);
        for (std::size_t d = 0; d < 2; ++d)
            for (std::size_t q = 0; q < 5; ++q)
            {
                auto const h           = statsOf(errors.handed[d][q], batch);
                handedRms[label][d][q] = h.rms;
                csv() << "handed," << run.boundaryFlux << "," << run.velocity << "," << run.ppc
                      << "," << d << "," << quantities[q] << "," << h.rms << "," << h.mean << ","
                      << h.sigma << "\n";
                if (run.boundaryFlux != "crossings")
                    continue;

                auto const c = statsOf(errors.crossing[d][q], batch);
                csv() << "crossing," << run.boundaryFlux << "," << run.velocity << "," << run.ppc
                      << "," << d << "," << quantities[q] << "," << c.rms << "," << c.mean << ","
                      << c.sigma << "\n";
                std::cout << label << " direction " << d << " " << quantities[q]
                          << ": crossing flux bias " << c.mean << " +- " << c.sigma << " rms "
                          << c.rms << "\n";
                EXPECT_LT(std::abs(c.mean), 4 * c.sigma)
                    << label << " direction " << d << " " << quantities[q];
                if (run.velocity == "held")
                    heldRms[d][q].push_back(c.rms);
            }
    }

    // 25, 100, 400 particles per cell
    for (std::size_t d = 0; d < 2; ++d)
        for (std::size_t q = 0; q < 5; ++q)
        {
            auto const& r = heldRms[d][q];
            ASSERT_EQ(r.size(), 3u);
            double const slope = std::log(r[2] / r[0]) / std::log(16.);
            EXPECT_NEAR(slope, -0.5, 0.15) << "direction " << d << " " << quantities[q];
        }

    // the noise of what the MHD level receives, crossings over moments
    for (int const ppc : {25, 100})
        for (std::size_t d = 0; d < 2; ++d)
            for (std::size_t q = 0; q < 5; ++q)
            {
                auto const p     = std::to_string(ppc);
                double const crs = handedRms.at("crossings held " + p)[d][q];
                double const mom = handedRms.at("moments held " + p)[d][q];
                std::cout << "ppc " << ppc << " direction " << d << " " << quantities[q]
                          << ": handed flux rms crossings " << crs << " moments " << mom
                          << " ratio " << crs / mom << "\n";
                csv() << "ratio,crossings/moments,held," << ppc << "," << d << "," << quantities[q]
                      << "," << crs / mom << ",,\n";
            }
}

#endif


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    PHARE::SamraiLifeCycle samsam(argc, argv);
    return RUN_ALL_TESTS();
}
