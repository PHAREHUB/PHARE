#include "phare_mpi.hpp"

#include "tests/simulator/per_test.hpp"

#include "amr/messengers/hybrid_messenger.hpp"
#include "amr/messengers/mhd_hybrid_messenger_strategy.hpp"
#include "core/numerics/MHD_equations/MHD_equations.hpp"
#include "core/numerics/moments/fluid_flux_from_moments.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <functional>
#include <map>
#include <string>
#include <vector>

/*
 * What the hybrid level 1 hands back to the MHD level 0 (job_return_uniform.py), on a uniform
 * state, so that the particles of level 1 are a uniform drifting Maxwellian:
 * - the mass, momentum and energy fluxes of the moments at the faces of the level 1 border,
 *   term by term, are the MHD flux of the same fluid state, within the particle noise: no bias
 *   beyond 4 sigma, an error falling as 1/sqrt(ppc);
 * - the cells of level 0 that level 1 covers take, after synchronize, the average of the
 *   deposited moments (to round-off) and the total energy of the formula; the round trip
 *   MHD state -> particles -> deposit -> coarsening gives back the MHD state within noise.
 * The particles per cell are set to each of nbrPartPerCell in turn. The errors are written to
 * m3_fluxes_errors.csv for the figure.
 */

using CoupledSimulator = SimulatorTestParam<SimOpts{2, 1, 4, MHDOpts::ReconstructionType::WENOZ,
                                                    MHDOpts::SlopeLimiterType::None,
                                                    MHDOpts::RiemannSolverType::Rusanov, true}>;

using HybridModel  = CoupledSimulator::HybridModel;
using MHDModel     = CoupledSimulator::MHDModel;
using MHDLayout    = MHDModel::gridlayout_type;
using HybridLayout = HybridModel::gridlayout_type;
using HybVecField  = HybridModel::vecfield_type;
using HybField     = HybVecField::field_type;
using HybMessenger = PHARE::amr::HybridMessenger<HybridModel>;
using Strategy     = PHARE::amr::MHDHybridMessengerStrategy<MHDModel, HybridModel>;
using PHARE::core::Component;

constexpr std::array components{Component::X, Component::Y, Component::Z};

// the state of job_return_uniform.py
double const rho0 = 1.0;
std::array<double, 3> const V0{0.3, -0.2, 0.25};
std::array<double, 3> const B0{0.6, 0.4, -0.5};
double const P0 = 1.2;
double const Te = 0.2;
// number fractions, masses, charges of the two populations
std::array<double, 2> const fraction{0.8, 0.2}, mass{1., 4.}, charge{1., 2.};
double const n0  = rho0 / (fraction[0] * mass[0] + fraction[1] * mass[1]);
double const ne0 = n0 * (fraction[0] * charge[0] + fraction[1] * charge[1]);
double const Pe0 = ne0 * Te;
double const Pi0 = P0 - Pe0;

// level 1, in its AMR cells: the refinement of the level 0 box (8, 8) - (23, 23)
int const lo = 16, hi = 47;

std::vector<int> const nbrPartPerCell{25, 100, 400};


auto& coupledStrategy(CoupledSimulator& sim)
{
    return dynamic_cast<Strategy&>(
        dynamic_cast<HybMessenger&>(sim.getMultiPhysicsIntegrator()->messengerWithCoarser(1))
            .strategy());
}

void setNbrPartPerCell(int const ppc)
{
    auto& dict = PHARE::initializer::PHAREDictHandler::INSTANCE().dict();
    if (!dict.contains("simulation")) // the first simulation reads the job, ppc as in it
    {
        ASSERT_EQ(ppc, nbrPartPerCell[0]);
        return;
    }
    for (std::string const pop : {"pop0", "pop1"})
        dict["simulation"]["ions"][pop]["particle_initializer"]["nbr_part_per_cell"] = ppc;
}


// ---------------------------------------------------------------------------------------------
// the terms of the fluxes, the hybrid ones and those of the uniform state
// ---------------------------------------------------------------------------------------------

struct Terms
{
    std::map<std::string, double> values;
};

Terms termsOf(PHARE::core::FluidFluxTerms const& f, double const poynting)
{
    Terms t;
    std::array<char, 3> const xyz{'x', 'y', 'z'};
    t.values["mass"] = f.mass;
    for (std::size_t j = 0; j < 3; ++j)
    {
        t.values[std::string{"momentum bulk "} + xyz[j]]         = f.momentumBulk[j];
        t.values[std::string{"momentum ion pressure "} + xyz[j]] = f.momentumIonPressure[j];
        t.values[std::string{"momentum electron pressure "} + xyz[j]]
            = f.momentumElectronPressure[j];
        t.values[std::string{"momentum magnetic "} + xyz[j]] = f.momentumMagnetic[j];
    }
    t.values["energy kinetic"]           = f.energyKinetic;
    t.values["energy ion enthalpy"]      = f.energyIonEnthalpy;
    t.values["energy electron enthalpy"] = f.energyElectronEnthalpy;
    t.values["energy Poynting"]          = poynting;
    return t;
}

// the terms of the MHD flux of the uniform state, through a face of normal d
Terms referenceTerms(std::size_t const d, double const gamma)
{
    PHARE::core::FluidFluxTerms f;
    double const B2 = B0[0] * B0[0] + B0[1] * B0[1] + B0[2] * B0[2];
    double const V2 = V0[0] * V0[0] + V0[1] * V0[1] + V0[2] * V0[2];
    double const VB = V0[0] * B0[0] + V0[1] * B0[1] + V0[2] * B0[2];
    f.mass          = rho0 * V0[d];
    for (std::size_t j = 0; j < 3; ++j)
    {
        double const delta            = j == d ? 1. : 0.;
        f.momentumBulk[j]             = rho0 * V0[d] * V0[j];
        f.momentumIonPressure[j]      = Pi0 * delta;
        f.momentumElectronPressure[j] = Pe0 * delta;
        f.momentumMagnetic[j]         = 0.5 * B2 * delta - B0[d] * B0[j];
    }
    f.energyKinetic          = 0.5 * rho0 * V2 * V0[d];
    f.energyIonEnthalpy      = gamma / (gamma - 1.) * Pi0 * V0[d];
    f.energyElectronEnthalpy = gamma / (gamma - 1.) * Pe0 * V0[d];
    return termsOf(f, B2 * V0[d] - B0[d] * VB);
}

// the MHD flux function of the code (MHDEquations) on the uniform state
template<auto direction>
auto mhdFlux(double const gamma)
{
    PHARE::core::MHDEquations<false> equations{gamma};
    return equations.template compute<direction>(
        PHARE::core::PerIndex<double>{rho0, {V0[0], V0[1], V0[2]}, {B0[0], B0[1], B0[2]}, P0});
}


// per face of the border of level 1, its normal direction, its position along the border and
// the hybrid terms
struct Sample
{
    std::size_t d;
    int side;  // 0 lower, 1 upper border
    int along; // AMR index along the border
    Terms terms;
};

std::vector<Sample> borderSamples(CoupledSimulator& sim)
{
    auto& strategy = coupledStrategy(sim);
    auto& hyb      = *sim.getHybridModel();
    auto& level1   = *sim.hierarchy->getPatchLevel(1);
    double const t = sim.currentTime();
    double const g = strategy.gamma();

    // the Poynting flux of the E and B of the level, uniform: those of a domain node
    std::array<double, 3> E{}, B{};
    for (auto& patch : hyb.resourcesManager->enumerate(level1, hyb.state.electromag))
    {
        auto const layout = PHARE::amr::layoutFromPatch<HybridLayout>(*patch);
        for (std::size_t c = 0; c < 3; ++c)
        {
            auto const& Ec = hyb.state.electromag.E(components[c]);
            auto const& Bc = hyb.state.electromag.B(components[c]);
            layout.domain_amr_lcl_idx(Ec, [&](auto const&, auto const& l) { E[c] = Ec(l); });
            layout.domain_amr_lcl_idx(Bc, [&](auto const&, auto const& l) { B[c] = Bc(l); });
        }
    }

    std::map<std::array<int, 3>, Sample> samples; // a face shared by two patches once
    strategy.forEachFacePoint(hyb, level1, t,
                              [&](auto const direction, auto const& face, auto const& point) {
                                  constexpr std::size_t d = direction;
                                  if (face[d] != lo and face[d] != hi + 1)
                                      return;
                                  auto const f = PHARE::core::fluidFluxFromMoments<d>(point, g);
                                  Sample s{d, face[d] == lo ? 0 : 1, face[1 - d],
                                           termsOf(f, PHARE::core::poyntingFlux<d>(E, B))};
                                  samples[{static_cast<int>(d), face[0], face[1]}] = s;
                              });
    std::vector<Sample> v;
    for (auto& [_, s] : samples)
        v.push_back(s);
    return v;
}


// mean, standard error of the mean from batches of consecutive values (the samples of
// neighbouring faces or cells share particles), root mean square
struct Stats
{
    double mean, sigma, rms;
};

Stats statsOf(std::vector<double> const& errors, std::size_t const batch = 8)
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

// least squares slope of log(y) against log(x)
double logSlope(std::vector<int> const& x, std::vector<double> const& y)
{
    double mx = 0, my = 0;
    auto const n = static_cast<double>(x.size());
    for (std::size_t i = 0; i < x.size(); ++i)
        mx += std::log(x[i]) / n, my += std::log(y[i]) / n;
    double sxy = 0, sxx = 0;
    for (std::size_t i = 0; i < x.size(); ++i)
    {
        sxy += (std::log(x[i]) - mx) * (std::log(y[i]) - my);
        sxx += (std::log(x[i]) - mx) * (std::log(x[i]) - mx);
    }
    return sxy / sxx;
}


std::ofstream& csv()
{
    static std::ofstream file{"m3_fluxes_errors.csv"};
    static bool header = [] {
        file << "check,direction,term,ppc,rms,mean,sigma,scale\n";
        return true;
    }();
    (void)header;
    return file;
}


// the terms the noise does not reach: B and E are those of the MHD state
bool exact(std::string const& term)
{
    return term.starts_with("momentum magnetic") or term == "energy Poynting";
}


TEST(MHDHybridFluxes, TheFluxesOfTheMomentsAreTheMHDFluxOfTheSameFluidState)
{
    // term -> direction -> rms per ppc
    std::map<std::string, std::array<std::vector<double>, 2>> rmsOf;

    for (auto const ppc : nbrPartPerCell)
    {
        setNbrPartPerCell(ppc);
        CoupledSimulator sim{PHARE_TEST_JOB};
        double const gamma = coupledStrategy(sim).gamma();
        auto const samples = borderSamples(sim);

        for (std::size_t d = 0; d < 2; ++d)
        {
            auto const reference = referenceTerms(d, gamma);

            // the terms add up to the MHD flux function of the code
            auto const flux = d == 0 ? mhdFlux<PHARE::core::Direction::X>(gamma)
                                     : mhdFlux<PHARE::core::Direction::Y>(gamma);
            auto const& r   = reference.values;
            EXPECT_NEAR(r.at("mass"), flux.rho, 1e-14);
            std::array<char, 3> const xyz{'x', 'y', 'z'};
            for (std::size_t j = 0; j < 3; ++j)
            {
                auto const sfx = std::string{" "} + xyz[j];
                EXPECT_NEAR(r.at("momentum bulk" + sfx) + r.at("momentum ion pressure" + sfx)
                                + r.at("momentum electron pressure" + sfx)
                                + r.at("momentum magnetic" + sfx),
                            flux.V(j), 1e-14);
            }
            EXPECT_NEAR(r.at("energy kinetic") + r.at("energy ion enthalpy")
                            + r.at("energy electron enthalpy") + r.at("energy Poynting"),
                        flux.P, 1e-14);

            // along the lower border then the upper one, in order
            std::vector<Sample const*> faces;
            for (auto const& s : samples)
                if (s.d == d)
                    faces.push_back(&s);
            std::sort(faces.begin(), faces.end(), [](auto a, auto b) {
                return std::pair{a->side, a->along} < std::pair{b->side, b->along};
            });
            ASSERT_EQ(faces.size(), 2u * (hi - lo + 1));

            for (auto const& [term, value] : reference.values)
            {
                std::vector<double> errors;
                for (auto const* s : faces)
                    errors.push_back(s->terms.values.at(term) - value);
                auto const stats = statsOf(errors);
                // the scale of the term for the figure: the momentum or energy flux scale
                double const scale = term == "mass"          ? rho0
                                     : term.starts_with("m") ? P0
                                                             : P0 * std::sqrt(P0 / rho0);
                csv() << "flux," << d << "," << term << "," << ppc << "," << stats.rms << ","
                      << stats.mean << "," << stats.sigma << "," << scale << "\n";

                // the off-diagonal electron pressure terms are zero by construction
                if (exact(term) or (term.starts_with("momentum electron") and value == 0.))
                {
                    EXPECT_LT(stats.rms, 1e-12) << term;
                    continue;
                }
                EXPECT_LT(std::abs(stats.mean), 4 * stats.sigma)
                    << term << " direction " << d << " ppc " << ppc << ": mean " << stats.mean
                    << " sigma " << stats.sigma;
                rmsOf[term][d].push_back(stats.rms);
            }
        }
    }

    for (auto const& [term, perDirection] : rmsOf)
        for (std::size_t d = 0; d < 2; ++d)
        {
            if (perDirection[d].empty()) // zero by construction in this direction
                continue;
            auto const slope = logSlope(nbrPartPerCell, perDirection[d]);
            EXPECT_NEAR(slope, -0.5, 0.15) << term << " direction " << d;
        }
}


// ---------------------------------------------------------------------------------------------
// synchronize: the covered cells of level 0
// ---------------------------------------------------------------------------------------------

using Node = std::array<int, 2>;

// the deposited moments of the domain nodes of level 1, by AMR index
std::map<Node, std::array<double, 11>> depositedNodes(CoupledSimulator& sim)
{
    auto& hyb        = *sim.getHybridModel();
    auto& rm         = *hyb.resourcesManager;
    auto const names = coupledStrategy(sim).depositNames();
    using HQ         = PHARE::core::HybridQuantity;
    HybField rho{names.rho, HQ::Scalar::rho}, ne{names.ne, HQ::Scalar::rho};
    HybVecField G{names.massFlux, HQ::Vector::V}, Mx{names.momentumX, HQ::Vector::V},
        My{names.momentumY, HQ::Vector::V};
    std::map<Node, std::array<double, 11>> nodes;
    for (auto& patch : rm.enumerate(*sim.hierarchy->getPatchLevel(1), rho, ne, G, Mx, My))
    {
        auto const layout = PHARE::amr::layoutFromPatch<HybridLayout>(*patch);
        layout.domain_amr_lcl_idx(rho, [&](auto const& amr, auto const& l) {
            nodes[{amr[0], amr[1]}] = {rho(l),
                                       ne(l),
                                       G(components[0])(l),
                                       G(components[1])(l),
                                       G(components[2])(l),
                                       Mx(components[0])(l),
                                       Mx(components[1])(l),
                                       Mx(components[2])(l),
                                       My(components[0])(l),
                                       My(components[1])(l),
                                       My(components[2])(l)};
        });
    }
    return nodes;
}

// the average of the nodal moments over the coarse cell (I, J): the mean, over its four fine
// cells, of the mean of their corners, (1, 2, 1) / 4 in each direction
std::array<double, 11> cellAverage(std::map<Node, std::array<double, 11>> const& nodes, int I,
                                   int J)
{
    std::array<double, 3> const w{0.25, 0.5, 0.25};
    std::array<double, 11> avg{};
    for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b)
        {
            auto const& v = nodes.at({2 * I + a, 2 * J + b});
            for (std::size_t k = 0; k < avg.size(); ++k)
                avg[k] += w[a] * w[b] * v[k];
        }
    return avg;
}

struct CellState
{
    double rho;
    std::array<double, 3> rhoV;
    double Etot;
    std::array<double, 3> B; // cell centred
};

// the MHD state of the cells of level 0 the level 1 box covers
std::map<Node, CellState> coveredCells(CoupledSimulator& sim)
{
    auto& mhd = *sim.getMHDModel();
    auto& s   = mhd.state;
    using MQ  = PHARE::core::MHDQuantity::Scalar;
    std::map<Node, CellState> cells;
    for (auto& patch : mhd.resourcesManager->enumerate(*sim.hierarchy->getPatchLevel(0), s.rho,
                                                       s.rhoV, s.Etot, s.B))
    {
        auto const layout = PHARE::amr::layoutFromPatch<MHDLayout>(*patch);
        layout.domain_amr_lcl_idx(s.rho, [&](auto const& amr, auto const& l) {
            if (amr[0] < lo / 2 or amr[0] > hi / 2 or amr[1] < lo / 2 or amr[1] > hi / 2)
                return;
            auto const i = l.template as<std::size_t>();
            cells[{amr[0], amr[1]}]
                = {s.rho(l),
                   {s.rhoV(components[0])(l), s.rhoV(components[1])(l), s.rhoV(components[2])(l)},
                   s.Etot(l),
                   {MHDLayout::project<MQ::Bx, MQ::rho>(s.B(components[0]), i),
                    MHDLayout::project<MQ::By, MQ::rho>(s.B(components[1]), i),
                    MHDLayout::project<MQ::Bz, MQ::rho>(s.B(components[2]), i)}};
        });
    }
    return cells;
}


TEST(MHDHybridFluxes, CoveredCellsTakeTheCoarsenedMomentsAndTheRoundTripGivesBackTheState)
{
    // quantity -> rms per ppc
    std::map<std::string, std::vector<double>> rmsOf;

    for (auto const ppc : nbrPartPerCell)
    {
        setNbrPartPerCell(ppc);
        CoupledSimulator sim{PHARE_TEST_JOB};
        auto& strategy     = coupledStrategy(sim);
        double const gamma = strategy.gamma();
        auto& level1       = *sim.hierarchy->getPatchLevel(1);

        auto const before = coveredCells(sim);
        ASSERT_EQ(before.size(), static_cast<std::size_t>((hi - lo + 1) * (hi - lo + 1) / 4));
        strategy.synchronize(level1);
        auto const after = coveredCells(sim);
        auto const nodes = depositedNodes(sim);

        std::map<std::string, std::vector<double>> errors;
        double maxRelative = 0;
        for (auto const& [cell, state] : after)
        {
            // the coarsening, to round-off
            auto const m = cellAverage(nodes, cell[0], cell[1]);
            auto const relative
                = [](double a, double b) { return std::abs(a - b) / std::max(1., std::abs(b)); };
            maxRelative = std::max(maxRelative, relative(state.rho, m[0]));
            for (std::size_t c = 0; c < 3; ++c)
                maxRelative = std::max(maxRelative, relative(state.rhoV[c], m[2 + c]));
            double const traceM = m[5] + m[8] + m[10];
            double const G2     = m[2] * m[2] + m[3] * m[3] + m[4] * m[4];
            double const Pi     = (traceM - G2 / m[0]) / 3.;
            double const Etot
                = PHARE::core::eosPToEtot(gamma, m[0], m[2] / m[0], m[3] / m[0], m[4] / m[0],
                                          state.B[0], state.B[1], state.B[2], Pi + Te * m[1]);
            maxRelative = std::max(maxRelative, relative(state.Etot, Etot));

            // the round trip
            auto const& was = before.at(cell);
            errors["rho"].push_back(state.rho - was.rho);
            for (std::size_t c = 0; c < 3; ++c)
                errors[std::string{"rhoV "} + "xyz"[c]].push_back(state.rhoV[c] - was.rhoV[c]);
            errors["Etot"].push_back(state.Etot - was.Etot);
        }
        EXPECT_LT(maxRelative, 1e-13) << "ppc " << ppc;

        for (auto const& [quantity, e] : errors)
        {
            auto const stats   = statsOf(e, (hi - lo + 1) / 2); // a batch per row of cells
            double const scale = quantity == "Etot" ? P0 : rho0;
            csv() << "roundtrip,-," << quantity << "," << ppc << "," << stats.rms << ","
                  << stats.mean << "," << stats.sigma << "," << scale << "\n";
            EXPECT_LT(std::abs(stats.mean), 4 * stats.sigma)
                << quantity << " ppc " << ppc << ": mean " << stats.mean << " sigma "
                << stats.sigma;
            rmsOf[quantity].push_back(stats.rms);
        }
    }

    for (auto const& [quantity, rms] : rmsOf)
        EXPECT_NEAR(logSlope(nbrPartPerCell, rms), -0.5, 0.15) << quantity;
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    PHARE::SamraiLifeCycle samsam(argc, argv);
    return RUN_ALL_TESTS();
}
