#include "phare_mpi.hpp"

#include "tests/simulator/per_test.hpp"

#include "amr/messengers/hybrid_messenger.hpp"
#include "amr/messengers/mhd_hybrid_messenger_strategy.hpp"
#include "amr/messengers/mhd_messenger.hpp"
#include "amr/messengers/refinement_config.hpp"
#include "amr/data/particles/particles_data.hpp"
#include "amr/data/field/field_variable_fill_pattern.hpp"
#include "amr/data/field/refine/field_refine_operator.hpp"
#include "amr/data/field/refine/magnetic_composite_refiner.hpp"
#include "amr/data/field/refine/magnetic_refine_patch_strategy.hpp"

#include <SAMRAI/hier/VariableDatabase.h>
#include <SAMRAI/xfer/RefineAlgorithm.h>
#include <SAMRAI/xfer/PatchLevelBorderFillPattern.h>

#include <algorithm>
#include <chrono>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <vector>

/*
 * MHD on level 0, hybrid on levels 1 and 2 (job_three_levels.py.in): level 2 sits one level 1
 * cell inside level 1's border, so its fills between two hybrid levels also read level 0
 * (SAMRAI's recursive coarse interpolation), where the MHD-hybrid messenger keeps the hybrid
 * mirror of the MHD state and makes the particles of the cells level 1 does not cover.
 * - the B of level 2, everywhere when made and on its level ghost nodes at any time of the
 *   substeps of level 1, is the MHD B of level 0 refined twice, as two MHD levels would refine
 *   it, and divergence free; its E is the mirror E of level 0 refined twice;
 * - a cell outside level 1 gets, in a level ghost particle fill of level 2, the particles the
 *   same level ghost cell of level 1 gets from the same MHD state;
 * - the MHD state is not left on level 2, the mirror on level 0 holds the hybrid data the fills
 *   read and nothing else;
 * - two coarse steps leave the fields and moments of level 2 finite.
 */

namespace MHDOpts = PHARE::MHDOpts;

using CoupledParam = SimulatorTestParam<SimOpts{
    2, PHARE_TEST_INTERP, 4, MHDOpts::ReconstructionType::WENOZ, MHDOpts::SlopeLimiterType::None,
    MHDOpts::RiemannSolverType::Rusanov, true}>;

struct CoupledSimulator : CoupledParam
{
    CoupledSimulator()
        : CoupledParam{PHARE_TEST_JOB}
    {
    }
};

using HybridModel = CoupledParam::HybridModel;
using MHDModel    = CoupledParam::MHDModel;
using MHDLayout   = MHDModel::gridlayout_type;
using MHDGrid     = MHDModel::grid_type;
using MHDVecField = MHDModel::vecfield_type;
using MHDVecFieldData
    = PHARE::amr::TensorFieldData<1, MHDLayout, MHDGrid, PHARE::core::MHDQuantity>;
using HybridLayout = HybridModel::gridlayout_type;
using HybridGrid   = HybridModel::grid_type;
using HybVecField  = HybridModel::vecfield_type;
using HybVecFieldData
    = PHARE::amr::TensorFieldData<1, HybridLayout, HybridGrid, PHARE::core::HybridQuantity>;
using Strategy       = PHARE::amr::MHDHybridMessengerStrategy<MHDModel, HybridModel>;
using HybMessenger   = PHARE::amr::HybridMessenger<HybridModel>;
using ParticleArray  = HybridModel::ions_type::particle_array_type;
using ParticlesDataT = PHARE::amr::ParticlesData<ParticleArray>;
using MHDMessengerT  = PHARE::amr::MHDMessenger<MHDModel>;
using RefParams      = CoupledParam::PHARETypes::Hybrid::RefinementParams_t;

using Cell          = std::array<int, 2>;
using Row           = std::array<double, 6>; // weight, v, delta
using CellParticles = std::map<Cell, std::vector<Row>>;
using Saved         = std::vector<std::vector<double>>;
using NodeValues    = std::map<std::array<int, 3>, double>; // component, AMR node -> value

constexpr std::array components{PHARE::core::Component::X, PHARE::core::Component::Y,
                                PHARE::core::Component::Z};
auto const order = PHARE::amr::RefinementConfig{}.order;
double const NaN = std::numeric_limits<double>::quiet_NaN();
double const kx = 2 * M_PI / 16., ky = 2 * M_PI / 16.;


auto& messenger(CoupledSimulator& sim, int const level)
{
    return dynamic_cast<HybMessenger&>(
        sim.getMultiPhysicsIntegrator()->messengerWithCoarser(level));
}

auto& coupledStrategy(CoupledSimulator& sim)
{
    return dynamic_cast<Strategy&>(messenger(sim, 1).strategy());
}

auto level(CoupledSimulator& sim, int const ln)
{
    return sim.hierarchy->getPatchLevel(ln);
}


// the component arrays of a vector field on each patch of a level
Saved save(auto& rm, SAMRAI::hier::PatchLevel& lvl, auto& vf)
{
    Saved saved;
    for (auto& patch : rm.enumerate(lvl, vf))
        for (auto const c : components)
            saved.emplace_back(vf(c).data(), vf(c).data() + vf(c).size());
    return saved;
}

void restore(auto& rm, SAMRAI::hier::PatchLevel& lvl, auto& vf, Saved const& saved)
{
    std::size_t k = 0;
    for (auto& patch : rm.enumerate(lvl, vf))
        for (auto const c : components)
            std::copy(saved[k].begin(), saved[k].end(), vf(c).data()), ++k;
}

// vf := (1 - alpha) start + alpha end, end the saved arrays of vf
void setLerp(auto& rm, SAMRAI::hier::PatchLevel& lvl, auto& vf, auto& start, Saved const& end,
             double const alpha)
{
    std::size_t k = 0;
    for (auto& patch : rm.enumerate(lvl, vf, start))
        for (auto const c : components)
        {
            for (std::size_t i = 0; i < vf(c).size(); ++i)
                vf(c).data()[i] = (1. - alpha) * start(c).data()[i] + alpha * end[k][i];
            ++k;
        }
}

void setTime(auto& rm, SAMRAI::hier::PatchLevel& lvl, auto& vf, double const time)
{
    for (auto& patch : rm.enumerate(lvl, vf))
        rm.setTime(vf, *patch, time);
}


// the MHD B of level 0: Bold := B at t0, then B += the curl of a potential at t1; the other MHD
// quantities keep their values, stamped at t1
void setMHDStep(CoupledSimulator& sim, double const t0, double const t1, double const amplitude)
{
    auto& model = *sim.getMHDModel();
    auto& rm    = *model.resourcesManager;
    auto& s     = model.state;
    MHDVecField Bold{MHDMessengerT::BOldName, PHARE::core::MHDQuantity::Vector::B};
    auto& B = s.B;

    for (auto& patch : rm.enumerate(*level(sim, 0), B, Bold, s.rho, s.rhoV, s.Etot))
    {
        auto const layout = PHARE::amr::layoutFromPatch<MHDLayout>(*patch);
        double const dx = layout.meshSize()[0], dy = layout.meshSize()[1];
        auto const Az = [&](int i, int j) {
            return amplitude * std::sin(kx * i * dx) * std::sin(ky * j * dy);
        };
        for (auto const c : components)
            std::copy(B(c).data(), B(c).data() + B(c).size(), Bold(c).data());
        layout.ghost_amr_lcl_idx(B(components[0]), [&](auto const& amr, auto const& lcl) {
            B(components[0])(lcl) += (Az(amr[0], amr[1] + 1) - Az(amr[0], amr[1])) / dy;
        });
        layout.ghost_amr_lcl_idx(B(components[1]), [&](auto const& amr, auto const& lcl) {
            B(components[1])(lcl) -= (Az(amr[0] + 1, amr[1]) - Az(amr[0], amr[1])) / dx;
        });
        layout.ghost_amr_lcl_idx(B(components[2]), [&](auto const& amr, auto const& lcl) {
            B(components[2])(lcl) += amplitude * std::cos(kx * (amr[0] + .5) * dx);
        });
        rm.setTime(Bold, *patch, t0);
        rm.setTime(B, *patch, t1);
        rm.setTime(s.rho, *patch, t1);
        rm.setTime(s.rhoV, *patch, t1);
        rm.setTime(s.Etot, *patch, t1);
    }
}


// the nodes of a vector field of level ln within the hybrid ghost box of its patches that no
// patch of the level holds inside (the level ghost nodes), or all of them
template<typename Layout>
NodeValues nodeValues(CoupledSimulator& sim, int const ln, auto& rm, auto& vf, bool const isB,
                      bool const levelGhostsOnly = true)
{
    auto& lvl         = *level(sim, ln);
    auto& hybRM       = *sim.getHybridModel()->resourcesManager;
    auto& hybB        = sim.getHybridModel()->state.electromag.B;
    auto& hybE        = sim.getHybridModel()->state.electromag.E;
    auto const ghosts = static_cast<int>(HybridLayout::options.field_ghost_width);

    std::vector<std::array<PHARE::core::Box<int, 2>, 3>> interiors;
    for (auto& patch : hybRM.enumerate(lvl, hybB, hybE))
    {
        auto const layout = PHARE::amr::layoutFromPatch<HybridLayout>(*patch);
        auto& ref         = isB ? hybB : hybE;
        interiors.push_back({layout.AMRBoxFor(ref(components[0])),
                             layout.AMRBoxFor(ref(components[1])),
                             layout.AMRBoxFor(ref(components[2]))});
    }

    NodeValues values;
    for (auto& patch : rm.enumerate(lvl, vf))
    {
        auto const layout = PHARE::amr::layoutFromPatch<Layout>(*patch);
        for (std::size_t c = 0; c < 3; ++c)
        {
            auto& field = vf(components[c]);
            auto box    = layout.AMRBoxFor(field);
            for (std::size_t d = 0; d < 2; ++d)
                box.lower[d] -= ghosts, box.upper[d] += ghosts;
            layout.amr_lcl_idx(box, [&](auto const& amr, auto const& lcl) {
                if (levelGhostsOnly)
                    for (auto const& interior : interiors)
                        if (PHARE::core::isIn(amr, interior[c]))
                            return;
                values[{static_cast<int>(c), amr[0], amr[1]}] = field(lcl);
            });
        }
    }
    return values;
}

double maxDiff(NodeValues const& a, NodeValues const& b)
{
    EXPECT_EQ(a.size(), b.size());
    EXPECT_GT(a.size(), 0u);
    double diff = 0;
    for (auto const& [node, value] : a)
    {
        EXPECT_TRUE(std::isfinite(value));
        diff = std::max(diff, std::abs(value - b.at(node)));
    }
    return diff;
}


// MHD B of the given level := the refinement of the MHD B of the next coarser one, everywhere
// on its ghost box (the form of a new level, InitField)
void refineMHDB(CoupledSimulator& sim, int const ln, double const time)
{
    auto& mhd     = *sim.getMHDModel();
    auto const id = *mhd.resourcesManager->getID(mhd.state.B.name());
    PHARE::amr::MagneticRefinePatchStrategy<MHDVecFieldData, MHDModel::boundary_manager_type>
        strategy{*mhd.boundaryManager};
    strategy.registerIDs(id);
    SAMRAI::xfer::RefineAlgorithm algo;
    algo.registerRefine(id, id, id,
                        std::make_shared<PHARE::amr::KernelVecFieldRefineOperator<MHDVecFieldData>>(
                            PHARE::amr::makeMagneticRefineKernel<MHDLayout, MHDGrid>(order)),
                        std::make_shared<PHARE::amr::TensorFieldFillPattern<2, 1, true>>());
    algo.createSchedule(level(sim, ln), nullptr, ln - 1, sim.hierarchy, &strategy)->fillData(time);
}

// the hybrid vector field `dst` of a level := the refinement of the hybrid vector field `src`
// of the next coarser one, everywhere on its ghost box
void refineHybrid(CoupledSimulator& sim, int const ln, std::string const& dst,
                  std::string const& src, double const time)
{
    auto& rm                  = *sim.getHybridModel()->resourcesManager;
    auto const [dstId, srcId] = rm.getIDsList(dst, src);
    SAMRAI::xfer::RefineAlgorithm algo;
    algo.registerRefine(dstId, srcId, dstId,
                        std::make_shared<PHARE::amr::KernelVecFieldRefineOperator<HybVecFieldData>>(
                            PHARE::amr::makeRefineKernel<HybridLayout, HybridGrid>(order)));
    algo.createSchedule(level(sim, ln), nullptr, ln - 1, sim.hierarchy)->fillData(time);
}

// the hybrid vector field `target` of level 1 := the MHD B of level 0, at alpha of its step,
// refined (as the first hybrid level gets it, through the shadow)
void setLevel1BFromMHD(CoupledSimulator& sim, HybVecField& target, double const alpha,
                       double const time)
{
    auto& mhd   = *sim.getMHDModel();
    auto& mhdRM = *mhd.resourcesManager;
    auto& hybRM = *sim.getHybridModel()->resourcesManager;
    MHDVecField Bold{MHDMessengerT::BOldName, PHARE::core::MHDQuantity::Vector::B};
    auto& B           = mhd.state.B;
    auto const savedB = save(mhdRM, *level(sim, 0), B);
    setLerp(mhdRM, *level(sim, 0), B, Bold, savedB, alpha);
    refineMHDB(sim, 1, time);
    restore(mhdRM, *level(sim, 0), B, savedB);

    for (auto& patch : hybRM.enumerate(*level(sim, 1), target))
    {
        auto onPatch         = mhdRM.setOnPatch(*patch, B);
        auto const hybLayout = PHARE::amr::layoutFromPatch<HybridLayout>(*patch);
        auto const mhdLayout = PHARE::amr::layoutFromPatch<MHDLayout>(*patch);
        for (auto const c : components)
            hybLayout.ghost_amr_lcl_idx(target(c), [&](auto const& amr, auto const& lcl) {
                target(c)(lcl) = B(c)(mhdLayout.AMRToLocal(amr));
            });
        hybRM.setTime(target, *patch, time);
    }
}


/*
 * The reference B of level 2 at alpha of the MHD step: the MHD B of level 0 at alpha, refined
 * onto level 1 (MHD B, the shadow), then onto level 2 into an MHD B allocated for it, from its
 * interior (initLevel: everywhere) as two MHD levels do, the hybrid path not involved.
 */
NodeValues referenceB(CoupledSimulator& sim, double const alpha, double const time,
                      bool const initLevel)
{
    auto& mhd     = *sim.getMHDModel();
    auto& mhdRM   = *mhd.resourcesManager;
    auto& hyb     = *sim.getHybridModel();
    auto& B       = mhd.state.B;
    auto& hybB    = hyb.state.electromag.B;
    auto& l2      = *level(sim, 2);
    auto const id = *mhdRM.getID(B.name());
    MHDVecField Bold{MHDMessengerT::BOldName, PHARE::core::MHDQuantity::Vector::B};

    auto const savedB = save(mhdRM, *level(sim, 0), B);
    setLerp(mhdRM, *level(sim, 0), B, Bold, savedB, alpha);
    refineMHDB(sim, 1, time);

    for (auto& patch : l2)
        patch->allocatePatchData(id, time);
    for (auto& patch : hyb.resourcesManager->enumerate(l2, hybB))
    {
        auto onPatch         = mhdRM.setOnPatch(*patch, B);
        auto const hybLayout = PHARE::amr::layoutFromPatch<HybridLayout>(*patch);
        auto const mhdLayout = PHARE::amr::layoutFromPatch<MHDLayout>(*patch);
        for (auto const c : components)
        {
            std::fill(B(c).data(), B(c).data() + B(c).size(), NaN);
            hybLayout.domain_amr_lcl_idx(hybB(c), [&](auto const& amr, auto const& lcl) {
                B(c)(mhdLayout.AMRToLocal(amr)) = hybB(c)(lcl);
            });
        }
    }

    if (initLevel)
        refineMHDB(sim, 2, time);
    else
    {
        PHARE::amr::MagneticRefinePatchStrategy<MHDVecFieldData, MHDModel::boundary_manager_type>
            strategy{*mhd.boundaryManager};
        strategy.registerIDs(id);
        SAMRAI::xfer::RefineAlgorithm algo;
        algo.registerRefine(
            id, id, id,
            std::make_shared<PHARE::amr::KernelVecFieldRefineOperator<MHDVecFieldData>>(
                PHARE::amr::makeMagneticRefineKernel<MHDLayout, MHDGrid>(order)),
            std::make_shared<PHARE::amr::TensorFieldFillPattern<2>>());
        algo.createSchedule(level(sim, 2), 1, sim.hierarchy, &strategy)->fillData(time);
    }

    auto const values = nodeValues<MHDLayout>(sim, 2, mhdRM, B, true, !initLevel);
    for (auto& patch : l2)
        patch->deallocatePatchData(id);
    restore(mhdRM, *level(sim, 0), B, savedB);
    return values;
}


// max |div B| over the cells of the ghost boxes of the patches of a level, within `layers`
// cells of their patch
double maxDivB(CoupledSimulator& sim, int const ln, int const layers)
{
    auto& hyb     = *sim.getHybridModel();
    auto& B       = hyb.state.electromag.B;
    double maxDiv = 0;
    for (auto& patch : hyb.resourcesManager->enumerate(*level(sim, ln), B))
    {
        auto const layout = PHARE::amr::layoutFromPatch<HybridLayout>(*patch);
        double const dx = layout.meshSize()[0], dy = layout.meshSize()[1];
        auto const& Bx = B(components[0]);
        auto const& By = B(components[1]);
        auto const& Bz = B(components[2]); // dual dual: one value per cell of the ghost box
        auto const ghosts
            = static_cast<int>(HybridLayout::nDNbrGhosts(PHARE::core::QtyCentering::dual)[0]);
        auto const skip = static_cast<std::uint32_t>(std::max(ghosts - layers, 0));
        for (std::uint32_t i = skip; i < Bz.shape()[0] - skip; ++i)
            for (std::uint32_t j = skip; j < Bz.shape()[1] - skip; ++j)
                maxDiv = std::max(maxDiv, std::abs((Bx(i + 1, j) - Bx(i, j)) / dx
                                                   + (By(i, j + 1) - By(i, j)) / dy));
    }
    return maxDiv;
}

// the level 2 ghost cells inside level 1 (at most two level 2 cells from its patches: level 2
// is one level 1 cell inside level 1)
int constexpr ghostLayersInsideLevel1 = 2;
int const allGhostLayers
    = static_cast<int>(HybridLayout::nDNbrGhosts(PHARE::core::QtyCentering::dual)[0]);


TEST(MHDHybridThreeLevels, Level2BIsTheMHDBRefinedTwiceWhenMade)
{
    CoupledSimulator sim;
    auto& hyb = *sim.getHybridModel();
    auto const hybrid
        = nodeValues<HybridLayout>(sim, 2, *hyb.resourcesManager, hyb.state.electromag.B, true,
                                   /*levelGhostsOnly=*/false);
    auto const reference = referenceB(sim, 0., sim.currentTime(), /*initLevel=*/true);
    EXPECT_LT(maxDiff(hybrid, reference), 1e-13);
    EXPECT_LT(maxDivB(sim, 2, allGhostLayers), 1e-10);
}


/*
 * Level 0 makes a step t0 -> t1, level 1 two substeps, during which level 2 fills its B and E
 * level ghosts. Level 1 holds, at the start and at the end of each substep, the MHD B (and the
 * mirror E) of level 0 refined at that time, so that the level ghosts of level 2 are, at any time,
 * the two-stage refinement of level 0 at that time.
 */
TEST(MHDHybridThreeLevels, Level2GhostsAreLevel0RefinedTwiceAtAnyTimeOfTheSubsteps)
{
    CoupledSimulator sim;
    auto& hyb       = *sim.getHybridModel();
    auto& hybRM     = *hyb.resourcesManager;
    auto& B         = hyb.state.electromag.B;
    auto& E         = hyb.state.electromag.E;
    auto& l0        = *level(sim, 0);
    auto& l1        = *level(sim, 1);
    auto& l2        = *level(sim, 2);
    double const t0 = sim.currentTime();
    double const dt = sim.timeStep();
    double const t1 = t0 + dt;
    auto const qB   = PHARE::core::HybridQuantity::Vector::B;
    auto const qE   = PHARE::core::HybridQuantity::Vector::E;
    HybVecField substepStartB{PHARE::amr::HybridSubstepStartNames::B, qB};
    HybVecField substepStartE{PHARE::amr::HybridSubstepStartNames::E, qE};

    setMHDStep(sim, t0, t1, 0.05);
    messenger(sim, 1).firstStep(hyb, l1, t0, t0, t1); // the mirror at t0 and t1
    auto const mirrorEnd = save(hybRM, l0, E);

    // level 1 E := the mirror E of level 0 at alpha, refined
    auto const setLevel1E = [&](HybVecField& target, double const alpha, double const time) {
        setLerp(hybRM, l0, E, substepStartE, mirrorEnd, alpha);
        refineHybrid(sim, 1, target.name(), E.name(), time);
        restore(hybRM, l0, E, mirrorEnd);
        setTime(hybRM, l1, target, time);
    };

    std::vector<double> changes;
    NodeValues firstB;
    for (auto const [a0, a1] : {std::array{0., .5}, std::array{.5, 1.}})
    {
        double const start = t0 + a0 * dt, end = t0 + a1 * dt;
        setLevel1BFromMHD(sim, substepStartB, a0, start);
        setLevel1BFromMHD(sim, B, a1, end);
        setLevel1E(substepStartE, a0, start);
        setLevel1E(E, a1, end);

        for (double const alpha : {0., .5, 1.})
        {
            double const time   = start + alpha * (end - start);
            double const alpha0 = (time - t0) / dt;

            messenger(sim, 2).fillMagneticGhosts(B, l2, time);
            auto const hybridB = nodeValues<HybridLayout>(sim, 2, hybRM, B, true);
            EXPECT_LT(maxDiff(hybridB, referenceB(sim, alpha0, time, false)), 1e-13)
                << "B, alpha0 = " << alpha0;
            // outside level 1, the outer ghost cells refined from the temporary level at
            // level 1's resolution are not divergence free: printed, not checked. The reference
            // above, MHD levels only, has the same values there
            EXPECT_LT(maxDivB(sim, 2, ghostLayersInsideLevel1), 1e-10) << "alpha0 = " << alpha0;
            std::cout << "alpha0 " << alpha0 << ": max |div B| level 2 ghost box "
                      << maxDivB(sim, 2, allGhostLayers) << ", inside level 1 "
                      << maxDivB(sim, 2, ghostLayersInsideLevel1) << "\n";

            messenger(sim, 2).fillElectricGhosts(E, l2, time);
            auto const hybridE = nodeValues<HybridLayout>(sim, 2, hybRM, E, false);

            // reference E: the mirror at alpha0 refined onto level 1, then level 2, statically
            auto const savedL1E = save(hybRM, l1, E);
            auto const savedL2E = save(hybRM, l2, E);
            setLerp(hybRM, l0, E, substepStartE, mirrorEnd, alpha0);
            refineHybrid(sim, 1, E.name(), E.name(), time);
            for (auto& patch : hybRM.enumerate(l2, E))
            {
                auto const layout = PHARE::amr::layoutFromPatch<HybridLayout>(*patch);
                for (auto const c : components)
                {
                    auto const domain = layout.AMRBoxFor(E(c));
                    layout.ghost_amr_lcl_idx(E(c), [&](auto const& amr, auto const& lcl) {
                        if (!PHARE::core::isIn(amr, domain))
                            E(c)(lcl) = NaN;
                    });
                }
            }
            {
                auto const id = *hybRM.getID(E.name());
                SAMRAI::xfer::RefineAlgorithm algo;
                algo.registerRefine(
                    id, id, id,
                    std::make_shared<PHARE::amr::KernelVecFieldRefineOperator<HybVecFieldData>>(
                        PHARE::amr::makeRefineKernel<HybridLayout, HybridGrid>(order)),
                    std::make_shared<PHARE::amr::TensorFieldFillPattern<2>>());
                algo.createSchedule(level(sim, 2), 1, sim.hierarchy)->fillData(time);
            }
            auto const referenceE = nodeValues<HybridLayout>(sim, 2, hybRM, E, false);
            restore(hybRM, l0, E, mirrorEnd);
            restore(hybRM, l1, E, savedL1E);
            restore(hybRM, l2, E, savedL2E);
            setTime(hybRM, l1, E, end);

            EXPECT_LT(maxDiff(hybridE, referenceE), 1e-13) << "E, alpha0 = " << alpha0;

            if (firstB.empty())
                firstB = hybridB;
            double change = 0;
            for (auto const& [node, value] : hybridB)
                change = std::max(change, std::abs(value - firstB.at(node)));
            changes.push_back(change);
        }
    }
    // the ghosts do change in time
    EXPECT_GT(*std::max_element(changes.begin(), changes.end()), 1e-3);
}


// per cell, the particles of a population in the arrays `select` gives of every patch of a level
template<typename Select>
CellParticles particlesByCell(CoupledSimulator& sim, int const ln, std::string const& popName,
                              Select&& select)
{
    auto& model = *sim.getHybridModel();
    auto& ions  = model.state.ions;
    CellParticles cells;
    for (auto& patch : model.resourcesManager->enumerate(*level(sim, ln), ions))
        for (auto& pop : ions)
            if (pop.name() == popName)
            {
                CellParticles patchCells;
                for (auto const& p : select(pop))
                    patchCells[p.iCell].push_back(
                        {p.weight, p.v[0], p.v[1], p.v[2], p.delta[0], p.delta[1]});
                // a cell held by several patches holds the same particles on each
                for (auto& [cell, rows] : patchCells)
                {
                    std::sort(rows.begin(), rows.end());
                    if (auto const it = cells.find(cell); it != cells.end())
                        EXPECT_EQ(it->second, rows);
                    cells[cell] = rows;
                }
            }
    return cells;
}


/*
 * Wraps the patch strategy of the particle source and records, in the frames of the temporary
 * levels at level 1's resolution, the particles the source made in the cells of the fill box
 * (level 1 does not cover them, so they hold no other domain particle).
 */
class RecordingStrategy : public SAMRAI::xfer::RefinePatchStrategy
{
public:
    RecordingStrategy(SAMRAI::xfer::RefinePatchStrategy& inner, std::map<std::string, int> ids)
        : inner_{inner}
        , ids_{std::move(ids)}
    {
    }

    void setPhysicalBoundaryConditions(SAMRAI::hier::Patch& patch, double const time,
                                       SAMRAI::hier::IntVector const& width) override
    {
        inner_.setPhysicalBoundaryConditions(patch, time, width);
    }
    SAMRAI::hier::IntVector
    getRefineOpStencilWidth(SAMRAI::tbox::Dimension const& dim) const override
    {
        return inner_.getRefineOpStencilWidth(dim);
    }
    void preprocessRefine(SAMRAI::hier::Patch& fine, SAMRAI::hier::Patch const& coarse,
                          SAMRAI::hier::Box const& box,
                          SAMRAI::hier::IntVector const& ratio) override
    {
        inner_.preprocessRefine(fine, coarse, box, ratio);
    }
    void postprocessRefine(SAMRAI::hier::Patch& fine, SAMRAI::hier::Patch const& coarse,
                           SAMRAI::hier::Box const& box,
                           SAMRAI::hier::IntVector const& ratio) override
    {
        inner_.postprocessRefine(fine, coarse, box, ratio);
        if (fine.getPatchLevelNumber() != 1)
            return;
        auto const fillBox = PHARE::amr::phare_box_from<2>(box);
        for (auto const& [pop, id] : ids_)
        {
            auto const data = std::dynamic_pointer_cast<ParticlesDataT>(fine.getPatchData(id));
            CellParticles cells;
            for (auto const& p : data->domainParticles)
                if (PHARE::core::isIn(PHARE::core::Point<int, 2>{p.iCell}, fillBox))
                    cells[p.iCell].push_back(
                        {p.weight, p.v[0], p.v[1], p.v[2], p.delta[0], p.delta[1]});
            for (auto& [cell, rows] : cells)
            {
                std::sort(rows.begin(), rows.end());
                if (auto const it = recorded[pop].find(cell); it != recorded[pop].end())
                    EXPECT_EQ(it->second, rows);
                recorded[pop][cell] = rows;
            }
        }
    }

    std::map<std::string, CellParticles> recorded;

private:
    SAMRAI::xfer::RefinePatchStrategy& inner_;
    std::map<std::string, int> ids_;
};


// a level ghost particle fill of level 2 with the particle source, recording what it makes
std::map<std::string, CellParticles> recordSourceFill(CoupledSimulator& sim, double const time)
{
    auto& hyb   = *sim.getHybridModel();
    auto source = coupledStrategy(sim).levelGhostParticleSource();
    EXPECT_EQ(source->levelNumber(), 2);
    std::map<std::string, int> ids;
    SAMRAI::xfer::RefineAlgorithm algo;
    for (auto const& pop : hyb.state.ions)
    {
        auto const id   = *hyb.resourcesManager->getID(pop.name());
        ids[pop.name()] = id;
        algo.registerRefine(id, id, id,
                            std::make_shared<typename RefParams::CoarseToFineRefineOpOld>());
    }
    source->registerSources(algo);
    RecordingStrategy recording{*source->strategy(), ids};
    auto schedule
        = algo.createSchedule(std::make_shared<SAMRAI::xfer::PatchLevelBorderFillPattern>(),
                              level(sim, 2), nullptr, 1, sim.hierarchy, &recording);
    source->beginFill(2, time);
    schedule->fillData(time);
    source->endFill();
    return recording.recorded;
}

// the cells recorded in the recursion frames hold the particles of the same level ghost cells of
// level 1; returns the number of cells compared
std::size_t expectSameAsLevel1(CoupledSimulator& sim,
                               std::map<std::string, CellParticles> const& recorded, auto&& select)
{
    std::size_t common = 0, onlyInFrames = 0;
    for (auto const& [pop, cells] : recorded)
    {
        auto const level1 = particlesByCell(sim, 1, pop, select);
        for (auto const& [cell, rows] : cells)
        {
            if (auto const it = level1.find(cell); it != level1.end())
            {
                EXPECT_EQ(rows, it->second) << pop << " cell " << cell[0] << "," << cell[1];
                ++common;
            }
            else
                ++onlyInFrames;
        }
    }
    std::cout << "recursion frame cells: " << common << " also level 1 level ghost cells, "
              << onlyInFrames << " beyond them\n";
    return common;
}


TEST(MHDHybridThreeLevels, RecursionFramesMakeTheParticlesOfLevel1LevelGhostCells)
{
    CoupledSimulator sim;
    auto& hyb       = *sim.getHybridModel();
    double const t0 = sim.currentTime();
    double const t1 = t0 + sim.timeStep();

    auto const ghostOld = [](auto& pop) -> auto& { return pop.levelGhostParticlesOld(); };
    auto const ghostNew = [](auto& pop) -> auto& { return pop.levelGhostParticlesNew(); };

    // the state of the initialization, index 0: level 1's old level ghost particles
    EXPECT_GT(expectSameAsLevel1(sim, recordSourceFill(sim, t0), ghostOld), 0u);

    // the state at the end of the next MHD step, index 1: level 1's new ones
    setMHDStep(sim, t0, t1, 0.05);
    messenger(sim, 1).firstStep(hyb, *level(sim, 1), t0, t0, t1);
    EXPECT_EQ(coupledStrategy(sim).mhdStateIndex(), 1u);
    EXPECT_GT(expectSameAsLevel1(sim, recordSourceFill(sim, t0), ghostNew), 0u);
}


/*
 * Not a check: the time of a level ghost particle fill of level 2 with the particle source (the
 * MHD state co-registered, refined also into level 2 for the time of the fill, and the spawn in
 * the recursion frames) and without it (particles only, nothing made where level 1 does not
 * cover), printed.
 */
TEST(MHDHybridThreeLevels, CostOfTheParticleSource)
{
    CoupledSimulator sim;
    auto& hyb         = *sim.getHybridModel();
    auto source       = coupledStrategy(sim).levelGhostParticleSource();
    double const time = sim.currentTime();

    SAMRAI::xfer::RefineAlgorithm plain, sourced;
    for (auto const& pop : hyb.state.ions)
    {
        auto const id = *hyb.resourcesManager->getID(pop.name());
        auto const op = std::make_shared<typename RefParams::CoarseToFineRefineOpNew>();
        plain.registerRefine(id, id, id, op);
        sourced.registerRefine(id, id, id, op);
    }
    source->registerSources(sourced);
    auto const pattern   = std::make_shared<SAMRAI::xfer::PatchLevelBorderFillPattern>();
    auto plainSchedule   = plain.createSchedule(pattern, level(sim, 2), nullptr, 1, sim.hierarchy);
    auto sourcedSchedule = sourced.createSchedule(pattern, level(sim, 2), nullptr, 1, sim.hierarchy,
                                                  source->strategy());

    auto const clearNew = [&]() {
        for (auto& patch : hyb.resourcesManager->enumerate(*level(sim, 2), hyb.state.ions))
            for (auto& pop : hyb.state.ions)
                pop.levelGhostParticlesNew().clear();
    };
    auto const seconds = [&](auto&& fill) {
        int constexpr repeats = 5;
        double total          = 0;
        for (int i = 0; i < repeats; ++i)
        {
            clearNew();
            auto const start = std::chrono::steady_clock::now();
            fill();
            total
                += std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        }
        return total / repeats;
    };
    double const withoutSource = seconds([&]() { plainSchedule->fillData(time); });
    double const withSource    = seconds([&]() {
        source->beginFill(2, time);
        sourcedSchedule->fillData(time);
        source->endFill();
    });
    std::cout << "level 2 level ghost particle fill: " << withoutSource * 1e3
              << " ms without the source, " << withSource * 1e3 << " ms with it\n";
}


// the ids allocated on the patches of a level among `ids`
std::set<int> allocated(CoupledSimulator& sim, int const ln, std::vector<int> const& ids)
{
    std::set<int> result;
    for (auto& patch : *level(sim, ln))
        for (auto const id : ids)
            if (patch->checkAllocated(id))
                result.insert(id);
    return result;
}

std::string names(std::set<int> const& ids)
{
    std::string s;
    auto* db = SAMRAI::hier::VariableDatabase::getDatabase();
    for (auto const id : ids)
    {
        std::shared_ptr<SAMRAI::hier::Variable> var;
        db->mapIndexToVariable(id, var);
        s += (var ? var->getName() : std::to_string(id)) + " ";
    }
    return s;
}


/*
 * Two coarse steps: the fields and the moments of level 2 stay finite; the MHD data is on the MHD
 * levels and the shadow of level 1 only, the hybrid data on level 0 is the mirror and the empty
 * particle arrays.
 */
TEST(MHDHybridThreeLevels, TwoCoarseStepsLeaveLevel2FiniteAndTheDataWhereItBelongs)
{
    CoupledSimulator sim;
    auto& hyb   = *sim.getHybridModel();
    auto& mhd   = *sim.getMHDModel();
    auto& hybRM = *hyb.resourcesManager;
    auto& mhdRM = *mhd.resourcesManager;

    sim.advance();
    sim.advance();

    auto& s             = hyb.state;
    auto& l2            = *level(sim, 2);
    std::size_t checked = 0;
    for (auto& patch : hybRM.enumerate(l2, s.electromag, s.J, s.ions))
    {
        auto const layout = PHARE::amr::layoutFromPatch<HybridLayout>(*patch);
        auto const finite = [&](auto const& field, bool const ghosts) {
            auto const check = [&](auto const& /*amr*/, auto const& lcl) {
                EXPECT_TRUE(std::isfinite(field(lcl))) << field.name();
                ++checked;
            };
            if (ghosts)
                layout.ghost_amr_lcl_idx(field, check);
            else
                layout.domain_amr_lcl_idx(field, check);
        };
        for (auto const c : components)
        {
            finite(s.electromag.B(c), true);
            finite(s.electromag.E(c), true);
            finite(s.J(c), false);
            finite(s.ions.chargeFlux()(c), false);
        }
        finite(s.ions.chargeDensity(), false);
        for (auto& pop : s.ions)
        {
            finite(pop.particleDensity(), false);
            for (auto const c : components)
                finite(pop.flux()(c), false);
            EXPECT_GT(pop.levelGhostParticles().size(), 0u);
        }
    }
    EXPECT_GT(checked, 0u);

    auto const mhdIds = mhdRM.restart_patch_data_ids();
    auto const hybIds = hybRM.restart_patch_data_ids();
    auto const idOf   = [](auto& rm, std::string const& name) { return *rm.getID(name); };

    EXPECT_EQ(allocated(sim, 2, mhdIds), std::set<int>{}) << names(allocated(sim, 2, mhdIds));

    // level 1: the shadow, and what it hands back to level 0: the MHD solver's flux sums and E
    // sum, and the messenger's own fluxes and cell moments
    auto const level1Ids = allocated(sim, 1, mhdIds);
    std::set<int> const shadow{idOf(mhdRM, mhd.state.rho.name()),
                               idOf(mhdRM, mhd.state.rhoV.name()),
                               idOf(mhdRM, mhd.state.Etot.name()), idOf(mhdRM, mhd.state.B.name())};
    for (auto const id : shadow)
        EXPECT_TRUE(level1Ids.contains(id)) << names({id});
    auto const handedBack = [](std::string const& name) {
        return name.starts_with(Strategy::stratName + "_") or name.starts_with("sum")
               or name == "MHDSolver_fluxSumE";
    };
    for (auto const id : level1Ids)
        EXPECT_TRUE(shadow.contains(id)
                    or handedBack(names({id}).substr(0, names({id}).size() - 1)))
            << names({id});

    std::set<int> mirror{idOf(hybRM, s.electromag.B.name()),
                         idOf(hybRM, s.electromag.E.name()),
                         idOf(hybRM, PHARE::amr::HybridSubstepStartNames::B),
                         idOf(hybRM, PHARE::amr::HybridSubstepStartNames::E),
                         idOf(hybRM, Strategy::stratName + "_mirrorJ"),
                         idOf(hybRM, Strategy::stratName + "_mirrorNe"),
                         idOf(hybRM, Strategy::stratName + "_mirrorVe"),
                         idOf(hybRM, Strategy::stratName + "_mirrorPressureTerm")};
    for (auto const& pop : s.ions)
        mirror.insert(idOf(hybRM, pop.name()));
    EXPECT_EQ(allocated(sim, 0, hybIds), mirror) << names(allocated(sim, 0, hybIds));

    // the particle arrays of level 0 stay empty
    for (auto& patch : *level(sim, 0))
        for (auto const& pop : s.ions)
        {
            auto const data = std::dynamic_pointer_cast<ParticlesDataT>(
                patch->getPatchData(idOf(hybRM, pop.name())));
            EXPECT_EQ(data->domainParticles.size(), 0u);
        }
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    PHARE::SamraiLifeCycle samsam(argc, argv);
    return RUN_ALL_TESTS();
}
