#include "phare_mpi.hpp"

#include "tests/simulator/per_test.hpp"

#include "amr/messengers/hybrid_messenger.hpp"
#include "amr/messengers/mhd_hybrid_messenger_strategy.hpp"
#include "amr/messengers/mhd_messenger.hpp"
#include "amr/messengers/refinement_config.hpp"
#include "core/numerics/interpolator/interpolator.hpp"
#include "core/numerics/moments/moments.hpp"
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
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <utility>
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
 * - two coarse steps leave the fields and moments of level 2 finite;
 * - in a coarse step, level 2 synchronizes onto level 1 before level 1 hands back to level 0, the
 *   ghosts of level 1 then being those a refill gives; after the hand-back, the fills of level 1
 *   for the next step read the corrected state of level 0, and no stale or unfilled value (set
 *   to NaN) is read.
 */

namespace MHDOpts = PHARE::MHDOpts;

using CoupledParam = SimulatorTestParam<SimOpts{
    2, PHARE_TEST_INTERP, 4, MHDOpts::ReconstructionType::WENOZ, MHDOpts::SlopeLimiterType::None,
    MHDOpts::RiemannSolverType::Rusanov}>;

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
                    {
                        EXPECT_EQ(it->second, rows);
                    }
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
                {
                    EXPECT_EQ(it->second, rows);
                }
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


// ---------------------------------------------------------------------------------------------
// the synchronizations of a coarse step: level 2 onto level 1 at the end of each substep of
// level 1, then level 1 onto level 0 (the reflux, then synchronize) at the end of the coarse step
// ---------------------------------------------------------------------------------------------

using HybField = HybVecField::field_type;

/*
 * Calls observe(time) at each evaluation of the fluxes level 1 hands back to level 0: at the
 * start of each substep of level 1 (prepareStep, after level 2 synchronized onto it) and at the
 * end of the coarse step, in the reflux of level 1 onto level 0, before the step of level 0 is
 * redone and level 1 synchronizes onto it. The hook is the test flux injection, which returns
 * zero fluxes. Returns the function to call between two coarse steps.
 */
std::function<void()> observeFluxEvaluations(CoupledSimulator& sim,
                                             std::function<void(double)> observe)
{
    auto last = std::make_shared<double>(NaN);
    coupledStrategy(sim).setFluxInjection(
        [last, observe](std::size_t, auto const&, double const time) {
            if (time != *last) // once per evaluation, which calls for every face
            {
                *last = time;
                observe(time);
            }
            return std::array<double, 5>{};
        });
    return [last] { *last = NaN; };
}

// the arrays of a field or of the components of a vector field
auto arraysOf(auto& resource)
{
    if constexpr (requires { resource.data(); })
        return std::vector{&resource};
    else
        return std::vector{&resource(components[0]), &resource(components[1]),
                           &resource(components[2])};
}

// the arrays of a resource on each patch of a level
Saved saveAll(auto& rm, SAMRAI::hier::PatchLevel& lvl, auto& resource)
{
    Saved saved;
    for (auto& patch : rm.enumerate(lvl, resource))
        for (auto* array : arraysOf(resource))
            saved.emplace_back(array->data(), array->data() + array->size());
    return saved;
}

// max |a - b|, a NaN in one and not the other an infinite difference
double maxDiff(Saved const& a, Saved const& b)
{
    EXPECT_EQ(a.size(), b.size());
    double diff = 0;
    for (std::size_t k = 0; k < std::min(a.size(), b.size()); ++k)
    {
        EXPECT_EQ(a[k].size(), b[k].size());
        for (std::size_t i = 0; i < std::min(a[k].size(), b[k].size()); ++i)
        {
            if (std::isnan(a[k][i]) and std::isnan(b[k][i]))
                continue;
            if (std::isnan(a[k][i]) or std::isnan(b[k][i]))
                return std::numeric_limits<double>::infinity();
            diff = std::max(diff, std::abs(a[k][i] - b[k][i]));
        }
    }
    return diff;
}


// level 2 covers the level 1 cells [17, 46] x [17, 30] (job_three_levels.py.in)
std::array<int, 2> constexpr level2Lower{17, 17}, level2Upper{46, 30};

/*
 * max |E of level 1 - E of level 2 coarsened| on the domain edges of level 1 strictly inside
 * level 2, with the coarsening of the synchronization (ElectricFieldCoarsener): the mean of the
 * two fine edges along a dual direction, the fine node along a primal one.
 */
double level1EVsLevel2ECoarsened(CoupledSimulator& sim)
{
    auto& hyb = *sim.getHybridModel();
    auto& rm  = *hyb.resourcesManager;
    auto& E   = hyb.state.electromag.E;

    std::map<std::array<int, 3>, double> fine;
    for (auto& patch : rm.enumerate(*level(sim, 2), E))
    {
        auto const layout = PHARE::amr::layoutFromPatch<HybridLayout>(*patch);
        for (int c = 0; c < 3; ++c)
            layout.domain_amr_lcl_idx(E(components[c]), [&](auto const& amr, auto const& lcl) {
                fine.emplace(std::array{c, amr[0], amr[1]}, E(components[c])(lcl));
            });
    }

    double diff       = 0;
    std::size_t edges = 0;
    for (auto& patch : rm.enumerate(*level(sim, 1), E))
    {
        auto const layout = PHARE::amr::layoutFromPatch<HybridLayout>(*patch);
        for (int c = 0; c < 3; ++c)
        {
            auto const& field    = E(components[c]);
            auto const centering = HybridLayout::centering(field);
            layout.domain_amr_lcl_idx(field, [&](auto const& amr, auto const& lcl) {
                std::array<bool, 2> dual;
                for (std::size_t d = 0; d < 2; ++d)
                {
                    dual[d]           = centering[d] == PHARE::core::QtyCentering::dual;
                    bool const inside = dual[d]
                                            ? amr[d] >= level2Lower[d] and amr[d] <= level2Upper[d]
                                            : amr[d] > level2Lower[d] and amr[d] <= level2Upper[d];
                    if (!inside)
                        return;
                }
                double coarsened = 0, weight = 0;
                for (int a = 0; a <= (dual[0] ? 1 : 0); ++a)
                    for (int b = 0; b <= (dual[1] ? 1 : 0); ++b)
                    {
                        coarsened += fine.at({c, 2 * amr[0] + a, 2 * amr[1] + b});
                        weight += 1;
                    }
                diff = std::max(diff, std::abs(field(lcl) - coarsened / weight));
                ++edges;
            });
        }
    }
    EXPECT_GT(edges, 0u);
    return diff;
}

// Bz of level 2 += a bump inside level 2, away from its border, which level 1 does not hold
// (B stays divergence free: Bz does not enter div B in 2D)
void addBzBumpOnLevel2(CoupledSimulator& sim)
{
    auto& hyb = *sim.getHybridModel();
    auto& B   = hyb.state.electromag.B;
    for (auto& patch : hyb.resourcesManager->enumerate(*level(sim, 2), B))
    {
        auto const layout = PHARE::amr::layoutFromPatch<HybridLayout>(*patch);
        auto const h      = layout.meshSize();
        auto& Bz          = B(components[2]); // dual dual
        layout.ghost_amr_lcl_idx(Bz, [&](auto const& amr, auto const& lcl) {
            double const x = (amr[0] + .5) * h[0] - 8., y = (amr[1] + .5) * h[1] - 6.;
            double const r2 = (x * x + y * y) / (1.2 * 1.2);
            if (r2 < 1)
                Bz(lcl) += 0.05 * (1 - r2) * (1 - r2) * (1 - r2);
        });
    }
}

// max |Bz of level 1 - the mean of the Bz of the four level 2 cells| over the level 1 cells
// under level 2
double level1BzVsLevel2BzMean(CoupledSimulator& sim)
{
    auto& hyb = *sim.getHybridModel();
    auto& rm  = *hyb.resourcesManager;
    auto& B   = hyb.state.electromag.B;
    std::map<Cell, double> fine;
    for (auto& patch : rm.enumerate(*level(sim, 2), B))
    {
        auto const layout = PHARE::amr::layoutFromPatch<HybridLayout>(*patch);
        layout.domain_amr_lcl_idx(B(components[2]), [&](auto const& amr, auto const& lcl) {
            fine.emplace(Cell{amr[0], amr[1]}, B(components[2])(lcl));
        });
    }
    double diff = 0;
    for (auto& patch : rm.enumerate(*level(sim, 1), B))
    {
        auto const layout = PHARE::amr::layoutFromPatch<HybridLayout>(*patch);
        layout.domain_amr_lcl_idx(B(components[2]), [&](auto const& amr, auto const& lcl) {
            if (amr[0] < level2Lower[0] or amr[0] > level2Upper[0] or amr[1] < level2Lower[1]
                or amr[1] > level2Upper[1])
                return;
            double mean = 0;
            for (int a = 0; a < 2; ++a)
                for (int b = 0; b < 2; ++b)
                    mean += 0.25 * fine.at({2 * amr[0] + a, 2 * amr[1] + b});
            diff = std::max(diff, std::abs(B(components[2])(lcl) - mean));
        });
    }
    return diff;
}

// the B and E of a hybrid level, ghosts included, after a refill by its messenger at `time`; B
// and E are left as they were
std::pair<Saved, Saved> levelRefill(CoupledSimulator& sim, int const ln, double const time)
{
    auto& hyb     = *sim.getHybridModel();
    auto& rm      = *hyb.resourcesManager;
    auto& B       = hyb.state.electromag.B;
    auto& E       = hyb.state.electromag.E;
    auto& lvl     = *level(sim, ln);
    auto const b0 = saveAll(rm, lvl, B), e0 = saveAll(rm, lvl, E);
    messenger(sim, ln).fillMagneticGhosts(B, lvl, time);
    messenger(sim, ln).fillElectricGhosts(E, lvl, time);
    std::pair refill{saveAll(rm, lvl, B), saveAll(rm, lvl, E)};
    restore(rm, lvl, B, b0);
    restore(rm, lvl, E, e0);
    return refill;
}

std::pair<Saved, Saved> level1Refill(CoupledSimulator& sim, double const time)
{
    return levelRefill(sim, 1, time);
}

// max |value - refill| over all the values of B and E of level 1, ghosts included
double level1FieldsVsRefill(CoupledSimulator& sim, double const time)
{
    auto& hyb           = *sim.getHybridModel();
    auto& rm            = *hyb.resourcesManager;
    auto& l1            = *level(sim, 1);
    auto const [rb, re] = level1Refill(sim, time);
    return std::max(maxDiff(saveAll(rm, l1, hyb.state.electromag.B), rb),
                    maxDiff(saveAll(rm, l1, hyb.state.electromag.E), re));
}

// the cells of level 0 under level 1, rho
std::map<Cell, double> coveredRho(CoupledSimulator& sim)
{
    auto& mhd = *sim.getMHDModel();
    std::map<Cell, double> cells;
    for (auto& patch : mhd.resourcesManager->enumerate(*level(sim, 0), mhd.state.rho))
    {
        auto const layout = PHARE::amr::layoutFromPatch<MHDLayout>(*patch);
        layout.domain_amr_lcl_idx(mhd.state.rho, [&](auto const& amr, auto const& lcl) {
            if (amr[0] >= 8 and amr[0] <= 23 and amr[1] >= 8 and amr[1] <= 23) // job: L0 B0
                cells[{amr[0], amr[1]}] = mhd.state.rho(lcl);
        });
    }
    return cells;
}


/*
 * The order of the synchronizations of one coarse step, seen at the evaluations of the fluxes
 * level 1 hands back: at each of them after the start of the step, the E of level 1 under
 * level 2 is already the coarsened E of level 2 (level 2 synchronized onto level 1 at that time).
 * Level 2 holds a bump of Bz that level 1 does not (Bz of level 1 differs from the mean of
 * level 2's under it), so that the Ohm's law of level 1 would not give the E of level 2: the
 * check sees the synchronization. The last evaluation, at the end of the step, is that of the
 * reflux of level 1 onto level 0: level 2 synchronized onto level 1 before level 1 hands back,
 * and the cells of level 0 under level 1 take their synchronized state after it. At each of them,
 * the B and E of level 1, ghosts included, are those a refill by the messenger gives.
 */
TEST(MHDHybridThreeLevels, Level2SynchronizesOntoLevel1BeforeLevel1HandsBackItsGhostsRefilled)
{
    CoupledSimulator sim;
    double const t0 = sim.currentTime();
    double const t1 = t0 + sim.timeStep();

    addBzBumpOnLevel2(sim);
    std::vector<double> times, syncDiffs, ghostDiffs, BzDiffs;
    std::map<Cell, double> rhoAtHandBack;
    observeFluxEvaluations(sim, [&](double const time) {
        times.push_back(time);
        syncDiffs.push_back(level1EVsLevel2ECoarsened(sim));
        BzDiffs.push_back(level1BzVsLevel2BzMean(sim));
        ghostDiffs.push_back(time > t0 ? level1FieldsVsRefill(sim, time) : 0.);
        rhoAtHandBack = coveredRho(sim);
    });
    sim.advance();

    ASSERT_GE(times.size(), 3u);
    EXPECT_EQ(times.front(), t0);
    EXPECT_NEAR(times.back(), t1, 1e-12 * t1);
    for (std::size_t k = 0; k < times.size(); ++k)
        std::cout << "flux evaluation at t = " << times[k] << ": max |E level 1 - E level 2 "
                  << "coarsened| under level 2 " << syncDiffs[k] << ", max |Bz level 1 - "
                  << "mean Bz level 2| " << BzDiffs[k] << ", max |B, E level 1 - refill| "
                  << ghostDiffs[k] << "\n";
    for (std::size_t k = 1; k < times.size(); ++k)
    {
        EXPECT_GT(BzDiffs[k], 1e-2) << "t = " << times[k];
        EXPECT_LT(syncDiffs[k], 1e-12) << "t = " << times[k];
        EXPECT_LT(ghostDiffs[k], 1e-13) << "t = " << times[k];
    }

    // the cells of level 0 under level 1 changed after the reflux of level 1: synchronize
    double change    = 0;
    auto const after = coveredRho(sim);
    ASSERT_EQ(after.size(), rhoAtHandBack.size());
    ASSERT_EQ(after.size(), 16u * 16u);
    for (auto const& [cell, rho] : after)
        change = std::max(change, std::abs(rho - rhoAtHandBack.at(cell)));
    std::cout << "max |rho level 0 under level 1 after the step - at the hand-back| " << change
              << "\n";
    EXPECT_GT(change, 1e-10);
}


/*
 * After the hand-back of level 1 onto level 0, the fills of the ghosts of level 1 for the next
 * step read the corrected state of level 0: the refill of level 1 at t1 at the start of the next
 * step (the MHD B of level 0 interpolated at its old B, the mirror at its start) is the refill at
 * t1 right after the step (the corrected B and the mirror recomputed from the corrected state),
 * and not the refill at t1 at the hand-back, before the correction. The old B of level 0 and its
 * start mirror at the next step are the corrected B and end mirror.
 */
TEST(MHDHybridThreeLevels, NextStepFillsLevel1FromTheCorrectedLevel0)
{
    CoupledSimulator sim;
    auto& hyb       = *sim.getHybridModel();
    auto& mhd       = *sim.getMHDModel();
    auto& hybRM     = *hyb.resourcesManager;
    auto& mhdRM     = *mhd.resourcesManager;
    auto& l0        = *level(sim, 0);
    double const t0 = sim.currentTime();
    double const t1 = t0 + sim.timeStep();
    MHDVecField BOld{MHDMessengerT::BOldName, PHARE::core::MHDQuantity::Vector::B};
    HybVecField startE{PHARE::amr::HybridSubstepStartNames::E,
                       PHARE::core::HybridQuantity::Vector::E};
    HybVecField startB{PHARE::amr::HybridSubstepStartNames::B,
                       PHARE::core::HybridQuantity::Vector::B};

    int step = 1;
    std::pair<Saved, Saved> stale, next;
    Saved oldB, startMirrorB, startMirrorE;
    auto const nextStep = observeFluxEvaluations(sim, [&](double const time) {
        if (std::abs(time - t1) > 1e-12 * t1)
            return;
        if (step == 1) // the hand-back
            stale = level1Refill(sim, t1);
        else if (next.first.empty()) // the start of the next step
        {
            next         = level1Refill(sim, t1);
            oldB         = saveAll(mhdRM, l0, BOld);
            startMirrorB = saveAll(hybRM, l0, startB);
            startMirrorE = saveAll(hybRM, l0, startE);
        }
    });

    sim.advance();
    auto const corrected  = level1Refill(sim, t1);
    auto const correctedB = saveAll(mhdRM, l0, mhd.state.B);
    auto const endMirrorB = saveAll(hybRM, l0, hyb.state.electromag.B);
    auto const endMirrorE = saveAll(hybRM, l0, hyb.state.electromag.E);
    ASSERT_FALSE(stale.first.empty());

    step = 2;
    nextStep();
    sim.advance();
    ASSERT_FALSE(next.first.empty());

    double const staleB = maxDiff(stale.first, corrected.first);
    double const staleE = maxDiff(stale.second, corrected.second);
    double const nextB  = maxDiff(next.first, corrected.first);
    double const nextE  = maxDiff(next.second, corrected.second);
    std::cout << "level 1 refill at t1, next step vs corrected: B " << nextB << " E " << nextE
              << "; at the hand-back (stale) vs corrected: B " << staleB << " E " << staleE << "\n";
    EXPECT_LT(nextB, 1e-13);
    EXPECT_LT(nextE, 1e-13);
    EXPECT_GT(staleB, 1e-10); // the correction reaches the ghosts of level 1: the check sees
    EXPECT_GT(staleE, 1e-10);

    EXPECT_EQ(maxDiff(oldB, correctedB), 0.);
    EXPECT_LT(maxDiff(startMirrorB, endMirrorB), 1e-13);
    EXPECT_LT(maxDiff(startMirrorE, endMirrorE), 1e-13);
}


// the hybrid data of the mirror on level 0: B and E at the end and at the start of the step,
// and the intermediate quantities of its Ohm's law
struct Mirror
{
    HybVecField B, E, startB, startE, J, Ve, pressureTerm;
    HybField Ne;

    explicit Mirror(HybridModel& hyb)
        : B{hyb.state.electromag.B.name(), PHARE::core::HybridQuantity::Vector::B}
        , E{hyb.state.electromag.E.name(), PHARE::core::HybridQuantity::Vector::E}
        , startB{PHARE::amr::HybridSubstepStartNames::B, PHARE::core::HybridQuantity::Vector::B}
        , startE{PHARE::amr::HybridSubstepStartNames::E, PHARE::core::HybridQuantity::Vector::E}
        , J{Strategy::stratName + "_mirrorJ", PHARE::core::HybridQuantity::Vector::J}
        , Ve{Strategy::stratName + "_mirrorVe", PHARE::core::HybridQuantity::Vector::V}
        , pressureTerm{Strategy::stratName + "_mirrorPressureTerm",
                       PHARE::core::HybridQuantity::Vector::E}
        , Ne{Strategy::stratName + "_mirrorNe", PHARE::core::HybridQuantity::Scalar::rho}
    {
    }

    void forEach(auto&& fn)
    {
        fn("B", B);
        fn("E", E);
        fn("start B", startB);
        fn("start E", startE);
        fn("J", J);
        fn("Ve", Ve);
        fn("pressure term", pressureTerm);
        fn("Ne", Ne);
    }
};

void setNaN(auto& rm, SAMRAI::hier::PatchLevel& lvl, auto& resource)
{
    for (auto& patch : rm.enumerate(lvl, resource))
        for (auto* array : arraysOf(resource))
            std::fill(array->data(), array->data() + array->size(), NaN);
}

// the number of values finite in `before` that are not in `now`
std::size_t lostValues(Saved const& before, Saved const& now)
{
    EXPECT_EQ(before.size(), now.size());
    std::size_t lost = 0;
    for (std::size_t k = 0; k < std::min(before.size(), now.size()); ++k)
        for (std::size_t i = 0; i < std::min(before[k].size(), now[k].size()); ++i)
            lost += std::isfinite(before[k][i]) and !std::isfinite(now[k][i]);
    return lost;
}

// the values of the ghost box of a resource, outside its domain box, := NaN
void setGhostsNaN(auto& rm, SAMRAI::hier::PatchLevel& lvl, auto& resource, auto layoutOf)
{
    for (auto& patch : rm.enumerate(lvl, resource))
    {
        auto const layout = layoutOf(*patch);
        for (auto* array : arraysOf(resource))
        {
            auto const domain = layout.AMRBoxFor(*array);
            layout.ghost_amr_lcl_idx(*array, [&](auto const& amr, auto const& lcl) {
                if (!PHARE::core::isIn(amr, domain))
                    (*array)(lcl) = NaN;
            });
        }
    }
}

// the level ghost nodes of a vector field of level 1 (no patch of the level holds them inside)
// := NaN
void setLevel1LevelGhostsNaN(CoupledSimulator& sim, HybVecField& field)
{
    auto& hyb      = *sim.getHybridModel();
    auto& rm       = *hyb.resourcesManager;
    auto& l1       = *level(sim, 1);
    auto* const vf = &field;
    {
        std::vector<std::array<PHARE::core::Box<int, 2>, 3>> interiors;
        for (auto& patch : rm.enumerate(l1, *vf))
        {
            auto const layout = PHARE::amr::layoutFromPatch<HybridLayout>(*patch);
            interiors.push_back({layout.AMRBoxFor((*vf)(components[0])),
                                 layout.AMRBoxFor((*vf)(components[1])),
                                 layout.AMRBoxFor((*vf)(components[2]))});
        }
        for (auto& patch : rm.enumerate(l1, *vf))
        {
            auto const layout = PHARE::amr::layoutFromPatch<HybridLayout>(*patch);
            for (std::size_t c = 0; c < 3; ++c)
            {
                auto& field = (*vf)(components[c]);
                layout.ghost_amr_lcl_idx(field, [&](auto const& amr, auto const& lcl) {
                    for (auto const& interior : interiors)
                        if (PHARE::core::isIn(amr, interior[c]))
                            return;
                    field(lcl) = NaN;
                });
            }
        }
    }
}

// the non finite values, ghosts included, of the fields of the hybrid levels and of the MHD
// state of level 0, and of the moments of the hybrid levels on their domain: what the next step
// reads
std::map<std::string, std::size_t> nonFinite(CoupledSimulator& sim)
{
    std::map<std::string, std::size_t> bad;
    auto const count
        = [&](std::string const& what, auto const& layout, auto const& field, bool const ghosts) {
              auto const check = [&](auto const&, auto const& lcl) {
                  if (!std::isfinite(field(lcl)))
                      ++bad[what];
              };
              if (ghosts)
                  layout.ghost_amr_lcl_idx(field, check);
              else
                  layout.domain_amr_lcl_idx(field, check);
          };

    auto& hyb = *sim.getHybridModel();
    auto& s   = hyb.state;
    for (int ln : {1, 2})
        for (auto& patch :
             hyb.resourcesManager->enumerate(*level(sim, ln), s.electromag, s.J, s.ions))
        {
            auto const layout = PHARE::amr::layoutFromPatch<HybridLayout>(*patch);
            auto const tag    = "level " + std::to_string(ln) + " ";
            for (auto const c : components)
            {
                count(tag + "B", layout, s.electromag.B(c), true);
                count(tag + "E", layout, s.electromag.E(c), true);
                count(tag + "J", layout, s.J(c), false);
                count(tag + "charge flux", layout, s.ions.chargeFlux()(c), false);
            }
            count(tag + "charge density", layout, s.ions.chargeDensity(), false);
            for (auto& pop : s.ions)
            {
                count(tag + pop.name() + " density", layout, pop.particleDensity(), false);
                for (auto const c : components)
                    count(tag + pop.name() + " flux", layout, pop.flux()(c), false);
            }
        }

    auto& mhd = *sim.getMHDModel();
    auto& m   = mhd.state;
    for (auto& patch : mhd.resourcesManager->enumerate(*level(sim, 0), m.rho, m.rhoV, m.Etot, m.B))
    {
        auto const layout = PHARE::amr::layoutFromPatch<MHDLayout>(*patch);
        count("level 0 rho", layout, m.rho, true);
        count("level 0 Etot", layout, m.Etot, true);
        for (auto const c : components)
        {
            count("level 0 rhoV", layout, m.rhoV(c), true);
            count("level 0 B", layout, m.B(c), true);
        }
    }
    return bad;
}

std::string describe(std::map<std::string, std::size_t> const& bad)
{
    std::string s;
    for (auto const& [what, n] : bad)
        s += what + ": " + std::to_string(n) + "; ";
    return s;
}


/*
 * No stale or unfilled value is read across the hand-back of level 1 onto level 0. Field data
 * is allocated NaN (FieldData, TensorFieldData), so that an unfilled read shows; to show a stale
 * read, at the hand-back (the reflux of level 1, before the step of level 0 is redone and level 1
 * synchronizes onto it) the mirror on level 0 and the ghosts of the MHD state of level 0 are set
 * to NaN. After the step, the ghosts of the MHD state and the end mirror are refilled where they
 * were; after the next step (fluxes of the moments again), the start mirror too, and the fields
 * of levels 0, 1 and 2, ghosts included, and the moments are finite.
 */
TEST(MHDHybridThreeLevels, HandBackRefillsLevel0ForTheNextStepNoStaleRead)
{
    CoupledSimulator sim;
    auto& hyb       = *sim.getHybridModel();
    auto& mhd       = *sim.getMHDModel();
    auto& hybRM     = *hyb.resourcesManager;
    auto& mhdRM     = *mhd.resourcesManager;
    auto& l0        = *level(sim, 0);
    double const t1 = sim.currentTime() + sim.timeStep();
    auto& m         = mhd.state;
    Mirror mirror{hyb};

    std::map<std::string, Saved> mirrorBefore;
    std::array<Saved, 4> stateBefore;
    auto const mhdLayoutOf
        = [](auto& patch) { return PHARE::amr::layoutFromPatch<MHDLayout>(patch); };
    observeFluxEvaluations(sim, [&](double const time) {
        if (std::abs(time - t1) > 1e-12 * t1 or !mirrorBefore.empty())
            return;
        mirror.forEach([&](std::string const& name, auto& resource) {
            mirrorBefore[name] = saveAll(hybRM, l0, resource);
            setNaN(hybRM, l0, resource);
        });
        stateBefore = {saveAll(mhdRM, l0, m.rho), saveAll(mhdRM, l0, m.rhoV),
                       saveAll(mhdRM, l0, m.Etot), saveAll(mhdRM, l0, m.B)};
        setGhostsNaN(mhdRM, l0, m.rho, mhdLayoutOf);
        setGhostsNaN(mhdRM, l0, m.rhoV, mhdLayoutOf);
        setGhostsNaN(mhdRM, l0, m.Etot, mhdLayoutOf);
        setGhostsNaN(mhdRM, l0, m.B, mhdLayoutOf);
    });
    sim.advance();
    ASSERT_FALSE(mirrorBefore.empty());

    std::array<Saved, 4> const stateAfter{saveAll(mhdRM, l0, m.rho), saveAll(mhdRM, l0, m.rhoV),
                                          saveAll(mhdRM, l0, m.Etot), saveAll(mhdRM, l0, m.B)};
    for (std::size_t k = 0; k < 4; ++k)
        EXPECT_EQ(lostValues(stateBefore[k], stateAfter[k]), 0u) << "MHD state " << k;
    for (std::string const name : {"B", "E", "J", "Ve", "pressure term", "Ne"})
        mirror.forEach([&](std::string const& which, auto& resource) {
            if (which == name)
            {
                EXPECT_EQ(lostValues(mirrorBefore[name], saveAll(hybRM, l0, resource)), 0u)
                    << "end mirror " << name;
            }
        });

    coupledStrategy(sim).setFluxInjection({}); // the fluxes of the moments
    sim.advance();
    mirror.forEach([&](std::string const& name, auto& resource) {
        EXPECT_EQ(lostValues(mirrorBefore[name], saveAll(hybRM, l0, resource)), 0u)
            << "mirror " << name << " after the next step";
    });
    auto const bad = nonFinite(sim);
    EXPECT_TRUE(bad.empty()) << describe(bad);
}


// the moments of level 1 the deposit computes, on one patch: the charge density, the charge flux,
// the mass density, the bulk velocity, then of each population the density, the charge density
// and the flux
std::vector<HybridModel::ions_type::field_type*> momentArrays(HybridModel::ions_type& ions)
{
    std::vector<HybridModel::ions_type::field_type*> arrays{&ions.chargeDensity()};
    for (auto const c : components)
        arrays.push_back(&ions.chargeFlux()(c));
    arrays.push_back(&ions.massDensity());
    for (auto const c : components)
        arrays.push_back(&ions.velocity()(c));
    for (auto& pop : ions)
    {
        arrays.push_back(&pop.particleDensity());
        arrays.push_back(&pop.chargeDensity());
        for (auto const c : components)
            arrays.push_back(&pop.flux()(c));
    }
    return arrays;
}

// per patch of level 1, its momentArrays
std::vector<Saved> level1Moments(CoupledSimulator& sim)
{
    auto& hyb  = *sim.getHybridModel();
    auto& ions = hyb.state.ions;
    std::vector<Saved> moments;
    for (auto& patch : hyb.resourcesManager->enumerate(*level(sim, 1), ions))
    {
        auto& onPatch = moments.emplace_back();
        for (auto* array : momentArrays(ions))
            onPatch.emplace_back(array->data(), array->data() + array->size());
    }
    return moments;
}

// the moments of level 1 deposited again from its domain particles and its old level ghost
// particles, as the level initialization deposits them (per patch, momentArrays); the moments
// are left as they were
std::vector<Saved> level1MomentsDepositedAgain(CoupledSimulator& sim, double const time)
{
    auto& hyb  = *sim.getHybridModel();
    auto& rm   = *hyb.resourcesManager;
    auto& ions = hyb.state.ions;
    auto& l1   = *level(sim, 1);

    auto const now = level1Moments(sim);
    PHARE::core::Interpolator<2, HybridLayout::options.interp_order> interpolate;
    for (auto& patch : rm.enumerate(l1, ions))
    {
        auto const layout = PHARE::amr::layoutFromPatch<HybridLayout>(*patch);
        PHARE::core::resetMoments(ions);
        PHARE::core::depositParticles(ions, layout, interpolate, PHARE::core::DomainDeposit{});
    }
    messenger(sim, 1).depositLevelGhostParticlesOld(ions, l1);
    messenger(sim, 1).fillFluxBorders(ions, l1, time);
    messenger(sim, 1).fillDensityBorders(ions, l1, time);
    for (auto& patch : rm.enumerate(l1, ions))
    {
        ions.computeChargeDensity();
        ions.computeBulkVelocity();
        ions.computeChargeFlux();
    }
    auto const again = level1Moments(sim);

    std::size_t p = 0;
    for (auto& patch : rm.enumerate(l1, ions))
    {
        auto const arrays = momentArrays(ions);
        for (std::size_t k = 0; k < arrays.size(); ++k)
            std::copy(now[p][k].begin(), now[p][k].end(), arrays[k]->data());
        ++p;
    }
    return again;
}

// the boxes of a level, in its index space
std::vector<PHARE::core::Box<int, 2>> boxesOf(SAMRAI::hier::PatchLevel const& lvl)
{
    std::vector<PHARE::core::Box<int, 2>> boxes;
    for (auto const& box : lvl.getBoxes())
        boxes.push_back(PHARE::amr::phare_box_from<2>(box));
    return boxes;
}


/*
 * The moments of level 1 at the end of the coarse step, after the hand-back made its level ghost
 * particles again from the corrected level 0, are those a level between two hybrid levels has at
 * the start of a step (SolverPPC::moveIons_ deposits them with the level ghost particles, then
 * the finer level's synchronization coarsens the charge density and flux onto it,
 * HybridHybridMessengerStrategy::synchronize, and postSynchronize refills the patch ghost nodes
 * of the charge density):
 * - on the nodes the level ghost particles reach (a particle in cell c reaches nodes c to c + 1
 *   at interpolation order 1, c - 1 to c + 2 at 2 and 3), the deposit with the particles made
 *   again, except where the finer level's synchronization wrote: the charge density on the
 *   nodes of the finer level's cells, the charge flux on those that are nodes of a patch;
 * - there, and on every other node, the moments as before the hand-back made the particles again,
 *   bitwise.
 * Where the synchronization wrote is checked against where the charge density and flux differ
 * from the sums of the populations' before the hand-back. With level 2 one level 1 cell inside
 * level 1's border, the nodes on level 2's border are both under it and reached at
 * interpolation orders 2 and 3; without level 2 the level ghost particles alone decide.
 */
TEST(MHDHybridMomentRefresh,
     Level1MomentsAreTheDepositWithTheNewLevelGhostParticlesOnlyWhereTheyReach)
{
    CoupledSimulator sim;
    auto& hyb       = *sim.getHybridModel();
    auto& rm        = *hyb.resourcesManager;
    auto& ions      = hyb.state.ions;
    double const t1 = sim.currentTime() + sim.timeStep();

    std::vector<Saved> before;
    std::vector<PHARE::core::Box<int, 2>> finerNodes; // node boxes of level 2's cells
    std::size_t syncWritten = 0, syncWrittenOutside = 0, syncWrittenOnBoxBorder = 0;
    coupledStrategy(sim).setBeforeMomentRefresh([&](HybridModel&, auto& lvl) {
        before = level1Moments(sim);
        if (sim.hierarchy->getNumberOfLevels() > 2)
            for (auto box : boxesOf(*level(sim, 2)))
            {
                for (std::size_t d = 0; d < 2; ++d)
                {
                    box.lower[d] = box.lower[d] / 2; // positive indices
                    box.upper[d] = box.upper[d] / 2 + 1;
                }
                finerNodes.push_back(box);
            }
        // where the charge density and flux are not the sums of the populations'
        for (auto& patch : rm.enumerate(lvl, ions))
        {
            auto const layout = PHARE::amr::layoutFromPatch<HybridLayout>(*patch);
            auto const& rho   = ions.chargeDensity();
            layout.ghost_amr_lcl_idx(rho, [&](auto const& amr, auto const& lcl) {
                double sum = 0;
                std::array<double, 3> flux{0, 0, 0};
                for (auto& pop : ions)
                {
                    sum += pop.chargeDensity()(lcl);
                    for (std::size_t c = 0; c < 3; ++c)
                        flux[c] += pop.charge() * pop.flux()(components[c])(lcl);
                }
                bool written = std::abs(rho(lcl) - sum) > 1e-12;
                for (std::size_t c = 0; c < 3; ++c)
                {
                    double const total = ions.chargeFlux()(components[c])(lcl);
                    written            = written or std::abs(total - flux[c]) > 1e-12;
                }
                if (!written)
                    return;
                ++syncWritten;
                if (!PHARE::core::isIn(amr, finerNodes))
                    ++syncWrittenOutside;
                for (auto const& box : finerNodes)
                    if (PHARE::core::isIn(amr, box)
                        and (amr[0] == box.lower[0] or amr[0] == box.upper[0]
                             or amr[1] == box.lower[1] or amr[1] == box.upper[1]))
                        ++syncWrittenOnBoxBorder;
            });
        }
    });
    sim.advance();
    coupledStrategy(sim).setBeforeMomentRefresh({});
    ASSERT_FALSE(before.empty()) << "the hand-back did not refresh the moments of level 1";

    auto const after = level1Moments(sim);
    auto const again = level1MomentsDepositedAgain(sim, t1);

    // the cells a node gathers deposits from: [node - hi, node - lo]
    int constexpr interp = HybridLayout::options.interp_order;
    int constexpr lo = interp == 1 ? 0 : -1, hi = interp == 1 ? 1 : 2;
    auto const level1Cells = boxesOf(*level(sim, 1));
    auto const reached     = [&](auto const& node) {
        for (int i = node[0] - hi; i <= node[0] - lo; ++i)
            for (int j = node[1] - hi; j <= node[1] - lo; ++j)
                if (!PHARE::core::isIn(PHARE::core::Point<int, 2>{i, j}, level1Cells))
                    return true;
        return false;
    };

    std::size_t nReached = 0, nBoth = 0, changedElsewhere = 0, changedUnderFiner = 0;
    double borderVsAgain = 0, borderChange = 0;
    std::size_t p = 0;
    for (auto& patch : rm.enumerate(*level(sim, 1), ions))
    {
        auto const layout = PHARE::amr::layoutFromPatch<HybridLayout>(*patch);
        auto const& rho   = ions.chargeDensity();
        auto const domain = layout.AMRBoxFor(rho);
        layout.ghost_amr_lcl_idx(rho, [&](auto const& amr, auto const& lcl) {
            auto const i       = static_cast<std::size_t>(&rho(lcl) - rho.data());
            bool const reach   = reached(amr);
            bool const under   = PHARE::core::isIn(amr, finerNodes);
            bool const onPatch = PHARE::core::isIn(amr, domain);
            nReached += reach;
            nBoth += reach and under;
            for (std::size_t k = 0; k < after[p].size(); ++k)
            {
                // the charge density (0) and flux (1 to 3) the finer level's synchronization wrote
                bool const synced = (k == 0 and under) or (k >= 1 and k <= 3 and under and onPatch);
                double const now = after[p][k][i], old = before[p][k][i];
                if (reach and !synced)
                {
                    borderVsAgain = std::max(borderVsAgain, std::abs(now - again[p][k][i]));
                    borderChange  = std::max(borderChange, std::abs(now - old));
                }
                else if (now != old)
                    ++(synced ? changedUnderFiner : changedElsewhere);
            }
        });
        ++p;
    }

    std::cout << "level 1 moments, nodes the level ghost particles reach: " << nReached
              << " (also under level 2: " << nBoth << "); there, max |refreshed - deposit again| "
              << borderVsAgain << ", max change by the refresh " << borderChange
              << "; values changed under level 2: " << changedUnderFiner
              << ", elsewhere: " << changedElsewhere
              << "; nodes level 2's synchronization wrote: " << syncWritten
              << " (outside level 2's node boxes: " << syncWrittenOutside
              << ", on their border: " << syncWrittenOnBoxBorder << ")\n";
    EXPECT_GT(nReached, 0u);
    EXPECT_GT(borderChange, 0.) << "the refresh changed no moment";
    EXPECT_LT(borderVsAgain, 1e-12);
    EXPECT_EQ(changedUnderFiner, 0u);
    EXPECT_EQ(changedElsewhere, 0u);
    EXPECT_EQ(syncWrittenOutside, 0u);
    if (!finerNodes.empty())
    {
        EXPECT_GT(syncWritten, 0u);
        if (interp > 1)
        {
            EXPECT_GT(nBoth, 0u) << "no node both under level 2 and reached";
        }
    }
}


/*
 * At the end of the coarse step, level 1 holds, from the state of level 0 before the hand-back
 * corrected it, what the next step reads before any fill: the level ghosts of its B (its last
 * fill, at t1 when level 2 synchronized onto it; SolverPPC::average_ averages the B of the state,
 * ghosts included, into the B that moves the particles), and the moments of its border nodes
 * (deposited with the level ghost particles made from that state; read by the first Ohm's law
 * of the next step). After the step they are those from the corrected level 0: B and E equal to
 * a refill at t1, the moments to the deposit with the level ghost particles the next step
 * pushes (made again from the corrected state). The level ghosts of E are refilled before they
 * are read: set to NaN between the steps, the next step leaves every field and moment finite.
 * Level 2, whose fills reach level 0 where level 1 does not cover it, is regridded at t1 after
 * the hand-back here, which fills it from the corrected levels: equal to a refill at t1 too.
 */
TEST(MHDHybridThreeLevels, NextStepReadsTheLevelGhostsOfLevel1FromTheCorrectedLevel0)
{
    CoupledSimulator sim;
    auto& hyb       = *sim.getHybridModel();
    auto& rm        = *hyb.resourcesManager;
    double const t1 = sim.currentTime() + sim.timeStep();
    sim.advance();
    auto const before = nonFinite(sim);
    EXPECT_TRUE(before.empty()) << describe(before);

    for (int const ln : {1, 2})
    {
        auto const corrected = levelRefill(sim, ln, t1);
        double const staleB
            = maxDiff(saveAll(rm, *level(sim, ln), hyb.state.electromag.B), corrected.first);
        double const staleE
            = maxDiff(saveAll(rm, *level(sim, ln), hyb.state.electromag.E), corrected.second);
        std::cout << "level " << ln << " after the coarse step vs the refill from the corrected "
                  << "level 0: B " << staleB << " E " << staleE << "\n";
        EXPECT_LT(staleB, 1e-13) << "the next step reads the level ghosts of B of level " << ln
                                 << " filled before the hand-back";
        EXPECT_LT(staleE, 1e-13) << "level " << ln;
    }

    setLevel1LevelGhostsNaN(sim, hyb.state.electromag.E);
    sim.advance();
    auto const bad = nonFinite(sim);
    EXPECT_TRUE(bad.empty()) << describe(bad);
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
#ifdef PHARE_TEST_TWO_LEVELS
    // the job has no level 2: only the tests that do not need it
    ::testing::GTEST_FLAG(filter) = "MHDHybridMomentRefresh.*";
#endif
    PHARE::SamraiLifeCycle samsam(argc, argv);
    return RUN_ALL_TESTS();
}
