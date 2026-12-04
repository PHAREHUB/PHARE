#include "phare_mpi.hpp" // IWYU pragma: keep

#include "amr/samrai.hpp"
#include "amr/wrappers/hierarchy.hpp"
#include "amr/wrappers/integrator.hpp"

#include "tests/simulator/per_test.hpp"

#include <SAMRAI/hier/PatchLevel.h>
#include <SAMRAI/mesh/GriddingAlgorithmStrategy.h>
#include <SAMRAI/mesh/TagAndInitializeStrategy.h>

#include <gtest/gtest.h>

#include <memory>
#include <string>
#include <vector>

/*
 * A SAMRAI schedule holds the levels it was built on. When the tags no longer ask for the finest
 * level, SAMRAI removes it and then calls resetHierarchyConfiguration up to the new finest level:
 * the messengers must drop the schedules of the removed level, or they keep it alive, with all its
 * data, until a new level takes its number.
 */

#if PHARE_TEST_MHD
using Simulator    = SimulatorTestParam<SimOpts{2, 0, 0, MHDOpts::ReconstructionType::WENOZ,
                                             MHDOpts::SlopeLimiterType::None,
                                             MHDOpts::RiemannSolverType::Rusanov}>;
auto constexpr job = "job_mhd";
#else
using Simulator    = SimulatorTestParam<SimOpts{1, 1, 2}>;
auto constexpr job = "job_hybrid";
#endif


TEST(LevelRelease, removedLevelIsReleased)
{
    Simulator sim{job};
    auto& hierarchy = *sim.hierarchy;
    ASSERT_EQ(hierarchy.getFinestLevelNumber(), 2);
    sim.advance();

    std::weak_ptr<SAMRAI::hier::PatchLevel> const removed = hierarchy.getPatchLevel(2);

    // what SAMRAI does when the tags no longer ask for level 2
    auto const& gridding = sim.integrator_->griddingAlgorithm();
    hierarchy.removePatchLevel(2);
    gridding->getTagAndInitializeStrategy()->resetHierarchyConfiguration(sim.hierarchy, 0, 1);
    EXPECT_TRUE(removed.expired());

    // level 2 comes back and the run goes on
    std::vector<int> const tagBuffer(hierarchy.getMaxNumberOfLevels(), 1);
    gridding->regridAllFinerLevels(1, tagBuffer, 0, sim.currentTime());
    ASSERT_EQ(hierarchy.getFinestLevelNumber(), 2);
    sim.advance();
}



int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    PHARE::SamraiLifeCycle samsam(argc, argv);
    return RUN_ALL_TESTS();
}
