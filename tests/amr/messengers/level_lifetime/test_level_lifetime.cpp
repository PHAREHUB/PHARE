#include "simulator/simulator_def.hpp"

#include "tests/amr/test_hierarchy_fixtures.hpp"

#include "gtest/gtest.h"

#include <memory>
#include <string>
#include <vector>

/*
 * A schedule holds its levels strongly: a messenger that keeps the schedules of a level SAMRAI
 * removed keeps that level, and all its patch data, allocated (#1633).
 */

namespace PHARE::amr
{

struct LevelLifetimeTest : public ::testing::Test
{
    AfullHybridBasicHierarchy<SimOpts{.dimension = 1, .interp_order = 1}> fixture{
        "inputs/1d_config.txt", /*ppc*/ 1};
};

TEST_F(LevelLifetimeTest, removedLevelIsFreed)
{
    auto& hierarchy = this->fixture.basicHierarchy->hierarchy();
    ASSERT_EQ(hierarchy->getFinestLevelNumber(), 1);

    auto const& strategy = *this->fixture.strategy;
    ASSERT_FALSE(strategy.cachesHolding(1).empty());

    std::weak_ptr<SAMRAI::hier::PatchLevel> const removed = hierarchy->getPatchLevel(1);
    hierarchy->removePatchLevel(1);
    ASSERT_FALSE(removed.expired()); // the messenger's level 1 schedules still hold it

    this->fixture.tagStrat->resetHierarchyConfiguration(hierarchy, 0, 0);
    EXPECT_EQ(strategy.cachesHolding(1), std::vector<std::string>{});
    EXPECT_TRUE(removed.expired());
}

} // namespace PHARE::amr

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
