#include "amr/utilities/cheapest_coarse_step.hpp"

#include "gtest/gtest.h"

#include <vector>

using namespace PHARE::amr;


TEST(CheapestCoarseStep, isTheStableDtOfASingleLevel)
{
    EXPECT_EQ(cheapestCoarseStep({{.stableDt = 0.3, .nbrCells = 10}}), 0.3);
}


TEST(CheapestCoarseStep, avoidsAThirdFineStepForAnExcessOfAFewPercent)
{
    std::vector<SteppedLevel> const levels{{.stableDt = 1., .nbrCells = 100},
                                           {.stableDt = 0.49, .nbrCells = 100}};

    EXPECT_DOUBLE_EQ(cellUpdatesPerTime(1., levels), 100 + 3 * 100);
    EXPECT_DOUBLE_EQ(cellUpdatesPerTime(0.98, levels), (100 + 2 * 100) / 0.98);
    EXPECT_DOUBLE_EQ(cheapestCoarseStep(levels), 0.98);
}


TEST(CheapestCoarseStep, keepsTheStableDtWhenTheFineLevelIsTooSmallToMatter)
{
    // 1003 cell updates per unit of time at 1, 1002 / 0.7 = 1431 at 0.7
    EXPECT_EQ(
        cheapestCoarseStep({{.stableDt = 1., .nbrCells = 1000}, {.stableDt = 0.35, .nbrCells = 1}}),
        1.);
}


TEST(CheapestCoarseStep, countsTheStepsThatSamraiAddsToALevelItMayRegrid)
{
    std::vector<SteppedLevel> const levels{
        {.stableDt = 1., .nbrCells = 100},
        {.stableDt = 0.4, .nbrCells = 100, .stepsMultipleOf = 2}};

    EXPECT_DOUBLE_EQ(cellUpdatesPerTime(1., levels), 100 + 4 * 100);
    EXPECT_DOUBLE_EQ(cheapestCoarseStep(levels), 0.8); // 300 / 0.8 = 375
}


TEST(CheapestCoarseStep, halvesTheStepsOfTwoLevelsOfAMagnetosphere)
{
    std::vector<SteppedLevel> const levels{
        {.stableDt = 0.0311, .nbrCells = 229e3},
        {.stableDt = 0.00896, .nbrCells = 229e3, .stepsMultipleOf = 2},
        {.stableDt = 0.00387, .nbrCells = 662e3, .stepsMultipleOf = 2},
        {.stableDt = 0.00194, .nbrCells = 770e3, .stepsMultipleOf = 2},
        {.stableDt = 0.00098, .nbrCells = 233e3}};

    // 0.0311 / 4 is just above 2 x 0.00387: 4 steps of level 2, each with 2 steps of level 3
    EXPECT_DOUBLE_EQ(cellUpdatesPerTime(0.0311, levels),
                     (229e3 + 4 * 229e3 + 16 * 662e3 + 32 * 770e3 + 32 * 233e3) / 0.0311);

    auto const cheapest = cheapestCoarseStep(levels);
    EXPECT_DOUBLE_EQ(cheapest, 8 * 0.00387);
    EXPECT_DOUBLE_EQ(cellUpdatesPerTime(cheapest, levels),
                     (229e3 + 4 * 229e3 + 8 * 662e3 + 16 * 770e3 + 32 * 233e3) / cheapest);
}


TEST(CheapestCoarseStep, isBeatenByNoOtherStep)
{
    std::vector<SteppedLevel> const levels{{.stableDt = 1., .nbrCells = 30},
                                           {.stableDt = 0.37, .nbrCells = 50, .stepsMultipleOf = 2},
                                           {.stableDt = 0.13, .nbrCells = 200},
                                           {.stableDt = 0.061, .nbrCells = 90}};

    auto const lowestCost = cellUpdatesPerTime(cheapestCoarseStep(levels), levels);

    int constexpr samples = 100'000;
    for (int i = 1; i <= samples; ++i)
        ASSERT_LE(lowestCost, cellUpdatesPerTime(static_cast<double>(i) / samples, levels)) << i;
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
