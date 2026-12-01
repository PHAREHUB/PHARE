#include "initializer/data_provider.hpp"

#include "core/utilities/strings.hpp"
#include "core/utilities/timestamps.hpp"

#include <dict.hpp>

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <limits>
#include <optional>
#include <random>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

using namespace PHARE::core;

TEST(ToStringExact, roundTrips)
{
    for (double const x : {0.1, 0.009000000000000001, std::nextafter(1.0, 2.0), 1e-300})
        EXPECT_EQ(std::stod(to_string_exact(x)), x);
}

TEST(DtBetween, fromZero)
{
    EXPECT_EQ(0.0 + dt_between(0.0, 0.1), 0.1);
}

TEST(DtBetween, nearbyTimes)
{
    double const t = 3.0 * 0.1;
    EXPECT_EQ(t + dt_between(t, 0.4), 0.4);
}

TEST(DtBetween, farApartTimes)
{
    double const t = 1e-20;
    EXPECT_EQ(t + dt_between(t, 0.1), 0.1);
}

TEST(DtBetween, randomPairsLandExactlyWithinAFactorTwo)
{
    std::mt19937_64 gen{42};
    std::uniform_real_distribution<double> u{0.0, 1e3};
    for (int i = 0; i < 100000; ++i)
    {
        auto const target = u(gen);
        auto const t      = std::uniform_real_distribution<double>{target / 2, target}(gen);
        if (!(target > t))
            continue;
        EXPECT_EQ(t + dt_between(t, target), target);
    }
}

TEST(DtBetween, landsExactlyOnARoundedSum)
{
    std::mt19937_64 gen{7};
    std::uniform_real_distribution<double> u{0.0, 1e3};
    for (int i = 0; i < 100000; ++i)
    {
        auto const t      = u(gen) * 1e-3;
        auto const target = t + u(gen);
        if (!(target > t))
            continue;
        EXPECT_EQ(t + dt_between(t, target), target);
    }
}

TEST(DtBetween, unreachableEndOvershootsByOneUlp)
{
    double const t      = 19.30026167262983;
    double const target = 297.62996909823011;
    auto const landed   = t + dt_between(t, target);
    EXPECT_EQ(landed, std::nextafter(target, std::numeric_limits<double>::infinity()));
}

TEST(DtBetween, randomPairsNeverLandBelowEnd)
{
    std::mt19937_64 gen{42};
    std::uniform_real_distribution<double> u{0.0, 1e3};
    auto constexpr inf = std::numeric_limits<double>::infinity();
    for (int i = 0; i < 100000; ++i)
    {
        auto const a = u(gen);
        auto const b = u(gen);
        if (a == b)
            continue;
        auto const t      = std::min(a, b);
        auto const target = std::max(a, b);
        auto const landed = t + dt_between(t, target);
        EXPECT_GE(landed, target);
        EXPECT_LE(landed, std::nextafter(target, inf));
    }
}

TEST(DtBetween, throwsWhenEndIsNotAfterStart)
{
    EXPECT_THROW(dt_between(2.0, 2.0), std::runtime_error);
}


TEST(ReachesTarget, acceptsTargetAndOneUlpAbove)
{
    auto constexpr inf = std::numeric_limits<double>::infinity();
    EXPECT_TRUE(reaches_target(0.4, 0.4));
    EXPECT_TRUE(reaches_target(std::nextafter(0.4, inf), 0.4));
}

TEST(ReachesTarget, rejectsBelowOrFurtherAbove)
{
    auto constexpr inf = std::numeric_limits<double>::infinity();
    EXPECT_FALSE(reaches_target(std::nextafter(0.4, 0.0), 0.4));
    EXPECT_FALSE(reaches_target(std::nextafter(std::nextafter(0.4, inf), inf), 0.4));
}


// The time reached is the sum of the steps and drifts from the requested times (from the 9th step
// of 0.001 on); with them on the step grid, each is due at its own step and is the one kept.
TEST(AdvancePastDue, eachRequestedTimeIsDueAtItsStepDespiteTheDrift)
{
    double constexpr dt         = 0.001;
    std::size_t constexpr steps = 100000;
    std::vector<double> requested(steps + 1);
    for (std::size_t i = 0; i <= steps; ++i)
        requested[i] = static_cast<double>(i) / 1000; // as typed: 0.009, not 9 * 0.001

    double time    = 0;
    std::size_t id = 0;
    bool drifted   = false;
    for (std::size_t step = 0; step <= steps; ++step)
    {
        if (step > 0)
            time += dt;
        drifted = drifted or time != requested[step];
        std::optional<double> nearest;
        ASSERT_TRUE(advance_past_due(requested, id, time, dt, /*on_step_grid=*/true, &nearest))
            << "step " << step;
        ASSERT_EQ(id, step + 1) << "step " << step;
        ASSERT_EQ(*nearest, requested[step]) << "step " << step;
    }
    EXPECT_TRUE(drifted);
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
