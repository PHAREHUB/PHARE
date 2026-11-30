#include "core/utilities/timestamps.hpp"
#include "core/utilities/strings.hpp"

#include "gtest/gtest.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <tuple>

using namespace PHARE::core;

TEST(TimeStampers, countTheirSteps)
{
    ConstantTimeStamper constant{0.1};
    KahanTimeStamper kahan{0.1};
    constant += 0.1;
    constant += 0.1;
    kahan += 0.1;
    EXPECT_EQ(constant.steps(), 2u);
    EXPECT_EQ(kahan.steps(), 1u);
}

TEST(TimeStamperFactory, constantModeNeedsTheStepCount)
{
    PHARE::initializer::PHAREDict dict;
    dict["time_step"]["value"] = 0.1;
    EXPECT_THROW(std::ignore = TimeStamperFactory::create(dict), std::runtime_error);
    dict["time_step_nbr"] = 3;
    EXPECT_NO_THROW(std::ignore = TimeStamperFactory::create(dict));
}

TEST(ToStringExact, roundTrips)
{
    for (double const x : {0.1, 0.009000000000000001, std::nextafter(1.0, 2.0), 1e-300})
        EXPECT_EQ(std::stod(to_string_exact(x)), x);
}

TEST(KahanTimeStamper, accumulatesConstantDt)
{
    KahanTimeStamper stamper{0.1};

    EXPECT_DOUBLE_EQ(stamper += 0.1, 0.1);
    EXPECT_DOUBLE_EQ(stamper += 0.1, 0.2);
    EXPECT_DOUBLE_EQ(stamper += 0.1, 0.3);
}

TEST(KahanTimeStamper, staysContinuousWhenDtChanges)
{
    KahanTimeStamper stamper{0.1};

    EXPECT_DOUBLE_EQ(stamper += 0.1, 0.1);
    EXPECT_DOUBLE_EQ(stamper += 0.1, 0.2);

    // dt grows: the accumulated time must keep advancing from where it left off, not reset
    EXPECT_DOUBLE_EQ(stamper += 0.2, 0.4);
    EXPECT_DOUBLE_EQ(stamper += 0.2, 0.6);

    // dt shrinks again
    EXPECT_DOUBLE_EQ(stamper += 0.05, 0.65);
    EXPECT_DOUBLE_EQ(stamper += 0.05, 0.7);
}

TEST(KahanTimeStamper, seedsFromANonZeroInitTime)
{
    // this is the restart case when the restart file saved no stamper state: the stamper counts
    // from the restored time
    KahanTimeStamper stamper{0.1, /*init_time=*/5.0};

    EXPECT_DOUBLE_EQ(stamper += 0.1, 5.1);
    EXPECT_DOUBLE_EQ(stamper += 0.1, 5.2);
}


// a run takes n steps, saves its stamper, and a second stamper resumes from that state at the
// time the first one reached: both must then give the same doubles, step after step
template<typename Stamper>
void expect_resumed_times_equal_continuous_ones(double const dt, std::size_t const n_before,
                                                std::size_t const n_after)
{
    Stamper continuous{dt};
    double restored_time = 0;
    for (std::size_t i = 0; i < n_before; ++i)
        restored_time = (continuous += dt);

    Stamper resumed{dt, restored_time};
    ASSERT_TRUE(resumed.resume(continuous.state(), restored_time));

    for (std::size_t i = 0; i < n_after; ++i)
        EXPECT_EQ(resumed += dt, continuous += dt) << "step " << n_before + i + 1;
    EXPECT_EQ(resumed.steps(), n_after);
}

TEST(ConstantTimeStamper, resumedGivesTheContinuousTimes)
{
    // 0.01 * 251 != 2.5 + 0.01: counting from the restored time would part at the first step
    expect_resumed_times_equal_continuous_ones<ConstantTimeStamper>(0.01, 250, 250);
    expect_resumed_times_equal_continuous_ones<ConstantTimeStamper>(0.001, 9, 12);
}

TEST(KahanTimeStamper, resumedGivesTheContinuousTimes)
{
    expect_resumed_times_equal_continuous_ones<KahanTimeStamper>(0.01, 250, 250);
}

TEST(ConstantTimeStamper, countsFromTheRestoredTimeWithoutAMatchingState)
{
    ConstantTimeStamper continuous{0.01};
    for (int i = 0; i < 250; ++i)
        continuous += 0.01;

    // a new dt: the saved steps do not apply
    ConstantTimeStamper newDt{0.05, 2.5};
    EXPECT_FALSE(newDt.resume(continuous.state(), 2.5));
    EXPECT_EQ(newDt += 0.05, 2.5 + 0.05 * 1);

    // a restored time the saved state does not reach
    ConstantTimeStamper elsewhere{0.01, 3.0};
    EXPECT_FALSE(elsewhere.resume(continuous.state(), 3.0));
    EXPECT_EQ(elsewhere += 0.01, 3.0 + 0.01 * 1);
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


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
