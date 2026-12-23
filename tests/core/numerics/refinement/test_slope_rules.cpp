#include "core/numerics/refinement/slope_rules.hpp"

#include "gtest/gtest.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

using namespace PHARE::core::refinement;

namespace
{
// five coarse values u[-2..+2] (anchor u[0]) and the expected slope
struct Row
{
    std::array<double, 5> u;
    double slope;
};

template<SlopeRule Rule>
double slopeOf(std::array<double, 5> const& u, double param = Rule::defaultParam)
{
    std::array<double, 2 * Rule::width + 1> line{};
    std::copy_n(u.begin() + 2 - Rule::width, line.size(), line.begin());
    return Rule::slope(line, unlimitedSlope<Rule::order>(u), param);
}

double scaleOf(std::array<double, 5> const& u)
{
    return std::abs(*std::ranges::max_element(u, {}, [](double x) { return std::abs(x); }));
}

double monotonizedCentralOf(std::array<double, 5> const& u)
{
    return monotonizedCentral(u[2] - u[1], unlimitedSlope<2>(u), u[3] - u[2]);
}

// The tabulated slopes are the rules' formulas evaluated independently of this code. Tolerance
// 1e-14 relative to the data: that evaluation reaches the slope through other round-off paths.
template<SlopeRule Rule>
void expectTable(std::vector<Row> const& rows, double param = Rule::defaultParam)
{
    for (auto const& row : rows)
        EXPECT_NEAR(slopeOf<Rule>(row.u, param), row.slope,
                    1e-14 * std::max(std::abs(row.slope), scaleOf(row.u)))
            << "u = {" << row.u[0] << ", " << row.u[1] << ", " << row.u[2] << ", " << row.u[3]
            << ", " << row.u[4] << "}";
}

std::array<double, 5> linear(double a, double b)
{
    return {a - 2 * b, a - b, a, a + b, a + 2 * b};
}
} // namespace


TEST(SlopeRules, LinearDataGivesTheUnlimitedSlope)
{
    for (auto const& [a, b] : std::vector<std::pair<double, double>>{
             {1., 0.25}, {-3., 0.7}, {10., -2.}, {0., 1e-3}, {1e5, 3.}})
    {
        auto const u   = linear(a, b);
        auto const s   = unlimitedSlope<2>(u);
        auto const tol = 1e-14 * std::max(std::abs(s), scaleOf(u));
        EXPECT_NEAR(monotonizedCentralOf(u), s, tol);
        EXPECT_NEAR(slopeOf<MCGateRule>(u), s, tol);
        EXPECT_NEAR(slopeOf<MCGateRule>(u, 0.), s, tol);
        EXPECT_NEAR(unlimitedSlope<4>(u), s, tol);
        EXPECT_NEAR(slopeOf<WENOAORule>(u), s, tol);
    }
}


TEST(SlopeRules, MonotonizedCentralIsZeroAtAnExtremum)
{
    for (auto const& u : std::vector<std::array<double, 5>>{
             {0., 1., 2., 1.5, 0.}, {3., 2., 1., 1.2, 5.}, {0., 1., 1., 0., 0.}})
        EXPECT_EQ(monotonizedCentralOf(u), 0.);
}


TEST(SlopeRules, MCGateKeepsTheUnlimitedSlopeBelowTheDistanceThreshold)
{
    // D- = 0.1, D+ = 0.4: unlimited 0.25, MC 0.2; |unlimited|/4 = 0.0625 = param |u0| at
    // param = 0.015625
    std::array<double, 5> const u{3.5, 3.9, 4., 4.4, 4.6};
    double const s = unlimitedSlope<2>(u), mc = monotonizedCentralOf(u);
    ASSERT_NEAR(mc, 0.2, 1e-14);
    EXPECT_EQ(slopeOf<MCGateRule>(u, 0.0625 / 4. * 1.001), s);
    EXPECT_EQ(slopeOf<MCGateRule>(u, 0.0625 / 4. * 0.999), mc);

    // extremum: the monotonized central slope is 0, the open gate keeps the unlimited slope
    std::array<double, 5> const e{1., 1.1, 1.5, 1.4, 1.2};
    EXPECT_EQ(slopeOf<MCGateRule>(e, 0.05), unlimitedSlope<2>(e));
    EXPECT_EQ(slopeOf<MCGateRule>(e, 0.0125), 0.);
}


TEST(SlopeRules, MonotonizedCentralMatchesTheReference)
{
    std::vector<Row> const rows{
        {{0.29999999999999999, 1, 1.25, 2, 2.2000000000000002}, 0.5},
        {{2, 1.7, 1, 0.90000000000000002, 0.20000000000000001}, -0.19999999999999996},
        {{1, 1.1000000000000001, 1.5, 1.3999999999999999, 1.2}, 0},
        {{0.10000000000000001, 0.20000000000000001, 0.40000000000000002, 1.5, 3},
         0.40000000000000002},
        {{5, 4, 3.8999999999999999, 3.8500000000000001, 1}, -0.074999999999999956},
        {{-1, -0.5, 0.25, 0.29999999999999999, 2}, 0.099999999999999978},
        {{1, 1, 1, 2, 2}, 0},
        {{0.20000000000000001, -0.29999999999999999, 0.69999999999999996, 0.75,
          -1.1000000000000001},
         0.10000000000000009},
        {{3.5, 3.8999999999999999, 4, 4.4000000000000004, 4.5999999999999996}, 0.20000000000000018},
    };
    for (auto const& row : rows)
        EXPECT_NEAR(monotonizedCentralOf(row.u), row.slope,
                    1e-14 * std::max(std::abs(row.slope), scaleOf(row.u)));
}

TEST(SlopeRules, MCGateMatchesTheReference)
{
    expectTable<MCGateRule>(
        {
            {{0.29999999999999999, 1, 1.25, 2, 2.2000000000000002}, 0.5},
            {{2, 1.7, 1, 0.90000000000000002, 0.20000000000000001}, -0.19999999999999996},
            {{1, 1.1000000000000001, 1.5, 1.3999999999999999, 1.2}, 0.14999999999999991},
            {{0.10000000000000001, 0.20000000000000001, 0.40000000000000002, 1.5, 3},
             0.40000000000000002},
            {{5, 4, 3.8999999999999999, 3.8500000000000001, 1}, -0.074999999999999956},
            {{-1, -0.5, 0.25, 0.29999999999999999, 2}, 0.099999999999999978},
            {{1, 1, 1, 2, 2}, 0},
            {{0.20000000000000001, -0.29999999999999999, 0.69999999999999996, 0.75,
              -1.1000000000000001},
             0.10000000000000009},
            {{3.5, 3.8999999999999999, 4, 4.4000000000000004, 4.5999999999999996},
             0.25000000000000022},
        },
        0.05);
    expectTable<MCGateRule>(
        {
            {{0.29999999999999999, 1, 1.25, 2, 2.2000000000000002}, 0.5},
            {{2, 1.7, 1, 0.90000000000000002, 0.20000000000000001}, -0.19999999999999996},
            {{1, 1.1000000000000001, 1.5, 1.3999999999999999, 1.2}, 0},
            {{0.10000000000000001, 0.20000000000000001, 0.40000000000000002, 1.5, 3},
             0.40000000000000002},
            {{5, 4, 3.8999999999999999, 3.8500000000000001, 1}, -0.074999999999999956},
            {{-1, -0.5, 0.25, 0.29999999999999999, 2}, 0.099999999999999978},
            {{1, 1, 1, 2, 2}, 0},
            {{0.20000000000000001, -0.29999999999999999, 0.69999999999999996, 0.75,
              -1.1000000000000001},
             0.10000000000000009},
            {{3.5, 3.8999999999999999, 4, 4.4000000000000004, 4.5999999999999996},
             0.20000000000000018},
        },
        0.0125);
}

// tabulated from the polynomials of the stencils (integrals and derivatives in exact rationals)
TEST(SlopeRules, WENOAOMatchesTheReference)
{
    expectTable<WENOAORule>({
        {{0.29999999999999999, 1, 1.25, 2, 2.2000000000000002}, 0.36580526521613349},
        {{2, 1.7, 1, 0.90000000000000002, 0.20000000000000001}, -0.34227810576093304},
        {{1, 1.1000000000000001, 1.5, 1.3999999999999999, 1.2}, -0.042930749608262646},
        {{0.10000000000000001, 0.20000000000000001, 0.40000000000000002, 1.5, 3},
         0.30071044728034257},
        {{5, 4, 3.8999999999999999, 3.8500000000000001, 1}, -0.074989071447235697},
        {{-1, -0.5, 0.25, 0.29999999999999999, 2}, 0.41694529105987255},
        {{1, 1, 1, 2, 2}, 4.1119241011521619e-56},
        {{0.20000000000000001, -0.29999999999999999, 0.69999999999999996, 0.75,
          -1.1000000000000001},
         0.70073088226940861},
        {{3.5, 3.8999999999999999, 4, 4.4000000000000004, 4.5999999999999996}, 0.20606048817380501},
    });
}


TEST(SlopeRules, WENOAODoesNotDependOnTheUnitsAndMirrors)
{
    std::array<double, 5> const u{1., 1.1, 1.5, 3.4, 3.2};
    double const s = slopeOf<WENOAORule>(u);
    ASSERT_GT(std::abs(s - unlimitedSlope<4>(u)), 0.1) << "the data must exercise the limiter";

    for (double const unit : {1e-12, 1e-3, 1e8})
    {
        auto scaled = u;
        for (auto& v : scaled)
            v *= unit;
        EXPECT_NEAR(slopeOf<WENOAORule>(scaled), unit * s, 1e-13 * unit * scaleOf(u));
    }

    auto mirrored = u;
    std::ranges::reverse(mirrored);
    EXPECT_NEAR(slopeOf<WENOAORule>(mirrored), -s, 1e-14 * scaleOf(u));
}


// a step next to or inside the 5-cell stencil: the children stay between the two states, where the
// unlimited slope overshoots
TEST(SlopeRules, WENOAODoesNotOvershootAStep)
{
    double overshoot = 0.;
    for (auto const& [low, high] :
         std::vector<std::pair<double, double>>{{0., 1.}, {0.1, 10.}, {1., 1.5}})
        for (std::size_t first = 1; first < 5; ++first)
        {
            std::array<double, 5> u{};
            for (std::size_t i = 0; i < 5; ++i)
                u[i] = i < first ? low : high;
            double const tol = 1e-12 * high;
            for (double const sigma : {-1., 1.})
            {
                double const child = u[2] + sigma * slopeOf<WENOAORule>(u) / 4.;
                EXPECT_GE(child, low - tol) << "first " << first;
                EXPECT_LE(child, high + tol) << "first " << first;
                double const unlimited = u[2] + sigma * unlimitedSlope<4>(u) / 4.;
                overshoot              = std::max({overshoot, low - unlimited, unlimited - high});
            }
        }
    EXPECT_GT(overshoot, 0.1);
}


// cell averages of sin on a smooth stretch: the blend differs from the unlimited slope by a term
// smaller than the error of the refinement, so the ratio to dx^5 does not grow
TEST(SlopeRules, WENOAOKeepsTheOrderOfTheUnlimitedSlope)
{
    auto const error = [](double const dx) {
        auto const average
            = [&](double const a, double const b) { return (std::cos(a) - std::cos(b)) / (b - a); };
        double worst = 0.;
        for (double x = 0.; x < 6.3; x += 0.05)
        {
            std::array<double, 5> u{};
            for (int k = -2; k <= 2; ++k)
                u[k + 2] = 2. + average(x + k * dx, x + (k + 1) * dx);
            double const child = 2. + average(x + dx / 2., x + dx);
            worst = std::max(worst, std::abs(u[2] + slopeOf<WENOAORule>(u) / 4. - child));
        }
        return worst;
    };
    double const order = std::log2(error(0.05) / error(0.025));
    EXPECT_GT(order, 4.7);
}


TEST(SlopeRules, RuleDescriptors)
{
    EXPECT_EQ(MCGateRule::order, 2u);
    EXPECT_TRUE(MCGateRule::hasParameter);
    EXPECT_EQ(WENOAORule::order, 4u);
    EXPECT_EQ(WENOAORule::width, 2);
    EXPECT_FALSE(WENOAORule::hasParameter);
    EXPECT_EQ(MCGateRule::defaultParam, 0.06);
    EXPECT_EQ(MCGateRule::width, 1);
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
