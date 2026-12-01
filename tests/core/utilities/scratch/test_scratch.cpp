#include "gtest/gtest.h"

#include "core/utilities/scratch.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <memory>
#include <numeric>
#include <thread>
#include <vector>

using namespace PHARE::core;


TEST(Scratch, hasTheRequestedSize)
{
    Scratch<double> scratch{7};
    EXPECT_EQ(scratch.size(), 7u);
    EXPECT_EQ(scratch.span().size(), 7u);
    EXPECT_EQ(scratch.span().data(), scratch.data());
    EXPECT_NE(scratch.data(), nullptr);
}


TEST(Scratch, nestedHandlesGetDistinctStorage)
{
    Scratch<double> outer{10};
    Scratch<double> inner{10};

    EXPECT_NE(outer.data(), inner.data());

    std::ranges::fill(outer.span(), 1.);
    std::ranges::fill(inner.span(), 2.);
    EXPECT_TRUE(std::ranges::all_of(outer.span(), [](auto const v) { return v == 1.; }));
    EXPECT_TRUE(std::ranges::all_of(inner.span(), [](auto const v) { return v == 2.; }));
}


TEST(Scratch, outerContentSurvivesInnerAcquisitionsAppendingBuffers)
{
    clean_scratch<double>();
    ASSERT_EQ(scratch_capacity<double>(), 0u);

    Scratch<double> outer{100};
    auto* const outerData = outer.data();
    std::iota(outer.span().begin(), outer.span().end(), 0.);

    std::size_t const nested = 64;
    std::vector<std::unique_ptr<Scratch<double>>> inner;
    for (std::size_t i = 0; i < nested; ++i)
    {
        inner.push_back(std::make_unique<Scratch<double>>(100));
        std::ranges::fill(inner.back()->span(), -1.);
    }
    EXPECT_EQ(scratch_capacity<double>(), (nested + 1) * 100);

    EXPECT_EQ(outer.data(), outerData);
    for (std::size_t i = 0; i < outer.size(); ++i)
        EXPECT_EQ(outer.data()[i], static_cast<double>(i));
}


TEST(Scratch, releasedBufferIsReusedByTheNextAcquisition)
{
    clean_scratch<double>();

    Scratch<double> outer{50};
    double* released = nullptr;
    {
        Scratch<double> inner{100};
        released = inner.data();
    }
    Scratch<double> next{100};

    EXPECT_EQ(next.data(), released);
    EXPECT_NE(next.data(), outer.data());
    EXPECT_EQ(scratch_capacity<double>(), 150u);
}


TEST(Scratch, eachTypeHasItsOwnPool)
{
    clean_scratch<double, float, int, std::size_t>();
    {
        Scratch<double> doubles{100};
    }
    Scratch<float> floats{200};
    Scratch<int> ints{300};

    EXPECT_EQ(scratch_capacity<double>(), 100u);
    EXPECT_EQ(scratch_capacity<float>(), 200u);
    EXPECT_EQ(scratch_capacity<int>(), 300u);
    EXPECT_EQ(scratch_capacity<std::size_t>(), 0u);

    std::ranges::fill(floats.span(), 2.f);
    std::ranges::fill(ints.span(), -1);
    EXPECT_TRUE(std::ranges::all_of(floats.span(), [](auto const v) { return v == 2.f; }));
    EXPECT_TRUE(std::ranges::all_of(ints.span(), [](auto const v) { return v == -1; }));
}


TEST(Scratch, takesAFreeBufferBigEnoughBeforeGrowingASmallerOne)
{
    clean_scratch<double>();

    double* large = nullptr;
    {
        Scratch<double> small{10};
        Scratch<double> big{1000};
        large = big.data();
    }

    Scratch<double> scratch{500};

    EXPECT_EQ(scratch.data(), large);
    EXPECT_EQ(scratch.size(), 500u);
    EXPECT_EQ(scratch_capacity<double>(), 1010u);
}


TEST(Scratch, growsWhenTheFreeBufferIsTooSmall)
{
    clean_scratch<double>();
    {
        Scratch<double> small{10};
    }
    Scratch<double> large{1000};

    EXPECT_EQ(large.size(), 1000u);
    EXPECT_EQ(scratch_capacity<double>(), 1000u);
    std::ranges::fill(large.span(), 3.);
    EXPECT_EQ(large.data()[999], 3.);
}


TEST(Scratch, isNotReallocatedBySmallerRequestsInBetweenLargeOnes)
{
    clean_scratch<double>();

    double* large = nullptr;
    {
        Scratch<double> scratch{1000};
        large = scratch.data();
    }

    for (std::size_t i = 0; i < 100; ++i)
    {
        Scratch<double> scratch{10};
        EXPECT_EQ(scratch.data(), large);
        EXPECT_EQ(scratch.size(), 10u);
    }

    Scratch<double> scratch{1000};
    EXPECT_EQ(scratch.data(), large);
    EXPECT_EQ(scratch.size(), 1000u);
    EXPECT_EQ(scratch_capacity<double>(), 1000u);
}


TEST(Scratch, cleanFreesUnusedBuffersAndLeavesHeldOnesIntact)
{
    clean_scratch<double>();
    ASSERT_EQ(scratch_capacity<double>(), 0u);
    {
        Scratch<double> first{100};
        Scratch<double> held{200};
        auto* const heldData = held.data();
        std::iota(held.span().begin(), held.span().end(), 0.);
        {
            Scratch<double> third{5000};
        }
        EXPECT_EQ(scratch_capacity<double>(), 5300u);

        clean_scratch<double>();
        EXPECT_EQ(scratch_capacity<double>(), 300u);

        Scratch<double> fourth{400};
        EXPECT_EQ(scratch_capacity<double>(), 700u);

        EXPECT_EQ(held.data(), heldData);
        for (std::size_t i = 0; i < held.size(); ++i)
            EXPECT_EQ(held.data()[i], static_cast<double>(i));
    }
    EXPECT_EQ(scratch_capacity<double>(), 700u);

    clean_scratch<double>();
    EXPECT_EQ(scratch_capacity<double>(), 0u);
}


TEST(Scratch, cleanFreesThePoolsOfTheGivenTypesOnly)
{
    {
        Scratch<double> doubles{10};
        Scratch<float> floats{20};
        Scratch<int> ints{30};
        Scratch<std::size_t> sizes{40};
    }

    clean_scratch<double, float, int>();

    EXPECT_EQ(scratch_capacity<double>(), 0u);
    EXPECT_EQ(scratch_capacity<float>(), 0u);
    EXPECT_EQ(scratch_capacity<int>(), 0u);
    EXPECT_EQ(scratch_capacity<std::size_t>(), 40u);

    clean_scratch<std::size_t>();
    EXPECT_EQ(scratch_capacity<std::size_t>(), 0u);
}


TEST(Scratch, holdsAnyDefaultConstructibleType)
{
    using Vector = std::array<double, 3>;

    Scratch<Vector> vectors{5};
    for (std::size_t i = 0; i < vectors.size(); ++i)
        vectors.data()[i] = {1. * i, 2. * i, 3. * i};

    EXPECT_EQ(vectors.data()[4][2], 12.);
    EXPECT_EQ(scratch_capacity<Vector>(), 5u);
}


TEST(Scratch, eachThreadHasItsOwnPool)
{
    clean_scratch<double>();
    Scratch<double> held{100};

    std::size_t otherCapacityBefore = 1;
    std::size_t otherCapacityAfter  = 0;
    double* otherData               = nullptr;
    std::thread{[&] {
        otherCapacityBefore = scratch_capacity<double>();
        Scratch<double> other{30};
        otherData          = other.data();
        otherCapacityAfter = scratch_capacity<double>();
    }}.join();

    EXPECT_EQ(otherCapacityBefore, 0u);
    EXPECT_EQ(otherCapacityAfter, 30u);
    EXPECT_NE(otherData, held.data());
    EXPECT_EQ(scratch_capacity<double>(), 100u);
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
