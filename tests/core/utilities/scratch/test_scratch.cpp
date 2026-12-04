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


template<typename T>
bool keeps_free_buffers()
{
    return std::ranges::any_of(detail::scratch_pool<T>,
                               [](auto const& buffer) { return !buffer.held && buffer.data; });
}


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
}


TEST(Scratch, eachTypeHasItsOwnPool)
{
    Scratch<double> doubles{100};
    Scratch<float> floats{200};
    Scratch<int> ints{300};

    std::ranges::fill(doubles.span(), 1.);
    std::ranges::fill(floats.span(), 2.f);
    std::ranges::fill(ints.span(), -1);
    EXPECT_TRUE(std::ranges::all_of(doubles.span(), [](auto const v) { return v == 1.; }));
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
}


TEST(Scratch, growsWhenTheFreeBufferIsTooSmall)
{
    clean_scratch<double>();
    {
        Scratch<double> small{10};
    }
    Scratch<double> large{1000};

    EXPECT_EQ(large.size(), 1000u);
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
}


TEST(Scratch, cleanFreesUnusedBuffersAndLeavesHeldOnesIntact)
{
    {
        Scratch<double> first{100};
        Scratch<double> held{200};
        auto* const heldData = held.data();
        std::iota(held.span().begin(), held.span().end(), 0.);
        {
            Scratch<double> third{5000};
        }
        EXPECT_TRUE(keeps_free_buffers<double>());

        clean_scratch<double>();
        EXPECT_FALSE(keeps_free_buffers<double>());

        Scratch<double> fourth{400};

        EXPECT_EQ(held.data(), heldData);
        for (std::size_t i = 0; i < held.size(); ++i)
            EXPECT_EQ(held.data()[i], static_cast<double>(i));
    }
    EXPECT_TRUE(keeps_free_buffers<double>());

    clean_scratch<double>();
    EXPECT_FALSE(keeps_free_buffers<double>());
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

    EXPECT_FALSE(keeps_free_buffers<double>());
    EXPECT_FALSE(keeps_free_buffers<float>());
    EXPECT_FALSE(keeps_free_buffers<int>());
    EXPECT_TRUE(keeps_free_buffers<std::size_t>());

    clean_scratch<std::size_t>();
    EXPECT_FALSE(keeps_free_buffers<std::size_t>());
}


TEST(Scratch, holdsAnyDefaultConstructibleType)
{
    using Vector = std::array<double, 3>;

    Scratch<Vector> vectors{5};
    for (std::size_t i = 0; i < vectors.size(); ++i)
        vectors.data()[i] = {1. * i, 2. * i, 3. * i};

    EXPECT_EQ(vectors.data()[4][2], 12.);
}


TEST(Scratch, eachThreadHasItsOwnPool)
{
    Scratch<double> held{100};

    bool otherPoolStartsEmpty = false;
    double* otherData         = nullptr;
    std::thread{[&] {
        otherPoolStartsEmpty = detail::scratch_pool<double>.empty();
        Scratch<double> other{30};
        otherData = other.data();
    }}.join();

    EXPECT_TRUE(otherPoolStartsEmpty);
    EXPECT_NE(otherData, held.data());
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
