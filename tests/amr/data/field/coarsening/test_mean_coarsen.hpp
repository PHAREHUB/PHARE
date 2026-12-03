#ifndef PHARE_TEST_MEAN_COARSEN_HPP
#define PHARE_TEST_MEAN_COARSEN_HPP

#include "amr/data/field/coarsening/mean_field_coarsener.hpp"
#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/utilities/point/point.hpp"

#include "gtest/gtest.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

namespace PHARE::amr::test
{
template<std::size_t dim>
struct MeanTestField
{
    static constexpr int n = 8;

    MeanTestField()
        : data(static_cast<std::size_t>(std::pow(n, dim)), 0.)
    {
    }

    int physicalQuantity() const { return 0; }

    template<typename... Is>
    double& operator()(Is... is)
    {
        return data[flat(is...)];
    }

    template<typename... Is>
    double const& operator()(Is... is) const
    {
        return data[flat(is...)];
    }

    template<typename... Is>
    std::size_t flat(Is... is) const
    {
        std::array<int, dim> idx{is...};
        std::size_t f = 0;
        for (auto i : idx)
            f = f * n + i;
        return f;
    }

    std::vector<double> data;
};

inline double nonLinear(int i, int j, int k)
{
    return 1. + i * i + 0.3 * j * j * j + 0.07 * k * k * k * k + 0.11 * i * j + 0.013 * j * k;
}

template<std::size_t dim>
void fillFine(MeanTestField<dim>& fine)
{
    for (int i = 0; i < MeanTestField<dim>::n; ++i)
    {
        if constexpr (dim == 1)
            fine(i) = nonLinear(i, 0, 0);
        else
            for (int j = 0; j < MeanTestField<dim>::n; ++j)
            {
                if constexpr (dim == 2)
                    fine(i, j) = nonLinear(i, j, 0);
                else
                    for (int k = 0; k < MeanTestField<dim>::n; ++k)
                        fine(i, j, k) = nonLinear(i, j, k);
            }
    }
}

template<std::size_t dim>
double fineAt(MeanTestField<dim> const& fine, std::array<int, dim> const& f)
{
    if constexpr (dim == 1)
        return fine(f[0]);
    else if constexpr (dim == 2)
        return fine(f[0], f[1]);
    else
        return fine(f[0], f[1], f[2]);
}

template<std::size_t dim>
double expectedMean(MeanTestField<dim> const& fine,
                    std::array<core::QtyCentering, dim> const& centering,
                    std::array<int, dim> const& coarse)
{
    double sum   = 0;
    int count    = 0;
    auto const n = 1 << dim;
    for (int mask = 0; mask < n; ++mask)
    {
        std::array<int, dim> f{};
        bool skip = false;
        for (std::size_t d = 0; d < dim; ++d)
        {
            int const bit = (mask >> d) & 1;
            if (centering[d] == core::QtyCentering::primal && bit == 1)
                skip = true;
            f[d] = 2 * coarse[d] + bit;
        }
        if (skip)
            continue;
        sum += fineAt<dim>(fine, f);
        ++count;
    }
    return sum / count;
}

template<std::size_t dim>
void checkCentering(std::array<core::QtyCentering, dim> const& centering)
{
    MeanTestField<dim> fine;
    MeanTestField<dim> coarse;
    fillFine(fine);

    SAMRAI::tbox::Dimension const sdim{static_cast<unsigned short>(dim)};
    SAMRAI::hier::Index lo{sdim, 0};
    SAMRAI::hier::Index up{sdim, MeanTestField<dim>::n - 1};
    SAMRAI::hier::Box const box{lo, up, SAMRAI::hier::BlockId{0}};
    SAMRAI::hier::IntVector const ratio{sdim, 2};

    MeanFieldCoarsener<dim> coarsener{centering, box, box, ratio};

    std::array<int, dim> c;
    c.fill(2);
    core::Point<int, dim> pt{c};
    coarsener(fine, coarse, pt);

    double const got = [&] {
        if constexpr (dim == 1)
            return coarse(c[0]);
        else if constexpr (dim == 2)
            return coarse(c[0], c[1]);
        else
            return coarse(c[0], c[1], c[2]);
    }();
    EXPECT_DOUBLE_EQ(expectedMean<dim>(fine, centering, c), got);
}

constexpr auto P = core::QtyCentering::primal;
constexpr auto D = core::QtyCentering::dual;
} // namespace PHARE::amr::test

TEST(MeanFieldCoarsenerTest, dual1D)
{
    PHARE::amr::test::checkCentering<1>({PHARE::amr::test::D});
}

TEST(MeanFieldCoarsenerTest, primal1D)
{
    PHARE::amr::test::checkCentering<1>({PHARE::amr::test::P});
}

TEST(MeanFieldCoarsenerTest, centerings2D)
{
    using namespace PHARE::amr::test;
    checkCentering<2>({D, D});
    checkCentering<2>({P, D});
    checkCentering<2>({D, P});
    checkCentering<2>({P, P});
}

TEST(MeanFieldCoarsenerTest, centerings3D)
{
    using namespace PHARE::amr::test;
    checkCentering<3>({D, D, D});
    checkCentering<3>({P, D, D});
    checkCentering<3>({D, P, D});
    checkCentering<3>({D, D, P});
    checkCentering<3>({P, P, D});
    checkCentering<3>({P, D, P});
    checkCentering<3>({D, P, P});
    checkCentering<3>({P, P, P});
}

#endif
