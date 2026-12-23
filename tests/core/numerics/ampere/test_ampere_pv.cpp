// The fourth-order point-value current AmperePV on a periodic patch. With E = eta J and Faraday's
// law, the magnetic energy 1/2 sum_faces <B>.B~ decreases at the rate eta sum_edges J^2, whatever
// <B>; on a smooth field J is fourth order.

#include "phare_core.hpp"
#include "simulator/simulator_def.hpp"
#include "core/numerics/ampere/ampere.hpp"
#include "core/numerics/faraday/faraday.hpp"
#include "tests/core/data/vecfield/test_vecfield_fixtures_mhd.hpp"

#include "gtest/gtest.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <random>

namespace PHARE::core
{
template<std::size_t dim>
struct PeriodicPatch
{
    static constexpr PHARE::SimOpts opts{dim,
                                         0,
                                         0,
                                         PHARE::MHDOpts::MHDOrder::O4,
                                         PHARE::MHDOpts::ReconstructionType::WENOZ,
                                         PHARE::MHDOpts::SlopeLimiterType::None,
                                         PHARE::MHDOpts::RiemannSolverType::Rusanov};

    using Layout   = PHARE_Types<opts>::MHD::GridLayout_t;
    using VecField = UsableVecFieldMHD<dim>;
    using Vector   = MHDQuantity::Vector;
    using Index    = MeshIndex<dim>;

    // a domain of size (1, 2, 3) with N cells along each direction
    explicit PeriodicPatch(std::uint32_t const N)
        : nCells{N}
        , layout{meshSize(N), ConstArray<std::uint32_t, dim>(N), Point<double, dim>{}}
    {
    }

    static std::array<double, dim> meshSize(std::uint32_t const N)
    {
        return for_N<dim, for_N_R_mode::make_array>([&](auto d) { return (d() + 1.) / N; });
    }

    auto start(auto const& field, std::size_t d) const
    {
        return layout.physicalStartIndex(layout.centering(field)[d], static_cast<Direction>(d));
    }

    // the node of the domain, last primal node excluded, that idx is a periodic image of
    Index wrapped(auto const& field, Index idx) const
    {
        for (std::size_t d = 0; d < dim; ++d)
            idx[d] = start(field, d) + (idx[d] + nCells - start(field, d)) % nCells;
        return idx;
    }

    std::array<double, 3> position(auto const& field, Index const& idx) const
    {
        std::array<double, 3> x{};
        for (std::size_t d = 0; d < dim; ++d)
        {
            auto const half = layout.centering(field)[d] == QtyCentering::dual ? 0.5 : 0.;
            x[d] = (static_cast<double>(idx[d]) - start(field, d) + half) * layout.meshSize()[d];
        }
        return x;
    }

    // sum of a.b over the domain, each periodic node counted once
    double dot(auto const& a, auto const& b) const
    {
        double sum = 0.;
        for (std::size_t c = 0; c < 3; ++c)
            layout.evalOnBox(a[c], [&](auto const&... ijk) {
                Index const idx{ijk...};
                if (wrapped(a[c], idx) == idx)
                    sum += a[c](idx) * b[c](idx);
            });
        return sum;
    }

    void ampere()
    {
        AmperePV<Layout>{layout}(B.super(), Btilde.super(), Jtilde.super(), J.super());
    }

    std::uint32_t nCells;
    Layout layout;
    VecField B{"B", layout, Vector::B}, Btilde{"Btilde", layout, Vector::B};
    VecField Jtilde{"Jtilde", layout, Vector::J}, J{"J", layout, Vector::J};
};


template<std::size_t dim>
void expectOhmicLoss()
{
    PeriodicPatch<dim> patch{12};
    auto const& layout = patch.layout;
    auto& B            = patch.B.super();
    auto const& J      = patch.J.super();

    std::mt19937 gen{42};
    std::uniform_real_distribution<double> uniform{-1., 1.};
    for (auto& Bc : B)
    {
        layout.evalOnGhostBox(Bc, [&](auto const&... ijk) { Bc(ijk...) = uniform(gen); });
        layout.evalOnGhostBox(
            Bc, [&](auto const&... ijk) { Bc(ijk...) = Bc(patch.wrapped(Bc, {ijk...})); });
    }

    patch.ampere();

    // <E> on the edges, as PointValueConverter averages the electric field
    constexpr double eta = 0.3;
    using Vector         = MHDQuantity::Vector;
    UsableVecFieldMHD<dim> Eavg{"Eavg", layout, Vector::E}, zero{"zero", layout, Vector::B},
        dBdt{"dBdt", layout, Vector::B};
    for_N<3>([&](auto i) {
        constexpr std::size_t a = i();
        auto const& Ja          = J[a];
        auto& Ea                = Eavg.super()[a];
        layout.evalOnBox(Ea, [&](auto const&... ijk) {
            Ea(ijk...) = eta * Ja(ijk...);
            if constexpr (a < dim)
                Ea(ijk...)
                    += eta
                       * layout.template directionalLapl<static_cast<Direction>(a)>(Ja, {ijk...})
                       / 24.;
        });
        layout.evalOnGhostBox(zero.super()[a],
                              [&](auto const&... ijk) { zero.super()[a](ijk...) = 0.; });
    });
    Faraday<typename PeriodicPatch<dim>::Layout>{layout}(zero.super(), Eavg.super(), dBdt.super(),
                                                         1.);

    auto const loss = eta * patch.dot(J, J);
    EXPECT_GT(loss, 0.);
    EXPECT_NEAR(patch.dot(patch.Btilde.super(), dBdt.super()) / loss, -1., 1e-13);
}


// max error of J on a sum of cosines, relative to the largest current
template<std::size_t dim>
double currentError(std::uint32_t const N)
{
    struct Mode
    {
        std::array<int, 3> n;    // wave numbers in the domain
        std::array<double, 3> b; // amplitude of B
        double phase;
    };
    static constexpr std::array<Mode, 3> modes{{{{1, 2, 1}, {0.5, -0.8, 0.3}, 0.4},
                                                {{2, 1, -1}, {-0.4, 0.6, 0.7}, 1.7},
                                                {{1, -1, 2}, {0.9, 0.2, -0.5}, 2.9}}};

    PeriodicPatch<dim> patch{N};
    auto const& layout = patch.layout;

    auto const waveVector = [](Mode const& mode) {
        std::array<double, 3> k{};
        for (std::size_t d = 0; d < dim; ++d)
            k[d] = 2 * std::numbers::pi * mode.n[d] / (d + 1.);
        return k;
    };
    auto const angle = [](auto const& k, auto const& x, double const phase) {
        return k[0] * x[0] + k[1] * x[1] + k[2] * x[2] + phase;
    };

    for (std::size_t b = 0; b < 3; ++b)
    {
        auto& Bb = patch.B.super()[b];
        layout.evalOnGhostBox(Bb, [&](auto const&... ijk) {
            Bb(ijk...) = 0.;
            for (auto const& mode : modes)
            {
                auto const k = waveVector(mode);
                double value
                    = mode.b[b] * std::cos(angle(k, patch.position(Bb, {ijk...}), mode.phase));
                for (std::size_t d = 0; d < dim; ++d) // exact face average
                    if (d != b)
                    {
                        auto const halfAngle = k[d] * layout.meshSize()[d] / 2;
                        value *= std::sin(halfAngle) / halfAngle;
                    }
                Bb(ijk...) += value;
            }
        });
    }

    patch.ampere();

    double error = 0., largest = 0.;
    for (std::size_t a = 0; a < 3; ++a)
    {
        auto const& Ja = patch.J.super()[a];
        layout.evalOnBox(Ja, [&](auto const&... ijk) {
            double exact = 0.;
            for (auto const& mode : modes)
            {
                auto const k = waveVector(mode);
                auto const b = (a + 1) % 3, c = (a + 2) % 3;
                exact -= (k[b] * mode.b[c] - k[c] * mode.b[b])
                         * std::sin(angle(k, patch.position(Ja, {ijk...}), mode.phase));
            }
            error   = std::max(error, std::abs(Ja(ijk...) - exact));
            largest = std::max(largest, std::abs(exact));
        });
    }
    return error / largest;
}

template<std::size_t dim>
void expectFourthOrder()
{
    auto const order = std::log2(currentError<dim>(32) / currentError<dim>(64));
    EXPECT_GT(order, 3.8);
    EXPECT_LT(order, 4.2);
}


TEST(AmperePV, resistiveFieldDissipatesEtaJ2)
{
    expectOhmicLoss<1>();
    expectOhmicLoss<2>();
    expectOhmicLoss<3>();
}

TEST(AmperePV, isFourthOrder)
{
    expectFourthOrder<1>();
    expectFourthOrder<2>();
    expectFourthOrder<3>();
}

} // namespace PHARE::core


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
