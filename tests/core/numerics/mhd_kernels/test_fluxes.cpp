// Godunov fluxes on the grid and edge electric field of the upwind constrained transport.

#include "mhd_kernels.hpp"

#include "gtest/gtest.h"

#include <array>
#include <cstddef>
#include <random>
#include <type_traits>
#include <utility>

namespace PHARE::core::mhd_kernels
{
template<std::size_t dim_, typename Scheme_, typename Solver_>
struct Method
{
    static constexpr std::size_t dim = dim_;
    using scheme                     = Scheme_;
    using solver                     = Solver_;
};

template<typename Method_t>
struct FluxTest : ::testing::Test
{
    static constexpr std::size_t dim = Method_t::dim;
    using scheme                     = Method_t::scheme;
    using solver                     = Method_t::solver;
    using Index                      = MeshIndex<dim>;

    FluxTest()
    {
        fillPrimitives(layout, state, gen);
        for (std::size_t c = 0; c < 3; ++c)
            fillRandom(layout, nonIdeal.E()[c], gen, -1., 1.);
    }

    void computeFluxes(bool const withNonIdeal = false)
    {
        nonIdeal.setActive(withNonIdeal);
        godunovFluxes<scheme, solver>(layout, state, nonIdeal, coefficients, fluxes);
    }

    void computeE(bool const withNonIdeal = false)
    {
        nonIdeal.setActive(withNonIdeal);
        constrainedTransport<scheme>(layout, coefficients, nonIdeal, state);
    }

    FaceValues at(std::size_t const direction, auto const& field, Index const index) const
    {
        return reconstructAt<scheme>(layout, direction, field, index);
    }

    // primitive states on both sides of a face; the normal B lives on the face
    std::pair<Values8, Values8> sides(std::size_t const direction, Index const index) const
    {
        Values8 L{}, R{};
        auto const set = [&](std::size_t const i, FaceValues const& values) {
            L[i] = values.L;
            R[i] = values.R;
        };
        set(0, at(direction, state.rho, index));
        set(7, at(direction, state.P, index));
        for (std::size_t c = 0; c < 3; ++c)
        {
            set(1 + c, at(direction, state.V[c], index));
            if (c == direction)
                set(4 + c, {state.B[c](index), state.B[c](index)});
            else
                set(4 + c, reconstructCenteredB<scheme>(layout, direction, c, state.B, index));
        }
        return {L, R};
    }

    std::mt19937 gen{11};
    Layout_t<dim, scheme> layout = makeLayout<dim, scheme>();
    State<dim> state{layout};
    Fluxes<dim> fluxes{layout};
    FaceCoefficients<dim> coefficients{layout};
    NonIdealField<dim> nonIdeal{layout};
};

using Methods = ::testing::Types<Method<1, LinearVanLeer, HLL>, Method<2, LinearVanLeer, HLL>,
                                 Method<3, LinearVanLeer, HLL>, Method<1, WENOZ, HLLD>,
                                 Method<2, WENOZ, HLLD>, Method<3, WENOZ, HLLD>,
                                 Method<3, Constant, Rusanov>>;
TYPED_TEST_SUITE(FluxTest, Methods);

// in 1D there is no edge between faces of two normals
template<typename Method_t>
struct EdgeTest : FluxTest<Method_t>
{
};

using MultiDimensionalMethods
    = ::testing::Types<Method<2, LinearVanLeer, HLL>, Method<3, LinearVanLeer, HLL>,
                       Method<2, WENOZ, HLLD>, Method<3, WENOZ, HLLD>,
                       Method<3, Constant, Rusanov>>;
TYPED_TEST_SUITE(EdgeTest, MultiDimensionalMethods);


// The non-ideal flux, when active, is added to the Riemann flux. E and B are averaged to the face
// from the nearest points where they are defined.
TYPED_TEST(FluxTest, solvesTheRiemannProblemOfEachFace)
{
    auto constexpr dim = TestFixture::dim;
    auto const mean    = [](auto const& f, MeshIndex<dim> const index, std::size_t const direction,
                         int const neighbour) {
        return direction < dim ? 0.5 * (f(index) + f(shifted<dim>(index, direction, neighbour)))
                                  : f(index);
    };

    for (bool const withNonIdeal : {false, true})
    {
        this->computeFluxes(withNonIdeal);
        for (std::size_t direction = 0; direction < dim; ++direction)
        {
            auto const flux = this->fluxes.components(direction);
            this->layout.evalOnBox(*flux[0], [&](auto const&... ijk) {
                MeshIndex<dim> const index{ijk...};
                auto const [L, R] = this->sides(direction, index);
                auto expected = solveRiemann<typename TestFixture::solver>(L, R, direction).flux;
                if (withNonIdeal)
                {
                    Vec3 E{nan, nan, nan}, B{nan, nan, nan};
                    for (std::size_t c = 0; c < 3; ++c)
                    {
                        if (c == direction)
                            continue;
                        auto const centered
                            = [&](auto const& at) { return mean(this->state.B[c], at, c, 1); };
                        B[c] = mean(centered, index, direction, -1);
                        E[c] = mean(this->nonIdeal.E()[c], index, 3 - c - direction, 1);
                    }
                    addNonIdealFlux(E, B, direction, expected);
                }
                for (std::size_t i : storedFluxes)
                    EXPECT_NEAR((*flux[i])(index), expected[i], roundOff) << "component " << i;
            });
        }
    }
}

// where the constrained transport reads them: it averages aL, aR, dL and dR between the two faces
// next to an edge, and reconstructs the transverse velocity across the edge
TYPED_TEST(FluxTest, savesTheRiemannCoefficientsOfEachFace)
{
    auto constexpr dim = TestFixture::dim;
    this->computeFluxes();
    for (std::size_t direction = 0; direction < dim; ++direction)
        for (std::size_t transverse = 0; transverse < 3; ++transverse)
        {
            if (transverse == direction)
                continue;
            auto const saved = this->coefficients.components(direction);
            for (std::size_t i = 0; i < 7; ++i)
            {
                if (i == 4 + direction)
                    continue;
                Point<std::uint32_t, dim> ghosts;
                if (transverse < dim)
                    ghosts[transverse] = i < 4 ? 1 : stencilWidth<typename TestFixture::scheme>;
                this->layout.evalOnBiggerBox(*saved[i], ghosts, [&](auto const&... ijk) {
                    MeshIndex<dim> const index{ijk...};
                    auto const [L, R] = this->sides(direction, index);
                    EXPECT_NEAR(
                        (*saved[i])(index),
                        solveRiemann<typename TestFixture::solver>(L, R, direction).coefficients[i],
                        roundOff)
                        << "coefficient " << i;
                });
            }
        }
}

// When nothing varies but along one axis n, E at the edges is the Riemann flux n x E of B, plus the
// non-ideal field
TYPED_TEST(FluxTest, planarFlowHasTheElectricFieldOfItsFluxes)
{
    auto constexpr dim = TestFixture::dim;
    auto& s            = this->state;
    for (std::size_t n = 0; n < dim; ++n)
    {
        for (auto* field : {&s.rho, &s.P, &s.V[0], &s.V[1], &s.V[2], &s.B[0], &s.B[1], &s.B[2]})
        {
            bool const positive = field == &s.rho or field == &s.P;
            std::uniform_real_distribution<double> dist{positive ? 0.5 : -1., positive ? 2. : 1.};
            std::array<double, 32> profile;
            for (auto& value : profile)
                value = dist(this->gen);
            // the coefficients of HLLD reproduce its flux of B only when the normal field is zero
            if (std::is_same_v<typename TestFixture::solver, HLLD> and field == &s.B[n])
                profile.fill(0.);
            this->layout.evalOnGhostBox(*field, [&](auto const&... ijk) {
                (*field)(ijk...) = profile[MeshIndex<dim>{ijk...}[n]];
            });
        }
        this->computeFluxes();
        this->computeE(/*withNonIdeal=*/true);

        for (std::size_t c : {(n + 1) % 3, (n + 2) % 3})
        {
            std::size_t const t = 3 - n - c;
            double const sign   = c == (n + 1) % 3 ? 1. : -1.;
            this->layout.evalOnBox(s.E[c], [&](auto const&... ijk) {
                MeshIndex<dim> const index{ijk...};
                auto const [L, R] = this->sides(n, index);
                auto const flux   = solveRiemann<typename TestFixture::solver>(L, R, n).flux;
                EXPECT_NEAR(s.E[c](index), sign * flux[4 + t] + this->nonIdeal.E()[c](index),
                            roundOff)
                    << "component " << c << " along " << n;
            });
        }
    }
}

// Composition of Mignone & Del Zanna (2021), Eqs. 33-35, at the edges between faces of two normals,
// on independent random coefficients. (c, a, b) is a cyclic permutation of the axes: E_c is minus
// the flux of B_b along a, and the flux of B_a along b. The non-ideal field is added to it.
TYPED_TEST(EdgeTest, electricFieldComposesTheFluxesOfItsFaces)
{
    auto constexpr dim = TestFixture::dim;

    for (std::size_t direction = 0; direction < dim; ++direction)
        for (auto* field : this->coefficients.components(direction))
            fillRandom(this->layout, *field, this->gen, -1., 1.);
    this->computeE(/*withNonIdeal=*/true);

    auto const& E = this->state.E;
    for (std::size_t c = 0; c < 3; ++c)
    {
        std::size_t const a = (c + 1) % 3, b = (c + 2) % 3;
        if (a >= dim or b >= dim)
            continue;

        this->layout.evalOnBox(E[c], [&](auto const&... ijk) {
            MeshIndex<dim> const index{ijk...};

            // flux of B_t through the two faces of normal n next to the edge
            auto const flux = [&](std::size_t const n, std::size_t const t) {
                auto const faces = this->coefficients.components(n);
                auto const mean  = [&](std::size_t const i) {
                    return 0.5 * ((*faces[i])(index) + (*faces[i])(shifted<dim>(index, t, -1)));
                };
                auto const B  = this->at(n, this->state.B[t], index);
                auto const vn = this->at(n, *this->coefficients.components(t)[4 + n], index);
                return mean(0) * vn.L * B.L + mean(1) * vn.R * B.R
                       - (mean(3) * B.R - mean(2) * B.L);
            };
            EXPECT_NEAR(E[c](index), flux(b, a) - flux(a, b) + this->nonIdeal.E()[c](index),
                        roundOff)
                << "component " << c;
        });
    }
}

} // namespace PHARE::core::mhd_kernels
