#include "gtest/gtest.h"

#include "core/boundary/boundary_defs.hpp"
#include "core/data/field/zero_field.hpp"
#include "core/numerics/boundary_condition/line_tied_electric_field.hpp"
#include "core/numerics/boundary_condition/primitive_boundary_condition.hpp"

#include "tests/core/models/test_external_field_fixtures.hpp"
#include "tests/core/numerics/boundary_condition/mhd_bc_test_fixtures.hpp"

#include <cmath>
#include <memory>

using namespace PHARE;
using namespace PHARE::core;

namespace
{
using Primitive3D = PrimitiveBoundaryCondition<FieldMHD<3>, VecFieldMHD<3>, GridLayoutMHD3D>;
using Primitive1D = PrimitiveBoundaryCondition<FieldMHD<1>, VecFieldMHD<1>, GridLayoutMHD1D>;
using WallField3D = LineTiedElectricField<VecFieldMHD<3>, GridLayoutMHD3D>;

constexpr double dl = 0.1;

// the wall moves along itself: a shear in x and a rotation, both growing with time
double wallUx(Point<double, 3> const& x, double const t)
{
    return t * (0.3 + 2. * x[1]);
}
double wallUy(Point<double, 3> const& x, double const t)
{
    return t * (-0.1 + x[0] * x[0]);
}

std::shared_ptr<WallVelocity<3> const> movingZWall()
{
    return std::make_shared<WallVelocity<3> const>(
        WallVelocity<3>{spaceTimeFunction<3>(wallUx), spaceTimeFunction<3>(wallUy),
                        spaceTimeFunction<3>([](auto const&, double) { return 0.; })});
}


struct PrimitiveCondition3D : testing::Test
{
    GridLayoutMHD3D layout{{dl, dl, dl}, {nCellsMHDX3D, nCellsMHDY3D, nCellsMHDZ3D}, {0., 0., 0.}};

    UsableVecFieldMHD<3> Vvec{"V", layout, MHDQuantity::Vector::V};
    GridMHD3D Pgrid{"P", MHDQuantity::Scalar::P, layout.allocSize(MHDQuantity::Scalar::P)};
    FieldMHD<3>& P{*(&Pgrid)};

    PrimitiveCondition3D()
    {
        auto fill = [&](auto& f, double a, double b, double c, double d) {
            auto const shape = f.shape();
            for (std::uint32_t i = 0; i < shape[0]; ++i)
                for (std::uint32_t j = 0; j < shape[1]; ++j)
                    for (std::uint32_t k = 0; k < shape[2]; ++k)
                        f(i, j, k) = a * i + b * j + c * k * k + d;
        };
        fill(Vvec[0], 0.3, 0.7, 0.11, 1.0);
        fill(Vvec[1], -0.2, 0.4, 0.07, 2.0);
        fill(Vvec[2], 0.5, -0.6, 0.05, 3.0);
        fill(P, 0.1, 0.2, 0.03, 4.0);
    }

    // calls check(ghost, mirror) for each ghost cell of the box
    void forEachGhost(BoundaryLocation const loc, Box<std::uint32_t, 3> const& box, auto&& check)
    {
        for_each_point(box, [&](auto const& ghost) {
            check(ghost, layout.boundaryMirrored(getDirection(loc), getSide(loc),
                                                 QtyCentering::dual, ghost));
        });
    }
};


TEST_F(PrimitiveCondition3D, ghostPressureIsThePressureOfTheMirrorCell)
{
    for (auto const kind :
         {GhostVelocity::ZeroGradient, GhostVelocity::FreeSlip, GhostVelocity::NoSlip})
        for (auto const& [loc, box] : {std::pair{BoundaryLocation::ZLower, mhd3DZLowerGhostBox()},
                                       std::pair{BoundaryLocation::XUpper, mhd3DXUpperGhostBox()}})
        {
            auto V = Vvec.super();
            Primitive3D{kind}.apply(V, P, loc, box, layout, 0.);
            forEachGhost(loc, box,
                         [&](auto const& g, auto const& m) { EXPECT_DOUBLE_EQ(P(g), P(m)); });
        }
}


TEST_F(PrimitiveCondition3D, zeroGradientCopiesTheVelocity)
{
    auto V         = Vvec.super();
    auto const loc = BoundaryLocation::YUpper;
    Primitive3D{GhostVelocity::ZeroGradient}.apply(V, P, loc, mhd3DYUpperGhostBox(), layout, 0.);
    forEachGhost(loc, mhd3DYUpperGhostBox(), [&](auto const& g, auto const& m) {
        for (std::size_t c = 0; c < 3; ++c)
            EXPECT_DOUBLE_EQ(V[c](g), V[c](m));
    });
}


TEST_F(PrimitiveCondition3D, freeSlipReversesTheNormalVelocityOnly)
{
    auto V         = Vvec.super();
    auto const loc = BoundaryLocation::YLower;
    Primitive3D{GhostVelocity::FreeSlip}.apply(V, P, loc, mhd3DYLowerGhostBox(), layout, 0.);
    forEachGhost(loc, mhd3DYLowerGhostBox(), [&](auto const& g, auto const& m) {
        EXPECT_DOUBLE_EQ(V[0](g), V[0](m));
        EXPECT_DOUBLE_EQ(V[1](g), -V[1](m));
        EXPECT_DOUBLE_EQ(V[2](g), V[2](m));
    });
}


TEST_F(PrimitiveCondition3D, noSlipWallAtRestReversesTheVelocity)
{
    auto V         = Vvec.super();
    auto const loc = BoundaryLocation::ZUpper;
    Primitive3D{GhostVelocity::NoSlip}.apply(V, P, loc, mhd3DZUpperGhostBox(), layout, 0.);
    forEachGhost(loc, mhd3DZUpperGhostBox(), [&](auto const& g, auto const& m) {
        for (std::size_t c = 0; c < 3; ++c)
            EXPECT_DOUBLE_EQ(V[c](g), -V[c](m));
    });
}


TEST_F(PrimitiveCondition3D, noSlipMovingWallCarriesThePlasmaAtItsFootOnTheWall)
{
    auto V            = Vvec.super();
    auto const loc    = BoundaryLocation::ZLower;
    double const time = 1.7;
    Primitive3D{GhostVelocity::NoSlip, movingZWall()}.apply(V, P, loc, mhd3DZLowerGhostBox(),
                                                            layout, time);

    forEachGhost(loc, mhd3DZLowerGhostBox(), [&](auto const& g, auto const& m) {
        auto const xg = layout.cellCenteredCoordinates(layout.localToAMR(g));
        Point<double, 3> const foot{xg[0], xg[1], 0.};
        // the velocity half way between the ghost cell and its mirror is the wall velocity
        EXPECT_NEAR(0.5 * (V[0](g) + V[0](m)), wallUx(foot, time), 1e-13);
        EXPECT_NEAR(0.5 * (V[1](g) + V[1](m)), wallUy(foot, time), 1e-13);
        EXPECT_DOUBLE_EQ(V[2](g), -V[2](m));
    });
}


TEST(PrimitiveCondition, aWallVelocityIsRefusedWithoutNoSlip)
{
    EXPECT_THROW((Primitive3D{GhostVelocity::FreeSlip, movingZWall()}), std::runtime_error);
}


TEST(PrimitiveCondition1D, movingWallIn1D)
{
    GridLayoutMHD1D layout{{dl}, {nCellsMHD}, {0.}};
    UsableVecFieldMHD<1> Vvec{"V", layout, MHDQuantity::Vector::V};
    GridMHD1D Pgrid{"P", MHDQuantity::Scalar::P, layout.allocSize(MHDQuantity::Scalar::P)};
    FieldMHD<1>& P{*(&Pgrid)};
    auto V = Vvec.super();
    for (std::uint32_t i = 0; i < P.shape()[0]; ++i)
    {
        P(i) = 1. + 0.1 * i;
        for (std::size_t c = 0; c < 3; ++c)
            V[c](i) = 0.2 * i - 0.5 * c;
    }

    auto const constant = [](double const value) {
        return spaceTimeFunction<1>([value](auto const&, double const t) { return value * t; });
    };
    auto const wall = std::make_shared<WallVelocity<1> const>(
        WallVelocity<1>{constant(0.), constant(2.), constant(-3.)});

    Primitive1D{GhostVelocity::NoSlip, wall}.apply(V, P, BoundaryLocation::XLower,
                                                   mhdLowerGhostCellBox(), layout, 0.5);

    for_each_point(mhdLowerGhostCellBox(), [&](auto const& g) {
        auto const m = layout.boundaryMirrored(Direction::X, Side::Lower, QtyCentering::dual, g);
        EXPECT_DOUBLE_EQ(P(g), P(m));
        EXPECT_DOUBLE_EQ(V[0](g), -V[0](m));
        EXPECT_NEAR(0.5 * (V[1](g) + V[1](m)), 1., 1e-14);
        EXPECT_NEAR(0.5 * (V[2](g) + V[2](m)), -1.5, 1e-14);
    });
}


struct LineTiedElectricField3D : testing::Test
{
    GridLayoutMHD3D layout{{dl, dl, dl}, {nCellsMHDX3D, nCellsMHDY3D, nCellsMHDZ3D}, {0., 0., 0.}};

    UsableVecFieldMHD<3> Evec{"E", layout, MHDQuantity::Vector::E};
    UsableVecFieldMHD<3> B1vec{"B1", layout, MHDQuantity::Vector::B1};
    UsableVecFieldMHD<3> B0vec{"B0", layout, MHDQuantity::Vector::B1};

    static constexpr double untouched = -77.;

    // Bz linear in x and y: its average over the two faces sharing an edge is its value on
    // the edge
    static double bz1(double const x, double const y) { return 2. + 0.5 * x - 0.3 * y; }
    static double bz0(double const x, double const y) { return -1. + 0.2 * x + 0.7 * y; }

    LineTiedElectricField3D()
    {
        for (std::size_t c = 0; c < 3; ++c)
        {
            auto& e = Evec[c];
            for (auto& v : e)
                v = untouched;
        }
        auto fillBz = [&](auto& bz, auto const& formula) {
            auto const shape = bz.shape();
            for (std::uint32_t i = 0; i < shape[0]; ++i)
                for (std::uint32_t j = 0; j < shape[1]; ++j)
                    for (std::uint32_t k = 0; k < shape[2]; ++k)
                    {
                        auto const x = layout.fieldNodeCoordinates(
                            bz, layout.localToAMR(Point<std::uint32_t, 3>{i, j, k}));
                        bz(i, j, k) = formula(x[0], x[1]);
                    }
        };
        fillBz(B1vec[2], bz1);
        fillBz(B0vec[2], bz0);
    }
};


TEST_F(LineTiedElectricField3D, wallEdgesHoldTheIdealFieldOfTheWallMotion)
{
    auto E            = Evec.super();
    auto const B1     = B1vec.super();
    auto const B0     = B0vec.super();
    double const time = 0.8;

    WallField3D{movingZWall()}.apply(E, B1, B0, BoundaryLocation::ZLower, layout, time);

    auto const kWall = layout.physicalStartIndex(QtyCentering::primal, Direction::Z);
    for (std::size_t c = 0; c < 2; ++c)
    {
        auto& e = E[c];
        for_each_point(layout.domainBoxFor(e), [&](auto const& index) {
            if (index[2] != kWall)
            {
                EXPECT_DOUBLE_EQ(e(index), untouched);
                return;
            }
            auto const x  = layout.fieldNodeCoordinates(e, layout.localToAMR(index));
            auto const bz = bz1(x[0], x[1]) + bz0(x[0], x[1]);
            // E = -u x B on the wall: Ex = -uy Bz, Ey = +ux Bz
            auto const expected = c == 0 ? -wallUy(x, time) * bz : wallUx(x, time) * bz;
            EXPECT_NEAR(e(index), expected, 1e-13) << "component " << c;
        });
    }

    // the normal component does not lie on the wall
    for (auto const& v : E[2])
        EXPECT_DOUBLE_EQ(v, untouched);
}


TEST_F(LineTiedElectricField3D, aPotentialGivesAFieldWithNoCirculationAroundTheWallFaces)
{
    auto E        = Evec.super();
    auto const B1 = B1vec.super();
    auto const B0 = B0vec.super();

    auto const phi = [](Point<double, 3> const& x, double const t) {
        return t * (std::sin(3. * x[0]) * std::cos(2. * x[1]) + 0.4 * x[0] * x[1]);
    };
    auto const potential
        = std::make_shared<initializer::SpaceTimeFunction<3> const>(spaceTimeFunction<3>(phi));
    double const time = 1.3;

    WallField3D{movingZWall(), potential}.apply(E, B1, B0, BoundaryLocation::ZLower, layout, time);

    auto const kWall = layout.physicalStartIndex(QtyCentering::primal, Direction::Z);
    auto& ex         = E[0];
    auto& ey         = E[1];

    // each edge holds the difference of the potential between its two nodes
    for_each_point(layout.domainBoxFor(ex), [&](auto const& index) {
        if (index[2] != kWall)
            return;
        auto x     = layout.fieldNodeCoordinates(ex, layout.localToAMR(index));
        auto lower = x, upper = x;
        lower[0] -= 0.5 * dl;
        upper[0] += 0.5 * dl;
        EXPECT_NEAR(ex(index), -(phi(upper, time) - phi(lower, time)) / dl, 1e-12);
    });

    // so Faraday's law leaves Bz on the wall alone: (curl E)_z = 0 on every face of the wall
    auto faces     = layout.domainBoxFor(B1[2]);
    faces.lower[2] = faces.upper[2] = kWall;
    for_each_point(faces, [&](auto const& f) {
        auto const curl = (ey(f.shift(0, 1)) - ey(f)) / dl - (ex(f.shift(1, 1)) - ex(f)) / dl;
        EXPECT_NEAR(curl, 0., 1e-11);
    });
}


TEST_F(LineTiedElectricField3D, withoutExternalFieldOnlyB1Counts)
{
    auto E        = Evec.super();
    auto const B1 = B1vec.super();
    ZeroVecField<VecFieldMHD<3>> const zero{MHDQuantity::Vector::B1};

    WallField3D{movingZWall()}.apply(E, B1, zero, BoundaryLocation::ZLower, layout, 1.);

    auto const kWall = layout.physicalStartIndex(QtyCentering::primal, Direction::Z);
    auto& ex         = E[0];
    for_each_point(layout.domainBoxFor(ex), [&](auto const& index) {
        if (index[2] != kWall)
            return;
        auto const x = layout.fieldNodeCoordinates(ex, layout.localToAMR(index));
        EXPECT_NEAR(ex(index), -wallUy(x, 1.) * bz1(x[0], x[1]), 1e-13);
    });
}


// On every wall, in 2D and 3D: E_t1 = -u_t2 B_n and E_t2 = +u_t1 B_n on the edges of the wall,
// with (n, t1, t2) cyclic and B_n = B1_n + B0_n, nothing else touched. Every component of B and
// of u varies along every direction, so a wrong component or a wrong side shows up.
template<std::size_t dim, typename Layout>
void checkIdealFieldOnEveryWall(Layout const& layout)
{
    using Wall = LineTiedElectricField<VecFieldMHD<dim>, Layout>;
    using P    = Point<double, dim>;

    auto const linear = [](double const a, std::array<double, 3> const& slope) {
        return [=](P const& x) {
            double v = a;
            for (std::size_t d = 0; d < dim; ++d)
                v += slope[d] * x[d];
            return v;
        };
    };
    // B linear in space: the mean of two faces sharing an edge is its value on the edge
    std::array const b1 = {linear(1.1, {0.3, -0.2, 0.15}), linear(-0.7, {0.25, 0.4, -0.1}),
                           linear(2.0, {0.5, -0.3, 0.2})};
    std::array const b0 = {linear(0.4, {-0.1, 0.2, 0.3}), linear(1.3, {0.1, -0.15, 0.05}),
                           linear(-1.0, {0.2, 0.7, -0.4})};
    auto const u        = [](std::size_t const c, P const& x, double const t) {
        double v = 0.2 * (c + 1);
        for (std::size_t d = 0; d < dim; ++d)
            v += (0.1 * (c + 1) + 0.3 * d) * x[d] * x[d];
        return t * v;
    };
    auto const velocity = std::make_shared<WallVelocity<dim> const>(WallVelocity<dim>{
        spaceTimeFunction<dim>([u](P const& x, double t) { return u(0, x, t); }),
        spaceTimeFunction<dim>([u](P const& x, double t) { return u(1, x, t); }),
        spaceTimeFunction<dim>([u](P const& x, double t) { return u(2, x, t); })});

    double constexpr untouched = -77.;
    double constexpr time      = 0.6;

    for (std::size_t iNormal = 0; iNormal < dim; ++iNormal)
        for (auto const side : {Side::Lower, Side::Upper})
        {
            auto const location
                = static_cast<BoundaryLocation>(2 * iNormal + (side == Side::Upper ? 1 : 0));
            SCOPED_TRACE("wall " + std::to_string(static_cast<int>(location)));

            UsableVecFieldMHD<dim> Evec{"E", layout, MHDQuantity::Vector::E};
            UsableVecFieldMHD<dim> B1vec{"B1", layout, MHDQuantity::Vector::B1};
            UsableVecFieldMHD<dim> B0vec{"B0", layout, MHDQuantity::Vector::B1};
            for (std::size_t c = 0; c < 3; ++c)
            {
                for (auto& v : Evec[c])
                    v = untouched;
                for (auto [vec, formula] : {std::pair{&B1vec, b1[c]}, std::pair{&B0vec, b0[c]}})
                {
                    auto& b = (*vec)[c];
                    for_each_point(layout.ghostBoxFor(b), [&](auto const& index) {
                        b(index)
                            = formula(layout.fieldNodeCoordinates(b, layout.localToAMR(index)));
                    });
                }
            }
            auto E        = Evec.super();
            auto const B1 = B1vec.super();
            auto const B0 = B0vec.super();

            Wall{velocity}.apply(E, B1, B0, location, layout, time);

            auto const iWall     = side == Side::Lower
                                       ? layout.physicalStartIndex(QtyCentering::primal,
                                                                   static_cast<Direction>(iNormal))
                                       : layout.physicalEndIndex(QtyCentering::primal,
                                                                 static_cast<Direction>(iNormal));
            std::size_t const t1 = (iNormal + 1) % 3;
            std::size_t const t2 = (iNormal + 2) % 3;
            std::size_t nSet     = 0;
            for (std::size_t c = 0; c < 3; ++c)
            {
                auto& e = E[c];
                for_each_point(layout.ghostBoxFor(e), [&](auto const& index) {
                    bool const onWall = c != iNormal && index[iNormal] == iWall
                                        && isIn(index, layout.domainBoxFor(e));
                    if (!onWall)
                    {
                        EXPECT_DOUBLE_EQ(e(index), untouched) << "component " << c;
                        return;
                    }
                    auto const x    = layout.fieldNodeCoordinates(e, layout.localToAMR(index));
                    double const bn = b1[iNormal](x) + b0[iNormal](x);
                    double const expected = c == t1 ? -u(t2, x, time) * bn : u(t1, x, time) * bn;
                    EXPECT_NEAR(e(index), expected, 1e-13) << "component " << c;
                    ++nSet;
                });
            }
            EXPECT_GT(nSet, 0u);
        }
}


TEST(LineTiedElectricField, idealFieldOnEveryWallIn3D)
{
    GridLayoutMHD3D layout{{dl, dl, dl}, {nCellsMHDX3D, nCellsMHDY3D, nCellsMHDZ3D}, {0., 0., 0.}};
    checkIdealFieldOnEveryWall<3>(layout);
}


TEST(LineTiedElectricField, idealFieldOnEveryWallIn2D)
{
    GridLayoutMHD2D layout{{dl, dl}, {nCellsMHDX2D, nCellsMHDY2D}, {0., 0.}};
    checkIdealFieldOnEveryWall<2>(layout);
}


} // namespace


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
