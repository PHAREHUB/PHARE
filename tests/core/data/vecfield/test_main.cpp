#include "core/data/field/field.hpp"
#include "core/data/grid/grid.hpp"
#include "core/data/ndarray/ndarray_vector.hpp"
#include "core/data/tensorfield/tensorfield.hpp"
#include "core/data/vecfield/vecfield.hpp"
#include "core/data/vecfield/vecfield_component.hpp"
#include "core/models/options/mhd_options_def.hpp"
#include "core/models/quantities/hybrid_quantities.hpp"
#include "core/models/quantities/mhd_quantities.hpp"
#include "phare_core.hpp"

#include "simulator/simulator_def.hpp"

#include "tests/core/data/gridlayout/test_gridlayout.hpp"
#include "tests/core/data/vecfield/test_vecfield_fixtures_mhd.hpp"

#include <gtest/gtest.h>

#include <cstddef>
#include <cstdint>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>


using namespace PHARE::core;



template<class NdArrayImpl>
class VecFieldGeneric : public ::testing::Test
{
public:
    VecFieldGeneric()
        : vf2{vf2_name,
              {{HybridQuantity::Scalar::Bx, HybridQuantity::Scalar::By,
                HybridQuantity::Scalar::Bz}}}
    {
    }

protected:
    std::string vf2_name = "vf";
    VecField<Field<NdArrayImpl::dimension, HybridQuantity::Scalar>, HybridQuantity> vf2;
};

using NdArrays = ::testing::Types<NdArrayView<1>, NdArrayView<2>, NdArrayView<3>>;

TYPED_TEST_SUITE(VecFieldGeneric, NdArrays);

template<std::size_t dim>
using Field_t = Field<dim, HybridQuantity::Scalar>;

template<std::size_t dim>
using VecField_t = VecField<Field_t<dim>, HybridQuantity>;


class VecFieldTest : public ::testing::Test
{
public:
    VecFieldTest()
        : bx1d_{"B1D_x", HybridQuantity::Scalar::Bx, nx}
        , by1d_{"B1D_y", HybridQuantity::Scalar::By, nx}
        , bz1d_{"B1D_z", HybridQuantity::Scalar::Bz, nx}
        , bx2d_{"B2D_x", HybridQuantity::Scalar::Bx, nx, ny}
        , by2d_{"B2D_y", HybridQuantity::Scalar::By, nx, ny}
        , bz2d_{"B2D_z", HybridQuantity::Scalar::Bz, nx, ny}
        , bx3d_{"B3D_x", HybridQuantity::Scalar::Bx, nx, ny, nz}
        , by3d_{"B3D_y", HybridQuantity::Scalar::By, nx, ny, nz}
        , bz3d_{"B3D_z", HybridQuantity::Scalar::Bz, nx, ny, nz}
        , B1D_{"B1D", HybridQuantity::Vector::B}
        , B2D_{"B2D", HybridQuantity::Vector::B}
        , B3D_{"B3D", HybridQuantity::Vector::B}
    {
    }

protected:
    void setBuffers()
    {
        B1D_[0].setBuffer(&bx1d_);
        B1D_[1].setBuffer(&by1d_);
        B1D_[2].setBuffer(&bz1d_);

        B2D_[0].setBuffer(&bx2d_);
        B2D_[1].setBuffer(&by2d_);
        B2D_[2].setBuffer(&bz2d_);

        B3D_[0].setBuffer(&bx3d_);
        B3D_[1].setBuffer(&by3d_);
        B3D_[2].setBuffer(&bz3d_);
    }

    void unsetBuffers()
    {
        B1D_[0].setBuffer(nullptr);
        B1D_[1].setBuffer(nullptr);
        B1D_[2].setBuffer(nullptr);

        B2D_[0].setBuffer(nullptr);
        B2D_[1].setBuffer(nullptr);
        B2D_[2].setBuffer(nullptr);

        B3D_[0].setBuffer(nullptr);
        B3D_[1].setBuffer(nullptr);
        B3D_[2].setBuffer(nullptr);
    }

    static std::uint32_t const nx;
    static std::uint32_t const ny;
    static std::uint32_t const nz;
    Grid<NdArrayVector<1>, HybridQuantity::Scalar> bx1d_;
    Grid<NdArrayVector<1>, HybridQuantity::Scalar> by1d_;
    Grid<NdArrayVector<1>, HybridQuantity::Scalar> bz1d_;

    Grid<NdArrayVector<2>, HybridQuantity::Scalar> bx2d_;
    Grid<NdArrayVector<2>, HybridQuantity::Scalar> by2d_;
    Grid<NdArrayVector<2>, HybridQuantity::Scalar> bz2d_;

    Grid<NdArrayVector<3>, HybridQuantity::Scalar> bx3d_;
    Grid<NdArrayVector<3>, HybridQuantity::Scalar> by3d_;
    Grid<NdArrayVector<3>, HybridQuantity::Scalar> bz3d_;

    VecField_t<1> B1D_;
    VecField_t<2> B2D_;
    VecField_t<3> B3D_;
};

std::uint32_t const VecFieldTest::nx = 10;
std::uint32_t const VecFieldTest::ny = 20;
std::uint32_t const VecFieldTest::nz = 30;


TEST_F(VecFieldTest, isNotInitiallyUsable1D)
{
    EXPECT_FALSE(B1D_.isUsable());
}


TEST_F(VecFieldTest, isNotInitiallyUsable2D)
{
    EXPECT_FALSE(B2D_.isUsable());
}


TEST_F(VecFieldTest, isNotInitiallyUsable3D)
{
    EXPECT_FALSE(B3D_.isUsable());
}


TEST_F(VecFieldTest, isSettableInitially1D)
{
    EXPECT_TRUE(B1D_.isSettable());
}

TEST_F(VecFieldTest, isSettableInitially2D)
{
    EXPECT_TRUE(B2D_.isSettable());
}


TEST_F(VecFieldTest, isSettableInitially3D)
{
    EXPECT_TRUE(B3D_.isSettable());
}



TEST_F(VecFieldTest, IsUsableAfterSet1D)
{
    this->setBuffers();
    EXPECT_TRUE(B1D_.isUsable());
    this->unsetBuffers();
}


TEST_F(VecFieldTest, IsUsableAfterSet2D)
{
    this->setBuffers();
    EXPECT_TRUE(B2D_.isUsable());
    this->unsetBuffers();
}



TEST_F(VecFieldTest, IsUsableAfterSet3D)
{
    this->setBuffers();
    EXPECT_TRUE(B3D_.isUsable());
    this->unsetBuffers();
}


TEST_F(VecFieldTest, isNotSettableAfterSet1D)
{
    this->setBuffers();
    EXPECT_FALSE(B1D_.isSettable());
    this->unsetBuffers();
}

TEST_F(VecFieldTest, isNotSettableAfterSet2D)
{
    this->setBuffers();
    EXPECT_FALSE(B2D_.isSettable());
    this->unsetBuffers();
}


TEST_F(VecFieldTest, isNotSettableAfterSet3D)
{
    this->setBuffers();
    EXPECT_FALSE(B3D_.isSettable());
    this->unsetBuffers();
}




TEST_F(VecFieldTest, SizeIsOkAfterSet1D)
{
    this->setBuffers();
    EXPECT_EQ(nx, B1D_.getComponent(Component::X).size());
    EXPECT_EQ(nx, B1D_.getComponent(Component::Y).size());
    EXPECT_EQ(nx, B1D_.getComponent(Component::Z).size());
    this->unsetBuffers();
}


TEST_F(VecFieldTest, SizeIsOkAfterSet2D)
{
    this->setBuffers();
    EXPECT_EQ(nx * ny, B2D_.getComponent(Component::X).size());
    EXPECT_EQ(nx * ny, B2D_.getComponent(Component::Y).size());
    EXPECT_EQ(nx * ny, B2D_.getComponent(Component::Z).size());
    this->unsetBuffers();
}


TEST_F(VecFieldTest, SizeIsOkAfterSet3D)
{
    this->setBuffers();
    EXPECT_EQ(nx * ny * nz, B3D_.getComponent(Component::X).size());
    EXPECT_EQ(nx * ny * nz, B3D_.getComponent(Component::Y).size());
    EXPECT_EQ(nx * ny * nz, B3D_.getComponent(Component::Z).size());
    this->unsetBuffers();
}




TEST_F(VecFieldTest, VecFieldsHaveBeginAndEnd)
{
    for ([[maybe_unused]] auto const& component : B1D_)
    {
    }
}




TEST(aVecField, dataCanBeCopiedIntoAnother)
{
    using Scalar = HybridQuantity::Scalar;

    Grid<NdArrayVector<3>, Scalar> bx1{"B1_x", Scalar::Bx, 2u, 3u, 4u};
    Grid<NdArrayVector<3>, Scalar> by1{"B1_y", Scalar::By, 2u, 3u, 4u};
    Grid<NdArrayVector<3>, Scalar> bz1{"B1_z", Scalar::Bz, 2u, 3u, 4u};
    VecField_t<3> B1{"B1", HybridQuantity::Vector::B};
    B1[0].setBuffer(&bx1);
    B1[1].setBuffer(&by1);
    B1[2].setBuffer(&bz1);

    bx1(1, 1, 1) = 12;
    by1(1, 1, 1) = 13;
    bz1(1, 1, 1) = 14;

    Grid<NdArrayVector<3>, Scalar> bx2{"B2_x", Scalar::Bx, 2u, 3u, 4u};
    Grid<NdArrayVector<3>, Scalar> by2{"B2_y", Scalar::By, 2u, 3u, 4u};
    Grid<NdArrayVector<3>, Scalar> bz2{"B2_z", Scalar::Bz, 2u, 3u, 4u};
    VecField_t<3> B2{"B2", HybridQuantity::Vector::B};
    B2[0].setBuffer(&bx2);
    B2[1].setBuffer(&by2);
    B2[2].setBuffer(&bz2);

    B2.copyData(B1);

    EXPECT_DOUBLE_EQ(12, bx2(1, 1, 1));
    EXPECT_DOUBLE_EQ(13, by2(1, 1, 1));
    EXPECT_DOUBLE_EQ(14, bz2(1, 1, 1));
}



namespace
{
constexpr PHARE::SimOpts mhd_opts{
    .dimension           = 2,
    .interp_order        = 1,
    .reconstruction_type = PHARE::MHDOpts::ReconstructionType::Constant,
    .slope_limiter_type  = PHARE::MHDOpts::SlopeLimiterType::None,
    .riemann_solver_type = PHARE::MHDOpts::RiemannSolverType::Rusanov};

using MHDGridLayout_t = PHARE_Types<mhd_opts>::MHD::GridLayout_t;
} // namespace


TEST(VecFieldViewOn, viewsConsecutiveSlicesOfTheBufferWithTheRequestedCentering)
{
    using VecField_t = VecFieldMHD<2>;
    TestGridLayout<MHDGridLayout_t> layout{8};
    std::vector<double> buffer(alloc_size<VecField_t>(MHDQuantity::Vector::E, layout));

    auto E = view_on<VecField_t>("A0", buffer, MHDQuantity::Vector::E, layout);

    EXPECT_EQ(E.name(), "A0");
    EXPECT_EQ(E.physicalQuantity(), MHDQuantity::Vector::E);
    EXPECT_EQ(E[0].data(), buffer.data());
    std::size_t total = 0;
    for (std::size_t i = 0; i < E.size(); ++i)
    {
        EXPECT_EQ(E[i].shape(), layout.allocSize(E[i].physicalQuantity()));
        EXPECT_EQ(E[i].data(), buffer.data() + total);
        total += E[i].size();
    }
    EXPECT_EQ(total, buffer.size());
}


TEST(VecFieldViewOn, throwsIfTheBufferIsTooSmall)
{
    using VecField_t = VecFieldMHD<2>;
    TestGridLayout<MHDGridLayout_t> layout{8};
    std::vector<double> buffer(alloc_size<VecField_t>(MHDQuantity::Vector::E, layout) - 1);

    EXPECT_THROW((void)view_on<VecField_t>("A0", buffer, MHDQuantity::Vector::E, layout),
                 std::runtime_error);
}



int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);

    return RUN_ALL_TESTS();
}
