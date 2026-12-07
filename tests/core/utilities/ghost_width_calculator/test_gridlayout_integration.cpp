#include "phare_core.hpp"
#include "simulator/simulator_def.hpp"
#include "core/utilities/meta/constexprifier.hpp"
#include "core/numerics/reconstructions/reconstruction_scheme.hpp"

#include <gtest/gtest.h>

#include <stdexcept>
#include <string>
#include <vector>

namespace PHARE::core
{

TEST(GridLayoutIntegration, UsesGhostWidthOrder1)
{
    static constexpr auto opts = SimOpts{1, 1};
    using Layout               = PHARE_Types<opts>::Hybrid::GridLayout_t;

    EXPECT_EQ(Layout::options.field_ghost_width, 2u);
}

TEST(GridLayoutIntegration, UsesGhostWidthOrder2)
{
    static constexpr auto opts = SimOpts{1, 2};
    using Layout               = PHARE_Types<opts>::Hybrid::GridLayout_t;

    EXPECT_EQ(Layout::options.field_ghost_width, 4u);
}

TEST(GridLayoutIntegration, UsesGhostWidthOrder3)
{
    static constexpr auto opts = SimOpts{1, 3};
    using Layout               = PHARE_Types<opts>::Hybrid::GridLayout_t;

    EXPECT_EQ(Layout::options.field_ghost_width, 4u);
}

// MHD ghost width tests - the width is part of the module identity, 2 or 4

// MHD-only options: interp_order 0 leaves hybrid off, mhd_ghosts > 0 turns MHD on with that width
constexpr SimOpts mhdOpts(std::size_t ghosts)
{
    return SimOpts{1, 0, mhd_ghosts_from(ghosts)};
}

static_assert(mhdOpts(2).mhd_ghosts == MHDGhosts::two);
static_assert(mhdOpts(4).mhd_ghosts == MHDGhosts::four);
static_assert(!mhdOpts(2).hybrid_enabled);
static_assert(mhdOpts(2).mhd_enabled);
static_assert(!SimOpts{1, 1}.mhd_enabled);

constexpr SimOpts mhdOptsFor(MHDOpts::ReconstructionScheme scheme)
{
    return mhdOpts(reconstructionGhostWidths[static_cast<std::size_t>(scheme)]);
}

TEST(GridLayoutIntegration, MHDGhostWidthOtherThan024Throws)
{
    EXPECT_EQ(mhd_ghosts_from(0), MHDGhosts::off);
    EXPECT_THROW(mhd_ghosts_from(1), std::invalid_argument);
    EXPECT_THROW(mhd_ghosts_from(3), std::invalid_argument);
}

TEST(GridLayoutIntegration, MHDConstantReconstruction)
{
    static constexpr auto opts = mhdOptsFor(MHDOpts::ReconstructionScheme::Constant);
    using Layout               = PHARE_Types<opts>::MHD::GridLayout_t;

    EXPECT_EQ(Layout::options.field_ghost_width, 2u);
}

TEST(GridLayoutIntegration, MHDLinearReconstruction)
{
    static constexpr auto opts = mhdOptsFor(MHDOpts::ReconstructionScheme::LinearVanLeer);
    using Layout               = PHARE_Types<opts>::MHD::GridLayout_t;

    EXPECT_EQ(Layout::options.field_ghost_width, 2u);
}

TEST(GridLayoutIntegration, MHDWENOZReconstruction)
{
    static constexpr auto opts = mhdOptsFor(MHDOpts::ReconstructionScheme::WENOZ);
    using Layout               = PHARE_Types<opts>::MHD::GridLayout_t;

    EXPECT_EQ(Layout::options.field_ghost_width, 4u);
}


template<std::size_t ghosts>
std::vector<MHDOpts::ReconstructionScheme> liftedSchemes()
{
    using Layout = PHARE_Types<mhdOpts(ghosts)>::MHD::GridLayout_t;

    std::vector<MHDOpts::ReconstructionScheme> lifted;
    for (std::size_t i = 0; i < static_cast<std::size_t>(MHDOpts::ReconstructionScheme::count); ++i)
    {
        auto const scheme = static_cast<MHDOpts::ReconstructionScheme>(i);
        try
        {
            Constexprifier{ReconstructionSchemeFor<ghosts>{scheme}}(
                [&]<MHDOpts::ReconstructionScheme lifted_scheme>() {
                    using Rec = ReconstructionOf<lifted_scheme>::template type<Layout>;
                    EXPECT_EQ(lifted_scheme, scheme);
                    EXPECT_EQ(nbrGhostsFromReconstruction<Rec::nghosts>(), ghosts);
                    EXPECT_EQ(Layout::options.field_ghost_width, ghosts);
                    lifted.push_back(lifted_scheme);
                });
        }
        catch (std::runtime_error const& e)
        {
            std::string const message = e.what();
            EXPECT_NE(message.find(reconstructionSchemeNames[i]), std::string::npos) << message;
            EXPECT_NE(message.find("ghost width is " + std::to_string(ghosts)), std::string::npos)
                << message;
            EXPECT_NE(message.find("allowed:"), std::string::npos) << message;
        }
    }
    return lifted;
}

TEST(ReconstructionSchemeFor, lifts_only_schemes_of_its_width)
{
    using enum MHDOpts::ReconstructionScheme;

    EXPECT_EQ(liftedSchemes<2>(), (std::vector{Constant, LinearVanLeer, LinearMinMod, WENO3}));
    EXPECT_EQ(liftedSchemes<4>(), (std::vector{WENOZ, MP5}));

    try
    {
        ConstexprLift<ReconstructionSchemeFor<2>>::lift(ReconstructionSchemeFor<2>{WENOZ});
        FAIL() << "width 2 lifted WENOZ";
    }
    catch (std::runtime_error const& e)
    {
        EXPECT_STREQ(e.what(),
                     "MHD reconstruction wenoz (needs ghost width 4) is not built in this module, "
                     "whose MHD ghost width is 2, allowed: constant, linear_vanleer, "
                     "linear_minmod, weno3");
    }

    try
    {
        ConstexprLift<ReconstructionSchemeFor<4>>::lift(ReconstructionSchemeFor<4>{Constant});
        FAIL() << "width 4 lifted Constant";
    }
    catch (std::runtime_error const& e)
    {
        EXPECT_STREQ(e.what(),
                     "MHD reconstruction constant (needs ghost width 2) is not built in this "
                     "module, whose MHD ghost width is 4, allowed: wenoz, mp5");
    }

    EXPECT_THROW(ConstexprLift<ReconstructionSchemeFor<4>>::lift(
                     ReconstructionSchemeFor<4>{static_cast<MHDOpts::ReconstructionScheme>(42)}),
                 std::runtime_error);
}

TEST(GridLayoutIntegration, BackwardCompatibilityOrder1)
{
    static constexpr auto opts = SimOpts{2, 1};
    using Layout               = PHARE_Types<opts>::Hybrid::GridLayout_t;

    EXPECT_EQ(Layout::options.field_ghost_width, 2u);
}

TEST(GridLayoutIntegration, BackwardCompatibilityOrder2)
{
    static constexpr auto opts = SimOpts{2, 2};
    using Layout               = PHARE_Types<opts>::Hybrid::GridLayout_t;

    EXPECT_EQ(Layout::options.field_ghost_width, 4u);
}

TEST(GridLayoutIntegration, BackwardCompatibilityOrder3)
{
    static constexpr auto opts = SimOpts{2, 3};
    using Layout               = PHARE_Types<opts>::Hybrid::GridLayout_t;

    EXPECT_EQ(Layout::options.field_ghost_width, 4u);
}

TEST(GridLayoutIntegration, GhostAlwaysEven)
{
    static constexpr auto h1opts   = SimOpts{1, 1};
    static constexpr auto h2opts   = SimOpts{1, 2};
    static constexpr auto h3opts   = SimOpts{1, 3};
    static constexpr auto mhd2opts = mhdOpts(2);
    static constexpr auto mhd4opts = mhdOpts(4);

    using Layout1 = PHARE_Types<h1opts>::Hybrid::GridLayout_t;
    using Layout2 = PHARE_Types<h2opts>::Hybrid::GridLayout_t;
    using Layout3 = PHARE_Types<h3opts>::Hybrid::GridLayout_t;
    using MHD2    = PHARE_Types<mhd2opts>::MHD::GridLayout_t;
    using MHD4    = PHARE_Types<mhd4opts>::MHD::GridLayout_t;

    EXPECT_EQ(Layout1::options.field_ghost_width % 2, 0u);
    EXPECT_EQ(Layout2::options.field_ghost_width % 2, 0u);
    EXPECT_EQ(Layout3::options.field_ghost_width % 2, 0u);
    EXPECT_EQ(MHD2::options.field_ghost_width % 2, 0u);
    EXPECT_EQ(MHD4::options.field_ghost_width % 2, 0u);
}

} // namespace PHARE::core

int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
