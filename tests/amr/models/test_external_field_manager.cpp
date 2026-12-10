#include "amr/physical_models/external_field_manager.hpp"
#include "core/models/external_field_updater_defs.hpp"

#include "initializer/data_provider.hpp"

#include "phare_core.hpp"
#include "simulator/simulator_def.hpp"

#include "tests/core/models/test_external_field_fixtures.hpp"

#include "gtest/gtest.h"

#include <SAMRAI/hier/Patch.h>

#include <memory>
#include <vector>

using namespace PHARE;
using namespace PHARE::core;


namespace
{
constexpr SimOpts mhd_opts{.dimension           = 2,
                           .interp_order        = 1,
                           .reconstruction_type = MHDOpts::ReconstructionType::Constant,
                           .slope_limiter_type  = MHDOpts::SlopeLimiterType::None,
                           .riemann_solver_type = MHDOpts::RiemannSolverType::Rusanov};

using MHDTypes  = PHARE_Types<mhd_opts>::MHD;
using Manager_t = solver::ExternalFieldManager<MHDTypes::VecField_t, MHDTypes::GridLayout_t>;

initializer::PHAREDict dictWithADipole()
{
    initializer::PHAREDict dict;
    auto& externalField            = dict["external_field"];
    externalField["type"]          = static_cast<int>(ExternalFieldUpdaterType::Dipole);
    externalField["position"]["x"] = -0.5;
    externalField["position"]["y"] = 0.5;
    externalField["moment"]["x"]   = 0.3;
    externalField["moment"]["y"]   = -0.2;
    externalField["radius"]        = 0.;
    return dict;
}

initializer::PHAREDict dictWithATimeDependentField()
{
    initializer::PHAREDict dict;
    auto& externalField                = dict["external_field"];
    externalField["type"]              = static_cast<int>(ExternalFieldUpdaterType::UserDefined);
    externalField["is_time_dependent"] = true;
    auto const zero = spaceTimeFunction<2>([](Point<double, 2> const&, double) { return 0.; });
    for (auto const axis : {"x", "y", "z"})
    {
        externalField["potential"][axis]                 = zero;
        externalField["potential_time_derivative"][axis] = zero;
    }
    return dict;
}

struct FakeLevel
{
    int number;
    int getLevelNumber() const { return number; }
};

struct CountingResourcesManager
{
    int computations = 0;
    std::vector<std::shared_ptr<SAMRAI::hier::Patch>> enumerate(FakeLevel const&, auto&)
    {
        ++computations;
        return {};
    }
};

} // namespace


TEST(ExternalFieldManager, isDisabledWithoutExternalFieldKey)
{
    Manager_t manager{"model", initializer::PHAREDict{}};

    EXPECT_FALSE(manager.isEnabled());
    EXPECT_FALSE(manager.isTimeDependent());
    EXPECT_TRUE(manager.state().getRunTimeResourcesViewList().empty());
}


TEST(ExternalFieldManager, aDipoleIsStaticAndAllocatesB0Only)
{
    Manager_t manager{"model", dictWithADipole()};

    EXPECT_TRUE(manager.isEnabled());
    EXPECT_FALSE(manager.isTimeDependent());
    EXPECT_EQ(manager.state().getRunTimeResourcesViewList().size(), 1u);
}


TEST(ExternalFieldManager, aTimeDependentFieldAllocatesB0AndItsTimeDerivative)
{
    Manager_t manager{"model", dictWithATimeDependentField()};

    EXPECT_TRUE(manager.isEnabled());
    EXPECT_TRUE(manager.isTimeDependent());
    EXPECT_EQ(manager.state().getRunTimeResourcesViewList().size(), 2u);
}


TEST(ExternalFieldManager, updateAtTheSameTimeComputesOnce)
{
    Manager_t manager{"model", dictWithATimeDependentField()};
    CountingResourcesManager rm;
    FakeLevel level0{0};

    manager.initialize(rm, level0, 0.);
    EXPECT_EQ(rm.computations, 1);
    manager.update(rm, level0, 0.1);
    EXPECT_EQ(rm.computations, 2);
    manager.update(rm, level0, 0.1);
    EXPECT_EQ(rm.computations, 2);
    manager.update(rm, level0, 0.2);
    EXPECT_EQ(rm.computations, 3);
}


TEST(ExternalFieldManager, updateWithoutARecordComputes)
{
    Manager_t manager{"model", dictWithATimeDependentField()};
    CountingResourcesManager rm;
    FakeLevel level0{0};

    manager.update(rm, level0, 0.1);
    EXPECT_EQ(rm.computations, 1);
}


TEST(ExternalFieldManager, initializeAlwaysComputes)
{
    Manager_t manager{"model", dictWithATimeDependentField()};
    CountingResourcesManager rm;
    FakeLevel level0{0};

    manager.initialize(rm, level0, 0.1);
    manager.initialize(rm, level0, 0.1);
    EXPECT_EQ(rm.computations, 2);
}


TEST(ExternalFieldManager, initializeOverwritesTheRecord)
{
    Manager_t manager{"model", dictWithATimeDependentField()};
    CountingResourcesManager rm;
    FakeLevel level0{0};

    manager.update(rm, level0, 0.2);
    EXPECT_EQ(rm.computations, 1);
    manager.initialize(rm, level0, 0.1);
    EXPECT_EQ(rm.computations, 2);
    manager.update(rm, level0, 0.1);
    EXPECT_EQ(rm.computations, 2);
    manager.update(rm, level0, 0.2);
    EXPECT_EQ(rm.computations, 3);
}


TEST(ExternalFieldManager, levelsAreIndependent)
{
    Manager_t manager{"model", dictWithATimeDependentField()};
    CountingResourcesManager rm;
    FakeLevel level0{0}, level1{1};

    manager.update(rm, level0, 0.1);
    manager.update(rm, level1, 0.1);
    EXPECT_EQ(rm.computations, 2);
    manager.update(rm, level0, 0.1);
    EXPECT_EQ(rm.computations, 2);
}


TEST(ExternalFieldManager, aStaticFieldIsNeverUpdated)
{
    Manager_t manager{"model", dictWithADipole()};
    CountingResourcesManager rm;
    FakeLevel level0{0};

    manager.update(rm, level0, 0.1);
    manager.update(rm, level0, 0.2);
    EXPECT_EQ(rm.computations, 0);
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
