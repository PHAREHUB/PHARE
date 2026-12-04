

#include "initializer/data_provider.hpp"

#include "core/data/electromag/electromag.hpp"
#include "core/data/electrons/electrons.hpp"
#include "core/data/field/field.hpp"
#include "core/data/grid/grid.hpp"
#include "core/data/ions/ion_population/ion_population.hpp"
#include "core/data/ions/ion_population/particle_pack.hpp"
#include "core/data/ions/ions.hpp"
#include "core/data/ions/particle_initializers/maxwellian_particle_initializer.hpp"
#include "core/data/particles/particle_array.hpp"
#include "core/data/tensorfield/tensorfield.hpp"
#include "core/data/vecfield/vecfield.hpp"
#include "core/models/hybrid_state.hpp"
#include "phare_core.hpp"

#include "phare_mpi.hpp" // IWYU pragma: keep

#include "amr/resources_manager/resources_meta.hpp"

#include "simulator/simulator_def.hpp"

#include "tests/amr/resources_manager/test_resources_manager.hpp"
#include "tests/amr/resources_manager/test_resources_manager_basic_hierarchy.hpp"
#include "tests/initializer/init_functions.hpp"

#include <SAMRAI/tbox/SAMRAIManager.h>
#include <SAMRAI/tbox/SAMRAI_MPI.h>
#include <dict.hpp>

#include <gtest/gtest.h>

#include <algorithm>
#include <iterator>
#include <string>
#include <vector>

using namespace PHARE::initializer::test_fn::func_1d; // density/etc are here

static constexpr std::size_t dim         = 1;
static constexpr std::size_t interpOrder = 1;
using GridLayout_t
    = PHARE::core::PHARE_Types<PHARE::SimOpts{dim, interpOrder}>::Hybrid::GridLayout_t;


using Field1D          = Field<dim, HybridQuantity::Scalar>;
using Grid1D           = Grid<NdArrayVector<dim>, HybridQuantity::Scalar>;
using VecField1D       = VecField<Field1D, HybridQuantity>;
using SymTensorField1D = SymTensorField<Field1D, HybridQuantity>;
using IonPopulation1D  = IonPopulation<ParticleArray<1>, VecField1D, SymTensorField1D>;
using Ions1D           = Ions<IonPopulation1D, GridLayout_t>;
using Electromag1D     = Electromag<VecField1D>;
using Electrons1D      = Electrons<Ions1D>;
using HybridState1D    = HybridState<Electromag1D, Ions1D, Electrons1D>;

using MaxwellianParticleInitializer1D
    = MaxwellianParticleInitializer<ParticleArray<dim>, GridLayout_t>;

using InitFunctionT = PHARE::initializer::InitFunction<dim>;

PHARE::initializer::PHAREDict createInitDict()
{
    PHARE::initializer::PHAREDict dict;
    dict["ions"]["nbrPopulations"] = std::size_t{2};
    dict["ions"]["pop0"]["name"]   = std::string{"protons"};
    dict["ions"]["pop0"]["mass"]   = 1.;
    dict["ions"]["pop0"]["particle_initializer"]["name"]
        = std::string{"MaxwellianParticleInitializer"};
    dict["ions"]["pop0"]["particle_initializer"]["density"] = static_cast<InitFunctionT>(density);

    dict["ions"]["pop0"]["particle_initializer"]["bulk_velocity_x"]
        = static_cast<InitFunctionT>(vx);

    dict["ions"]["pop0"]["particle_initializer"]["bulk_velocity_y"]
        = static_cast<InitFunctionT>(vy);

    dict["ions"]["pop0"]["particle_initializer"]["bulk_velocity_z"]
        = static_cast<InitFunctionT>(vz);


    dict["ions"]["pop0"]["particle_initializer"]["thermal_velocity_x"]
        = static_cast<InitFunctionT>(vthx);

    dict["ions"]["pop0"]["particle_initializer"]["thermal_velocity_y"]
        = static_cast<InitFunctionT>(vthy);

    dict["ions"]["pop0"]["particle_initializer"]["thermal_velocity_z"]
        = static_cast<InitFunctionT>(vthz);


    dict["ions"]["pop0"]["particle_initializer"]["nbrPartPerCell"] = int{100};
    dict["ions"]["pop0"]["particle_initializer"]["charge"]         = -1.;
    dict["ions"]["pop0"]["particle_initializer"]["basis"]          = std::string{"Cartesian"};

    dict["ions"]["pop1"]["name"] = std::string{"alpha"};
    dict["ions"]["pop1"]["mass"] = 1.;
    dict["ions"]["pop1"]["particle_initializer"]["name"]
        = std::string{"MaxwellianParticleInitializer"};
    dict["ions"]["pop1"]["particle_initializer"]["density"] = static_cast<InitFunctionT>(density);

    dict["ions"]["pop1"]["particle_initializer"]["bulk_velocity_x"]
        = static_cast<InitFunctionT>(vx);

    dict["ions"]["pop1"]["particle_initializer"]["bulk_velocity_y"]
        = static_cast<InitFunctionT>(vy);

    dict["ions"]["pop1"]["particle_initializer"]["bulk_velocity_z"]
        = static_cast<InitFunctionT>(vz);


    dict["ions"]["pop1"]["particle_initializer"]["thermal_velocity_x"]
        = static_cast<InitFunctionT>(vthx);

    dict["ions"]["pop1"]["particle_initializer"]["thermal_velocity_y"]
        = static_cast<InitFunctionT>(vthy);

    dict["ions"]["pop1"]["particle_initializer"]["thermal_velocity_z"]
        = static_cast<InitFunctionT>(vthz);


    dict["ions"]["pop1"]["particle_initializer"]["nbrPartPerCell"] = int{100};
    dict["ions"]["pop1"]["particle_initializer"]["charge"]         = -1.;
    dict["ions"]["pop1"]["particle_initializer"]["basis"]          = std::string{"Cartesian"};

    dict["electromag"]["name"]             = std::string{"EM"};
    dict["electromag"]["electric"]["name"] = std::string{"E"};
    dict["electromag"]["magnetic"]["name"] = std::string{"B"};

    dict["electromag"]["magnetic"]["initializer"]["x_component"] = static_cast<InitFunctionT>(bx);
    dict["electromag"]["magnetic"]["initializer"]["y_component"] = static_cast<InitFunctionT>(by);
    dict["electromag"]["magnetic"]["initializer"]["z_component"] = static_cast<InitFunctionT>(bz);

    dict["electrons"]["pressure_closure"]["name"] = std::string{"isothermal"};
    dict["electrons"]["pressure_closure"]["Te"]   = 0.12;


    return dict;
}
static auto init_dict = createInitDict();

struct IonPopulation1D_P
{
    IonPopulation1D user{init_dict["ions"]["pop0"]};
};


struct VecField1D_P
{
    std::string name = "B";
    HybridQuantity::Vector qty{HybridQuantity::Vector::B};
    VecField1D user{name, qty};
};




struct Ions1D_P
{
    Ions1D user{init_dict["ions"]};
};




struct Electromag1D_P
{
    std::string name = "ElectroTest";
    Electromag1D user;
    Electromag1D_P()
        : user{init_dict["electromag"]}
    {
    }
};



struct HybridState1D_P
{
    HybridState1D user{init_dict};
};




using IonPop1DOnly          = std::tuple<IonPopulation1D_P>;
using VecField1DOnly        = std::tuple<VecField1D_P>;
using Ions1DOnly            = std::tuple<Ions1D_P>;
using VecField1DAndIonPop1D = std::tuple<VecField1D_P, IonPopulation1D_P>;
using Electromag1DOnly      = std::tuple<Electromag1D_P>;
using HybridState1DOnly     = std::tuple<HybridState1D_P>;

TYPED_TEST_SUITE_P(aResourceUserCollection);




TYPED_TEST_P(aResourceUserCollection, hasPointersValidOnlyWithGuard)
{
    TypeParam resourceUserCollection;

    auto check = [this](auto& resourceUserPack) {
        auto& hierarchy_   = this->hierarchy->hierarchy;
        auto& resourceUser = resourceUserPack.user;

        for (int iLevel = 0; iLevel < hierarchy_->getNumberOfLevels(); ++iLevel)
        {
            auto patchLevel = hierarchy_->getPatchLevel(iLevel);
            for (auto const& patch : *patchLevel)
            {
                auto dataOnPatch = this->resourcesManager.setOnPatch(*patch, resourceUser);
                EXPECT_TRUE(resourceUser.isUsable());
                EXPECT_FALSE(resourceUser.isSettable());
            }
            EXPECT_FALSE(resourceUser.isUsable());
            EXPECT_TRUE(resourceUser.isSettable());
        }
    };

    std::apply(check, resourceUserCollection);
}



TYPED_TEST_P(aResourceUserCollection, hasPointersValidWithEnumerate)
{
    TypeParam resourceUserCollection;

    auto check = [this](auto& resourceUserPack) {
        auto& hierarchy_   = this->hierarchy->hierarchy;
        auto& resourceUser = resourceUserPack.user;
        auto& rm           = this->resourcesManager;
        for (int iLevel = 0; iLevel < hierarchy_->getNumberOfLevels(); ++iLevel)
        {
            auto patchLevel = hierarchy_->getPatchLevel(iLevel);
            for (auto const& patch : rm.enumerate(*patchLevel, resourceUser))
            {
                EXPECT_TRUE(resourceUser.isUsable());
                EXPECT_FALSE(resourceUser.isSettable());
            }
            EXPECT_FALSE(resourceUser.isUsable());
            EXPECT_TRUE(resourceUser.isSettable());
        }
    };

    std::apply(check, resourceUserCollection);
}

TYPED_TEST_P(aResourceUserCollection, hasPointersValidWithBracketOperator)
{
    TypeParam resourceUserCollection;

    auto check = [this](auto& resourceUserPack) {
        auto& hierarchy_   = this->hierarchy->hierarchy;
        auto& resourceUser = resourceUserPack.user;
        auto& rm           = this->resourcesManager;
        for (int iLevel = 0; iLevel < hierarchy_->getNumberOfLevels(); ++iLevel)
        {
            auto patchLevel   = hierarchy_->getPatchLevel(iLevel);
            auto level_looper = rm.enumerate(*patchLevel, resourceUser);

            for (std::size_t i = 0; i < level_looper.size(); ++i)
            {
                auto const& _ = level_looper[i];
                EXPECT_TRUE(resourceUser.isUsable());
                EXPECT_FALSE(resourceUser.isSettable());
            }
            EXPECT_FALSE(resourceUser.isUsable());
            EXPECT_TRUE(resourceUser.isSettable());
        }
    };

    std::apply(check, resourceUserCollection);
}


TEST(usingResourcesManager, toGetTimeOfAResourcesUser)
{
    std::unique_ptr<BasicHierarchy> hierarchy;
    ResourcesManager<PHARE::core::PHARE_Types<PHARE::SimOpts{1, 1}>::Hybrid::GridLayout_t, Grid1D>
        resourcesManager;
    IonPopulation1D_P pop;
    static_assert(IsParticlesResource<ParticlesPack<ParticleArray<1>>>);

    auto s    = inputBase + std::string("/input/input_db_1d");
    hierarchy = std::make_unique<BasicHierarchy>(inputBase + std::string("/input/input_db_1d"));
    hierarchy->init();
    resourcesManager.registerResources(pop.user);
    auto& patchHierarchy = hierarchy->hierarchy;

    double const initDataTime{3.14};

    for (int iLevel = 0; iLevel < patchHierarchy->getNumberOfLevels(); ++iLevel)
    {
        auto patchLevel = patchHierarchy->getPatchLevel(iLevel);
        for (auto& patch : *patchLevel)
        {
            resourcesManager.allocate(pop.user, *patch, initDataTime);
            auto times = resourcesManager.getTimes(pop.user, *patch);

            EXPECT_TRUE(std::equal(std::begin(times) + 1, std::end(times), std::begin(times)));
            EXPECT_DOUBLE_EQ(initDataTime, times[0]);
        }
    }
}




REGISTER_TYPED_TEST_SUITE_P(aResourceUserCollection, hasPointersValidOnlyWithGuard,
                            hasPointersValidWithEnumerate, hasPointersValidWithBracketOperator);


typedef ::testing::Types<IonPop1DOnly, VecField1DOnly, Ions1DOnly, Electromag1DOnly,
                         HybridState1DOnly>
    MyTypes;
INSTANTIATE_TYPED_TEST_SUITE_P(testResourcesManager, aResourceUserCollection, MyTypes);



int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);

    SAMRAI::tbox::SAMRAI_MPI::init(&argc, &argv);
    SAMRAI::tbox::SAMRAIManager::initialize();
    SAMRAI::tbox::SAMRAIManager::startup();


    int testResult = RUN_ALL_TESTS();

    // Finalize
    SAMRAI::tbox::SAMRAIManager::shutdown();
    SAMRAI::tbox::SAMRAIManager::finalize();
    SAMRAI::tbox::SAMRAI_MPI::finalize();

    return testResult;
}
