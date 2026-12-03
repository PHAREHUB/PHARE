#ifndef PHARE_TESTS_AMR_TOOLS_RESSOURCE_RESSOURCE_TEST_1D_HPP
#define PHARE_TESTS_AMR_TOOLS_RESSOURCE_RESSOURCE_TEST_1D_HPP

#include "core/data/grid/grid.hpp"
#include "core/data/ndarray/ndarray_vector.hpp"
#include "core/models/quantities/hybrid_quantities.hpp"
#include "phare_core.hpp"

#include "phare_mpi.hpp" // IWYU pragma: keep

#include "amr/resources_manager/resources_manager.hpp"

#include "simulator/simulator_def.hpp"

#include "input_config.h"
#include "tests/amr/resources_manager/test_resources_manager_basic_hierarchy.hpp"

#include <SAMRAI/hier/PatchHierarchy.h>
#include <SAMRAI/hier/PatchLevel.h>

#include <gtest/gtest.h>

#include <cstddef>
#include <memory>
#include <string>
#include <tuple>

using namespace PHARE::core;
using namespace PHARE::amr;


template<typename ResourcesUsers>
class aResourceUserCollection : public ::testing::Test
{
public:
    std::size_t constexpr static dimension    = 1;
    std::size_t constexpr static interp_order = 1;
    using Grid_t = Grid<NdArrayVector<dimension>, HybridQuantity::Scalar>;
    std::unique_ptr<BasicHierarchy> hierarchy;
    ResourcesManager<
        PHARE::core::PHARE_Types<PHARE::SimOpts{dimension, interp_order}>::Hybrid::GridLayout_t,
        Grid_t>
        resourcesManager;

    ResourcesUsers users;

    void SetUp()
    {
        auto s    = inputBase + std::string("/input/input_db_1d");
        hierarchy = std::make_unique<BasicHierarchy>(inputBase + std::string("/input/input_db_1d"));
        hierarchy->init();

        auto registerAndAllocate = [this](auto& resourcesUser) {
            auto& patchHierarchy = hierarchy->hierarchy;

            resourcesManager.registerResources(resourcesUser.user);

            double const initDataTime{0.0};

            for (int iLevel = 0; iLevel < patchHierarchy->getNumberOfLevels(); ++iLevel)
            {
                auto patchLevel = patchHierarchy->getPatchLevel(iLevel);
                for (auto& patch : *patchLevel)
                {
                    resourcesManager.allocate(resourcesUser.user, *patch, initDataTime);
                }
            }
        }; // end lambda

        std::apply(registerAndAllocate, users);
    }
};




#endif
