#include "phare_mpi.hpp" // IWYU pragma: keep

#include "phare_core.hpp"
#include "simulator/simulator_def.hpp"

#include "amr/tagging/concrete_tagger.hpp"

#include <SAMRAI/hier/Box.h>
#include <SAMRAI/hier/Patch.h>
#include <SAMRAI/hier/PatchDescriptor.h>
#include <SAMRAI/pdat/CellData.h>
#include <SAMRAI/pdat/CellDataFactory.h>
#include <SAMRAI/pdat/CellIndex.h>
#include <SAMRAI/tbox/SAMRAIManager.h>
#include <SAMRAI/tbox/SAMRAI_MPI.h>

#include "gtest/gtest.h"

#include <cstddef>
#include <memory>
#include <numeric>
#include <string>
#include <string_view>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>

using namespace SAMRAI;

// minimal model for the tagger: only the saved tags are used
template<std::size_t dim>
struct ModelWithTags : public PHARE::solver::IPhysicalModel<PHARE::amr::SAMRAI_Types>
{
    using Super           = PHARE::solver::IPhysicalModel<PHARE::amr::SAMRAI_Types>;
    using gridlayout_type = PHARE::core::PHARE_Types<PHARE::SimOpts{dim, 1}>::Hybrid::GridLayout_t;
    static constexpr std::size_t dimension       = dim;
    static constexpr std::string_view model_name = "HybridModel";

    ModelWithTags()
        : Super{std::string{model_name}}
    {
    }

    // like the real guard, it does something when destroyed: the compiler would call it unused
    struct OnPatchGuard
    {
        ~OnPatchGuard() {}
    };
    OnPatchGuard setOnPatch(hier::Patch const&) { return {}; }

    void initialize(level_t&) override {}
    void allocate(patch_t&, double const) override {}
    std::vector<std::pair<std::string, int>> restartPatchData() const override { return {}; }
    void fillMessengerInfo(std::unique_ptr<PHARE::amr::IMessengerInfo> const&) const override {}
    void initializeExternalField(level_t&, double) override {}
    void updateExternalField(level_t&, double) override {}

    std::unordered_map<std::string, std::shared_ptr<PHARE::core::NdArrayVector<dim, int>>> tags;
};


// gives every cell a different value, so that a cell saved at the place of another shows
template<typename Model>
struct NumberEveryCell : public PHARE::amr::TaggerStrategy<Model>
{
    void tag(Model&, Model::gridlayout_type const& layout, int* tags) const override
    {
        std::iota(tags, tags + PHARE::core::product(layout.nbrCells()), 1);
    }
};


template<typename Dimension_t>
struct TaggedPatch : public ::testing::Test
{
    static constexpr std::size_t dim = Dimension_t::value;
    using Model                      = ModelWithTags<dim>;

    Model model;
    std::shared_ptr<hier::PatchDescriptor> descriptor = std::make_shared<hier::PatchDescriptor>();
    int const tagIndex                                = descriptor->definePatchDataComponent(
        "tags", std::make_shared<pdat::CellDataFactory<int>>(
                    1, hier::IntVector::getZero(tbox::Dimension{dim})));
    hier::Patch patch{box(), descriptor};

    TaggedPatch()
    {
        patch.setPatchLevelNumber(0);
        patch.allocatePatchData(tagIndex);
        PHARE::amr::ConcreteTagger<Model> tagger{std::make_unique<NumberEveryCell<Model>>()};
        tagger.tag(model, patch, tagIndex);
    }

    // another number of cells in each direction, so that swapped directions show
    static hier::Box box()
    {
        hier::Index const lower{tbox::Dimension{dim}, 0};
        hier::Index upper{lower};
        for (int iDim = 0; iDim < static_cast<int>(dim); ++iDim)
            upper[iDim] = 4 + iDim;
        return hier::Box{lower, upper, hier::BlockId{0}};
    }

    int samraiTag(hier::Index const& cell) const
    {
        auto const tags
            = std::dynamic_pointer_cast<pdat::CellData<int>>(patch.getPatchData(tagIndex));
        return (*tags)(pdat::CellIndex{cell});
    }

    int savedTag(hier::Index const& cell) const
    {
        auto const& [patchKey, savedTags] = *model.tags.begin();
        return (*savedTags)(PHARE::core::Point{
            PHARE::core::for_N_make_array<dim>([&](auto iDim) { return cell[iDim]; })});
    }
};

template<std::size_t dim>
using Dimension = std::integral_constant<std::size_t, dim>;

using Dimensions = ::testing::Types<Dimension<1>, Dimension<2>, Dimension<3>>;
TYPED_TEST_SUITE(TaggedPatch, Dimensions);


TYPED_TEST(TaggedPatch, savedTagsAreThoseOfSamraiInEveryCell)
{
    ASSERT_EQ(this->model.tags.size(), 1u);
    for (auto const& cell : this->patch.getBox())
        EXPECT_EQ(this->savedTag(cell), this->samraiTag(cell)) << "cell " << cell;
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);

    tbox::SAMRAI_MPI::init(&argc, &argv);
    tbox::SAMRAIManager::initialize();
    tbox::SAMRAIManager::startup();

    int testResult = RUN_ALL_TESTS();

    tbox::SAMRAIManager::shutdown();
    tbox::SAMRAIManager::finalize();
    tbox::SAMRAI_MPI::finalize();

    return testResult;
}
