#include "phare_mpi.hpp" // IWYU pragma: keep

#include "amr/tagging/tag_filter.hpp"

#include <SAMRAI/geom/CartesianGridGeometry.h>
#include <SAMRAI/hier/BoxLevel.h>
#include <SAMRAI/hier/PatchHierarchy.h>
#include <SAMRAI/hier/VariableDatabase.h>
#include <SAMRAI/pdat/CellData.h>
#include <SAMRAI/pdat/CellVariable.h>
#include <SAMRAI/tbox/DatabaseBox.h>
#include <SAMRAI/tbox/MemoryDatabase.h>
#include <SAMRAI/tbox/SAMRAIManager.h>
#include <SAMRAI/tbox/SAMRAI_MPI.h>

#include "gtest/gtest.h"

#include <memory>
#include <set>
#include <utility>
#include <vector>

using namespace SAMRAI;

// One 2D level of 32x16 cells made of two patches, x in [0, 15] and [16, 31], so that tags next
// to x = 15.5 have neighbours in the other patch.
struct TwoPatchLevel : public ::testing::Test
{
    tbox::Dimension const dim{2};
    std::shared_ptr<hier::PatchHierarchy> hierarchy;
    int tagIdx = -1;

    TwoPatchLevel()
    {
        int const lo[] = {0, 0}, up[] = {31, 15};
        auto geomDB = std::make_shared<tbox::MemoryDatabase>("geometry");
        geomDB->putDatabaseBoxVector("domain_boxes", {tbox::DatabaseBox(dim, lo, up)});
        geomDB->putDoubleVector("x_lo", {0., 0.});
        geomDB->putDoubleVector("x_up", {32., 16.});
        auto geometry
            = std::make_shared<geom::CartesianGridGeometry>(dim, "TagFilterGeometry", geomDB);
        hierarchy = std::make_shared<hier::PatchHierarchy>("TagFilterHierarchy", geometry);

        // 1 ghost, as the model fields have: the geometry fixes its widest ghost layer when the
        // first level is made, and the filter's scratch copy of the tags needs 1
        auto* vardb = hier::VariableDatabase::getDatabase();
        auto var    = std::make_shared<pdat::CellVariable<int>>(dim, "TestTags", 1);
        tagIdx      = vardb->registerVariableAndContext(var, vardb->getContext("TestTagFilter"),
                                                        hier::IntVector::getOne(dim));

        hier::BoxContainer boxes;
        int localId = 0;
        for (auto const& [xlo, xup] : {std::pair{0, 15}, std::pair{16, 31}})
        {
            hier::Box box{hier::Index{xlo, 0}, hier::Index{xup, 15}, hier::BlockId{0}};
            box.setId(hier::BoxId{hier::LocalId{localId++}, 0});
            boxes.pushBack(box);
        }
        hierarchy->makeNewPatchLevel(0,
                                     hier::BoxLevel{boxes, hier::IntVector::getOne(dim), geometry});
        hierarchy->getPatchLevel(0)->allocatePatchData(tagIdx);
    }

    ~TwoPatchLevel() { hier::VariableDatabase::getDatabase()->removeVariable("TestTags"); }

    void tag(std::set<std::pair<int, int>> const& cells)
    {
        for (auto& patch : *hierarchy->getPatchLevel(0))
        {
            auto tags = std::dynamic_pointer_cast<pdat::CellData<int>>(patch->getPatchData(tagIdx));
            tags->fill(0);
            for (auto const& [i, j] : cells)
                if (patch->getBox().contains(hier::Index{i, j}))
                    (*tags)(pdat::CellIndex{hier::Index{i, j}}) = 1;
        }
    }

    std::set<std::pair<int, int>> tagged()
    {
        std::set<std::pair<int, int>> cells;
        for (auto& patch : *hierarchy->getPatchLevel(0))
        {
            auto tags = std::dynamic_pointer_cast<pdat::CellData<int>>(patch->getPatchData(tagIdx));
            auto const box = patch->getBox();
            for (auto it = box.begin(), end = box.end(); it != end; ++it)
                if ((*tags)(pdat::CellIndex{*it}) == 1)
                    cells.emplace((*it)[0], (*it)[1]);
        }
        return cells;
    }

    std::set<std::pair<int, int>> filtered(std::set<std::pair<int, int>> const& cells,
                                           int minTaggedAround)
    {
        tag(cells);
        PHARE::amr::TagFilter filter{1, dim};
        filter(hierarchy, 0, tagIdx, 0., minTaggedAround);
        return tagged();
    }
};


TEST_F(TwoPatchLevel, loneTagIsRemoved)
{
    EXPECT_TRUE(filtered({{5, 8}}, 4).empty());
}

TEST_F(TwoPatchLevel, oneCellWideLineIsRemovedIn2D)
{
    // 3 tagged cells in each 3x3 block: below the 2D default (4)
    EXPECT_TRUE(filtered({{4, 8}, {5, 8}, {6, 8}, {7, 8}}, 4).empty());
}

TEST_F(TwoPatchLevel, bandTipIsKept)
{
    // a band 2 cells wide: its tip cells see themselves, the cell beside and the 2 behind (4)
    std::set<std::pair<int, int>> band;
    for (int i = 3; i <= 10; ++i)
        band.insert({{i, 7}, {i, 8}});
    EXPECT_EQ(filtered(band, 4), band);
}

TEST_F(TwoPatchLevel, neighboursInTheOtherPatchCount)
{
    // each cell of this 2x2 block has 2 of its 4 tagged neighbours in the other patch
    std::set<std::pair<int, int>> const square{{15, 8}, {16, 8}, {15, 9}, {16, 9}};
    EXPECT_EQ(filtered(square, 4), square);
    EXPECT_TRUE(filtered(square, 5).empty());
}

TEST_F(TwoPatchLevel, rebuiltOrRemovedLevelIsReleased)
{
    tag({{5, 8}});
    PHARE::amr::TagFilter filter{1, dim};
    filter(hierarchy, 0, tagIdx, 0., 4);
    std::weak_ptr<hier::PatchLevel> const rebuilt = hierarchy->getPatchLevel(0);
    auto const boxes                              = hierarchy->getPatchLevel(0)->getBoxLevel();
    hierarchy->removePatchLevel(0);
    hierarchy->makeNewPatchLevel(0, *boxes);
    filter.onHierarchyChanged(*hierarchy);
    EXPECT_TRUE(rebuilt.expired());

    hierarchy->getPatchLevel(0)->allocatePatchData(tagIdx);
    tag({{5, 8}});
    filter(hierarchy, 0, tagIdx, 0., 4);
    std::weak_ptr<hier::PatchLevel> const removed = hierarchy->getPatchLevel(0);
    hierarchy->removePatchLevel(0);
    filter.onHierarchyChanged(*hierarchy);
    EXPECT_TRUE(removed.expired());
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
