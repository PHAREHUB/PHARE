#ifndef PHARE_TESTS_AMR_SOLVERS_PERIODIC_HIERARCHY_HPP
#define PHARE_TESTS_AMR_SOLVERS_PERIODIC_HIERARCHY_HPP

#include <SAMRAI/geom/CartesianGridGeometry.h>
#include <SAMRAI/hier/Box.h>
#include <SAMRAI/hier/BoxLevel.h>
#include <SAMRAI/hier/BoxLevelConnectorUtils.h>
#include <SAMRAI/hier/PatchHierarchy.h>
#include <SAMRAI/tbox/MemoryDatabase.h>
#include <SAMRAI/tbox/SAMRAI_MPI.h>

#include <memory>
#include <string>
#include <vector>

// single-patch level 0 of a fully periodic 3D hierarchy on [0,1]^3, which can hold `maxLevels`
// levels at ratio 2 (addCubeLevel)
inline std::shared_ptr<SAMRAI::hier::PatchHierarchy> makePeriodicHierarchy3D(int nCells,
                                                                             int maxLevels = 1)
{
    auto const dim = SAMRAI::tbox::Dimension{3};

    auto geomDB  = std::make_shared<SAMRAI::tbox::MemoryDatabase>("Hall3DGeomDB");
    int lower[3] = {0, 0, 0};
    int upper[3] = {nCells - 1, nCells - 1, nCells - 1};
    std::vector<SAMRAI::tbox::DatabaseBox> dbBoxes;
    dbBoxes.emplace_back(dim, lower, upper);
    geomDB->putDatabaseBoxVector("domain_boxes", dbBoxes);

    double x_lo[3] = {0.0, 0.0, 0.0};
    double x_up[3] = {1.0, 1.0, 1.0};
    geomDB->putDoubleArray("x_lo", x_lo, 3);
    geomDB->putDoubleArray("x_up", x_up, 3);

    int periodicity[3] = {1, 1, 1};
    geomDB->putIntegerArray("periodic_dimension", periodicity, 3);

    auto hierDB = std::make_shared<SAMRAI::tbox::MemoryDatabase>("Hall3DHierarchyDB");
    hierDB->putInteger("max_levels", maxLevels);
    auto ratioDB = hierDB->putDatabase("ratio_to_coarser");
    int ratio[3] = {2, 2, 2};
    for (int ln = 1; ln < maxLevels; ++ln)
        ratioDB->putIntegerArray("level_" + std::to_string(ln), ratio, 3);

    auto geometry
        = std::make_shared<SAMRAI::geom::CartesianGridGeometry>(dim, "Hall3DGeom", geomDB);
    auto hierarchy
        = std::make_shared<SAMRAI::hier::PatchHierarchy>("Hall3DHierarchy", geometry, hierDB);

    SAMRAI::hier::Box domain{dim};
    static int boxCounter = 0;
    auto const rank       = SAMRAI::tbox::SAMRAI_MPI::getSAMRAIWorld().getRank();
    auto const gid        = SAMRAI::hier::GlobalId{SAMRAI::hier::LocalId{boxCounter++}, rank};
    domain.setBlockId(SAMRAI::hier::BlockId{0});
    domain.setId(SAMRAI::hier::BoxId{gid});
    domain.setLower(SAMRAI::hier::Index{std::vector<int>{0, 0, 0}});
    domain.setUpper(SAMRAI::hier::Index{std::vector<int>{nCells - 1, nCells - 1, nCells - 1}});

    SAMRAI::hier::BoxContainer levelBoxes;
    levelBoxes.push_back(domain);
    SAMRAI::hier::BoxLevel level0{levelBoxes, SAMRAI::hier::IntVector::getOne(dim), geometry};

    // A hand-built BoxLevel has no periodic images: "periodic_dimension" only sets up the
    // geometry's shift catalog, and SAMRAI adds the coarsest level's images in
    // GriddingAlgorithm::makeCoarsestLevel (BoxLevelConnectorUtils::addPeriodicImages), which
    // this fixture bypasses. Without them a RefineSchedule sees one isolated patch and leaves the
    // whole ghost layer to a coarser level that does not exist. Added here as makeCoarsestLevel
    // does.
    SAMRAI::hier::BoxLevelConnectorUtils blcu;
    blcu.addPeriodicImages(
        level0, geometry->getDomainSearchTree(),
        SAMRAI::hier::IntVector::max(hierarchy->getRequiredConnectorWidth(0, 0, true),
                                     SAMRAI::hier::IntVector::getOne(dim)));

    hierarchy->makeNewPatchLevel(0, level0);

    return hierarchy;
}

// a single-patch level `levelNumber` on the cube [lower, upper]^3 of its own index space. It has
// no periodic images: a schedule on it would not see across the periodic boundary.
inline void addCubeLevel(SAMRAI::hier::PatchHierarchy& hierarchy, int const levelNumber,
                         int const lower, int const upper)
{
    auto const dim        = SAMRAI::tbox::Dimension{3};
    static int boxCounter = 0;
    auto const rank       = SAMRAI::tbox::SAMRAI_MPI::getSAMRAIWorld().getRank();
    SAMRAI::hier::Box box{dim};
    box.setBlockId(SAMRAI::hier::BlockId{0});
    box.setId(
        SAMRAI::hier::BoxId{SAMRAI::hier::GlobalId{SAMRAI::hier::LocalId{boxCounter++}, rank}});
    box.setLower(SAMRAI::hier::Index{std::vector<int>{lower, lower, lower}});
    box.setUpper(SAMRAI::hier::Index{std::vector<int>{upper, upper, upper}});

    SAMRAI::hier::BoxContainer boxes;
    boxes.push_back(box);
    SAMRAI::hier::BoxLevel level{boxes, SAMRAI::hier::IntVector{dim, 1 << levelNumber},
                                 hierarchy.getGridGeometry()};
    hierarchy.makeNewPatchLevel(levelNumber, level);
}

#endif
