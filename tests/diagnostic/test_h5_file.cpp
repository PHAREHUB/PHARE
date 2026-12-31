#include "phare_mpi.hpp"

#include "hdf5/detail/h5/h5_file.hpp"

#include "gtest/gtest.h"

#include <string>
#include <cstddef>
#include <filesystem>


using namespace PHARE;
using hdf5::h5::HiFile;
using hdf5::h5::HighFiveFile;

static std::string out_dir; // set in main


/* The ranks create objects together, but in between each accesses the file on its own, some more
 * than others. This must not change what their metadata caches hold of the collective reads, or
 * the next creation blocks or aborts. Trivial on one rank.
 */
TEST(HighFiveFileTest, ranksCanCreateTogetherAfterUnevenAccesses)
{
    std::string const path = out_dir + "/uneven_accesses.h5";
    std::size_t const size = 8;
    int const patches      = 300;
    int const reads        = 40000; // enough for HDF5 to resize an adaptive cache several times

    auto const dataset = [](int patch, std::string const& name) {
        return "/t/pl0/p" + std::to_string(patch) + "/" + name;
    };
    auto const create = [&](HighFiveFile& h5, std::string const& name) {
        for (int patch = 0; patch < patches; ++patch)
            h5.create_data_set<float>(dataset(patch, name), size);
    };

    {
        HighFiveFile h5{path, HiFile::ReadWrite | HiFile::Truncate};
        create(h5, "x");
        h5.create_data_set<float>("/elsewhere/x", size);
    }

    HighFiveFile h5{path, HiFile::ReadWrite}; // a dump adds to a file that has others already
    create(h5, "y");

    if (mpi::rank() == mpi::size() - 1)
        for (int i = 0; i < reads; ++i)
            h5.getDataSet("/elsewhere/x");

    create(h5, "z");

    for (int patch = 0; patch < patches; ++patch)
        EXPECT_TRUE(h5.exist(dataset(patch, "z")));
}


int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    MPI_Init(&argc, &argv);

    out_dir = "phare_outputs/test_h5_file/" + std::to_string(mpi::size());
    if (mpi::rank() == 0)
        std::filesystem::create_directories(out_dir);
    mpi::barrier();

    auto const result = RUN_ALL_TESTS();

    mpi::barrier();
    if (result == 0 and mpi::rank() == 0)
        std::filesystem::remove_all(out_dir);

    MPI_Finalize();
    return result;
}
