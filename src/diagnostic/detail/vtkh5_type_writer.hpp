#ifndef PHARE_DIAGNOSTIC_DETAIL_VTK_H5_TYPE_WRITER_HPP
#define PHARE_DIAGNOSTIC_DETAIL_VTK_H5_TYPE_WRITER_HPP


#include "core/logger.hpp"
#include "core/utilities/meta/for_N.hpp"
#include "core/utilities/array.hpp"
#include "core/utilities/numeric.hpp"
#include "core/utilities/env.hpp"
#include "core/utilities/algorithm.hpp"
#include "mpi/mpi_utils.hpp"
#include "core/data/tensorfield/tensorfield.hpp"

#include "amr/resources_manager/amr_utils.hpp"

#include "diagnostic/diagnostic_writer.hpp"

#include "hdf5/detail/h5/h5_file.hpp"

#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>
#include <utility>
#include <algorithm>
#include <unordered_map>

#if !defined(PHARE_DIAG_DOUBLES)
#error // PHARE_DIAG_DOUBLES not defined
#endif


namespace PHARE::diagnostic::vtkh5
{

using namespace hdf5::h5;


template<std::size_t dim>
struct HierarchyData
{
    // data is duplicated in lower dimensions to fit a 3d view
    //  so 2d data is * 2
    //  and 1d data is * 4
    constexpr static auto X_TIMES = std::array{4, 2, 1}[dim - 1];

    std::size_t static constexpr boxValsIn3D = 6; // lo0, up0, lo1, up1, lo2, up2

    static auto& INSTANCE()
    {
        static HierarchyData data;
        return data;
    }

    static void reset(auto& h5Writer) // called once per dump
    {
        PHARE_LOG_SCOPE(3, "HierarchyData<H5Writer::reset");

        auto const maxLevels = h5Writer.modelView().maxLevel() + 1;
        auto& data           = INSTANCE();

        data.level_data_size.resize(maxLevels);
        data.n_boxes_per_level.resize(maxLevels);
        data.level_boxes_per_rank.resize(maxLevels);
        data.level_rank_data_size.resize(maxLevels);
        data.flattened_level_boxes.resize(maxLevels);

        h5Writer.modelView().onLevels(
            [&](auto const& level) {
                auto const ilvl = level.getLevelNumber();

                data.n_boxes_per_level[ilvl]    = 0;
                data.level_boxes_per_rank[ilvl] = amr::boxesPerRankOn<dim>(level);
                data.flattened_level_boxes[ilvl].clear();
                if (mpi::rank() == 0)
                    data.flattened_level_boxes[ilvl]
                        = flatten_boxes(data.level_boxes_per_rank[ilvl]);

                for (std::size_t i = 0; i < data.level_boxes_per_rank[ilvl].size(); ++i)
                {
                    data.level_rank_data_size[ilvl].resize(mpi::size());

                    data.level_rank_data_size[ilvl][i] = 0;
                    for (auto box : data.level_boxes_per_rank[ilvl][i])
                    {
                        box.upper += 1;                                             // all primal
                        data.level_rank_data_size[ilvl][i] += box.size() * X_TIMES; // no ghosts
                    }
                    data.n_boxes_per_level[ilvl] += data.level_boxes_per_rank[ilvl][i].size();
                }

                data.level_data_size[ilvl] = core::sum(data.level_rank_data_size[ilvl]);
            },
            [&](int const ilvl) { // ilvl does not exist currently
                data.level_data_size[ilvl]   = 0;
                data.n_boxes_per_level[ilvl] = 0;
                data.level_rank_data_size[ilvl].clear();
                data.level_rank_data_size[ilvl].resize(mpi::size());
                data.level_boxes_per_rank[ilvl].clear();
                data.level_boxes_per_rank[ilvl].resize(mpi::size());
                data.flattened_level_boxes[ilvl].clear();
            },
            h5Writer.minLevel, h5Writer.maxLevel);
    }


    auto static flatten_boxes(auto const& boxes_per_rank)
    {
        auto constexpr empty_box = core::ConstArray<int, boxValsIn3D>(0);

        std::vector<std::array<int, boxValsIn3D>> data;
        data.reserve(
            core::sum_from(boxes_per_rank, [](auto const& boxes) { return boxes.size(); }));
        for (auto const& boxes : boxes_per_rank)
            for (auto const& box : boxes)
            {
                auto& flat = data.emplace_back(empty_box);
                for (std::size_t i = 0; i < dim; ++i)
                {
                    flat[0 + i * 2] = box.lower[i];
                    flat[1 + i * 2] = box.upper[i];
                }
            }
        return data;
    }

    std::vector<std::vector<std::array<int, boxValsIn3D>>> flattened_level_boxes;
    std::vector<std::vector<std::vector<core::Box<int, dim>>>> level_boxes_per_rank;
    // row/box counts are 64 bit, a single dump of a large 2d/3d run overflows 32 bits
    std::vector<std::vector<std::size_t>> level_rank_data_size;
    std::vector<std::size_t> n_boxes_per_level, level_data_size;
};


template<typename Writer>
class H5TypeWriter : public PHARE::diagnostic::TypeWriter
{
    using FloatType = std::conditional_t<PHARE_DIAG_DOUBLES, double, float>;
    // on disk type of the Steps/ offsets, mandated by VTK: its own writer stores them as
    //  vtkIdType / H5T_STD_I64LE. In memory the counts stay std::size_t, which is what
    //  box.size() and HighFive getDimensions/select/resize give and take. Narrowing this
    //  saturates the offsets - HDF5 clamps rather than wraps - and every step past the
    //  limit then points at the same rows, so readers replay one frozen timestep.
    using VTKOffsetType                        = std::int64_t;
    using HierData                             = HierarchyData<Writer::dimension>;
    using ModelView                            = Writer::ModelView;
    using physical_quantity_type               = ModelView::physical_quantity_type;
    using Attributes                           = Writer::Attributes;
    std::string static inline const base       = "/VTKHDF";
    std::string static inline const level_base = base + "/Level";
    std::string static inline const step_level = base + "/Steps/Level";
    auto static inline const level_data_path
        = [](auto const ilvl) { return level_base + std::to_string(ilvl) + "/PointData/data"; };
    std::size_t static constexpr steps_chunk_size         = 1024;
    std::size_t static constexpr amr_box_chunk_size       = 1024;
    std::size_t static inline const data_chunk_size_bytes = core::get_env_as(
        "PHARE_VTKHDF_CHUNK_BYTES", std::size_t{1024 * 1024}); // default = 1 MebiByte (MiB)


public:
    static constexpr auto dimension = Writer::dimension;

    H5TypeWriter(Writer& h5Writer)
        : h5Writer_{h5Writer}
    {
    }

    virtual void setup(DiagnosticProperties&) = 0;

    void writeFileAttributes(DiagnosticProperties const&, Attributes const&);

    //------ valid for all h5type writers -------------------------------------
    void flush() { fileData_.clear(); }

    void finalize(DiagnosticProperties& diagnostic)
    {
        // we close the file by removing the associated file
        // from the map. This is done only at flush time otherwise
        ++diagnostic.dumpIdx;

        assert(diagnostic.params.contains("flush_every"));

        std::size_t flushEvery = diagnostic.param<std::size_t>("flush_every");

        if (flushEvery != Writer::flush_never and diagnostic.dumpIdx % flushEvery == 0)
        {
            fileData_.erase(diagnostic.quantity);
            assert(fileData_.count(diagnostic.quantity) == 0);
        }
    }

protected:
    class VTKFileInitializer;

    class VTKFileWriter;


    auto& getOrCreateH5File(DiagnosticProperties const& diagnostic)
    {
        if (!fileExistsFor(diagnostic))
            fileData_.emplace(diagnostic.quantity, this->h5Writer_.makeFile(diagnostic));
        return *fileData_.at(diagnostic.quantity);
    }

    bool fileExistsFor(DiagnosticProperties const& diagnostic) const
    {
        return fileData_.count(diagnostic.quantity);
    }


    Writer& h5Writer_;
    std::unordered_map<std::string, std::unique_ptr<HighFiveFile>> fileData_;
};


template<typename Writer>
void H5TypeWriter<Writer>::writeFileAttributes(DiagnosticProperties const& prop,
                                               Attributes const& attrs)
{
    if (fileExistsFor(prop)) // otherwise qty not supported (yet)
        h5Writer_.writeGlobalAttributeDict(*fileData_.at(prop.quantity), attrs, "/");
}


template<typename Writer>
class H5TypeWriter<Writer>::VTKFileInitializer
{
    auto static constexpr primal_qty  = physical_quantity_type::all_primal_field;
    auto static constexpr boxValsIn3D = HierData::boxValsIn3D;

public:
    VTKFileInitializer(DiagnosticProperties const& prop, H5TypeWriter<Writer>* const typewriter);

    void initFileLevel(int const ilvl);

    std::size_t initFieldFileLevel(auto const ilvl) { return initAnyFieldLevel(ilvl); }

    template<std::size_t rank = 2>
    std::size_t initTensorFieldFileLevel(auto const ilvl)
    {
        return initAnyFieldLevel<core::detail::tensor_field_dim_from_rank<rank>()>(ilvl);
    }

private:
    auto level_spacing(int const lvl) const
    {
        auto const mesh_size = typewriter->h5Writer_.modelView().cellWidth();
        return core::for_N_make_array<dimension>(
            [&](auto i) { return static_cast<float>(mesh_size[i] / std::pow(2, lvl)); });
    }

    template<std::size_t N = 1>
    std::size_t initAnyFieldLevel(auto const ilvl)
    {
        auto const chunk_rows
            = std::max<std::size_t>(1, data_chunk_size_bytes / (N * sizeof(FloatType)));
        h5file.create_resizable_2d_data_set<FloatType, N>(level_data_path(ilvl), chunk_rows, N);
        initFileLevel(ilvl);
        if (!isDumpedLevel(ilvl))
        {
            zero_boxes(ilvl);
            return data_offset;
        }
        resize_boxes(ilvl);
        resize_data<N>(ilvl);
        return data_offset;
    }

    // dump_level only writes levels in [minLevel, maxLevel], but NSteps grows on every dump
    NO_DISCARD bool isDumpedLevel(std::size_t const ilvl) const
    {
        auto const& h5Writer = typewriter->h5Writer_;
        return ilvl >= h5Writer.minLevel and ilvl <= h5Writer.maxLevel;
    }

    // keep every level at one Steps entry per NSteps, a level not dumped has no data this step
    void zero_boxes(int const ilvl);


    template<std::size_t N = 1>
    void resize_data(int const ilvl);

    void resize_boxes(int const ilvl);

    // the Steps/ datasets are the only index a reader has from one dump to the next, so
    //  they are created and appended to here only, never inline: one place to be 64 bit in
    void create_step_offsets(std::string const& path)
    {
        h5file.create_resizable_1d_data_set<VTKOffsetType>(path, steps_chunk_size);
    }

    void append_step_offset(std::string const& path, std::size_t const offset)
    {
        assert(std::in_range<VTKOffsetType>(offset)); // never saturate an offset on write

        auto ds             = h5file.getDataSet(path);
        auto const old_size = ds.getDimensions()[0];
        ds.resize({old_size + 1});
        if (mpi::rank() == 0)
            ds.select({old_size}, {1}).write(static_cast<VTKOffsetType>(offset));
    }

    bool const newFile;
    DiagnosticProperties const& diagnostic;
    H5TypeWriter<Writer>* const typewriter;
    HighFiveFile& h5file;
    std::size_t data_offset;
    ModelView& modelView = typewriter->h5Writer_.modelView();
};


template<typename Writer>
class H5TypeWriter<Writer>::VTKFileWriter
{
    auto static constexpr primal_qty = physical_quantity_type::all_primal_field;


public:
    VTKFileWriter(DiagnosticProperties const& prop, H5TypeWriter<Writer>* const typewriter,
                  int const level, std::size_t const offset);

    void appendFieldPatchData(auto const& field, auto const& layout);

    template<std::size_t rank = 2>
    void appendTensorFieldPatchData(auto const& tf, auto const& layout);

    // one writer per level per dump, it holds the rows reserved for this rank on that level
    void writeLevel();

private:
    auto local_box(auto const& layout) const
    {
        return layout.AMRToLocal(layout.AMRBoxFor(primal_qty));
    }

    void reserve(std::size_t const nDataComponents)
    {
        if (levelDataOnRank.empty())
            levelDataOnRank.reserve(HierData::INSTANCE().level_rank_data_size[level][mpi::rank()]
                                    * nDataComponents);
    }

    DiagnosticProperties const& diagnostic;
    H5TypeWriter<Writer>* const typewriter;
    HighFiveFile& h5file;
    int const level;
    std::size_t const start_offset;
    std::size_t data_offset = start_offset;
    std::vector<FloatType> levelDataOnRank;
    ModelView& modelView = typewriter->h5Writer_.modelView();
};


template<typename Writer>
H5TypeWriter<Writer>::VTKFileInitializer::VTKFileInitializer(DiagnosticProperties const& prop,
                                                             H5TypeWriter<Writer>* const tw)
    : newFile{!tw->fileExistsFor(prop)}
    , diagnostic{prop}
    , typewriter{tw}
    , h5file{tw->getOrCreateH5File(prop)}
{
    {
        PHARE_LOG_SCOPE(3, "VTKFileInitializer::VTKFileInitializer::0");
        h5file.create_resizable_1d_data_set<FloatType>(base + "/Steps/Values", steps_chunk_size);
        auto steps_group = h5file.file().getGroup(base + "/Steps");
        if (!steps_group.hasAttribute("NSteps"))
            steps_group.template createAttribute<int>("NSteps", HighFive::DataSpace::From(0))
                .write(0);
        auto steps_attr = steps_group.getAttribute("NSteps");
        steps_attr.write(steps_attr.template read<int>() + 1);
    }

    {
        PHARE_LOG_SCOPE(3, "VTKFileInitializer::VTKFileInitializer::1");
        auto const& timestamp = typewriter->h5Writer_.timestamp();
        auto ds               = h5file.getDataSet(base + "/Steps/Values");
        auto const old_size   = ds.getDimensions()[0];
        ds.resize({old_size + 1});
        if (mpi::rank() == 0)
            ds.select({old_size}, {1}).write(timestamp);
    }

    if (newFile)
    {
        PHARE_LOG_SCOPE(3, "VTKFileInitializer::VTKFileInitializer::2");
        auto root = h5file.file().getGroup(base);

        if (!root.hasAttribute("Version"))
            root.template createAttribute<std::array<int, 2>>("Version", std::array<int, 2>{2, 2});

        if (!root.hasAttribute("Origin"))
            root.template createAttribute<std::array<float, 3>>("Origin",
                                                                std::array<float, 3>{0, 0, 0});

        if (!root.hasAttribute("Type"))
            root.template createAttribute<std::string>("Type", "OverlappingAMR");

        if (!root.hasAttribute("GridDescription"))
            root.template createAttribute<std::string>("GridDescription", "XYZ");
    }
}


template<typename Writer>
H5TypeWriter<Writer>::VTKFileWriter::VTKFileWriter(DiagnosticProperties const& prop,
                                                   H5TypeWriter<Writer>* const tw, int const ilvl,
                                                   std::size_t const offset)
    : diagnostic{prop}
    , typewriter{tw}
    , h5file{tw->getOrCreateH5File(prop)}
    , level{ilvl}
    , start_offset{offset}
{
}


template<typename Writer>
void H5TypeWriter<Writer>::VTKFileWriter::appendFieldPatchData(auto const& field,
                                                               auto const& layout)
{
    PHARE_LOG_SCOPE(3, "VTKFileWriter::appendFieldPatchData");

    auto const& frimal = core::convert_to_fortran_primal(modelView.tmpField(), field, layout);
    auto const size    = local_box(layout).size();
    auto const data    = frimal.data();

    reserve(1);
    for (std::uint16_t i = 0; i < HierData::X_TIMES; ++i)
        levelDataOnRank.insert(levelDataOnRank.end(), data, data + size);
    data_offset += size * HierData::X_TIMES;
}


template<typename Writer>
template<std::size_t rank>
void H5TypeWriter<Writer>::VTKFileWriter::appendTensorFieldPatchData(auto const& tf,
                                                                     auto const& layout)
{
    PHARE_LOG_SCOPE(3, "VTKFileWriter::appendTensorFieldPatchData");

    auto static constexpr N = core::detail::tensor_field_dim_from_rank<rank>();
    auto const& frimal
        = core::convert_to_fortran_primal(modelView.template tmpTensorField<rank>(), tf, layout);
    auto const size = local_box(layout).size();

    reserve(N);
    auto const first = levelDataOnRank.size();
    levelDataOnRank.resize(first + size * N * HierData::X_TIMES);
    auto out = levelDataOnRank.data() + first;
    for (std::uint16_t i = 0; i < HierData::X_TIMES; ++i)
        for (std::size_t p = 0; p < size; ++p, out += N)
            for (std::uint32_t c = 0; c < N; ++c)
                out[c] = frimal[c].data()[p];
    data_offset += size * HierData::X_TIMES;
}


template<typename Writer>
void H5TypeWriter<Writer>::VTKFileWriter::writeLevel()
{
    PHARE_LOG_SCOPE(3, "VTKFileWriter::writeLevel");

    auto const n_rows = data_offset - start_offset;
    if (n_rows == 0)
        return;

    // the rows reserved come from the level AMRBoxes, the rows written come from the
    //  patch layouts: two independent counts of the same thing. If they disagree, the
    //  next rank, or the next step, is indexed onto rows nobody wrote
    assert(n_rows == HierData::INSTANCE().level_rank_data_size[level][mpi::rank()]);

    auto ds           = h5file.getDataSet(level_data_path(level));
    auto const n_cols = ds.getDimensions()[1];
    assert(levelDataOnRank.size() == n_rows * n_cols);
    ds.select({start_offset, 0}, {n_rows, n_cols}).write_raw(levelDataOnRank.data());
}


template<typename Writer>
void H5TypeWriter<Writer>::VTKFileInitializer::initFileLevel(int const ilvl)
{
    PHARE_LOG_SCOPE(3, "VTKFileInitializer::initFileLevel");

    auto const lvl = std::to_string(ilvl);

    h5file.create_resizable_2d_data_set<int, boxValsIn3D>(level_base + lvl + "/AMRBox",
                                                          amr_box_chunk_size, boxValsIn3D);
    create_step_offsets(step_level + lvl + "/AMRBoxOffset");
    create_step_offsets(step_level + lvl + "/NumberOfAMRBox");
    create_step_offsets(step_level + lvl + "/PointDataOffset/data");

    auto level_group = h5file.file().getGroup(level_base + lvl);
    if (!level_group.hasAttribute("Spacing"))
    {
        PHARE_LOG_SCOPE(3, "VTKFileInitializer::initFileLevel::0");

        level_group.template createAttribute<std::array<float, dimension>>("Spacing",
                                                                           level_spacing(ilvl));

        level_group.createGroup("CellData");
        level_group.createGroup("FieldData");

        auto steps_group = h5file.file().getGroup(step_level + lvl);
        steps_group.createGroup("CellDataOffset");
        steps_group.createGroup("FieldDataOffset");
    }
}


template<typename Writer>
void H5TypeWriter<Writer>::VTKFileInitializer::zero_boxes(int const ilvl)
{
    PHARE_LOG_SCOPE(3, "VTKFileInitializer::zero_boxes");

    auto const lvl = std::to_string(ilvl);
    data_offset    = h5file.getDataSet(level_data_path(ilvl)).getDimensions()[0];

    append_step_offset(step_level + lvl + "/NumberOfAMRBox", 0);
    append_step_offset(step_level + lvl + "/AMRBoxOffset",
                       h5file.getDataSet(level_base + lvl + "/AMRBox").getDimensions()[0]);
    append_step_offset(step_level + lvl + "/PointDataOffset/data", data_offset);
}


template<typename Writer>
template<std::size_t N>
void H5TypeWriter<Writer>::VTKFileInitializer::resize_data(int const ilvl)
{
    PHARE_LOG_SCOPE(3, "VTKFileInitializer::resize_data");

    auto const& hier_data = HierData::INSTANCE();
    auto const lvl        = std::to_string(ilvl);
    auto const data_path  = level_data_path(ilvl);
    auto point_data_ds    = h5file.getDataSet(data_path);
    data_offset           = point_data_ds.getDimensions()[0];

    {
        PHARE_LOG_SCOPE(3, "VTKFileInitializer::resize_data::0");
        // this step starts where the last one stopped appending, by construction
        append_step_offset(step_level + lvl + "/PointDataOffset/data", data_offset);
    }

    PHARE_LOG_SCOPE(3, "VTKFileInitializer::resize_data::1");
    auto const& rank_data_sizes = hier_data.level_rank_data_size[ilvl];
    auto const& level_data_size = hier_data.level_data_size[ilvl];
    auto const new_size         = data_offset + level_data_size;

    point_data_ds.resize({new_size, N});
    for (int i = 0; i < mpi::rank(); ++i)
        data_offset += rank_data_sizes[i];
}


template<typename Writer>
void H5TypeWriter<Writer>::VTKFileInitializer::resize_boxes(int const ilvl)
{
    PHARE_LOG_SCOPE(3, "VTKFileInitializer::resize_boxes");

    auto const lvl          = std::to_string(ilvl);
    auto const& hier_data   = HierData::INSTANCE();
    auto const& total_boxes = hier_data.n_boxes_per_level[ilvl];

    {
        PHARE_LOG_SCOPE(3, "VTKFileInitializer::resize_boxes::0");
        append_step_offset(step_level + lvl + "/NumberOfAMRBox", total_boxes);
    }

    auto amrbox_ds  = h5file.getDataSet(level_base + lvl + "/AMRBox");
    auto box_offset = amrbox_ds.getDimensions()[0];

    {
        PHARE_LOG_SCOPE(3, "VTKFileInitializer::resize_boxes::1");
        append_step_offset(step_level + lvl + "/AMRBoxOffset", box_offset);
    }

    PHARE_LOG_SCOPE(3, "VTKFileInitializer::resize_boxes::2");
    amrbox_ds.resize({box_offset + total_boxes, boxValsIn3D});

    PHARE_LOG_SCOPE(3, "VTKFileInitializer::resize_boxes::3");
    if (mpi::rank() == 0 and total_boxes > 0)
        amrbox_ds.select({box_offset, 0}, {total_boxes, boxValsIn3D})
            .write(hier_data.flattened_level_boxes[ilvl]);
}


} // namespace PHARE::diagnostic::vtkh5

#endif // PHARE_DIAGNOSTIC_DETAIL_VTK_H5_TYPE_WRITER_HPP
