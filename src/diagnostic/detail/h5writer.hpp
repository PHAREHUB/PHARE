#ifndef PHARE_DETAIL_DIAGNOSTIC_HIGHFIVE_HPP
#define PHARE_DETAIL_DIAGNOSTIC_HIGHFIVE_HPP

#include "core/utilities/meta/type_meta.hpp"
#include "core/utilities/strings.hpp"
#include "mpi/mpi_utils.hpp"
#include "core/data/vecfield/vecfield_component.hpp"

#include "initializer/data_provider.hpp"

#include "diagnostic/diagnostic_model_view.hpp"
#include "hdf5/detail/h5/h5_file.hpp"


#include "diagnostic/diagnostic_props.hpp"
#include "diagnostic/detail/h5typewriter.hpp"
#include "diagnostic/detail/types/info.hpp"
#include "diagnostic/detail/types/meta.hpp"
#include "diagnostic/detail/types/fluid.hpp"
#include "diagnostic/detail/types/particle.hpp"
#include "diagnostic/detail/types/electromag.hpp"
#include "diagnostic/detail/types/mhd.hpp"

#include <unordered_set>


#if !defined(PHARE_DIAG_DOUBLES)
#error // PHARE_DIAG_DOUBLES not defined
#endif


namespace PHARE::diagnostic::h5
{
using namespace hdf5::h5;



template<typename ModelView>
class H5Writer
{
    using FloatType = std::conditional_t<PHARE_DIAG_DOUBLES, double, float>;

    static constexpr std::size_t timestamp_precision = 10;

public:
    using This       = H5Writer<ModelView>;
    using Model_t    = ModelView::Model_t;
    using GridLayout = ModelView::GridLayout;
    using Attributes = ModelView::PatchProperties;

    static constexpr auto dimension  = GridLayout::dimension;
    static constexpr auto READ_WRITE = HiFile::AccessMode::OpenOrCreate;

    // flush_never: disables manual file closing, but still occurrs via RAII
    static constexpr std::size_t flush_never = 0;

    template<typename Hierarchy, typename Model>
    H5Writer(Hierarchy& hier, Model& model, std::string const hifivePath, HiFile::AccessMode _flags)
        : modelView_{hier, model}
        , flags{_flags}
        , filePath_{hifivePath}
    {
        if constexpr (solver::is_hybrid_model_v<Model>)
        {
            typeWriters_ = {
                {"info", make_writer<InfoDiagnosticWriter<This>>()},
                {"meta", make_writer<MetaDiagnosticWriter<This>>()},
                {"fluid", make_writer<FluidDiagnosticWriter<This>>()},
                {"electromag", make_writer<ElectromagDiagnosticWriter<This>>()},
                {"particle", make_writer<ParticlesDiagnosticWriter<This>>()} //
            };
        }
        else if constexpr (solver::is_mhd_model_v<Model>)
        {
            typeWriters_ = {
                {"meta", make_writer<MetaDiagnosticWriter<This>>()},
                {"mhd", make_writer<MHDDiagnosticWriter<This>>()},
                {"electromag", make_writer<ElectromagDiagnosticWriter<This>>()} //
            };
        }
        else
            static_assert(!core::dependent_false_v<Model>, "Unsupported model type in H5Writer");
    }

    ~H5Writer() {}

    // files of the output directory already created by a writer of the run
    using FilesOfTheRun = std::unordered_set<std::string>;

    template<typename Hierarchy, typename Model>
    static auto make_unique(Hierarchy& hier, Model& model, initializer::PHAREDict const& dict,
                            std::shared_ptr<FilesOfTheRun> const& filesOfTheRun = nullptr)
    {
        std::string filePath     = dict["filePath"].template to<std::string>();
        HiFile::AccessMode flags = READ_WRITE;
        if (dict.contains("mode") and dict["mode"].template to<std::string>() == "overwrite")
            flags |= HiFile::Truncate;
        auto writer = std::make_unique<This>(hier, model, filePath, flags);

        // In a run with several models the writer of a model is bound to the levels of that
        // model, the only ones holding its data.
        if (dict.contains("min_level"))
            writer->minLevel = static_cast<std::size_t>(dict["min_level"].template to<int>());
        if (dict.contains("max_level"))
            writer->maxLevel = static_cast<std::size_t>(dict["max_level"].template to<int>());

        // Quantities another writer of the run writes too, each writer its levels of the same
        // file. HDF5 does not open a file twice through MPI-IO: such a file is closed at the end
        // of every dump, whatever flush_every. The writer that opens it first in the run creates
        // it, the others add to it: filesOfTheRun, common to the writers, says which one that is.
        if (dict.contains("shared_quantities"))
            for (auto const& quantity :
                 dict["shared_quantities"].template to<std::vector<std::string>>())
                writer->sharedQuantities_.insert(quantity);
        writer->filesOfTheRun_ = filesOfTheRun;

        return writer;
    }


    void dump(std::vector<DiagnosticProperties*> const&, double current_timestamp);
    void dump_level(std::size_t level, std::vector<DiagnosticProperties*> const& diagnostics,
                    double timestamp);

    // closes every open file, collective: all ranks have the same files open
    void flush()
    {
        for (auto& [_, typeWriter] : typeWriters_)
            typeWriter->flush();
    }

    template<typename String>
    auto getDiagnosticWriterForType(String& type)
    {
        return typeWriters_.at(type);
    }

    static std::string fileString(std::string fileStr)
    {
        if (fileStr[0] == '/')
            fileStr = fileStr.substr(1);
        std::replace(fileStr.begin(), fileStr.end(), '/', '_');
        return fileStr + ".h5";
    }

    auto makeFile(std::string const filename, HiFile::AccessMode const file_flag)
    {
        return std::make_unique<HighFiveFile>(filePath_ + "/" + filename, file_flag);
    }

    auto makeFile(DiagnosticProperties const& diagnostic)
    {
        return makeFile(fileString(diagnostic.quantity),
                        file_flags[diagnostic.type + diagnostic.quantity]);
    }


    static std::string getFullPatchPath(std::string timestamp, int iLevel, std::string globalCoords)
    {
        return "/t/" + timestamp + "/pl" + std::to_string(iLevel) + "/p" + globalCoords;
    }

    template<typename Type, typename Size>
    static void createDataSet(HighFiveFile& h5, std::string const& path, Size const& size)
    {
        if constexpr (std::is_same_v<Type, double>) // force doubles for floats for storage
            h5.create_data_set_per_mpi<FloatType>(path, size);
        else
            h5.create_data_set_per_mpi<Type>(path, size);
    }


    // global function when all path+key are the same
    template<typename Data>
    static void writeAttribute(HighFiveFile& h5, std::string const& path, std::string const& key,
                               Data const& value)
    {
        h5.write_attribute(path, key, value);
    }


    template<typename Dict>
    static void writeAttributeDict(HighFiveFile& h5, Dict dict, std::string path)
    {
        dict.visit([&](std::string const& key, auto const& val) {
            auto constexpr static unsupported
                = std::is_same_v<std::decay_t<decltype(val)>, std::vector<std::string>>;

            // the dict might have types that are not supported, but not actually contain
            //  any of the types at runtime
            if constexpr (!unsupported)
                h5.write_attributes_per_mpi(path, key, val);

            // runtime detection of unsupported types
            if (unsupported)
                throw std::runtime_error("Unsupported operation: Cannot write attribute: path("
                                         + path + "), key(" + key + ")");
        });
    }

    template<typename Dict>
    static void writeGlobalAttributeDict(HighFiveFile& h5, Dict dict, std::string path)
    {
        dict.visit(
            [&](std::string const& key, auto const& val) { h5.write_attribute(path, key, val); });
    }



    template<typename TensorField>
    static void writeTensorFieldAsDataset(HighFiveFile& h5, std::string path, TensorField& tField)
    {
        for (auto& [id, type] : core::Components::componentMap<TensorField::rank>())
            h5.write_data_set_flat<dimension>(path + "_" + id, tField.getComponent(type).data());
    }

    auto& modelView() { return modelView_; }
    auto timestamp() const { return timestamp_; }

private:
    ModelView modelView_;

public:
    std::size_t minLevel = 0, maxLevel = modelView_.maxLevel();
    HiFile::AccessMode flags;


private:
    double timestamp_ = 0;
    std::string filePath_;
    std::string patchPath_; // is passed around as "virtual write()" has no parameters
    Attributes fileAttributes_;

    std::unordered_map<std::string, HiFile::AccessMode> file_flags;
    std::unordered_set<std::string> sharedQuantities_;
    std::shared_ptr<FilesOfTheRun> filesOfTheRun_;

    // how the file of a diagnostic is opened by its first dump: as the run asks (`flags`), but
    // for a file another writer of the run has already created
    HiFile::AccessMode firstOpening_(DiagnosticProperties const& diagnostic)
    {
        if (filesOfTheRun_ and sharedQuantities_.count(diagnostic.quantity))
            if (!filesOfTheRun_->insert(fileString(diagnostic.quantity)).second)
                return READ_WRITE;
        return this->flags;
    }

    std::unordered_map<std::string, std::shared_ptr<H5TypeWriter<This>>> typeWriters_;

    template<typename Writer>
    std::shared_ptr<H5TypeWriter<This>> make_writer()
    {
        return std::make_shared<Writer>(*this);
    }


    void initializeDatasets_(std::vector<DiagnosticProperties*> const& diagnotics);
    void writeDatasets_(std::vector<DiagnosticProperties*> const& diagnotics);

    H5Writer(H5Writer const&)            = delete;
    H5Writer(H5Writer&&)                 = delete;
    H5Writer& operator=(H5Writer const&) = delete;
    H5Writer& operator=(H5Writer&&)      = delete;


    //  State of this class is controlled via "dump()"
    //  block public access to internal state
    friend class FluidDiagnosticWriter<This>;
    friend class ElectromagDiagnosticWriter<This>;
    friend class MHDDiagnosticWriter<This>;
    friend class ParticlesDiagnosticWriter<This>;
    friend class MetaDiagnosticWriter<This>;
    friend class InfoDiagnosticWriter<This>;
    friend class H5TypeWriter<This>;

    // used by friends start
    std::string getPatchPathAddTimestamp(int iLevel, std::string globalCoords)
    {
        return getFullPatchPath(core::to_string_with_precision(timestamp_, timestamp_precision),
                                iLevel, globalCoords);
    }


    auto& patchPath() const { return patchPath_; }
    // used by friends end
};



template<typename ModelView>
void H5Writer<ModelView>::dump(std::vector<DiagnosticProperties*> const& diagnostics,
                               double timestamp)
{
    timestamp_                   = timestamp;
    fileAttributes_["dimension"] = dimension;
    if constexpr (solver::is_hybrid_model_v<Model_t>)
        fileAttributes_["interpOrder"] = GridLayout::options.interp_order;
    fileAttributes_["layoutType"] = modelView_.getLayoutTypeString();
    fileAttributes_["domain_box"] = modelView_.domainBox();
    fileAttributes_["cell_width"] = modelView_.cellWidth();
    fileAttributes_["origin"]     = modelView_.origin();

    fileAttributes_["periodicities"] = modelView_.periodicities();

    for (auto* diagnostic : diagnostics)
        if (!file_flags.count(diagnostic->type + diagnostic->quantity))
            file_flags[diagnostic->type + diagnostic->quantity] = firstOpening_(*diagnostic);

    initializeDatasets_(diagnostics);
    writeDatasets_(diagnostics);

    for (auto* diagnostic : diagnostics)
    {
        typeWriters_.at(diagnostic->type)->finalize(*diagnostic);
        if (sharedQuantities_.count(diagnostic->quantity))
            typeWriters_.at(diagnostic->type)->close(*diagnostic);
        // don't truncate past first dump
        file_flags[diagnostic->type + diagnostic->quantity] = READ_WRITE;
    }
}

template<typename ModelView>
void H5Writer<ModelView>::dump_level(std::size_t level,
                                     std::vector<DiagnosticProperties*> const& diagnostics,
                                     double timestamp)
{
    // the model has no data outside its levels
    if (level < this->minLevel or level > this->maxLevel)
        return;

    std::size_t _minLevel = this->minLevel;
    std::size_t _maxLevel = this->maxLevel;

    this->minLevel = level;
    this->maxLevel = level;

    this->dump(diagnostics, timestamp);

    this->minLevel = _minLevel;
    this->maxLevel = _maxLevel;
}




template<typename ModelView>
void H5Writer<ModelView>::initializeDatasets_(std::vector<DiagnosticProperties*> const& diagnostics)
{
    std::size_t maxLocalLevel = 0;
    std::unordered_map<std::size_t, std::vector<std::string>> lvlPatchIDs;
    Attributes patchAttributes; // stores dataset info/size for synced MPI creation

    for (auto* diag : diagnostics)
        typeWriters_.at(diag->type)->createFiles(*diag);

    auto collectPatchAttributes = [&](GridLayout&, std::string patchID, std::size_t iLevel) {
        if (!lvlPatchIDs.count(iLevel))
            lvlPatchIDs.emplace(iLevel, std::vector<std::string>());

        lvlPatchIDs.at(iLevel).emplace_back(patchID);

        for (auto* diag : diagnostics)
        {
            typeWriters_.at(diag->type)->getDataSetInfo(*diag, iLevel, patchID, patchAttributes);
        }
        maxLocalLevel = iLevel;
    };

    modelView_.visitHierarchy(collectPatchAttributes, minLevel, maxLevel);

    // sets empty vectors in case current process lacks patch on a level
    std::size_t maxMPILevel = mpi::max(maxLocalLevel);
    for (std::size_t lvl = minLevel; lvl <= maxMPILevel; lvl++)
        if (!lvlPatchIDs.count(lvl))
            lvlPatchIDs.emplace(lvl, std::vector<std::string>());

    for (auto* diagnostic : diagnostics)
    {
        typeWriters_.at(diagnostic->type)
            ->initDataSets(*diagnostic, lvlPatchIDs, patchAttributes, maxMPILevel);
    }
}



template<typename ModelView>
void H5Writer<ModelView>::writeDatasets_(std::vector<DiagnosticProperties*> const& diagnostics)
{
    std::unordered_map<std::size_t, std::vector<std::pair<std::string, Attributes>>>
        patchAttributes;

    std::size_t maxLocalLevel = 0;
    auto writePatch = [&](GridLayout& gridLayout, std::string patchID, std::size_t iLevel) {
        if (!patchAttributes.count(iLevel))
            patchAttributes.emplace(iLevel, std::vector<std::pair<std::string, Attributes>>{});
        patchPath_ = getPatchPathAddTimestamp(iLevel, patchID);
        patchAttributes[iLevel].emplace_back(patchID,
                                             modelView_.getPatchProperties(patchID, gridLayout));
        for (auto* diagnostic : diagnostics)
            typeWriters_.at(diagnostic->type)->write(*diagnostic);
        maxLocalLevel = iLevel;
    };

    modelView_.visitHierarchy(writePatch, minLevel, maxLevel);

    std::size_t maxMPILevel = mpi::max(maxLocalLevel);
    // sets empty vectors in case current process lacks patch on a level
    for (std::size_t lvl = minLevel; lvl <= maxMPILevel; lvl++)
        if (!patchAttributes.count(lvl))
            patchAttributes.emplace(lvl, std::vector<std::pair<std::string, Attributes>>{});

    for (auto* diagnostic : diagnostics)
        typeWriters_.at(diagnostic->type)
            ->writeAttributes(*diagnostic, fileAttributes_, patchAttributes, maxMPILevel);
}



} /* namespace PHARE::diagnostic::h5 */

#endif /* PHARE_DETAIL_DIAGNOSTIC_HIGHFIVE_HPP */
