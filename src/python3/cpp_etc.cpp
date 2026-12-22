// This file is for the python module for everything besides C++ Simulators.


#include "core/def.hpp"
#include "core/def/phare_config.hpp"
#include "core/data/particles/particle_array.hpp"
#include "core/numerics/ohm/ohm.hpp"
#include "core/boundary/boundary_defs.hpp"

#include "core/models/options/mhd_options_def.hpp"
#include "core/models/external_field_updater_defs.hpp"

#include "amr/samrai.hpp"             // SamraiLifeCycle without simulators
#include "amr/wrappers/hierarchy.hpp" // for HierarchyRestarter::getRestartFileFullPath

#include "python3/pybind_def.hpp"
#include "python3/patch_data.hpp"
#include "pybind11/stl.h" // IWYU pragma: keep # std::vector/unordered_map casters

#include "core/utilities/timestamps.hpp"

#include "hdf5/phare_hdf5.hpp"
#include "simulator/simulator_runtime.hpp"

#if PHARE_HAS_HIGHFIVE
#include "hdf5/detail/h5/h5_file.hpp"

#include "SAMRAI/tbox/HDFDatabase.h"
#endif

#include <algorithm>
#include <filesystem>

namespace py = pybind11;

namespace PHARE::pydata
{

template<std::size_t dim>
void declareParticles(py::module& m)
{
    using Particle   = core::Particle<dim>;
    std::string name = "Particle_" + std::to_string(dim) + "D";
    py::class_<Particle, std::shared_ptr<Particle>>(m, name.c_str())
        .def_readonly("iCell", &Particle::iCell)
        .def_readonly("delta", &Particle::delta)
        .def_readonly("v", &Particle::v);

    using ParticleArray = core::ParticleArray<dim>;
    name                = "ParticleArray_" + std::to_string(dim) + "D";
    py::class_<ParticleArray, std::shared_ptr<ParticleArray>>(m, name.c_str())
        .def("size", &ParticleArray::size)
        .def("__len__", &ParticleArray::size)
        .def("__getitem__", [](ParticleArray& self, std::size_t const idx) -> auto& {
            if (idx >= self.size()) // python iteration stops on IndexError
                throw py::index_error();
            return self[idx];
        });
}


template<typename Type, std::size_t dimension>
void declarePatchData(py::module& m, std::string key)
{
    using PatchDataType = PatchData<Type, dimension>;
    py::class_<PatchDataType>(m, key.c_str())
        .def_readonly("patchID", &PatchDataType::patchID)
        .def_readonly("origin", &PatchDataType::origin)
        .def_readonly("lower", &PatchDataType::lower)
        .def_readonly("upper", &PatchDataType::upper)
        .def_readonly("nGhosts", &PatchDataType::nGhosts)
        .def_readonly("data", &PatchDataType::data);
}

template<std::size_t dim>
void declareDim(py::module& m)
{
    using CP         = core::ContiguousParticles<dim>;
    std::string name = "ContiguousParticles_" + std::to_string(dim);
    py::class_<CP, std::shared_ptr<CP>>(m, name.c_str())
        .def(py::init<std::size_t>())
        .def_readwrite("iCell", &CP::iCell)
        .def_readwrite("delta", &CP::delta)
        .def_readwrite("weight", &CP::weight)
        .def_readwrite("v", &CP::v)
        .def("size", &CP::size);

    name = "PatchData" + name;
    declarePatchData<CP, dim>(m, name.c_str());
}

auto pybind_version()
{
    std::stringstream ss;
    ss << PYBIND11_VERSION_MAJOR << ".";
    ss << PYBIND11_VERSION_MINOR << ".";
    ss << PHARE_TO_STR(PYBIND11_VERSION_PATCH);
    return ss.str();
}

namespace
{
    std::string first_restart_file(std::string const& folder)
    {
        namespace fs = std::filesystem;
        std::vector<fs::path> files;
        if (fs::is_directory(folder))
            for (auto const& entry : fs::recursive_directory_iterator(folder))
                if (entry.is_regular_file()
                    and entry.path().filename().string().starts_with("proc."))
                    files.push_back(entry.path());
        if (files.empty())
            throw std::runtime_error("no restart file under " + folder);
        return std::ranges::min(files).string();
    }

    double restored_time(std::string const& folder)
    {
        _PHARE_WITH_HIGHFIVE({
            auto const file = mpi::is_init()
                                  ? PHARE::amr::HierarchyRestarter::getRestartFileFullPath(folder)
                                  : first_restart_file(folder);
            if (!std::filesystem::exists(file))
                throw std::runtime_error("no restart file " + file + " under " + folder);

            {
                PHARE::hdf5::h5::HighFiveFile h5File{file, HighFive::File::ReadOnly,
                                                     /*para=*/false};
                auto const phare = h5File.file().getGroup("/phare");
                if (phare.hasAttribute("time"))
                {
                    double time = 0;
                    phare.getAttribute("time").read(time);
                    return time;
                }
            }

            SAMRAI::tbox::HDFDatabase db{"restored_time"};
            db.open(file);
            if (db.keyExists("TimeRefinementIntegrator"))
            {
                auto const integrator = db.getDatabase("TimeRefinementIntegrator");
                if (integrator->keyExists("d_integrator_time"))
                {
                    auto const time = integrator->getDouble("d_integrator_time");
                    db.close();
                    return time;
                }
            }
            db.close();
            throw std::runtime_error("restart file " + file + " holds no restart time");
        });

        throw std::runtime_error("PHARE not built with highfive support");
    }
} // namespace

auto samrai_version()
{
    std::stringstream ss;
    ss << SAMRAI_VERSION_MAJOR << ".";
    ss << SAMRAI_VERSION_MINOR << ".";
    ss << SAMRAI_VERSION_PATCHLEVEL;
    return ss.str();
}

PYBIND11_MODULE(cpp_etc, m)
{
    auto samrai_restart_file = [](std::string path) {
        return PHARE::amr::HierarchyRestarter::getRestartFileFullPath(path);
    };
    py::class_<core::Span<double>, py::smart_holder>(m, "Span");
    // buffer protocol so np.asarray(span) is a zero-copy (readonly) view
    py::class_<core::Span<double const>, py::smart_holder>(m, "ConstSpan", py::buffer_protocol())
        .def_buffer([](core::Span<double const> const& span) {
            return py::buffer_info(span.data(), span.size(), /*readonly=*/true);
        });
    // py::array, not py_array_t, so no forcecast copy can happen on the way in
    m.def("are_the_same_data", [](py::array const& array, core::Span<double const> const& span) {
        return array.data() == static_cast<void const*>(span.data());
    });
    py::class_<PyArrayWrapper<double>, py::smart_holder, core::Span<double>>(m, "PyWrapper");


    m.def("mpi_size", []() { return mpi::size(); });
    m.def("mpi_rank", []() { return mpi::rank(); });
    m.def("mpi_barrier", []() { mpi::barrier(); });
    m.def("mpi_abort", [](int const code) { mpi::abort(code); });
    m.def("mpi_initialized", []() { return mpi::is_init(); });
    m.def("mpi_hostname", []() { return mpi::hostname(); });
    m.def("mpi_is_root_rank_for_host", []() { return mpi::is_root_rank_for_host(); });

    py::class_<SamraiLifeCycle, std::shared_ptr<SamraiLifeCycle>>(m, "SamraiLifeCycle")
        .def(py::init<>())
        .def("reset", &SamraiLifeCycle::reset);

    py::class_<PHARE::amr::Hierarchy, std::shared_ptr<PHARE::amr::Hierarchy>>(m, "AMRHierarchy");
    m.def("make_hierarchy", []() { return PHARE::make_hierarchy(); });

    m.def("makePyArrayWrapper", makePyArrayWrapper<double>);

    py::enum_<core::TimeStepType>(m, "TimeStepType")
        .value("constant", core::TimeStepType::constant)
        .value("adaptive", core::TimeStepType::adaptive);

    m.def("phare_deps", []() {
        std::unordered_map<std::string, std::string> versions{{"pybind", pybind_version()},
                                                              {"samrai", samrai_version()}};
        _PHARE_WITH_HIGHFIVE(versions["highfive"] = HIGHFIVE_VERSION_STRING);
        return versions;
    });

    m.def("samrai_restart_file", samrai_restart_file);

    m.def("restart_path_for_time", [](std::string path, double timestamp) {
        return PHARE::amr::Hierarchy::restartFilePathForTime(path, timestamp);
    });

    m.def("phare_build_config", []() { return PHARE::build_config(); });

    m.def("patch_data_ids", [&](std::string const& path) -> std::vector<int> {
        _PHARE_WITH_HIGHFIVE({
            auto const& restart_file = samrai_restart_file(path);
            PHARE::hdf5::h5::HighFiveFile h5File{restart_file, HighFive::File::ReadOnly,
                                                 /*para=*/false};
            return h5File.read_data_set<int>("/phare/patch/ids");
        });

        throw std::runtime_error("PHARE not built with highfive support");
    });
    m.def("restored_time", restored_time);
    m.def("serialized_simulation_string", [&](std::string const& path) -> std::string {
        _PHARE_WITH_HIGHFIVE({
            auto const& restart_file = samrai_restart_file(path);
            PHARE::hdf5::h5::HighFiveFile h5File{restart_file, HighFive::File::ReadOnly,
                                                 /*para=*/false};
            return h5File.read_attribute("/phare", "serialized_simulation");
        });

        throw std::runtime_error("PHARE not built with highfive support");
    });

    py::enum_<core::ExternalFieldUpdaterType>(m, "ExternalFieldUpdaterType")
        .value("user-defined", core::ExternalFieldUpdaterType::UserDefined)
        .value("dipole", core::ExternalFieldUpdaterType::Dipole);


    py::enum_<MHDOpts::TimeIntegratorType>(m, "TimeIntegratorType")
        .value("euler", MHDOpts::TimeIntegratorType::Euler)
        .value("tvdrk2", MHDOpts::TimeIntegratorType::TVDRK2)
        .value("tvdrk3", MHDOpts::TimeIntegratorType::TVDRK3)
        .value("ssprk4_5", MHDOpts::TimeIntegratorType::SSPRK4_5);

    py::enum_<core::HyperMode>(m, "HyperMode")
        .value("constant", core::HyperMode::constant)
        .value("spatial", core::HyperMode::spatial);

    py::enum_<core::BoundaryType>(m, "BoundaryType")
        .value("none", core::BoundaryType::None)
        .value("reflective", core::BoundaryType::Reflective)
        .value("super_magnetofast_inflow", core::BoundaryType::SuperMagnetofastInflow)
        .value("open", core::BoundaryType::Open);

    declareDim<1>(m);
    declareDim<2>(m);
    declareDim<3>(m);

    declarePatchData<py_array_t<double>, 1>(m, "PatchPyArrayDouble_1D");
    declarePatchData<py_array_t<double>, 2>(m, "PatchPyArrayDouble_2D");
    declarePatchData<py_array_t<double>, 3>(m, "PatchPyArrayDouble_3D");

    declareParticles<1>(m);
    declareParticles<2>(m);
    declareParticles<3>(m);

    declarePatchData<core::ParticleArray<1>*, 1>(m, "PatchDataParticleArrayPtr_1D");
    declarePatchData<core::ParticleArray<2>*, 2>(m, "PatchDataParticleArrayPtr_2D");
    declarePatchData<core::ParticleArray<3>*, 3>(m, "PatchDataParticleArrayPtr_3D");
}

} // namespace PHARE::pydata
