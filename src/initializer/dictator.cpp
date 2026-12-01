
#include "initializer/data_provider.hpp"

#include "python3/pybind_def.hpp"

#include <dict.hpp>
#include <pybind11/functional.h> // IWYU pragma: keep
#include <pybind11/numpy.h>      // IWYU pragma: keep
#include <pybind11/pybind11.h>
#include <pybind11/stl.h> // IWYU pragma: keep

#include <cstddef>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>




using PHARE::initializer::InitFunction;
using PHARE::initializer::SpaceTimeFunction;


template<typename T>
void add(std::string const& path, T&& value)
{
    cppdict::add(path, std::forward<T>(value),
                 PHARE::initializer::PHAREDictHandler::INSTANCE().dict());
}

template<typename T>
void add_array_as_vector(std::string path, PHARE::pydata::py_array_t<T>& array)
{
    auto buf = array.request();

    if (buf.ndim != 1)
        throw std::runtime_error("Number of dimensions must be one");

    T* ptr = static_cast<T*>(buf.ptr);

    cppdict::add(path, std::vector<T>(ptr, ptr + buf.size),
                 PHARE::initializer::PHAREDictHandler::INSTANCE().dict());
}


PYBIND11_MODULE(dictator, m)
{
    // expose dict add function per template type to force casts/error when used from python
    m.def("add_size_t", add<std::size_t>, "add_size_t");
    m.def("add_optional_size_t", add<std::optional<std::size_t>>, "add_optional_size_t");

    m.def("add_bool", add<bool>, "add");
    m.def("add_int", add<int>, "add");
    m.def("add_vector_int", add<std::vector<int>>, "add");
    m.def("add_double", add<double>, "add");
    m.def("add_string", add<std::string>, "add");
    m.def("add_vector_string", add<std::vector<std::string>>, "add");

    m.def("addInitFunction1D", add<InitFunction<1>>, "add");
    m.def("addInitFunction2D", add<InitFunction<2>>, "add");
    m.def("addInitFunction3D", add<InitFunction<3>>, "add");

    m.def("add_space_time_function_1d", add<SpaceTimeFunction<1>>, "add");
    m.def("add_space_time_function_2d", add<SpaceTimeFunction<2>>, "add");
    m.def("add_space_time_function_3d", add<SpaceTimeFunction<3>>, "add");

    m.def("add_array_as_vector", add_array_as_vector<double>, "add_array_as_vector");

    m.def("stop", []() { PHARE::initializer::PHAREDictHandler::INSTANCE().stop(); });
}
