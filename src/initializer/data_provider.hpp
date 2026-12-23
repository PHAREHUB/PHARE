#ifndef DATA_PROVIDER_HPP
#define DATA_PROVIDER_HPP

#include <memory>
#include <string>
#include <vector>
#include <optional>
#include <functional>
#include <type_traits>

#include "core/def.hpp"
#include "core/utilities/span.hpp"

#include "dict.hpp"

namespace cppdict
{
/**
 * @brief reads a scoped enum stored in the dict as its underlying integer.
 *
 * overloads cppdict::get_value
 */
template<typename Enum, typename... Types>
    requires(std::is_enum_v<Enum>)
Enum get_value(Dict<Types...> const& dict, std::string const& path, Enum const default_value,
               char delimiter = '/')
{
    return static_cast<Enum>(
        get_value(dict, detail::split_string(path, delimiter), static_cast<int>(default_value)));
}

//! the value at `path`, or nullopt when a node of the path is absent
template<typename T, typename... Types>
std::optional<T> get_optional(Dict<Types...> const& dict, std::string const& path,
                              char delimiter = '/')
{
    if (auto leaf = get(detail::split_string(path, delimiter), 0, dict))
        return leaf->template to<T>();
    return std::nullopt;
}
} // namespace cppdict


namespace PHARE
{
namespace initializer
{
    template<typename ReturnType, std::size_t dim>
    struct InitFunctionHelper
    {
    };

    template<>
    struct InitFunctionHelper<double, 1>
    {
        using return_type = std::shared_ptr<core::Span<double>>;
        using param_type  = core::Span<double const> const&;
        using type        = std::function<return_type(param_type)>;
    };

    template<>
    struct InitFunctionHelper<double, 2>
    {
        using return_type = std::shared_ptr<core::Span<double>>;
        using param_type  = core::Span<double const> const&;
        using type        = std::function<return_type(param_type, param_type)>;
    };

    template<>
    struct InitFunctionHelper<double, 3>
    {
        using return_type = std::shared_ptr<core::Span<double>>;
        using param_type  = core::Span<double const> const&;
        using type        = std::function<return_type(param_type, param_type, param_type)>;
    };

    template<std::size_t dim>
    using InitFunction = InitFunctionHelper<double, dim>::type;


    template<typename ReturnType, std::size_t dim>
    struct SpaceTimeFunctionHelper
    {
    };

    template<>
    struct SpaceTimeFunctionHelper<double, 1>
    {
        using return_type = std::shared_ptr<core::Span<double>>;
        using param_type  = core::Span<double const> const&;
        using type        = std::function<return_type(param_type, double)>;
    };

    template<>
    struct SpaceTimeFunctionHelper<double, 2>
    {
        using return_type = std::shared_ptr<core::Span<double>>;
        using param_type  = core::Span<double const> const&;
        using type        = std::function<return_type(param_type, param_type, double)>;
    };

    template<>
    struct SpaceTimeFunctionHelper<double, 3>
    {
        using return_type = std::shared_ptr<core::Span<double>>;
        using param_type  = core::Span<double const> const&;
        using type        = std::function<return_type(param_type, param_type, param_type, double)>;
    };

    template<std::size_t dim>
    using SpaceTimeFunction = SpaceTimeFunctionHelper<double, dim>::type;


    using PHAREDict
        = cppdict::Dict<bool, int, std::vector<int>, double, std::vector<double>, std::size_t,
                        std::optional<std::size_t>, std::string, std::vector<std::string>,
                        InitFunction<1>, InitFunction<2>, InitFunction<3>, SpaceTimeFunction<1>,
                        SpaceTimeFunction<2>, SpaceTimeFunction<3>>;


    class PHAREDictHandler
    {
    public:
        NO_DISCARD static PHAREDictHandler& INSTANCE();

        void init() { phareDict = std::make_unique<PHAREDict>(); }

        void stop() { phareDict.reset(); }

        NO_DISCARD auto& dict()
        {
            if (!phareDict)
                init();
            return *phareDict;
        }

    private:
        PHAREDictHandler() = default;
        std::unique_ptr<PHAREDict> phareDict;
    };


    class DataProvider
    {
    public:
        /**
         * @brief read will read the data from whatever source specific DataProvider classes
         * implement. readData() must be called before passing
         */
        virtual void read()     = 0;
        virtual ~DataProvider() = default;
    };

} // namespace initializer
} // namespace PHARE

#endif // DATA_PROVIDER_HPP
