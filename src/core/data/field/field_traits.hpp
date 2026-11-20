#ifndef PHARE_CORE_DATA_FIELD_FIELD_TRAITS
#define PHARE_CORE_DATA_FIELD_FIELD_TRAITS

#include <concepts>
#include <algorithm>
#include <cstddef>
#include <string>

namespace PHARE::core
{

/** has a physicalQuantity(): a Field, a TensorField, or a resource view of one */
template<typename T>
concept HasPhysicalQuantity = requires(T t) { t.physicalQuantity(); };


/**
 * @brief Define the requirements for a Field type.
 *
 * A Field must provide static metadata, identification methods,
 * memory access, and dimension-specific indexing operators.
 */
template<typename T>
concept IsField = requires(T field) {
    { T::dimension } -> std::convertible_to<std::size_t>;
    typename T::value_type;
    typename T::physical_quantity_type;

    { field.name() } -> std::convertible_to<std::string const&>;
    { field.physicalQuantity() } -> std::same_as<typename T::physical_quantity_type const&>;

    { field.data() } -> std::same_as<typename T::value_type*>; // Inherited from NdArrayView

    requires((T::dimension == 1 && requires(T f) {
                 { f(std::declval<std::size_t>()) } -> std::same_as<typename T::value_type&>;
             }) || (T::dimension == 2 && requires(T f) {
                 {
                     f(std::declval<std::size_t>(), std::declval<std::size_t>())
                 } -> std::same_as<typename T::value_type&>;
             }) || (T::dimension == 3 && requires(T f) {
                 {
                     f(std::declval<std::size_t>(), std::declval<std::size_t>(),
                       std::declval<std::size_t>())
                 } -> std::same_as<typename T::value_type&>;
             }));
};


/** element operations for operate_on_fields / FieldBox */
template<typename D>
struct SetEqual
{
    void operator()(auto& d0) { d = d0; }
    D& d;
};

template<typename D>
struct PlusEquals
{
    void operator()(auto& d0) { d += d0; }
    D& d;
};

template<typename D>
struct SetMax
{
    void operator()(auto& d0) { d = std::max(d, d0); }
    D& d;
};

template<typename D>
struct SetEqualProduct
{
    void operator()(auto& d0, auto& o) { d = d0 * o; }
    D& d;
};

template<typename D>
struct PlusEqualsProduct
{
    void operator()(auto& d0, auto& o) { d += d0 * o; }
    D& d;
};

} // namespace PHARE::core

#endif // PHARE_CORE_DATA_FIELD_FIELD_TRAITS
