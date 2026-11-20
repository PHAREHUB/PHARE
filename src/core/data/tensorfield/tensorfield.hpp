#ifndef PHARE_TENSORFIELD_HPP
#define PHARE_TENSORFIELD_HPP

#include <cstddef>
#include <string>
#include <array>
#include <span>
#include <vector>
#include <stdexcept>
#include <unordered_map>

#include "core/def.hpp"
#include "core/utilities/meta/for_N.hpp"
#include "core/utilities/numeric.hpp"
#include "core/data/vecfield/vecfield_component.hpp"

namespace PHARE::core::detail
{
template<std::size_t rank>
constexpr static std::size_t tensor_field_dim_from_rank()
{
    static_assert(rank > 0 and rank < 3);
    if constexpr (rank == 1) // Vector field
        return 3;
    else if constexpr (rank == 2) // symmetric 3x3 tensor field
        return 6;
}

template<std::size_t rank, typename R = std::array<std::string, tensor_field_dim_from_rank<rank>()>>
R static tensor_field_names(std::string const& name)
{
    if constexpr (rank == 1)
        return {{name + "_x", name + "_y", name + "_z"}};

    else if constexpr (rank == 2)
        return {
            {name + "_xx", name + "_xy", name + "_xz", name + "_yy", name + "_yz", name + "_zz"}};
}

template<typename Field_t, std::size_t N, typename Qtys>
auto static tensor_field_make_fields(std::array<std::string, N> const& names, Qtys const& qtys)
{
    return for_N_make_array<N>([&](auto i) { return Field_t{names[i], qtys[i]}; });
}

} // namespace PHARE::core::detail



namespace PHARE::core
{
template<typename Field_t, typename PhysicalQuantity, std::size_t rank_ = 1>
class TensorField
{
protected:
    auto constexpr static N = detail::tensor_field_dim_from_rank<rank_>();

public:
    static constexpr std::size_t dimension = Field_t::dimension;
    static constexpr std::size_t rank      = rank_;

    using field_type     = Field_t;
    using value_type     = Field_t::type;
    using tensor_t       = PhysicalQuantity::template TensorType<rank>;
    using component_type = Component;


    TensorField()                                     = delete;
    TensorField(TensorField const& source)            = default;
    TensorField(TensorField&& source)                 = default;
    TensorField& operator=(TensorField const& source) = delete;
    TensorField& operator=(TensorField&& source)      = default;

    TensorField(std::string const& name, tensor_t physQty)
        : qty_{physQty}
        , name_{name}
        , physQties_{PhysicalQuantity::componentsQuantities(physQty)}
        , componentNames_{detail::tensor_field_names<rank>(name)}
        , components_{detail::tensor_field_make_fields<Field_t>(componentNames_, physQties_)}
        , nameToIndex_{makeMap_()}
    {
    }

    //-------------------------------------------------------------------------
    //                  start the ResourcesUser interface
    //-------------------------------------------------------------------------

    void setBuffer(std::nullptr_t ptr)
    {
        for_N<N, for_N_R_mode::forward_tuple>([&](auto i) { components_[i].setBuffer(nullptr); });
    }

    template<typename Fields>
    void setBuffer(Fields* const fields)
    {
        if (!fields)
            throw std::runtime_error("use other fn");
        for_N<N>([&](auto i) { components_[i].setBuffer(&(*fields)[i]); });
    }


    //! return true if the TensorField can be used to access component data
    NO_DISCARD bool isUsable() const
    {
        return std::all_of(std::begin(components_), std::end(components_),
                           [](auto const& c) { return c.isUsable(); });
    }

    NO_DISCARD bool isSettable() const
    {
        return std::all_of(std::begin(components_), std::end(components_),
                           [](auto const& c) { return c.isSettable(); });
    }



    void zero()
    {
        PHARE_DEBUG_DO({
            if (!isUsable())
                throw std::runtime_error(
                    "Error, cannot zero the TensorField because it is not usable");
        })

        for (auto& component : components_)
            component.zero();
    }


    //-------------------------------------------------------------------------
    //                  ends the ResourcesUser interface
    //-------------------------------------------------------------------------

    NO_DISCARD std::string const& name() const { return name_; }




    NO_DISCARD field_type& getComponent(Component component)
    {
        return components_[_get_index_for(component)];
    }

    NO_DISCARD field_type const& getComponent(Component component) const
    {
        return components_[_get_index_for(component)];
    }


    NO_DISCARD std::string getComponentName(Component component) const
    {
        return componentNames_[_get_index_for(component)];
    }


    NO_DISCARD auto components() const
    {
        return for_N_fold<N>([&](auto... i) { return std::forward_as_tuple((*this)[i]...); });
    }

    NO_DISCARD auto components()
    {
        return for_N_fold<N>([&](auto... i) { return std::forward_as_tuple((*this)[i]...); });
    }


    NO_DISCARD auto& operator()(Component component) const { return getComponent(component); }
    NO_DISCARD auto& operator()(Component component) { return getComponent(component); }


    NO_DISCARD auto operator()() const { return components(); }
    NO_DISCARD auto operator()() { return components(); }


    NO_DISCARD auto& operator[](std::size_t i) { return components_[i]; }
    NO_DISCARD auto& operator[](std::size_t i) const { return components_[i]; }

    // operator()(Component) without the usability check, for hot loops over a tensor that is
    // known to be usable: the check's throw keeps such loops from vectorising
    NO_DISCARD auto& operator[](Component component)
    {
        return components_[_get_index_for(component)];
    }
    NO_DISCARD auto& operator[](Component component) const
    {
        return components_[_get_index_for(component)];
    }


    void copyData(TensorField const& source)
    {
        PHARE_DEBUG_DO({
            if (!isUsable() || !source.isUsable())
                throw std::runtime_error("Error, unusable TensorField, cannot copyData");
        })

        for_N<N>([&](auto i) { components_[i].copyData(source.components_[i]); });
    }


    NO_DISCARD auto begin() { return std::begin(components_); }
    NO_DISCARD auto begin() const { return std::cbegin(components_); }
    NO_DISCARD auto end() { return std::end(components_); }
    NO_DISCARD auto end() const { return std::cend(components_); }

    NO_DISCARD auto& componentNames() const { return componentNames_; }
    NO_DISCARD auto& physicalQuantity() const { return qty_; }
    NO_DISCARD auto static constexpr size() { return N; }

private:
    auto static _get_index_for(Component component)
    {
        auto val = static_cast<std::underlying_type_t<Component>>(component);
        if constexpr (rank == 1)
            return val;
        else if constexpr (rank == 2)
            return val - detail::tensor_field_dim_from_rank<1>();
    }


    auto makeMap_() const
    {
        std::unordered_map<std::string, std::size_t> m;
        for (std::size_t i = 0; i < N; ++i)
            m[componentNames_[i]] = i;
        return m;
    }



    tensor_t qty_;
    std::string const name_{"No Name"};
    std::array<typename PhysicalQuantity::Scalar, N> physQties_;
    std::array<std::string, N> const componentNames_;
    std::array<field_type, N> components_;
    std::unordered_map<std::string, std::size_t> const nameToIndex_;
};



template<typename Field_t, typename PhysicalQuantity>
using SymTensorField = TensorField<Field_t, PhysicalQuantity, /*rank=*/2>;


template<typename TensorFieldT, typename GridLayout>
NO_DISCARD std::size_t alloc_size(typename TensorFieldT::tensor_t qty, GridLayout const& layout)
{
    TensorFieldT const components{"", qty};
    std::size_t size = 0;
    for (std::size_t i = 0; i < components.size(); ++i)
        size += product(layout.allocSize(components[i].physicalQuantity()));
    return size;
}


template<typename TensorFieldT, typename GridLayout>
NO_DISCARD TensorFieldT view_on(std::string const& name,
                                std::span<typename TensorFieldT::value_type> buffer,
                                typename TensorFieldT::tensor_t qty, GridLayout const& layout)
{
    if (buffer.size() < alloc_size<TensorFieldT>(qty, layout))
        throw std::runtime_error("view_on: buffer too small for " + name);

    TensorFieldT view{name, qty};
    auto* data = buffer.data();
    for (std::size_t i = 0; i < view.size(); ++i)
    {
        auto const shape = layout.allocSize(view[i].physicalQuantity());
        view[i] = typename TensorFieldT::field_type{view[i].name(), view[i].physicalQuantity(),
                                                    data, shape};
        data += product(shape);
    }
    return view;
}


} // namespace PHARE::core


#endif /* PHARE_TENSORFIELD_HPP */
