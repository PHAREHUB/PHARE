#ifndef PHARE_CORE_DATA_VECFIELD_VECTOR_POTENTIAL_INITIALIZER_HPP
#define PHARE_CORE_DATA_VECFIELD_VECTOR_POTENTIAL_INITIALIZER_HPP

#include "core/data/field/field_scratch.hpp"
#include "core/data/field/initializers/field_user_initializer.hpp"
#include "core/data/tensorfield/tensorfield.hpp"
#include "core/numerics/differential_operators.hpp"
#include "initializer/data_provider.hpp"

#include <array>
#include <cstddef>
#include <optional>
#include <stdexcept>
#include <string>

namespace PHARE::core
{
template<std::size_t dimension>
class VectorPotentialInitializer
{
    using InitFn = initializer::InitFunction<dimension>;

public:
    VectorPotentialInitializer(initializer::PHAREDict const& dict)
        : potential_{dict["vector_potential"]["x_component"].template to<InitFn>(),
                     dict["vector_potential"]["y_component"].template to<InitFn>(),
                     dict["vector_potential"]["z_component"].template to<InitFn>()}
        , direct_z_{read_direct_z_(dict)}
    {
        if constexpr (dimension == 1)
            throw std::runtime_error("VectorPotentialInitializer: needs dimension > 1");
    }

    template<typename VecField, typename GridLayout>
    void initialize(VecField& B, GridLayout const& layout) const
    {
        static_assert(GridLayout::dimension == VecField::dimension,
                      "dimension mismatch between vecfield and gridlayout");

        if constexpr (dimension > 1)
        {
            auto constexpr edges = VecField::tensor_t::E;

            ScratchWrite scratch;
            auto& buffer = scratch.get().get_no_copy(alloc_size<VecField>(edges, layout))();
            auto A       = view_on<VecField>("vector_potential", buffer, edges, layout);

            sample_potential_(A, layout);
            curlOnGhostBox(layout, A, B);

            if (direct_z_)
                FieldUserFunctionInitializer::initialize(B[2], layout, *direct_z_);
        }
    }

private:
    template<typename VecField, typename GridLayout>
    void sample_potential_(VecField& A, GridLayout const& layout) const
    {
        for (std::size_t c = 0; c < 3; ++c)
            FieldUserFunctionInitializer::initialize(A[c], layout, potential_[c]);
    }

    // B along a simulated direction is the curl of A: only Bz in 2D may be given directly
    static std::optional<InitFn> read_direct_z_(initializer::PHAREDict const& dict)
    {
        for (std::string const key : {"x_component", "y_component", "z_component"})
            if (dict.contains(key) && !(dimension == 2 && key == "z_component"))
                throw std::runtime_error("VectorPotentialInitializer: " + key
                                         + " cannot be given with a vector potential in "
                                         + std::to_string(dimension)
                                         + "D, B along simulated directions is the curl of A");

        if (!dict.contains("z_component"))
            return std::nullopt;
        return dict["z_component"].template to<InitFn>();
    }

    std::array<InitFn, 3> potential_;
    std::optional<InitFn> direct_z_;
};

} // namespace PHARE::core

#endif // PHARE_CORE_DATA_VECFIELD_VECTOR_POTENTIAL_INITIALIZER_HPP
