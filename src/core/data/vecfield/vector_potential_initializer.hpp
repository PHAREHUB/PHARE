#ifndef PHARE_CORE_DATA_VECFIELD_VECTOR_POTENTIAL_INITIALIZER_HPP
#define PHARE_CORE_DATA_VECFIELD_VECTOR_POTENTIAL_INITIALIZER_HPP

#include "core/data/field/initializers/field_user_initializer.hpp"
#include "core/data/tensorfield/tensorfield.hpp"
#include "core/numerics/differential_operators.hpp"
#include "core/utilities/scratch.hpp"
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
        , finestLevel_{read_finest_level_(dict)}
        , given_{read_given_(dict, "x"), read_given_(dict, "y"), read_given_(dict, "z")}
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

            Scratch<typename VecField::value_type> scratch{alloc_size<VecField>(edges, layout)};
            auto A = view_on<VecField>("vector_potential", scratch.span(), edges, layout);

            sample_potential_(A, layout);
            curlOnGhostBox(layout, A, B);

            if (direct_z_)
                FieldUserFunctionInitializer::initialize(B[2], layout, *direct_z_);
        }
    }

    std::array<bool, 3> fromPotential() const { return {true, true, !direct_z_}; }

private:
    template<typename VecField, typename GridLayout>
    void sample_potential_(VecField& A, GridLayout const& layout) const
    {
        auto const level = layout.levelNumber();
        if (level > finestLevel_)
            throw std::runtime_error("VectorPotentialInitializer: level above finest_level");

        std::size_t const m = std::size_t{1} << (finestLevel_ - level);

        for (std::size_t c = 0; c < 3; ++c)
            if (c < dimension && given_[c])
                FieldUserFunctionInitializer::initializeAsMean(A[c], layout, potential_[c], c, m);
            else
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

    static int read_finest_level_(initializer::PHAREDict const& dict)
    {
        if (!dict["vector_potential"].contains("finest_level"))
            return 0;
        return dict["vector_potential"]["finest_level"].template to<int>();
    }

    static bool read_given_(initializer::PHAREDict const& dict, std::string const& component)
    {
        auto const key = component + "_given";
        if (!dict["vector_potential"].contains(key))
            return true;
        return dict["vector_potential"][key].template to<bool>();
    }

    std::array<InitFn, 3> potential_;
    int finestLevel_;
    std::array<bool, 3> given_;
    std::optional<InitFn> direct_z_;
};

} // namespace PHARE::core

#endif // PHARE_CORE_DATA_VECFIELD_VECTOR_POTENTIAL_INITIALIZER_HPP
