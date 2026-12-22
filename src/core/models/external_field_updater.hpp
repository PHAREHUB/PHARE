#ifndef PHARE_CORE_MODELS_EXTERNAL_FIELD_UPDATER_HPP
#define PHARE_CORE_MODELS_EXTERNAL_FIELD_UPDATER_HPP

#include "core/def.hpp"
#include "core/utilities/scratch.hpp"
#include "core/data/tensorfield/tensorfield.hpp"
#include "core/models/external_field_state.hpp"
#include "core/numerics/differential_operators.hpp"
#include "core/utilities/point/point.hpp"

#include <cstddef>

namespace PHARE::core
{


/**
 * @brief Interface of the external field updaters.
 *
 * @tparam VecFieldT vecfield implementation
 * @tparam GridLayoutT grid layout implementation
 *
 * Implementations provide the vector potential @f$\mathbf{A}_0@f$ of the external field, and
 * its time derivative when the field is time dependent. The external field itself is obtained
 * here as @f$\mathbf{B}_0 = \nabla\times\mathbf{A}_0@f$, so that it is divergence free by
 * construction at the discrete level.
 */
template<typename VecFieldT, typename GridLayoutT>
class IExternalFieldUpdater
{
public:
    using vecfield_type  = VecFieldT;
    using field_type     = VecFieldT::field_type;
    using value_type     = field_type::value_type;
    using tensor_type    = VecFieldT::tensor_t;
    using component_type = VecFieldT::component_type;
    using point_type     = Point<double, GridLayoutT::dimension>;
    using state_type     = ExternalFieldState<VecFieldT>;

    static constexpr std::size_t dimension = GridLayoutT::dimension;

    virtual ~IExternalFieldUpdater() = default;

    /**
     * @brief fill an external field at a given time
     *
     * @param state the external field state to fill
     * @param layout the current grid layout
     * @param time the current time
     */
    virtual void operator()(state_type& state, GridLayoutT const& layout, double time)
    {
        computeB0(state.B0(), layout, time);
        if (isTimeDependent())
        {
            Scratch<value_type> scratch{alloc_size<vecfield_type>(tensor_type::E, layout)};
            auto potential = potential_(scratch, layout);
            computePotentialTimeDerivative(potential, time, layout);
            curlOnGhostBox_(state.dB0dt(), potential, layout);
        }
    }

    /**
     * @brief fill only the external field B0 at a given time, not its time derivative
     *
     * @param B0 the face-centered vecfield receiving the external field
     * @param layout the current grid layout
     * @param time the current time
     */
    virtual void computeB0(vecfield_type& B0, GridLayoutT const& layout, double time)
    {
        Scratch<value_type> scratch{alloc_size<vecfield_type>(tensor_type::E, layout)};
        auto potential = potential_(scratch, layout);
        computePotential(potential, time, layout);
        curlOnGhostBox_(B0, potential, layout);
    }

    virtual void computePotential(vecfield_type& a0, double time, GridLayoutT const& layout) = 0;
    virtual void computePotentialTimeDerivative(vecfield_type& da0_dt, double time,
                                                GridLayoutT const& layout)
        = 0;

    NO_DISCARD virtual bool isTimeDependent() const = 0;

private:
    NO_DISCARD static vecfield_type potential_(Scratch<value_type>& scratch,
                                               GridLayoutT const& layout)
    {
        return view_on<vecfield_type>("external_field_potential", scratch.span(), tensor_type::E,
                                      layout);
    }

    void curlOnGhostBox_(vecfield_type& out, vecfield_type const& in, GridLayoutT const& layout)
    {
        auto& outX = out(component_type::X);
        auto& outY = out(component_type::Y);
        auto& outZ = out(component_type::Z);

        auto const curlIn = curl(layout, in);

        layout.evalOnGhostBox(outX, [&](auto const&... ijk) { outX(ijk...) = curlIn.x({ijk...}); });
        layout.evalOnGhostBox(outY, [&](auto const&... ijk) { outY(ijk...) = curlIn.y({ijk...}); });
        layout.evalOnGhostBox(outZ, [&](auto const&... ijk) { outZ(ijk...) = curlIn.z({ijk...}); });
    }
};

} // namespace PHARE::core

#endif // PHARE_CORE_MODELS_EXTERNAL_FIELD_UPDATER_HPP
