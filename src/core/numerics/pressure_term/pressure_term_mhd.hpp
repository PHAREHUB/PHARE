#ifndef PHARE_CORE_NUMERICS_PRESSURE_TERM_MHD_HPP
#define PHARE_CORE_NUMERICS_PRESSURE_TERM_MHD_HPP

#include "core/data/field/field.hpp"
#include "core/utilities/scratch.hpp"
#include "core/data/vecfield/vecfield_component.hpp"
#include "core/models/quantities/mhd_quantities.hpp"
#include "core/numerics/differential_operators.hpp"

#include <cmath>
#include <cstddef>
#include <stdexcept>

namespace PHARE::core
{
// The isothermal electron pressure term of the Hall electric field, -te [ln n]/dx, on every
// Yee edge.
//
// The node value is the 2^d cell mean of n around each node (the dual -> primal projection of
// the cell-average density), so the term is the discrete gradient of the node scalar
// te ln(n_node). As a discrete gradient its discrete curl vanishes exactly, so density noise
// cannot create magnetic field.
//
// The term is added to E in the constrained transport step. It must not enter the non-ideal
// electric field used by the Godunov energy flux. In that flux, E_pe x B and the electron enthalpy
// carried by the current, -(F + Pe) J/n with F = te n ln(n), sum to -curl(h B), h = te (ln(n) + 1):
// a divergence-free flux, which changes no cell energy. Neither is added.
//
// The curl vanishes on one level only. At a coarse-fine boundary the E reflux replaces coarse edge
// values by averages of fine ones, next to coarse edges that keep the coarse node values, so the
// refluxed term is no longer a gradient there and changes B (#1654, same defect in hybrid).
template<typename GridLayout>
class IsothermalMHDPressureTerm
{
public:
    explicit IsothermalMHDPressureTerm(double const te)
        : te_{te}
    {
    }

    template<typename Rho, typename VecField>
    void operator()(GridLayout const& layout, Rho const& rho, VecField& pressureTerm) const
    {
        using Qty       = MHDQuantity::Scalar;
        using NodeField = Field<GridLayout::dimension, Qty>;

        auto const nodeDims = layout.allocSize(Qty::ScalarAllPrimal);
        std::size_t hSize   = 1;
        for (auto const n : nodeDims)
            hSize *= n;

        // te ln(n_node) on the domain nodes, in a scratch buffer held until the term is written.
        // The gradient on each E component's domain box reads the node field on the node domain box
        // only: its ghost nodes keep whatever the buffer held before, and are never read.
        Scratch<typename NodeField::value_type> scratch{hSize};
        auto h = NodeField{"rho_node", Qty::ScalarAllPrimal, scratch.data(), nodeDims};

        layout.evalOnBox(h, [&](auto const&... ijk) {
            h(ijk...) = te_
                        * std::log(layout.template project<Qty::rho, Qty::ScalarAllPrimal>(
                            rho, MeshIndex<GridLayout::dimension>{ijk...}));
        });

        auto const gradH = grad(layout, h);
        auto const fill  = [&](auto& component, auto const& partial) {
            if (layout.centering(component) != partial.centering())
                throw std::runtime_error(
                    "isothermal MHD pressure term: the gradient is not centred like the "
                     "pressure term (n must be a cell average, the term E-centred)");
            layout.evalOnBox(component,
                              [&](auto const&... ijk) { component(ijk...) = -partial({ijk...}); });
        };
        fill(pressureTerm(Component::X), gradH.x);
        fill(pressureTerm(Component::Y), gradH.y);
        fill(pressureTerm(Component::Z), gradH.z);
    }

private:
    double te_;
};
} // namespace PHARE::core

#endif
