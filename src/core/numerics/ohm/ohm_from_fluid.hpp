#ifndef PHARE_CORE_NUMERICS_OHM_OHM_FROM_FLUID_HPP
#define PHARE_CORE_NUMERICS_OHM_OHM_FROM_FLUID_HPP

#include "core/numerics/ohm/ohm.hpp"
#include "core/numerics/ampere/ampere.hpp"
#include "core/data/vecfield/vecfield_component.hpp"

#include <array>
#include <cstddef>
#include <sstream>
#include <stdexcept>
#include <string>


namespace PHARE::core
{
/**
 * @brief The electric field of the hybrid model's Ohm's law, evaluated from a fluid (MHD) state.
 *
 * A hybrid level above an MHD level takes its level ghost E from the MHD level. That E is the
 * one the hybrid Ohm (ohm.hpp), with the resistivities of the hybrid levels, would give for the
 * MHD state:
 *
 *     E = -Ve x B - grad(Pe) / ne + eta J - nu laplacian(J),
 *     Ve = V - J / ne (Hall MHD),    Ve = V (ideal MHD),
 *
 * with V = rhoV / rho, ne the electron density, equal to the ion charge density: ne = c rho, c
 * the charge per unit mass of the ion mix, and J = curl B. With an ideal MHD fluid the Hall term
 * is left out, the resistive and hyper-resistive terms are kept. With the spatial hyper-resistive
 * mode, nu is scaled as the hybrid Ohm does it, by (|B| / (ne + 0.1) + 1) / 4^l, l the number of
 * the level the law is evaluated on (the MHD level).
 *
 * It is written on the hybrid layout of the patch, on the domain edges of E, by the hybrid Ohm,
 * from:
 * - B: the MHD B, same Yee staggering, copied on the hybrid ghost box;
 * - ne and Ve on the hybrid moment nodes: rho and rhoV are cell centred, a node takes the mean
 *   of the 2^dim cells around it, then V = mean(rhoV) / mean(rho);
 * - the pressure term, given by the caller on the E edges from ne (the hybrid electron
 *   closure, see pressure_term.hpp);
 * - J: the hybrid Ampere on the domain grown by one, the cells the laplacian of J on the domain
 *   edges reads; for the Hall term, projected onto the nodes as the hybrid electron flux does.
 * The fluid state is read around the domain: rho and rhoV one cell out, B over the hybrid ghost
 * box (J on the domain grown by one reads B two cells out), so its ghosts must be filled.
 */
template<typename HybridLayout, typename FluidLayout>
class OhmFromFluid
{
    static constexpr auto dimension = HybridLayout::dimension;
    using Scalar                    = HybridLayout::Scalar;

    static_assert(dimension == FluidLayout::dimension);
    static_assert(FluidLayout::options.field_ghost_width >= HybridLayout::options.field_ghost_width,
                  "the fluid B must cover the hybrid ghost box");

public:
    /**
     * @param hall whether the fluid model is Hall MHD: Ve = V - J / ne, else Ve = V
     * @param ohmInfo the resistivities of the hybrid Ohm's law
     */
    OhmFromFluid(HybridLayout const& hybridLayout, FluidLayout const& fluidLayout,
                 double const chargePerMass, bool const hall, OhmInfo const& ohmInfo)
        : hybridLayout_{hybridLayout}
        , fluidLayout_{fluidLayout}
        , chargePerMass_{chargePerMass}
        , hall_{hall}
        , ohmInfo_{ohmInfo}
    {
    }

    /**
     * @brief E on the domain edges of the patch, from the fluid rho, rhoV and B. Bh, J, ne, Ve
     * and pressureTerm are hybrid fields of the patch the evaluation works with.
     * @param pressureTermFn called as pressureTermFn(hybridLayout, ne, pressureTerm), gives
     * -grad(Pe)/ne on the E edges
     */
    template<typename FluidField, typename FluidVecField, typename VecField, typename Field,
             typename PressureTermFn>
    void operator()(FluidField const& rho, FluidVecField const& rhoV, FluidVecField const& B,
                    VecField& Bh, VecField& J, Field& ne, VecField& Ve, VecField& pressureTerm,
                    PressureTermFn&& pressureTermFn, VecField& E) const
    {
        copyB_(B, Bh);
        Ampere<HybridLayout, AmpereBox{AmpereMode::GrownPhysical, 1}>{hybridLayout_}(Bh, J);
        nodeMoments_(rho, rhoV, J, ne, Ve);
        pressureTermFn(hybridLayout_, ne, pressureTerm);
        Ohm<HybridLayout>{ohmInfo_, hybridLayout_}(ne, Ve, pressureTerm, Bh, J, E);
    }

private:
    void copyB_(auto const& fluidB, auto& B) const
    {
        for (auto const c : {Component::X, Component::Y, Component::Z})
        {
            auto& dst       = B(c);
            auto const& src = fluidB(c);
            hybridLayout_.ghost_amr_lcl_idx(dst, [&](auto const& amr, auto const& local) {
                dst(local) = src(fluidLayout_.AMRToLocal(amr));
            });
        }
    }

    // node p sits at the lower corner of cell p: the cells around it are p - {0,1}^dim
    void nodeMoments_(auto const& rho, auto const& rhoV, auto const& J, auto& ne, auto& Ve) const
    {
        constexpr std::size_t nCells = 1u << dimension;

        hybridLayout_.domain_amr_lcl_idx(ne, [&](auto const& amr, auto const& local) {
            double rhoNode = 0;
            std::array<double, 3> rhoVNode{0, 0, 0};
            for (std::size_t corner = 0; corner < nCells; ++corner)
            {
                auto cell = amr;
                for (std::size_t d = 0; d < dimension; ++d)
                    cell[d] -= static_cast<int>((corner >> d) & 1u);
                auto const index = fluidLayout_.AMRToLocal(cell);
                rhoNode += rho(index);
                rhoVNode[0] += rhoV(Component::X)(index);
                rhoVNode[1] += rhoV(Component::Y)(index);
                rhoVNode[2] += rhoV(Component::Z)(index);
            }
            if (!(rhoNode > 0))
                throw std::runtime_error(nonPositiveDensity_(amr, rhoNode / nCells));

            ne(local) = chargePerMass_ * rhoNode / nCells;
            std::array<double, 3> Vnode{rhoVNode[0] / rhoNode, rhoVNode[1] / rhoNode,
                                        rhoVNode[2] / rhoNode};
            if (hall_)
            {
                auto const index = toMeshIndex_(local);
                Vnode[0] -= HybridLayout::template project<Scalar::Jx, Scalar::Vx>(J(Component::X),
                                                                                   index)
                            / ne(local);
                Vnode[1] -= HybridLayout::template project<Scalar::Jy, Scalar::Vy>(J(Component::Y),
                                                                                   index)
                            / ne(local);
                Vnode[2] -= HybridLayout::template project<Scalar::Jz, Scalar::Vz>(J(Component::Z),
                                                                                   index)
                            / ne(local);
            }
            Ve(Component::X)(local) = Vnode[0];
            Ve(Component::Y)(local) = Vnode[1];
            Ve(Component::Z)(local) = Vnode[2];
        });
    }

    static auto toMeshIndex_(auto const& local)
    {
        MeshIndex<dimension> index;
        for (std::size_t d = 0; d < dimension; ++d)
            index[d] = local[d];
        return index;
    }

    std::string nonPositiveDensity_(auto const& node, double const rho) const
    {
        std::ostringstream ss;
        ss.precision(17);
        ss << "Ohm from the fluid state: level " << hybridLayout_.levelNumber() << ", node (";
        for (std::size_t d = 0; d < dimension; ++d)
            ss << (d ? "," : "") << node[d];
        ss << "): mass density rho = " << rho << " <= 0";
        return ss.str();
    }

    HybridLayout hybridLayout_;
    FluidLayout fluidLayout_;
    double chargePerMass_;
    bool hall_;
    OhmInfo ohmInfo_;
};

} // namespace PHARE::core

#endif
