#ifndef PHARE_CORE_NUMERICS_ION_FRICTION_ION_FRICTION_HPP
#define PHARE_CORE_NUMERICS_ION_FRICTION_ION_FRICTION_HPP

#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/data/vecfield/vecfield_component.hpp"
#include "core/utilities/index/index.hpp"
#include "core/utilities/box/box.hpp"

#include <algorithm>
#include <array>
#include <concepts>
#include <cstddef>
#include <utility>


namespace PHARE::core
{
/* Electric field seen by the ions of one population when the electrons feel a friction.
 *
 * The resistive term eta J of Ohm's law is the friction of the ions on the massless electrons.
 * Its reaction acts on the ions (Newton's third law), so the ions must not be pushed with the
 * Ohm's E alone. For Coulomb collisions (nu_es proportional to q_s^2 n_s), the friction on one
 * ion of population s is, in PHARE units (e = 1),
 *
 *     F_s = eta q_s^2 n_e^2 / S (Ve - V_s),     S = sum_k q_k^2 n_k,
 *
 * with n_e = sum_k q_k n_k the charge density, Ve = (sum_k q_k F_k - J) / n_e the electron
 * velocity and V_s = F_s / n_s the bulk velocity of s. Split the drift in a part common to all
 * populations and the own drift of s relative to the mean ion velocity U = sum_k q_k F_k / n_e:
 *
 *     Ve - V_s = -J / n_e - (V_s - U).
 *
 * With the friction weight w = n_e / S, the ions of s are pushed with
 *
 *     E_s = E + F_s / q_s = E - eta q_s [ w J + w (n_e V_s - sum_k q_k F_k) ],
 *                                         common   own drift of s (population term)
 *
 * With one population, w = 1/q and n_e V_s = q F: E_s = E - eta J.
 * The hyper-resistive term of Ohm's law is left in E (it stands for an electron viscosity).
 *
 * References:
 * - Coulomb electron-ion collisions, nu_es = kappa Z_s^2 n_s: Braginskii 1965, Reviews of Plasma
 *   Physics 1, 205. w is not this kappa: with eta = m_e nu_tot / (n_e e^2),
 *   kappa = eta e^2 w / m_e.
 * - the reaction of eta J on the ions: Winske et al. 2023, "Hybrid codes (massless electron
 *   fluid)", arXiv:2204.01676 (Sec. 2, after eq. 3); Kunz, Stone & Bai 2014, Pegasus,
 *   arXiv:1311.4865 (eq. 11b, ions pushed with E - eta J).
 *
 * w and the population term are moments, defined on primal nodes; they are projected on the
 * E components. J must be curl(B) at the same time as E (the solver passes curl of B average).
 * Where n_e = 0 there is no friction (w = 0); where n_s = 0 the population term is zero
 * (V_s taken as the mean ion velocity).
 *
 * J = curl B is not known on the outermost ghost layer of E (it needs B one node further). There
 * the correction of the next layer inward is used (zero gradient).
 *
 * eta may depend on the position (damping layers): EtaAt gives it at each E point, as Ohm's law
 * reads it. The default is a uniform eta.
 *
 * Ohm's law of PHARE has no "differential drift" term D = (eta n_e / S) sum_s q_s^2 n_s (V_s - U),
 * U = sum_k q_k F_k / n_e: D = 0 when all populations have the same charge. With mixed charges and
 * populations drifting relative to each other, the total momentum is then not exactly conserved.
 */
//! uniform resistivity: eta at any E point
struct UniformEta
{
    double eta;
    double operator()(auto const& /*Ecomponent*/, auto const&... /*ijk*/) const { return eta; }
};


template<typename GridLayout, typename EtaAt = UniformEta>
class IonFriction
{
    static constexpr auto dimension = GridLayout::dimension;
    using Scalar                    = GridLayout::Scalar;

public:
    // etaAt(Ecomponent, ijk...): eta at the local index ijk of the E component
    IonFriction(GridLayout const& layout, EtaAt etaAt)
        : layout_{layout}
        , etaAt_{std::move(etaAt)}
    {
    }

    IonFriction(GridLayout const& layout, double const eta)
        requires std::same_as<EtaAt, UniformEta>
        : IonFriction{layout, UniformEta{eta}}
    {
    }


    // friction weight w = n_e / sum_k q_k^2 n_k on every node, 0 where there is no ion. Not
    // needed (left untouched) with a single population, see operator()
    template<typename Ions, typename Field>
    void frictionWeight(Ions const& ions, Field& weight) const
    {
        if (ions.size() == 1)
            return;
        weight.zero();
        for (auto const& pop : ions)
        {
            auto const q2 = pop.charge() * pop.charge();
            auto const& n = pop.particleDensity();
            std::transform(std::begin(weight), std::end(weight), std::begin(n), std::begin(weight),
                           [q2](auto const s, auto const ns) { return s + q2 * ns; });
        }
        auto const& ne = ions.chargeDensity();
        std::transform(std::begin(ne), std::end(ne), std::begin(weight), std::begin(weight),
                       [](auto const n_e, auto const s) { return s > 0 ? n_e / s : 0.; });
    }


    /* Es = E + F_s / q_s for the population pop, on the whole ghost box of E.
     * weight from frictionWeight(), J = curl B on the ghost box of J shrunk by one, popTerm a
     * primal scratch vector field (overwritten). Reads the moments of pop: call before they are
     * reset. A single population feels E - eta J exactly: weight, popTerm and the moments are not
     * read.
     */
    template<typename Pop, typename Ions, typename Field, typename VecField>
    void operator()(Pop const& pop, Ions const& ions, Field const& weight, VecField const& J,
                    VecField& popTerm, VecField const& E, VecField& Es) const
    {
        if (ions.size() == 1)
        {
            minusEtaJ_<Component::X>(J, E, Es);
            minusEtaJ_<Component::Y>(J, E, Es);
            minusEtaJ_<Component::Z>(J, E, Es);
            return;
        }

        populationTerm_(pop, ions, weight, popTerm);

        auto const q = pop.charge();
        correct_<Component::X, Scalar::Ex, Scalar::Vx>(q, weight, J, popTerm, E, Es);
        correct_<Component::Y, Scalar::Ey, Scalar::Vy>(q, weight, J, popTerm, E, Es);
        correct_<Component::Z, Scalar::Ez, Scalar::Vz>(q, weight, J, popTerm, E, Es);
    }


private:
    // w (n_e V_s - sum_k q_k F_k) on every node, 0 where n_s = 0
    template<typename Pop, typename Ions, typename Field, typename VecField>
    void populationTerm_(Pop const& pop, Ions const& ions, Field const& weight,
                         VecField& popTerm) const
    {
        auto const& ns  = pop.particleDensity();
        auto const& ne  = ions.chargeDensity();
        auto const* nsp = ns.data();
        auto const* nep = ne.data();
        auto const* wp  = weight.data();

        for (auto const c : {Component::X, Component::Y, Component::Z})
        {
            auto const* fs = pop.flux()(c).data();
            auto const* fq = ions.chargeFlux()(c).data();
            auto* out      = popTerm(c).data();
            for (std::size_t i = 0; i < ns.size(); ++i)
                out[i] = nsp[i] > 0 ? wp[i] * (nep[i] * fs[i] / nsp[i] - fq[i]) : 0.;
        }
    }


    // the field of a single population, E - eta J
    template<auto component, typename VecField>
    void minusEtaJ_(VecField const& J, VecField const& E, VecField& Es) const
    {
        auto const& Ec   = E(component);
        auto const& Jc   = J(component);
        auto& Esc        = Es(component);
        auto const inner = shrink(layout_.ghostBoxFor(Esc), 1);

        layout_.evalOnGhostBox(Esc, [&](auto const&... ijk) {
            std::array<std::uint32_t, dimension> const at{static_cast<std::uint32_t>(ijk)...};
            std::array<std::uint32_t, dimension> clamped;
            for (std::size_t d = 0; d < dimension; ++d)
                clamped[d] = std::clamp(at[d], inner.lower[d], inner.upper[d]);
            Esc(ijk...) = Ec(ijk...) - etaAt_(Esc, ijk...) * Jc(clamped);
        });
    }


    template<auto component, auto eQty, auto vQty, typename Field, typename VecField>
    void correct_(double const q, Field const& weight, VecField const& J, VecField const& popTerm,
                  VecField const& E, VecField& Es) const
    {
        auto const& Ec = E(component);
        auto const& Jc = J(component);
        auto const& Pc = popTerm(component);
        auto& Esc      = Es(component);

        auto const ghostBox = layout_.ghostBoxFor(Esc);
        auto const inner    = shrink(ghostBox, 1);

        layout_.evalOnGhostBox(Esc, [&](auto const&... ijk) {
            std::array<std::uint32_t, dimension> const at{static_cast<std::uint32_t>(ijk)...};
            MeshIndex<dimension> clamped;
            for (std::size_t d = 0; d < dimension; ++d)
                clamped[d] = std::clamp(at[d], inner.lower[d], inner.upper[d]);

            auto const weightOnE = GridLayout::template project<Scalar::rho, eQty>(weight, clamped);
            auto const popOnE    = GridLayout::template project<vQty, eQty>(Pc, clamped);

            auto const coef = etaAt_(Esc, ijk...) * q;
            Esc(ijk...)     = Ec(ijk...) - coef * (weightOnE * Jc(clamped.toArray()) + popOnE);
        });
    }


    GridLayout layout_;
    EtaAt etaAt_;
};

} // namespace PHARE::core

#endif
