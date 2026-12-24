#ifndef PHARE_CORE_NUMERICS_ION_FRICTION_ION_FRICTION_HPP
#define PHARE_CORE_NUMERICS_ION_FRICTION_ION_FRICTION_HPP

#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/data/vecfield/vecfield_component.hpp"
#include "core/utilities/index/index.hpp"
#include "core/utilities/box/box.hpp"
#include "core/utilities/logic.hpp"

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
 * velocity and V_s = F_s / n_s the bulk velocity of s. Over all ions it sums to - n_e (eta J + D),
 * the reaction of the friction in Ohm's law, D = eta Q (IonDrift below). So the field pushing the
 * ions of s, E_s = E + F_s / q_s, is split in two:
 *
 *     E_s = [E - eta (J + Q)]  +  K_s,     K_s = eta (J + Q) + F_s / q_s.
 *             yeeField              populationField
 *
 * - yeeField, on the E points, is the same for all the ions: it removes what Ohm's law added. With
 *   one population it is all there is: Q = 0, K = 0, E_s = E - eta J.
 * - K_s only exchanges momentum between the populations: sum_s q_s n_s K_s = 0 on every moment
 *   node. It stays on these nodes, and the particles gather it with the weights of their deposit
 *   (PushFields), so the kicks of all the particles cancel too. Projected on the E points, where
 *   the particles gather with other weights, they would not.
 *
 * The cancellation on the particles is exact, to rounding, for particles where the moments were
 * deposited. The push gathers at mid-step, between the two deposits the terms are averaged over
 * (below): what remains is second order in the displacement of a step.
 *
 * The hyper-resistive term of Ohm's law is left in E (it stands for an electron viscosity).
 *
 * References:
 * - Coulomb electron-ion collisions, nu_es = kappa Z_s^2 n_s: Braginskii 1965, Reviews of Plasma
 *   Physics 1, 205.
 * - the reaction of eta J on the ions: Winske et al. 2023, "Hybrid codes (massless electron
 *   fluid)", arXiv:2204.01676 (Sec. 2, after eq. 3); Kunz, Stone & Bai 2014, Pegasus,
 *   arXiv:1311.4865 (eq. 11b, ions pushed with E - eta J).
 *
 * J must be curl(B) at the same time as E (the solver passes curl of B average). It is not known
 * on its outermost ghost layer (it needs B one node further): fillOuterGhosts copies the next layer
 * inward there. Where n_e = 0 there is no friction; where n_s = 0, V_s is taken as the mean ion
 * velocity.
 *
 * eta may depend on the position (damping layers): EtaAt gives it at each point, of E as Ohm's law
 * reads it, and of the moment nodes. The default is a uniform eta.
 *
 * Time centering. The ions are pushed twice per step (doc/source/numerics/
 * hybrid_time_integration.rst): a trial push from the time-n moments, then the real push from
 * the time-n particles with the predicted n+1 moments. E average holds the mean of eta (J + Q)
 * at n and at n+1, so Q and K are centered the same way: the trial push (FrictionPush::trial)
 * keeps those of the time-n moments, the real push (FrictionPush::real) uses the average of these
 * and of those of the predicted moments. Pushing the real particles with the predicted terms alone
 * would make the friction first order in time.
 */


//! which ion push of the time step the friction terms are for (see IonFriction)
enum class FrictionPush {
    trial, //!< from the time-n moments, which are kept
    real   //!< the average of the kept time-n terms and of those of the predicted moments
};

// value set (trial) or averaged with the one held (real)
inline void setFrictionTerm(double& held, double const value, FrictionPush const push)
{
    held = push == FrictionPush::trial ? value : 0.5 * (held + value);
}


/* Ion moments of the friction, on every moment node: no layout, no eta, no state.
 *
 *     S = sum_k q_k^2 n_k,     w = n_e / S  (0 where S = 0, no ion),
 *     Q = w sum_s q_s^2 F_s - sum_k q_k F_k,
 *
 * eta Q = D is the differential drift term of Ohm's law, D = (m_e / e) sum_s nu_es (V_s - U): the
 * friction of the electrons on the drift of each population relative to the mean ion velocity
 * U = sum_k q_k F_k / n_e (eta J is the friction on U itself). D = 0 with one population or when
 * all charges are equal (hasMixedCharges): the electrons compute Q only otherwise (electrons.hpp),
 * Ohm adds eta Q projected on the E points (ohm.hpp).
 */
struct IonDrift
{
    // Exact comparison on purpose: this only skips computing Q, which is exactly 0 when all
    // charges are equal (they are read from the input, so equal charges are the same double).
    // Charges that differ, even slightly, give a non-zero Q that must be computed: a tolerance
    // would drop it.
    template<typename Ions>
    NO_DISCARD static bool hasMixedCharges(Ions const& ions)
    {
        return core::any(
            ions, [&](auto const& pop) { return pop.charge() != std::begin(ions)->charge(); });
    }

    // n_e and sum_k q_k F_k (component c) on the node i, summed here and not read from the totals
    // of ions: under a refined level these come from the finer level, the moments of each
    // population do not, and the momentum exchange cancels only if they agree
    template<typename Ions>
    NO_DISCARD static double chargeDensityAt(Ions const& ions, std::size_t const i)
    {
        auto ne = 0.;
        for (auto const& pop : ions)
            ne += pop.charge() * pop.particleDensity().data()[i];
        return ne;
    }

    template<typename Ions>
    NO_DISCARD static double chargeFluxAt(Ions const& ions, Component const c, std::size_t const i)
    {
        auto flux = 0.;
        for (auto const& pop : ions)
            flux += pop.charge() * pop.flux()(c).data()[i];
        return flux;
    }

    // w on the node i
    template<typename Ions>
    NO_DISCARD static double weightAt(Ions const& ions, std::size_t const i)
    {
        auto S = 0.;
        for (auto const& pop : ions)
            S += pop.charge() * pop.charge() * pop.particleDensity().data()[i];
        return S > 0 ? chargeDensityAt(ions, i) / S : 0.;
    }

    // Q of the component c on the node i, w = weightAt(ions, i)
    template<typename Ions>
    NO_DISCARD static double driftAt(Ions const& ions, double const w, Component const c,
                                     std::size_t const i)
    {
        auto Q2 = 0.; // sum_k q_k^2 F_k
        for (auto const& pop : ions)
            Q2 += pop.charge() * pop.charge() * pop.flux()(c).data()[i];
        return w * Q2 - chargeFluxAt(ions, c, i);
    }

    // Q on every node
    template<typename Ions, typename VecField>
    static void drift(Ions const& ions, VecField& Q, FrictionPush const push = FrictionPush::trial)
    {
        for (std::size_t i = 0; i < ions.chargeDensity().size(); ++i)
        {
            auto const w = weightAt(ions, i);
            for (auto const c : {Component::X, Component::Y, Component::Z})
                setFrictionTerm(Q(c).data()[i], driftAt(ions, w, c, i), push);
        }
    }
};


//! uniform resistivity: eta at any point
struct UniformEta
{
    double eta;
    double operator()(auto const& /*component*/, auto const&... /*ijk*/) const { return eta; }
};


template<typename GridLayout, typename EtaAt = UniformEta>
class IonFriction
{
    static constexpr auto dimension = GridLayout::dimension;
    using Scalar                    = GridLayout::Scalar;

public:
    // etaAt(component, ijk...): eta at the local index ijk of a field component (E or moment node)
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


    // J on its outermost ghost layer, where curl B is not known: the value of the next layer inward
    template<typename VecField>
    void fillOuterGhosts(VecField& J) const
    {
        for (auto const c : {Component::X, Component::Y, Component::Z})
        {
            auto& Jc         = J(c);
            auto const inner = shrink(layout_.ghostBoxFor(Jc), 1);
            layout_.evalOnGhostBox(Jc, [&](auto const&... ijk) {
                Jc(ijk...) = Jc(clamped_(inner, ijk...).toArray());
            });
        }
    }


    // Es = E - eta J on the whole ghost box of E: all of the friction with a single population. No
    // moment is read
    template<typename VecField>
    void yeeField(VecField const& J, VecField const& E, VecField& Es) const
    {
        for (auto const c : {Component::X, Component::Y, Component::Z})
            layout_.evalOnGhostBox(Es(c), [&](auto const&... ijk) {
                Es(c)(ijk...) = E(c)(ijk...) - etaAt_(Es(c), ijk...) * J(c)(ijk...);
            });
    }

    // Es = E - eta (J + Q), Q projected from the moment nodes as Ohm's law does
    template<typename VecField>
    void yeeField(VecField const& J, VecField const& Q, VecField const& E, VecField& Es) const
    {
        yeeField(J, E, Es);
        removeDrift_<Component::X, Scalar::Vx, Scalar::Ex>(Q, Es);
        removeDrift_<Component::Y, Scalar::Vy, Scalar::Ey>(Q, Es);
        removeDrift_<Component::Z, Scalar::Vz, Scalar::Ez>(Q, Es);
    }


    // K of pop on every moment node, from the current moments: set (trial) or averaged with the
    // values it holds (real). The moments are read: call it before any population is moved
    template<typename Pop, typename Ions, typename VecField>
    void populationField(Pop const& pop, Ions const& ions, VecField const& J, VecField& K,
                         FrictionPush const push) const
    {
        populationField_<Component::X, Scalar::Jx, Scalar::Vx>(pop, ions, J, K, push);
        populationField_<Component::Y, Scalar::Jy, Scalar::Vy>(pop, ions, J, K, push);
        populationField_<Component::Z, Scalar::Jz, Scalar::Vz>(pop, ions, J, K, push);
    }


private:
    // the index ijk moved inside the box inner
    template<typename InnerBox, typename... Indexes>
    static MeshIndex<dimension> clamped_(InnerBox const& inner, Indexes const&... ijk)
    {
        std::array<std::uint32_t, dimension> const at{static_cast<std::uint32_t>(ijk)...};
        MeshIndex<dimension> clamped;
        for (std::size_t d = 0; d < dimension; ++d)
            clamped[d] = std::clamp(at[d], inner.lower[d], inner.upper[d]);
        return clamped;
    }


    template<auto component, auto vQty, auto eQty, typename VecField>
    void removeDrift_(VecField const& Q, VecField& Es) const
    {
        auto& Esc        = Es(component);
        auto const inner = shrink(layout_.ghostBoxFor(Esc), 1); // the projection reads neighbours

        layout_.evalOnGhostBox(Esc, [&](auto const&... ijk) {
            Esc(ijk...) -= etaAt_(Esc, ijk...)
                           * GridLayout::template project<vQty, eQty>(Q(component),
                                                                      clamped_(inner, ijk...));
        });
    }


    /* K = eta (J + Q + F_s / (eta q_s)) = eta [ (1 - q w) J + Q - q w (n_e V_s - sum_k q_k F_k) ],
     * F_s the force on one ion. The J part is zero when the charges are equal (q w = 1)
     */
    template<auto component, auto jQty, auto vQty, typename Pop, typename Ions, typename VecField>
    void populationField_(Pop const& pop, Ions const& ions, VecField const& J, VecField& K,
                          FrictionPush const push) const
    {
        auto const* ns   = pop.particleDensity().data();
        auto const* fs   = pop.flux()(component).data();
        auto& Kc         = K(component);
        auto const inner = shrink(layout_.ghostBoxFor(Kc), 1); // the projection reads neighbours

        layout_.evalOnGhostBox(Kc, [&](auto const&... ijk) {
            auto const i = static_cast<std::size_t>(&Kc(ijk...) - Kc.data());
            auto const w = IonDrift::weightAt(ions, i);
            auto value   = 0.; // no ion, no friction
            if (w > 0)
            {
                auto const qw    = pop.charge() * w;
                auto const Jnode = GridLayout::template project<jQty, vQty>(
                    J(component), clamped_(inner, ijk...));
                auto const ownDrift = ns[i] > 0 ? IonDrift::chargeDensityAt(ions, i) * fs[i] / ns[i]
                                                      - IonDrift::chargeFluxAt(ions, component, i)
                                                : 0.;
                value               = etaAt_(Kc, ijk...)
                        * ((1. - qw) * Jnode + IonDrift::driftAt(ions, w, component, i)
                           - qw * ownDrift);
            }
            setFrictionTerm(Kc.data()[i], value, push);
        });
    }


    GridLayout layout_;
    EtaAt etaAt_;
};

} // namespace PHARE::core

#endif
