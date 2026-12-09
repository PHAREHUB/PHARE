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
 * Everything is evaluated on the E nodes, where the fluxes are deposited (fluxE, #1577): the
 * densities n_s, n_e and S are averaged from the moment nodes to each E node, the fluxes are
 * read there. J must be curl(B) at the same time as E (the solver passes curl of B average).
 * Where n_e = 0 there is no friction (w = 0); where n_s = 0 the population term is zero
 * (V_s taken as the mean ion velocity).
 *
 * J = curl B is not known on the outermost ghost layer of E (it needs B one node further). There
 * the correction of the next layer inward is used (zero gradient).
 *
 * eta may depend on the position (damping layers): EtaAt gives it at each E point, as Ohm's law
 * reads it. The default is a uniform eta.
 *
 * Time centering. The ions are pushed twice per step (doc/source/numerics/
 * hybrid_time_integration.rst): a trial push from the time-n moments, then the real push from
 * the time-n particles with the predicted n+1 moments. E average holds the mean of eta (J + Q)
 * at n and at n+1. The correction is centered the same way: write it Es = E - eta q (W J + P),
 * W = w and P = w (n_e V_s - sum_k q_k F_k) the population term. The trial push (FrictionPush::
 * trial) keeps W and P from the time-n moments; the real push (FrictionPush::real) uses the
 * average of these and of those of the predicted moments. Pushing the real particles with the
 * predicted terms alone would make the friction first order in time.
 *
 * With w = n_e / S taken from the averaged densities, the sum of these frictions over all ions
 * is - n_e (eta J + D) at each E node, with D = eta Q the differential drift term of Ohm's law
 * (IonDrift below, D = 0 when all charges are equal): ions and electrons conserve momentum.
 *
 * This balance holds node by node for the densities averaged to the E nodes, not exactly on the
 * particles. The force on the particles of s at an E node is q_s n_s Es with n_s deposited with
 * the weights of the E gather (those of fluxE), not the average of the moment nodes. The two
 * differ where the density changes at the cell scale, so with two populations or more the
 * kicks of all ions do not sum exactly to - n_e (eta J + D). Measured with two equal-charge
 * counterstreams, E = J = 0: about 0.1 % of the friction on one population at a step-wise
 * density wave, up to 0.5 % at a beam front in 2D (2 to 6 % node by node there); in a uniform
 * plasma only particle noise (0.005 % at 1000 particles per cell). Depositing n_s on the E nodes
 * with the gather weights would make it exact. One population feels E - eta J and is not
 * concerned.
 */
/* Ion moments of the friction: no eta, no state.
 *
 *     S = sum_k q_k^2 n_k,     w = n_e / S  (0 where S = 0, no ion),
 *     Q = w sum_s q_s^2 F_s - sum_k q_k F_k,
 *
 * S is a moment (primal nodes); w and Q are evaluated on the E nodes, with n_e and S averaged
 * there and the E-node fluxes F_s = fluxE_s, sum_k q_k F_k = chargeFluxE.
 * w is the friction weight of the ion push (IonFriction). eta Q = D is the differential drift
 * term of Ohm's law, D = (m_e / e) sum_s nu_es (V_s - U): the friction of the electrons on the
 * drift of each population relative to the mean ion velocity U = sum_k q_k F_k / n_e (eta J is the
 * friction on U itself). D = 0 with one population or when all charges are equal
 * (hasMixedCharges): the electrons compute Q only otherwise (electrons.hpp), Ohm adds eta Q
 * (ohm.hpp).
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

    // S on the moment node `node`
    template<typename Ions, typename Node>
    NO_DISCARD static double chargeSquaredDensityAt(Ions const& ions, Node const& node)
    {
        auto S = 0.;
        for (auto const& pop : ions)
            S += pop.charge() * pop.charge() * pop.particleDensity()(node);
        return S;
    }

    // S on every moment node
    template<typename Ions, typename Field>
    static void chargeSquaredDensity(Ions const& ions, Field& S)
    {
        for (std::size_t i = 0; i < S.size(); ++i)
        {
            auto sum = 0.;
            for (auto const& pop : ions)
                sum += pop.charge() * pop.charge() * pop.particleDensity().data()[i];
            S.data()[i] = sum;
        }
    }

    // w at the E node `index` of the E component eQty: n_e and S (fields or callables on the
    // moment nodes) averaged there
    template<auto eQty, typename GridLayout, typename Ne, typename S>
    NO_DISCARD static double weightOnE(Ne const& ne, S const& s,
                                       MeshIndex<GridLayout::dimension> const& index)
    {
        using Scalar    = GridLayout::Scalar;
        auto const sOnE = GridLayout::template project<Scalar::rho, eQty>(s, index);
        return sOnE > 0 ? GridLayout::template project<Scalar::rho, eQty>(ne, index) / sOnE : 0.;
    }

    // Q on the E nodes of the domain, where Ohm's law computes E
    template<typename GridLayout, typename Ions, typename VecField>
    static void drift(GridLayout const& layout, Ions const& ions, VecField& Q)
    {
        using Scalar = GridLayout::Scalar;
        driftComponent_<Component::X, Scalar::Ex>(layout, ions, Q);
        driftComponent_<Component::Y, Scalar::Ey>(layout, ions, Q);
        driftComponent_<Component::Z, Scalar::Ez>(layout, ions, Q);
    }

private:
    template<auto component, auto eQty, typename GridLayout, typename Ions, typename VecField>
    static void driftComponent_(GridLayout const& layout, Ions const& ions, VecField& Q)
    {
        auto constexpr dimension = GridLayout::dimension;
        auto const S   = [&](auto const& node) { return chargeSquaredDensityAt(ions, node); };
        auto const& Ji = ions.chargeFluxE()(component);
        auto& Qc       = Q(component);

        layout.evalOnBox(Qc, [&](auto const&... ijk) {
            auto const w = weightOnE<eQty, GridLayout>(ions.chargeDensity(), S,
                                                       MeshIndex<dimension>{ijk...});
            auto q2F     = 0.; // sum_s q_s^2 F_s
            for (auto const& pop : ions)
                q2F += pop.charge() * pop.charge() * pop.fluxE()(component)(ijk...);
            Qc(ijk...) = w * q2F - Ji(ijk...);
        });
    }
};


//! uniform resistivity: eta at any E point
struct UniformEta
{
    double eta;
    double operator()(auto const& /*Ecomponent*/, auto const&... /*ijk*/) const { return eta; }
};


//! which ion push of the time step the friction terms are for (see IonFriction)
enum class FrictionPush {
    trial, //!< from the time-n moments, which are kept
    real   //!< the average of the kept time-n terms and of those of the predicted moments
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


    /* Es = E + F_s / q_s for the population pop, on the whole ghost box of E.
     * S from IonDrift::chargeSquaredDensity() before any population is moved, J = curl B on the
     * ghost box of J shrunk by one. Reads the moments of pop: call before they are reset. A single
     * population feels E - eta J exactly: S and the moments are not read.
     */
    template<typename Pop, typename Ions, typename Field, typename VecField>
    void operator()(Pop const& pop, Ions const& ions, Field const& S, VecField const& J,
                    VecField const& E, VecField& Es) const
    {
        if (ions.size() == 1)
        {
            minusEtaJ(J, E, Es);
            return;
        }

        correct_<Component::X, Scalar::Ex>(pop, ions, S, J, E, Es);
        correct_<Component::Y, Scalar::Ey>(pop, ions, S, J, E, Es);
        correct_<Component::Z, Scalar::Ez>(pop, ions, S, J, E, Es);
    }


    // the field of a single population, Es = E - eta J on the whole ghost box of E: no moment
    // is read (J as for operator())
    template<typename VecField>
    void minusEtaJ(VecField const& J, VecField const& E, VecField& Es) const
    {
        minusEtaJ_<Component::X>(J, E, Es);
        minusEtaJ_<Component::Y>(J, E, Es);
        minusEtaJ_<Component::Z>(J, E, Es);
    }


    /* The friction terms of a push, on the whole ghost box of E, from the current moments:
     * W = w (common to all populations) and P the population term of pop. With push = trial
     * they are set from the moments; with push = real they become the average of the values they
     * hold (those of the trial push) and of those of the moments. S as for operator().
     */
    template<typename Ions, typename Field, typename VecField>
    void weight(Ions const& ions, Field const& S, VecField& W, FrictionPush const push) const
    {
        weight_<Component::X, Scalar::Ex>(ions, S, W, push);
        weight_<Component::Y, Scalar::Ey>(ions, S, W, push);
        weight_<Component::Z, Scalar::Ez>(ions, S, W, push);
    }

    template<typename Pop, typename Ions, typename Field, typename VecField>
    void populationTerm(Pop const& pop, Ions const& ions, Field const& S, VecField& P,
                        FrictionPush const push) const
    {
        populationTerm_<Component::X, Scalar::Ex>(pop, ions, S, P, push);
        populationTerm_<Component::Y, Scalar::Ey>(pop, ions, S, P, push);
        populationTerm_<Component::Z, Scalar::Ez>(pop, ions, S, P, push);
    }


    // Es = E - eta q (W J + P) on the whole ghost box of E, J read as in operator()
    template<typename VecField>
    void field(double const q, VecField const& W, VecField const& P, VecField const& J,
               VecField const& E, VecField& Es) const
    {
        for (auto const component : {Component::X, Component::Y, Component::Z})
        {
            auto const& Ec   = E(component);
            auto const& Jc   = J(component);
            auto const& Wc   = W(component);
            auto const& Pc   = P(component);
            auto& Esc        = Es(component);
            auto const inner = shrink(layout_.ghostBoxFor(Esc), 1);

            layout_.evalOnGhostBox(Esc, [&](auto const&... ijk) {
                auto const at   = clamped_(inner, ijk...).toArray();
                auto const coef = etaAt_(Esc, ijk...) * q;
                Esc(ijk...)     = Ec(ijk...) - coef * (Wc(ijk...) * Jc(at) + Pc(ijk...));
            });
        }
    }


private:
    // the index ijk of an E point, moved inside the box inner (the ghost box shrunk by one): J is
    // not known on the outermost ghost layer, the next layer inward is read there
    template<typename InnerBox, typename... Indexes>
    static MeshIndex<dimension> clamped_(InnerBox const& inner, Indexes const&... ijk)
    {
        std::array<std::uint32_t, dimension> const at{static_cast<std::uint32_t>(ijk)...};
        MeshIndex<dimension> clamped;
        for (std::size_t d = 0; d < dimension; ++d)
            clamped[d] = std::clamp(at[d], inner.lower[d], inner.upper[d]);
        return clamped;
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
            auto const clamped = clamped_(inner, ijk...);
            Esc(ijk...)        = Ec(ijk...) - etaAt_(Esc, ijk...) * Jc(clamped.toArray());
        });
    }


    // Es = E - eta q_s [w J + w (n_e F_s / n_s - sum_k q_k F_k)] on the E nodes of one component,
    // the population term 0 where n_s = 0
    template<auto component, auto eQty, typename Pop, typename Ions, typename Field,
             typename VecField>
    void correct_(Pop const& pop, Ions const& ions, Field const& S, VecField const& J,
                  VecField const& E, VecField& Es) const
    {
        auto const& Ec = E(component);
        auto const& Jc = J(component);
        auto const& Fs = pop.fluxE()(component);
        auto const& Ji = ions.chargeFluxE()(component);
        auto const& ns = pop.particleDensity();
        auto const& ne = ions.chargeDensity();
        auto& Esc      = Es(component);
        auto const q   = pop.charge();

        auto const inner = shrink(layout_.ghostBoxFor(Esc), 1);

        layout_.evalOnGhostBox(Esc, [&](auto const&... ijk) {
            auto const clamped = clamped_(inner, ijk...);
            auto const at      = clamped.toArray();
            auto const w       = IonDrift::weightOnE<eQty, GridLayout>(ne, S, clamped);
            auto const popTerm = populationTermAt_<eQty>(w, ns, ne, Fs, Ji, clamped);

            auto const coef = etaAt_(Esc, ijk...) * q;
            Esc(ijk...)     = Ec(ijk...) - coef * (w * Jc(at) + popTerm);
        });
    }


    // w (n_e F_s / n_s - sum_k q_k F_k) at the E node `at` of eQty, 0 where n_s = 0
    template<auto eQty, typename Field, typename FieldE>
    static double populationTermAt_(double const w, Field const& ns, Field const& ne,
                                    FieldE const& Fs, FieldE const& Ji,
                                    MeshIndex<dimension> const& at)
    {
        auto const nsOnE = GridLayout::template project<Scalar::rho, eQty>(ns, at);
        auto const neOnE = GridLayout::template project<Scalar::rho, eQty>(ne, at);
        auto const a     = at.toArray();
        return nsOnE > 0 ? w * (neOnE * Fs(a) / nsOnE - Ji(a)) : 0.;
    }


    // value set (trial) or averaged with the one held (real)
    static void set_(double& held, double const value, FrictionPush const push)
    {
        held = push == FrictionPush::trial ? value : 0.5 * (held + value);
    }


    template<auto component, auto eQty, typename Ions, typename Field, typename VecField>
    void weight_(Ions const& ions, Field const& S, VecField& W, FrictionPush const push) const
    {
        auto const& ne   = ions.chargeDensity();
        auto& Wc         = W(component);
        auto const inner = shrink(layout_.ghostBoxFor(Wc), 1);

        layout_.evalOnGhostBox(Wc, [&](auto const&... ijk) {
            auto const clamped = clamped_(inner, ijk...);
            set_(Wc(ijk...), IonDrift::weightOnE<eQty, GridLayout>(ne, S, clamped), push);
        });
    }


    template<auto component, auto eQty, typename Pop, typename Ions, typename Field,
             typename VecField>
    void populationTerm_(Pop const& pop, Ions const& ions, Field const& S, VecField& P,
                         FrictionPush const push) const
    {
        auto const& Fs   = pop.fluxE()(component);
        auto const& Ji   = ions.chargeFluxE()(component);
        auto const& ns   = pop.particleDensity();
        auto const& ne   = ions.chargeDensity();
        auto& Pc         = P(component);
        auto const inner = shrink(layout_.ghostBoxFor(Pc), 1);

        layout_.evalOnGhostBox(Pc, [&](auto const&... ijk) {
            auto const clamped = clamped_(inner, ijk...);
            auto const w       = IonDrift::weightOnE<eQty, GridLayout>(ne, S, clamped);
            set_(Pc(ijk...), populationTermAt_<eQty>(w, ns, ne, Fs, Ji, clamped), push);
        });
    }


    GridLayout layout_;
    EtaAt etaAt_;
};

} // namespace PHARE::core

#endif
