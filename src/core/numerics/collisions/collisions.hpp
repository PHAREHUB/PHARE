#ifndef PHARE_CORE_NUMERICS_COLLISIONS_COLLISIONS_HPP
#define PHARE_CORE_NUMERICS_COLLISIONS_COLLISIONS_HPP


#include "core/def.hpp"
#include "core/utilities/box/box.hpp"
#include "core/utilities/box/box_spans.hpp"
#include "core/utilities/meta/enum_meta.hpp"

#include "initializer/data_provider.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <numbers>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>


/* Binary Monte-Carlo Coulomb collisions between the macro-ions of one cell.
 *
 * In each cell, particles are pooled in species groups (populations with the same mass and
 * charge), then paired within each group and between each pair of groups (Takizuka & Abe 1977).
 * The deflection of a pair is drawn from the scattering parameter
 *
 *     s = nu0 Za^2 Zb^2 n_eff dt / (m_ab^2 u^3)
 *
 * in PHARE units, nu0 being the Coulomb logarithm times e^4 n0 / (4 pi eps0^2 mp^2 VA^3 Omega_p).
 * Unequal weights follow Higginson et al. 2020 as written by Angus et al. 2025: n_eff uses the
 * larger weight of the pair and each partner is deflected with probability w_other / w_max.
 *
 * Random draws are pure functions of (seed, level, step, cell, block, draw index) and of the
 * particles, so for given particles they do not depend on how the level is split into patches
 * and ranks. Runs on different numbers of ranks differ at round-off in the moments, which
 * changes the pairing: they are different statistical realizations.
 *
 * Accuracy: relaxation rates converge to the Landau-Fokker-Planck ones as dt -> 0, the error
 * growing like sqrt(s_th) (Wang et al. 2008), s_th being s at the thermal relative speed:
 * roughly 0.2 sqrt(s_th) for Nanbu's law, 1.5 times that for Takizuka & Abe's (kept as a
 * cross-check), twice that with weights spread over two decades (measured on temperature
 * isotropization within about 30 %, see the tests).
 */
namespace PHARE::core
{
enum class ScatteringLaw { nanbu, takizuka_abe, count };


struct CollisionInfo
{
    double const nu0;
    std::int64_t const every;
    ScatteringLaw const law;
    bool const exactConservation;
    std::uint64_t const seed;

    NO_DISCARD bool isActive() const { return nu0 > 0.; }

    // from simulation/algo, inactive when it has no "collisions" entry
    CollisionInfo static FROM(initializer::PHAREDict const& algo)
    {
        if (!algo.contains("collisions"))
            return {0., 1, ScatteringLaw::nanbu, false, 0};

        auto const& dict = algo["collisions"];
        auto const every = cppdict::get_value(dict, "every", 1);
        if (every < 1)
            throw std::runtime_error("collisions: 'every' must be at least 1");
        auto const scheme = cppdict::get_value(dict, "scheme", 0);
        if (scheme < 0 or scheme >= static_cast<int>(ScatteringLaw::count))
            throw std::runtime_error("collisions: unknown 'scheme'");
        return {dict["nu0"].template to<double>(), every, static_cast<ScatteringLaw>(scheme),
                cppdict::get_value(dict, "exact_conservation", true),
                cppdict::get_value(dict, "seed", std::size_t{0})};
    }
    NO_DISCARD bool collidesAt(std::int64_t const step) const
    {
        assert(every > 0);
        return isActive() and step % every == 0;
    }
};


struct CollisionCounters
{
    std::size_t pairs   = 0;
    std::size_t skipped = 0; // pairs with no relative velocity, e.g. split siblings
    std::size_t large_s = 0; // s > 1 for a pair moving faster than 0.1 of the block thermal speed
};


namespace collisions
{
    // stateless 64-bit mixer, the output function of SplitMix64 (Steele et al. 2014)
    NO_DISCARD constexpr std::uint64_t splitmix64(std::uint64_t x)
    {
        x += 0x9e3779b97f4a7c15ULL;
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        return x ^ (x >> 31);
    }

    NO_DISCARD constexpr std::uint64_t combine(std::uint64_t const key, std::uint64_t const value)
    {
        return splitmix64(key ^ splitmix64(value));
    }

    // uniform in (0, 1], never 0 since the scattering laws take its logarithm
    NO_DISCARD constexpr double toUnit(std::uint64_t const x)
    {
        return static_cast<double>((x >> 11) + 1) * 0x1.0p-53;
    }

    // draw number i of the stream `key` (a Weyl sequence through the mixer)
    struct Stream
    {
        std::uint64_t const key;
        std::uint64_t index = 0;

        double operator()() { return toUnit(splitmix64(key + index++ * 0x9e3779b97f4a7c15ULL)); }
    };


    template<ScatteringLaw law>
    NO_DISCARD double cosChi(double const s, Stream& draw);

    // Nanbu 1997 cumulative angle, A(s) fitted by Perez et al. 2012 (as in WarpX and PICNIC)
    template<>
    inline double cosChi<ScatteringLaw::nanbu>(double const s, Stream& draw)
    {
        auto const fromA = [&](double const A) {
            return std::log(std::exp(-A) + 2. * draw() * std::sinh(A)) / A;
        };

        if (s < 0.1)
            while (true) // the law is truncated at -1
                if (auto const c = 1. + s * std::log(draw()); c >= -1.)
                    return c;
        if (s < 3.)
            return fromA(1.
                         / (0.0056958 + 0.9560202 * s - 0.508139 * s * s + 0.47913906 * s * s * s
                            - 0.12788975 * s * s * s * s + 0.02389567 * s * s * s * s * s));
        if (s < 6.)
            return fromA(3. * std::exp(-s));
        return 2. * draw() - 1.;
    }

    // Takizuka & Abe 1977: tan(chi/2) is gaussian with variance s/2
    template<>
    inline double cosChi<ScatteringLaw::takizuka_abe>(double const s, Stream& draw)
    {
        if (s >= 6.)
            return 2. * draw() - 1.;
        auto const r     = std::sqrt(-2. * std::log(draw()));
        auto const delta = std::sqrt(0.5 * s) * r * std::cos(2. * std::numbers::pi * draw());
        return (1. - delta * delta) / (1. + delta * delta);
    }


    // rotates the relative velocity u = va - vb by the polar angle chi and the azimuth phi
    // (Takizuka & Abe 1977) and shares the change between the partners in proportion to
    // the other's mass, so that the momentum and energy of the pair are kept
    inline void scatter(std::array<double, 3>& va, std::array<double, 3>& vb, double const ma,
                        double const mb, double const cosChi, double const phi, bool const updateA,
                        bool const updateB)
    {
        std::array<double, 3> const u{va[0] - vb[0], va[1] - vb[1], va[2] - vb[2]};
        auto const uPerp  = std::sqrt(u[0] * u[0] + u[1] * u[1]);
        auto const uNorm  = std::sqrt(uPerp * uPerp + u[2] * u[2]);
        auto const sinChi = std::sqrt(std::max(0., 1. - cosChi * cosChi));
        auto const cosPhi = std::cos(phi); // the compiler fuses these into one sincos
        auto const sinPhi = std::sin(phi);

        std::array<double, 3> du;
        if (uPerp > 1e-12 * uNorm)
        {
            du[0] = (u[0] * u[2] * sinChi * cosPhi - u[1] * uNorm * sinChi * sinPhi) / uPerp
                    - u[0] * (1. - cosChi);
            du[1] = (u[1] * u[2] * sinChi * cosPhi + u[0] * uNorm * sinChi * sinPhi) / uPerp
                    - u[1] * (1. - cosChi);
            du[2] = -uPerp * sinChi * cosPhi - u[2] * (1. - cosChi);
        }
        else // u along z, any perpendicular axes do
        {
            du[0] = uNorm * sinChi * cosPhi;
            du[1] = uNorm * sinChi * sinPhi;
            du[2] = -u[2] * (1. - cosChi);
        }

        auto const mTotal = ma + mb;
        for (std::size_t i = 0; i < 3; ++i)
        {
            if (updateA)
                va[i] += mb / mTotal * du[i];
            if (updateB)
                vb[i] -= ma / mTotal * du[i];
        }
    }


    // pairs of indexes in 0..n-1, consecutive in a shuffled group. An odd group starts with the
    // triangle (0,1), (1,2), (2,0) at half strength (Takizuka & Abe 1977).
    void forEachIntraPair(std::size_t const n, auto&& fn)
    {
        auto first = std::size_t{0};
        if (n % 2 == 1 and n >= 3)
        {
            fn(0, 1, 0.5);
            fn(1, 2, 0.5);
            fn(2, 0, 0.5);
            first = 3;
        }
        for (auto i = first; i + 1 < n; i += 2)
            fn(i, i + 1, 1.);
    }

    // every particle of the larger group meets one of the smaller group, used in turn
    void forEachInterPair(std::size_t const nLarge, std::size_t const nSmall, auto&& fn)
    {
        for (std::size_t i = 0; i < nLarge; ++i)
            fn(i, i % nSmall);
    }

    // Fisher-Yates, drawing from `draw`
    void shuffle(auto& range, Stream& draw)
    {
        for (auto i = range.size(); i > 1; --i)
            std::swap(range[i - 1], range[std::min(static_cast<std::size_t>(draw() * i), i - 1)]);
    }

    // n_eff / w_max for a pair, s being nu0 (Za Zb)^2 n_eff dt / (m_ab^2 u^3): within a group
    // of n, the n - 1 others (halved in the odd triangle); between groups, the size of the
    // smaller one (Angus et al. 2025, Eq. 12)
    NO_DISCARD inline double intraStrength(std::size_t const n, double const factor)
    {
        return factor * static_cast<double>(n - 1);
    }

    // Collisions keep the momentum of each cell, so the part of the anisotropy (or of any second
    // moment) carried by the mean velocity of the cell, a fraction 1/n_eff of it, does not relax:
    // with the strength above, the plasma relaxes at (n_eff - 1)/n_eff of the rate once particles
    // change cells, which they do lambda_mfp / dx times per collision time. This factor restores
    // the rate there, n_eff = (sum w)^2 / sum w^2 being the effective number of particles of the
    // group (n / (n - 1) for equal weights); in cells that keep their particles (lambda_mfp < dx),
    // the relaxation is then up to n_eff / (n_eff - 1) too fast. Capped at 2, the factor of two
    // equal weights: below n_eff = 2 one particle holds most of the weight, and overdriving the
    // others would only saturate their deflections
    NO_DISCARD inline double movingParticlesFactor(double const sumW, double const sumW2)
    {
        return std::min(2., sumW * sumW / (sumW * sumW - sumW2));
    }

    NO_DISCARD inline double interStrength(std::size_t const nSmall)
    {
        return static_cast<double>(nSmall);
    }

    // probabilities that each partner of a pair is deflected, s being built on the larger
    // weight: the lighter partner always, the heavier one with the ratio of the weights
    struct Acceptance
    {
        double a, b;
    };

    NO_DISCARD inline Acceptance acceptance(double const wa, double const wb)
    {
        auto const wMax = std::max(wa, wb);
        return {wb / wMax, wa / wMax};
    }
} // namespace collisions



template<typename Ions>
class Collisions : CollisionInfo // private: the solver reads only the schedule below
{
    using ParticleArray_t           = Ions::particle_array_type;
    static constexpr auto dimension = ParticleArray_t::dimension;
    using Box_t                     = Box<int, dimension>;

    struct Slot
    {
        std::array<double, 3> v;
        std::array<double, dimension> delta;
        double weight;
        std::uint64_t key;
        ParticleArray_t* particles;
        std::size_t index;
        std::uint64_t population;
    };

    struct Group
    {
        double mass;
        double charge;
        std::vector<Slot> slots; // the group's particles in the current cell, capacity kept
    };

public:
    using CollisionInfo::collidesAt, CollisionInfo::every, CollisionInfo::seed;

    explicit Collisions(CollisionInfo const& info)
        : CollisionInfo{info}
    {
    }

    // collides the domain particles of all populations in every cell of `cells`; one Collisions
    // object per thread, its buffers are reused from cell to cell
    void operator()(Ions& ions, Box_t const& cells, std::uint64_t const stepKey, double const dt)
    {
        if (groups_.empty())
            makeGroups_(ions);

        Constexprifier{law, exactConservation}([&]<ScatteringLaw lawV, bool exactV>() {
            for_each_point(cells, [&](auto const& cell) {
                collideCell_<lawV, exactV>(ions, cell, cellKey_(stepKey, cell), dt);
            });
        });
    }

    NO_DISCARD auto const& counters() const { return counters_; }


private:
    void makeGroups_(Ions const& ions)
    {
        for (auto const& pop : ions)
        {
            auto const mass   = pop.mass();
            auto const charge = pop.charge();
            auto const sameSpecies
                = std::find_if(groups_.begin(), groups_.end(), [&](auto const& group) {
                      return group.mass == mass and group.charge == charge;
                  });
            groupOf_.push_back(
                static_cast<std::size_t>(std::distance(groups_.begin(), sameSpecies)));
            if (sameSpecies == groups_.end())
                groups_.push_back({mass, charge, {}});
        }
    }

    static std::uint64_t cellKey_(std::uint64_t key, auto const& cell)
    {
        for (auto const c : cell)
            key = collisions::combine(key, static_cast<std::uint64_t>(c));
        return key;
    }

    // sorts a group by a hash of the key, of the population and of every bit of the particle:
    // a random order that does not depend on how the particles are stored. Only bitwise
    // identical particles of one population tie, and their order does not matter.
    void sortRandomly_(std::vector<Slot>& slots, std::uint64_t const blockKey)
    {
        // words folded by an odd multiplication, a bijection, then one full mix
        auto const hash = [&](Slot const& slot) {
            auto h         = blockKey ^ slot.population;
            auto const add = [&](double const x) {
                h = (h ^ std::bit_cast<std::uint64_t>(x)) * 0x9e3779b97f4a7c15ULL;
            };
            add(slot.weight);
            for (auto const x : slot.delta)
                add(x);
            for (auto const x : slot.v)
                add(x);
            return collisions::splitmix64(h);
        };

        for (auto& slot : slots)
            slot.key = hash(slot);
        sortBy_(slots, [](auto const& a, auto const& b) { return a.key < b.key; });
    }

    // sorts through an index, cheaper than moving slots around
    void sortBy_(std::vector<Slot>& slots, auto&& less)
    {
        index_.resize(slots.size());
        std::iota(index_.begin(), index_.end(), std::size_t{0});
        std::sort(index_.begin(), index_.end(),
                  [&](auto const i, auto const j) { return less(slots[i], slots[j]); });

        sorted_.clear();
        for (auto const i : index_)
            sorted_.push_back(slots[i]);
        slots.swap(sorted_);
    }

    static double thermalSpeed_(std::vector<Slot> const& a) { return thermalSpeed_(a, {}); }

    static double thermalSpeed_(std::vector<Slot> const& a, std::vector<Slot> const& b)
    {
        double w = 0, sq = 0;
        std::array<double, 3> mean{};
        for (auto const* slots : {&a, &b})
            for (auto const& slot : *slots)
            {
                w += slot.weight;
                for (std::size_t i = 0; i < 3; ++i)
                {
                    mean[i] += slot.weight * slot.v[i];
                    sq += slot.weight * slot.v[i] * slot.v[i];
                }
            }
        auto const meanSq = (mean[0] * mean[0] + mean[1] * mean[1] + mean[2] * mean[2]) / (w * w);
        return std::sqrt(std::max(0., sq / w - meanSq) / 3.);
    }

    // weighted sums of a block about a reference velocity, one of its particles', so that the
    // energy in the centre of mass frame does not cancel for a cold drifting block; m_p = m w_p
    // being the mass of a macro-particle
    struct Sums
    {
        std::array<double, 3> reference{};
        std::array<double, 3> momentum{}; // sum m_p (v - reference)
        double energy = 0;                // sum m_p (v - reference)^2 / 2
        double mass   = 0;                // sum m_p

        NO_DISCARD std::array<double, 3> velocity() const
        {
            return {reference[0] + momentum[0] / mass, reference[1] + momentum[1] / mass,
                    reference[2] + momentum[2] / mass};
        }
        NO_DISCARD double internalEnergy() const // in the centre of mass frame
        {
            auto const& p = momentum;
            return energy - 0.5 * (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]) / mass;
        }
    };

    static Sums sums_(auto const&... groups)
    {
        Sums sums{std::get<0>(std::forward_as_tuple(groups...)).slots.front().v};
        auto const add = [&](Group const& g) {
            for (auto const& slot : g.slots)
            {
                auto const mp = g.mass * slot.weight;
                for (std::size_t i = 0; i < 3; ++i)
                {
                    auto const dv = slot.v[i] - sums.reference[i];
                    sums.momentum[i] += mp * dv;
                    sums.energy += 0.5 * mp * dv * dv;
                }
                sums.mass += mp;
            }
        };
        (add(groups), ...);
        return sums;
    }

    // equal weights: every pair conserves exactly, nothing to restore
    static bool equalWeights_(auto const&... groups)
    {
        auto const w   = std::get<0>(std::forward_as_tuple(groups...)).slots.front().weight;
        auto const all = [&](Group const& g) {
            return std::all_of(g.slots.begin(), g.slots.end(),
                               [&](auto const& slot) { return slot.weight == w; });
        };
        return (all(groups) and ...);
    }

    // The weighted acceptance conserves momentum and energy only on average. One affine map of
    // the block's velocities, v <- V_before + alpha (v - V_after), alpha^2 the ratio of its
    // energies in the centre of mass frame before and after, restores both; being affine, it does
    // not itself change the shape of the distribution. Angus et al. 2025 (Eqs. 17-24) correct the
    // heaviest particles first instead: measured against equal weights, that fattens the tails, the
    // more so at smaller dt, while this map leaves heavy macro-particles slightly colder than light
    // ones, by about 1.5 % of T at 100 particles per cell with weights 1 and 1/2 (see
    // collisions.rst).
    static void conserve_(Sums const& before, auto&... groups)
    {
        if (equalWeights_(groups...))
            return;

        auto const after   = sums_(groups...).velocity();
        double internal    = 0;
        auto const measure = [&](Group const& g) {
            for (auto const& slot : g.slots)
                for (std::size_t i = 0; i < 3; ++i)
                    internal += 0.5 * g.mass * slot.weight * (slot.v[i] - after[i])
                                * (slot.v[i] - after[i]);
        };
        (measure(groups), ...);
        auto const target = before.internalEnergy();
        if (internal <= 0. or target <= 0.) // nothing moved in the centre of mass frame
            return;

        auto const alpha    = std::sqrt(target / internal);
        auto const velocity = before.velocity();
        auto const map      = [&](Group& g) {
            for (auto& slot : g.slots)
                for (std::size_t i = 0; i < 3; ++i)
                    slot.v[i] = velocity[i] + alpha * (slot.v[i] - after[i]);
        };
        (map(groups), ...);
    }

    template<ScatteringLaw law>
    void collidePair_(Slot& a, Slot& b, Group const& ga, Group const& gb, double const strength,
                      double const vth, collisions::Stream& draw)
    {
        auto const squared = [](auto const& x) { return x[0] * x[0] + x[1] * x[1] + x[2] * x[2]; };
        auto const uSq     = squared(std::array{a.v[0] - b.v[0], a.v[1] - b.v[1], a.v[2] - b.v[2]});

        ++counters_.pairs;
        auto const noRelativeVelocity = uSq <= 1e-28 * (squared(a.v) + squared(b.v));
        if (noRelativeVelocity) // e.g. split siblings
        {
            ++counters_.skipped;
            return;
        }
        auto const uNorm = std::sqrt(uSq);

        auto const wMax = std::max(a.weight, b.weight);
        auto const mab  = ga.mass * gb.mass / (ga.mass + gb.mass);
        auto const qq   = ga.charge * gb.charge;
        auto const s    = nu0 * qq * qq * wMax * strength / (mab * mab * uNorm * uNorm * uNorm);
        if (s > 1. and uNorm > 0.1 * vth)
            ++counters_.large_s;

        auto const cosChi   = collisions::cosChi<law>(s, draw);
        auto const phi      = 2. * std::numbers::pi * draw();
        auto const [pA, pB] = collisions::acceptance(a.weight, b.weight);
        auto const accepted = [&](double const p) { return p >= 1. or draw() < p; };
        auto const updateA  = accepted(pA);
        auto const updateB  = accepted(pB);
        collisions::scatter(a.v, b.v, ga.mass, gb.mass, cosChi, phi, updateA, updateB);
    }

    template<ScatteringLaw law, bool exact>
    void collideCell_(Ions& ions, auto const& cell, std::uint64_t const cellKey, double const dt)
    {
        gatherCell_(ions, cell);

        // the block numbering orders the random draws: it advances for skipped blocks too
        std::uint64_t block = 0;
        for (auto& group : groups_)
            collideWithin_<law, exact>(group, collisions::combine(cellKey, ++block), dt);
        for (std::size_t a = 0; a < groups_.size(); ++a)
            for (std::size_t b = a + 1; b < groups_.size(); ++b)
                collideBetween_<law, exact>(groups_[a], groups_[b],
                                            collisions::combine(cellKey, ++block), dt);

        writeBackVelocities_();
    }

    // copies each population's particles of the cell into its species group; the population
    // index feeds the sort hash
    void gatherCell_(Ions& ions, auto const& cell)
    {
        for (auto& group : groups_)
            group.slots.clear();

        std::uint64_t populationIndex = 0;
        for (auto& pop : ions)
        {
            auto& particles = pop.domainParticles();
            auto& slots     = groups_[groupOf_[populationIndex]].slots;
            for (auto const index : particles.cellIndexes(cell))
            {
                auto const& particle = particles[index];
                slots.push_back({particle.v, particle.delta, particle.weight, 0, &particles, index,
                                 populationIndex});
            }
            ++populationIndex;
        }
    }

    // pairs within one species, in a random order, the strength scaled by
    // movingParticlesFactor; this order is the one the blocks between species shuffle further
    template<ScatteringLaw law, bool exact>
    void collideWithin_(Group& group, std::uint64_t const blockKey, double const dt)
    {
        auto& slots = group.slots;
        if (slots.size() < 2)
            return;

        auto draw               = collisions::Stream{blockKey};
        auto const groupSize    = slots.size();
        auto const movingFactor = collisions::movingParticlesFactor(
            sumOf_(slots, [](auto const& slot) { return slot.weight; }),
            sumOf_(slots, [](auto const& slot) { return slot.weight * slot.weight; }));
        auto const vth    = thermalSpeed_(slots);
        auto const before = exact ? sums_(group) : Sums{};
        sortRandomly_(slots, blockKey);
        collisions::forEachIntraPair(
            groupSize, [&](auto const i, auto const j, double const pairShare) {
                auto const strength
                    = collisions::intraStrength(groupSize, pairShare) * movingFactor * dt;
                collidePair_<law>(slots[i], slots[j], group, group, strength, vth, draw);
            });
        if constexpr (exact)
            conserve_(before, group);
    }

    // every particle of the larger group meets one of the smaller
    template<ScatteringLaw law, bool exact>
    void collideBetween_(Group& groupA, Group& groupB, std::uint64_t const blockKey,
                         double const dt)
    {
        if (groupA.slots.empty() or groupB.slots.empty())
            return;

        auto draw         = collisions::Stream{blockKey};
        auto const vth    = thermalSpeed_(groupA.slots, groupB.slots);
        auto const before = exact ? sums_(groupA, groupB) : Sums{};
        collisions::shuffle(groupA.slots, draw);
        collisions::shuffle(groupB.slots, draw);

        auto const aIsLarger = groupA.slots.size() >= groupB.slots.size();
        auto& larger         = aIsLarger ? groupA : groupB;
        auto& smaller        = aIsLarger ? groupB : groupA;
        auto const strength  = collisions::interStrength(smaller.slots.size()) * dt;
        collisions::forEachInterPair(larger.slots.size(), smaller.slots.size(),
                                     [&](auto const i, auto const j) {
                                         collidePair_<law>(larger.slots[i], smaller.slots[j],
                                                           larger, smaller, strength, vth, draw);
                                     });
        if constexpr (exact)
            conserve_(before, groupA, groupB);
    }

    // slots are copies, and v is the only field collisions change
    void writeBackVelocities_()
    {
        for (auto const& group : groups_)
            for (auto const& slot : group.slots)
                (*slot.particles)[slot.index].v = slot.v;
    }

    static double sumOf_(std::vector<Slot> const& slots, auto&& term)
    {
        return std::accumulate(
            slots.begin(), slots.end(), 0.,
            [&](double const sum, auto const& slot) { return sum + term(slot); });
    }

    std::vector<Group> groups_;
    std::vector<std::size_t> groupOf_; // population index -> group index
    std::vector<std::size_t> index_;   // sort scratch
    std::vector<Slot> sorted_;         // sort scratch
    CollisionCounters counters_;
};

} // namespace PHARE::core

#endif
