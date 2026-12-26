#ifndef PHARE_CORE_DATA_PARTICLES_PARTICLE_THINNER_HPP
#define PHARE_CORE_DATA_PARTICLES_PARTICLE_THINNER_HPP

#include "core/utilities/random.hpp"

#include "particle.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <random>
#include <span>
#include <tuple>
#include <vector>


namespace PHARE::core
{
/** @brief Replaces the particles of one cell by fewer, heavier ones, taken among them.
 *
 * The particles kept have their position and velocity unchanged, so they sample the same
 * distribution function, whatever its shape. Merging particles would cool the plasma, and drawing
 * from a Maxwellian would forget beams and anisotropies.
 *
 * Systematic sampling: put the particles side by side on a line, each as long as its weight, and
 * lay on it a comb of nbrKept teeth, regularly spaced and shifted at random. A particle is kept if
 * a tooth falls on it:
 *
 *   particles   |  a  | b |   c   |  d  |  e  | f |  g  |   h   |
 *   teeth           ^           ^           ^           ^
 *   kept            a           c           e           g          each of weight total/nbrKept
 *
 * - the total weight is exact, whatever the shift;
 * - a particle is kept with a probability proportional to its weight, so every other moment is
 *   right on average;
 * - two neighbors are rarely both kept or both dropped. The particles are laid in an order where
 *   neighbors have close velocities, so each region of velocity space keeps its share, and the
 *   moments are 1.5 to 7 times less noisy than if the particles were picked independently.
 */
template<std::size_t dim>
class ParticleThinner
{
    using Particle_t = Particle<dim>;

    struct RankedParticle
    {
        std::uint64_t rank;
        std::uint32_t index;
    };

    static constexpr int velocityBits = 5; // per component, more does not reduce the noise
    static constexpr int positionBits = (64 - 3 * velocityBits) / static_cast<int>(dim);
    static constexpr int rankBits     = 3 * velocityBits + static_cast<int>(dim) * positionBits;

    // the first bits of a rank give its bucket: 3 bits per velocity component, 512 buckets
    static constexpr int bucketBits         = 9;
    static constexpr std::size_t nbrBuckets = std::size_t{1} << bucketBits;

    static constexpr std::uint32_t nbrSlots = 1u << velocityBits;

public:
    /** @brief calls keep(particle) for nbrKept particles at most, fewer if one weighs more than
     * several teeth. The result does not depend on the order of the particles.
     */
    void operator()(std::span<Particle_t const> const particles, std::size_t const nbrKept,
                    SplitMix64 generator, auto&& keep)
    {
        if (particles.empty())
            return;

        sortByVelocity_(particles);

        double const spacing = totalWeight_(particles) / static_cast<double>(nbrKept);
        double const shift   = std::uniform_real_distribution<double>{0, 1}(generator);

        // tooth k is at (k + shift) * spacing
        auto const nbrTeethBefore = [&](double const position) {
            auto const nbrTeeth = static_cast<std::size_t>(std::ceil(position / spacing - shift));
            return std::min(nbrTeeth, nbrKept);
        };

        double particleEnd         = 0;
        std::size_t nbrTeethPassed = 0;
        for (auto const& ranked : sorted_)
        {
            auto particle = particles[ranked.index];
            particleEnd += particle.weight;

            // rounding must not leave the last tooth out
            bool const isLast       = &ranked == &sorted_.back();
            auto const nbrTeeth     = isLast ? nbrKept : nbrTeethBefore(particleEnd);
            auto const nbrTeethOnIt = nbrTeeth - nbrTeethPassed;
            nbrTeethPassed          = nbrTeeth;

            if (nbrTeethOnIt > 0)
            {
                particle.weight = static_cast<double>(nbrTeethOnIt) * spacing;
                keep(particle);
            }
        }
    }


private:
    void sortByVelocity_(std::span<Particle_t const> const particles)
    {
        auto const [lowest, width]    = velocityRange_(particles);
        double const slotsPerVelocity = width > 0 ? nbrSlots / width : 0;

        ranked_.clear();
        for (std::uint32_t index = 0; index < particles.size(); ++index)
            ranked_.push_back({rank_(particles[index], lowest, slotsPerVelocity), index});

        // Same result as one std::sort, in half the time for 100 to 1000 particles, which are few
        // per bucket: the thinning is the main cost of a redraw
        auto const bucketStart = distributeInBuckets_();
        for (std::size_t bucket = 0; bucket < nbrBuckets; ++bucket)
            std::sort(sorted_.data() + bucketStart[bucket],
                      sorted_.data() + bucketStart[bucket + 1], RankOrder{particles});
    }


    struct VelocityRange
    {
        std::array<double, 3> lowest;
        double width; // the largest of the three components, used for all of them
    };

    static VelocityRange velocityRange_(std::span<Particle_t const> const particles)
    {
        auto lowest  = particles[0].v;
        auto highest = lowest;
        for (auto const& particle : particles)
            for (std::size_t i = 0; i < lowest.size(); ++i)
            {
                lowest[i]  = std::min(lowest[i], particle.v[i]);
                highest[i] = std::max(highest[i], particle.v[i]);
            }

        double width = 0;
        for (std::size_t i = 0; i < lowest.size(); ++i)
            width = std::max(width, highest[i] - lowest[i]);
        return {lowest, width};
    }


    // copies ranked_ to sorted_, bucket after bucket, and returns where each bucket starts
    auto distributeInBuckets_()
    {
        auto const bucketOf = [](RankedParticle const& ranked) {
            return static_cast<std::size_t>(ranked.rank >> (rankBits - bucketBits));
        };

        std::array<std::size_t, nbrBuckets + 1> bucketStart{};
        for (auto const& ranked : ranked_)
            ++bucketStart[bucketOf(ranked) + 1];
        for (std::size_t bucket = 0; bucket < nbrBuckets; ++bucket)
            bucketStart[bucket + 1] += bucketStart[bucket];

        sorted_.resize(ranked_.size());
        auto nextInBucket = bucketStart;
        for (auto const& ranked : ranked_)
            sorted_[nextInBucket[bucketOf(ranked)]++] = ranked;
        return bucketStart;
    }


    struct RankOrder
    {
        std::span<Particle_t const> particles;

        bool operator()(RankedParticle const& left, RankedParticle const& right) const
        {
            if (left.rank != right.rank)
                return left.rank < right.rank;

            // particles split from the same one may still be very close to each other
            auto const& leftParticle  = particles[left.index];
            auto const& rightParticle = particles[right.index];
            return std::tie(leftParticle.v, leftParticle.delta)
                   < std::tie(rightParticle.v, rightParticle.delta);
        }
    };


    // summed in sorted order, for the last digits not to depend on the order in memory
    double totalWeight_(std::span<Particle_t const> const particles) const
    {
        double total = 0;
        for (auto const& ranked : sorted_)
            total += particles[ranked.index].weight;
        return total;
    }


    /** @brief place of a particle in the order of the thinning, two close ranks being two close
     * velocities.
     *
     * Velocity space is cut in nbrSlots slots per direction, and the bits of the three slot numbers
     * are interleaved (Morton order): the first three bits tell the octant, the next three the
     * octant of that octant, etc. The bits left hold the position in the cell. They order the
     * particles of a same slot: all of them in a cold beam.
     */
    NO_DISCARD static std::uint64_t rank_(Particle_t const& particle,
                                          std::array<double, 3> const& lowest,
                                          double const slotsPerVelocity)
    {
        std::uint64_t rank = 0;
        for (std::size_t i = 0; i < lowest.size(); ++i)
        {
            auto const slot
                = static_cast<std::size_t>((particle.v[i] - lowest[i]) * slotsPerVelocity);
            // the highest velocity is at the end of the last slot, in or out by rounding
            rank = rank << 1 | everyThirdBit_[std::min<std::size_t>(slot, nbrSlots - 1)];
        }

        constexpr auto positionSlots = static_cast<double>(std::uint64_t{1} << positionBits);
        for (auto const delta : particle.delta)
            rank = rank << positionBits | static_cast<std::uint64_t>(delta * positionSlots);
        return rank;
    }


    // slot numbers with two zeros put before each bit: 0b101 gives 0b1000001
    static constexpr auto everyThirdBit_ = [] {
        std::array<std::uint64_t, nbrSlots> spread{};
        for (std::uint32_t slot = 0; slot < nbrSlots; ++slot)
            for (int bit = 0; bit < velocityBits; ++bit)
                spread[slot] |= std::uint64_t{slot >> bit & 1u} << (3 * bit);
        return spread;
    }();


    // kept between calls, to allocate once
    std::vector<RankedParticle> ranked_;
    std::vector<RankedParticle> sorted_;
};

} // namespace PHARE::core

#endif
