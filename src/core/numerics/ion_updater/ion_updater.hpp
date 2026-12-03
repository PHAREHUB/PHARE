#ifndef PHARE_ION_UPDATER_HPP
#define PHARE_ION_UPDATER_HPP


#include "core/logger.hpp"
#include "core/utilities/box/box.hpp"
#include "core/utilities/range/range.hpp"
#include "core/numerics/pusher/pusher.hpp"
#include "core/numerics/ion_updater/boundary_crossings.hpp"
#include "core/numerics/ion_updater/level_ghost_cells.hpp"
#include "core/numerics/moments/moments.hpp"
#include "core/numerics/pusher/pusher_factory.hpp"
#include "core/numerics/interpolator/interpolator.hpp"
#include "core/numerics/boundary_condition/boundary_condition.hpp"

#include "initializer/data_provider.hpp"


#include <memory>


namespace PHARE::core
{
enum class UpdaterMode { domain_only = 1, all = 2 };

template<typename Ions, typename Electromag, typename GridLayout>
class IonUpdater
{
    using This = IonUpdater<Ions, Electromag, GridLayout>;

public:
    static constexpr auto dimension    = GridLayout::dimension;
    static constexpr auto interp_order = GridLayout::options.interp_order;

    using Box               = PHARE::core::Box<int, dimension>;
    using Interpolator      = PHARE::core::Interpolator<dimension, interp_order>;
    using VecField          = Ions::vecfield_type;
    using ParticleArray     = Ions::particle_array_type;
    using Particle_t        = ParticleArray::Particle_t;
    using PartIterator      = ParticleArray::iterator;
    using ParticleRange     = IndexRange<ParticleArray>;
    using BoundaryCondition = PHARE::core::BoundaryCondition<dimension, interp_order>;
    using Pusher = PHARE::core::Pusher<dimension, ParticleRange, Electromag, Interpolator,
                                       BoundaryCondition, GridLayout>;

private:
    constexpr static auto makePusher
        = PHARE::core::PusherFactory::makePusher<dimension, ParticleRange, Electromag, Interpolator,
                                                 BoundaryCondition, GridLayout>;

    std::unique_ptr<Pusher> pusher_;
    Interpolator interpolator_;

public:
    IonUpdater(PHARE::initializer::PHAREDict const& dict)
        : pusher_{makePusher(dict["pusher"]["name"].template to<std::string>())}
    {
    }

    using Crossings = BoundaryCrossings<dimension>;

    /**
     * crossings, if given, receives the particles that cross the border of the level in this
     * push, when mode is UpdaterMode::all (see BoundaryCrossings)
     */
    template<typename Boxing_t>
    void updatePopulations(Ions& ions, Electromag const& em, Boxing_t const& boxing, double dt,
                           UpdaterMode = UpdaterMode::all, Crossings* crossings = nullptr);


    void updateIons(Ions& ions);


    void reset()
    {
        // clear memory
        tmp_particles_ = std::move(ParticleArray{Box{}});
    }


private:
    template<typename Boxing_t>
    void updateAndDepositDomain_(Ions& ions, Electromag const& em, Boxing_t const& boxing);

    template<typename Boxing_t>
    void updateAndDepositAll_(Ions& ions, Electromag const& em, Boxing_t const& boxing,
                              Crossings* crossings);

    template<typename Boxing_t>
    void countCrossing_(Crossings& crossings, Particle_t const& particle, double const mass,
                        double const charge, bool const entering, Electromag const& em,
                        Boxing_t const& boxing);


    // dealloced on regridding/load balancing coarsest
    ParticleArray tmp_particles_{Box{}}; //{std::make_unique<ParticleArray>(Box{})};
    double dt_ = 0;
};




template<typename Ions, typename Electromag, typename GridLayout>
template<typename Boxing_t>
void IonUpdater<Ions, Electromag, GridLayout>::updatePopulations(Ions& ions, Electromag const& em,
                                                                 Boxing_t const& boxing, double dt,
                                                                 UpdaterMode mode,
                                                                 Crossings* crossings)
{
    PHARE_LOG_SCOPE(3, "IonUpdater::updatePopulations");

    resetMoments(ions);
    pusher_->setMeshAndTimeStep(boxing.layout.meshSize(), dt);
    dt_ = dt;

    if (mode == UpdaterMode::domain_only)
    {
        updateAndDepositDomain_(ions, em, boxing);
    }
    else
    {
        updateAndDepositAll_(ions, em, boxing, crossings);
    }
}



template<typename Ions, typename Electromag, typename GridLayout>
void IonUpdater<Ions, Electromag, GridLayout>::updateIons(Ions& ions)
{
    ions.computeChargeDensity();
    ions.computeBulkVelocity();
    ions.computeChargeFlux();
}

// this is to detach how we partition particles from the updater directly
template<typename IonUpdater_t, typename GridLayout>
struct UpdaterSelectionBoxing
{
    auto constexpr static partGhostWidth = GridLayout::options.particle_ghost_width;
    using GridLayout_t                   = GridLayout;
    using Box_t                          = IonUpdater_t::Box;
    using Selector_t                     = IonUpdater_t::Pusher::ParticleSelector;

    GridLayout_t const layout;
    std::vector<Box_t> const nonLevelGhostBox;
    // domain cells owned by an overlapping same-level patch, usually empty
    std::vector<Box_t> const nonOwnedBoxes{};
    Box_t const domainBox = layout.AMRBox();
    Box_t const ghostBox  = grow(domainBox, partGhostWidth);
    // outside-domain cells included (no domainClip), see LevelGhostCells
    LevelGhostCells<GridLayout::dimension> const levelGhostCells{ghostBox, nonLevelGhostBox};

    static bool isOwned(auto const& cell, Box_t const& domainBox,
                        std::vector<Box_t> const& nonOwnedBoxes)
    {
        return isIn(cell, domainBox)
               and (nonOwnedBoxes.empty() or !isIn(Point{cell}, nonOwnedBoxes));
    }

    // a particle belongs to this patch if and only if its cell is in the domain and owned
    bool isOwned(auto const& cell) const { return isOwned(cell, domainBox, nonOwnedBoxes); }

    Selector_t const noop = [](auto& particleRange) { return particleRange; };

    // lambda copy captures to detach from above references in case of class copy construct
    Selector_t const inOwnedDomain
        = [domainBox = domainBox, nonOwnedBoxes = nonOwnedBoxes](auto& particleRange) {
              return particleRange.array().partition(particleRange, [&](auto const& cell) {
                  return isOwned(cell, domainBox, nonOwnedBoxes);
              });
          };

    Selector_t const inGhostBox = [ghostBox = ghostBox](auto& particleRange) {
        return particleRange.array().partition(
            particleRange, [&](auto const& cell) { return isIn(cell, ghostBox); });
    };

    Selector_t const inNonLevelGhostBox
        = [nonLevelGhostBox = nonLevelGhostBox](auto& particleRange) {
              return particleRange.array().partition(particleRange, [&](auto const& cell) {
                  return isIn(Point{cell}, nonLevelGhostBox);
              });
          };

    // ghost cells outside the level: cells of a same-level neighbour's domain are excluded, a
    // level ghost particle entering one is that neighbour's (it holds its own copy)
    Selector_t const inLevelGhostLayer = [levelGhostCells = levelGhostCells](auto& particleRange) {
        return particleRange.array().partition(
            particleRange, [&](auto const& cell) { return levelGhostCells.contains(cell); });
    };

    Selector_t const outsideGhostBox = [ghostBox = ghostBox](auto& particleRange) {
        return particleRange.array().partition(
            particleRange, [&](auto const& cell) { return !isIn(cell, ghostBox); });
    };
};

/**
 * @brief IonUpdater<Ions, Electromag, GridLayout>::updateAndDepositDomain_
   evolves moments from time n to n+1 without updating particles, which stay at time n
 */
template<typename Ions, typename Electromag, typename GridLayout>
template<typename Boxing_t>
void IonUpdater<Ions, Electromag, GridLayout>::updateAndDepositDomain_(Ions& ions,
                                                                       Electromag const& em,
                                                                       Boxing_t const& boxing)
{
    PHARE_LOG_SCOPE(3, "IonUpdater::updateAndDepositDomain_");

    auto const& layout = boxing.layout;

    for (auto& pop : ions)
    {
        auto& domain = (tmp_particles_ = pop.domainParticles()); // make local copy

        // first push all domain particles twice
        // accumulate those inNonLevelGhostBox
        auto outRange = makeIndexRange(domain);
        auto allowed  = outRange
            = pusher_->move(outRange, outRange, em, pop.charge(), pop.mass(), interpolator_, layout,
                            boxing.noop, boxing.inNonLevelGhostBox);

        interpolator_(allowed, pop.particleDensity(), pop.flux(), layout);


        // push those in the ghostArea (i.e. stop pushing if they're not out of it)
        // deposit moments on those which leave to go inOwnedDomain

        auto pushAndAccumulateGhosts = [&](auto const& inputArray) {
            tmp_particles_ = inputArray; // work on local copy

            auto outRange = makeIndexRange(tmp_particles_);

            auto enteredInDomain
                = pusher_->move(outRange, outRange, em, pop.charge(), pop.mass(), interpolator_,
                                layout, boxing.inGhostBox, boxing.inOwnedDomain);

            interpolator_(enteredInDomain, pop.particleDensity(), pop.flux(), layout);
        };

        // After this function is done domain particles overlaping ghost layers of neighbor patches
        // are sent to these neighbor's patchghost particle array.
        // After being pushed, some patch ghost particles may enter the domain. These need to be
        // copied into the domain array so they are transfered to the neighbor patch
        // ghost array and contribute to moments there too.
        // On the contrary level ghost particles entering the domain here do not need to be copied:
        // this pass only computes moments, they are deposited and the particle arrays are left
        // as they are. Level border nodes also receive the contributions of levelghost old and
        // new particles.

        if (pop.levelGhostParticles().size())
            pushAndAccumulateGhosts(pop.levelGhostParticles());
    }
}


/**
 * @brief IonUpdater<Ions, Electromag, GridLayout>::updateAndDepositDomain_
   evolves moments and particles from time n to n+1
 */
template<typename Ions, typename Electromag, typename GridLayout>
template<typename Boxing_t>
void IonUpdater<Ions, Electromag, GridLayout>::updateAndDepositAll_(Ions& ions,
                                                                    Electromag const& em,
                                                                    Boxing_t const& boxing,
                                                                    Crossings* crossings)
{
    PHARE_LOG_SCOPE(3, "IonUpdater::updateAndDepositAll_");

    auto const& layout = boxing.layout;

    // push domain particles, erase from array those leaving domain
    // push level ghost particles that are in ghost area (==ghost box without domain)
    // copy ghost particles out of ghost area that are in domain, in particle array
    // finally all particles in non level ghost box are to be interpolated on mesh.
    for (auto& pop : ions)
    {
        auto& domainParticles = pop.domainParticles();
        auto domainPartRange  = makeIndexRange(domainParticles);

        auto inDomain
            = pusher_->move(domainPartRange, domainPartRange, em, pop.charge(), pop.mass(),
                            interpolator_, layout, boxing.noop, boxing.inOwnedDomain);

        auto now_ghosts = makeRange(domainParticles, inDomain.iend(), domainParticles.size());
        auto const not_level_ghosts = boxing.inNonLevelGhostBox(now_ghosts);

        // copy out new patch ghosts
        auto& patchGhost = pop.patchGhostParticles();
        patchGhost.reserve(patchGhost.size() + not_level_ghosts.size());
        std::copy(not_level_ghosts.begin(), not_level_ghosts.end(), std::back_inserter(patchGhost));

        PHARE_DEBUG_DO({
            auto const outsideGhostBox = boxing.outsideGhostBox(now_ghosts);
            for (auto const& particle : outsideGhostBox)
            {
                PHARE_LOG_LINE_SS(particle);
                auto const nearbyBox = grow(Box(particle.iCell, particle.iCell), 3);
                for (auto const& xyz : em.E)
                    if (auto const overlap = nearbyBox * layout.AMRGhostBoxFor(xyz))
                        layout.amr_lcl_idx(*overlap, [&](auto const& bix, auto const& lix) {
                            PHARE_LOG_LINE_SS(xyz.name() << " at:" << bix << ":" << xyz(lix));
                        });
            }
            if (outsideGhostBox.size())
                throw core::DictionaryException{}("ID", "Updater::outsideGhostBox");
        })

        // the domain particles that left the level
        if (crossings)
            for (auto i = not_level_ghosts.iend(); i < domainParticles.size(); ++i)
                countCrossing_(*crossings, domainParticles[i], pop.mass(), pop.charge(),
                               /*entering=*/false, em, boxing);

        domainParticles.erase(now_ghosts); // drop all ghosts

        if (pop.levelGhostParticles().size())
        {
            auto particleRange = makeIndexRange(pop.levelGhostParticles());
            auto inGhostLayerRange
                = pusher_->move(particleRange, particleRange, em, pop.charge(), pop.mass(),
                                interpolator_, layout, boxing.inGhostBox, boxing.inLevelGhostLayer);

            auto& particleArray = particleRange.array();
            if (crossings)
                for (auto const& particle : particleArray)
                    if (boxing.isOwned(particle.iCell))
                        countCrossing_(*crossings, particle, pop.mass(), pop.charge(),
                                       /*entering=*/true, em, boxing);
            particleArray.export_particles(domainParticles,
                                           [&](auto const& cell) { return boxing.isOwned(cell); });

            particleArray.erase(
                makeRange(particleArray, inGhostLayerRange.iend(), particleArray.size()));
        }

        interpolator_( //
            domainParticles, pop.particleDensity(), pop.flux(), layout);
        interpolator_( //
            patchGhost, pop.particleDensity(), pop.flux(), layout);
    }
}



/**
 * @brief Adds to `crossings` the particle, now after its push, that entered the domain of the
 * patch from outside the level or left the level from it. Its position and velocity before the
 * push are those the Boris push started from: the half step position is x^{n+1} - dt/2 v^{n+1},
 * v^n follows from v^{n+1} and the fields there (borisVelocityBefore), x^n = x^{n+1/2} - dt/2
 * v^n, all to round-off.
 */
template<typename Ions, typename Electromag, typename GridLayout>
template<typename Boxing_t>
void IonUpdater<Ions, Electromag, GridLayout>::countCrossing_(
    Crossings& crossings, Particle_t const& particle, double const mass, double const charge,
    bool const entering, Electromag const& em, Boxing_t const& boxing)
{
    auto const& layout = boxing.layout;
    auto const dl      = layout.meshSize();

    std::array<double, dimension> after, half, before;
    auto halfStep = particle;
    for (std::size_t d = 0; d < dimension; ++d)
    {
        after[d]          = particle.iCell[d] + particle.delta[d];
        half[d]           = after[d] - 0.5 * dt_ * particle.v[d] / dl[d];
        auto cell         = std::floor(half[d]);
        halfStep.iCell[d] = static_cast<int>(cell);
        halfStep.delta[d] = half[d] - cell;
    }
    auto const [E, B]  = interpolator_(halfStep, em, layout);
    auto const vBefore = borisVelocityBefore(particle.v, E, B, 0.5 * dt_ * charge / mass);
    for (std::size_t d = 0; d < dimension; ++d)
        before[d] = half[d] - 0.5 * dt_ * vBefore[d] / dl[d];

    auto const& inside  = entering ? after : before;
    auto const& outside = entering ? before : after;
    auto const choice   = BorderFaceChooser<dimension>{dl}(
        inside, outside, [&](auto const& cell) { return boxing.isOwned(cell); },
        [&](auto const& cell) { return isIn(cell, boxing.nonLevelGhostBox); });

    double const mw = mass * particle.weight;
    if (!choice.found)
    {
        crossings.unattributed += mw;
        return;
    }

    std::array<double, 3> v;
    for (std::size_t c = 0; c < 3; ++c)
        v[c] = crossings.velocity == CrossingVelocity::centred
                   ? 0.5 * (vBefore[c] + particle.v[c])
                   : (entering ? particle.v[c] : vBefore[c]);

    double const sign = entering ? choice.inward : -choice.inward;
    crossings.crossings.push_back({choice.direction, choice.face, sign * mw, v});
}


} // namespace PHARE::core


#endif // ION_UPDATER_HPP
