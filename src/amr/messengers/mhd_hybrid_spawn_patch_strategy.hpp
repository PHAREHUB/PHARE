#ifndef PHARE_AMR_MHD_HYBRID_SPAWN_PATCH_STRATEGY_HPP
#define PHARE_AMR_MHD_HYBRID_SPAWN_PATCH_STRATEGY_HPP

#include "core/def.hpp"
#include "core/utilities/random.hpp"
#include "core/utilities/meta/for_N.hpp"
#include "core/utilities/box/box_spans.hpp"
#include "core/utilities/index/index.hpp"
#include "core/data/particles/particle.hpp"
#include "core/models/quantities/mhd_quantities.hpp"
#include "core/numerics/ion_updater/level_ghost_cells.hpp"
#include "core/data/ions/particle_initializers/maxwellian_particle_initializer.hpp"
#include "core/numerics/primite_conservative_converter/to_primitive_converter.hpp"

#include "amr/resources_manager/amr_utils.hpp"
#include "amr/data/particles/particles_data.hpp"

#include "mpi/mpi_utils.hpp"

#include "SAMRAI/hier/Box.h"
#include "SAMRAI/hier/Patch.h"
#include "SAMRAI/hier/IntVector.h"
#include "SAMRAI/xfer/RefinePatchStrategy.h"

#include <array>
#include <cmath>
#include <cstdint>
#include <functional>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace PHARE::amr
{
//! which particles of the first hybrid level a fill from the MHD level makes. recursionFrame:
//! those of the cells the first hybrid level does not cover, in a temporary level at its
//! resolution that a fill of the next finer level makes (see setRecursionFrameTarget)
enum class SpawnSet { none, domain, levelGhostOld, levelGhostNew, recursionFrame };


/**
 * @brief Stops the run on an error found where the ranks do not all go: inside a communication
 * schedule, or before one. A rank throwing alone there leaves the others waiting for it, so with
 * several ranks the message goes to stderr and every rank is ended (mpi::abort). With one rank,
 * the error is thrown.
 */
[[noreturn]] inline void stopCoupledRun(std::string const& message)
{
    if (mpi::size() > 1)
    {
        std::cerr << message << std::endl;
        mpi::abort(1);
    }
    throw std::runtime_error(message);
}


//! what the particles of one ion population of the first hybrid level are made with
struct SpawnPopulation
{
    std::string name;
    double mass;
    double charge;
    double fraction; //!< share of the ion number density
    std::uint32_t nbrPartPerCell;
    std::uint64_t seed;
};


/**
 * @brief The fluid state of one fine cell turned into ion populations: number density
 * n = rho / sum_s(f_s m_s), population s carrying f_s n, all with the bulk velocity rhoV / rho and
 * the temperature T = Pi / n, where Pi = P - Pe is the ion pressure, P the pressure of the MHD
 * total energy and Pe the hybrid electron closure at the electron density sum_s(q_s f_s n).
 */
struct SpawnCellState
{
    double n;
    std::array<double, 3> V;
    double P, Pe, Pi, T;
};


/**
 * @brief Makes the particles of the first hybrid level from the MHD state refined onto it.
 *
 * It is the last strategy of the schedules that refine the MHD conserved state (rho, rhoV, Etot,
 * B) onto the first hybrid level. SAMRAI calls postprocessRefine once per fill box, after every
 * item of the schedule has been refined over that box, so the hook reads the refined state of
 * the cells it makes particles in. Which particles are made depends on the target set before
 * the fill:
 * - domain: the cells of the fill box inside the patch (whole level at creation, cells new to
 *   the level at regrid),
 * - levelGhostOld / levelGhostNew: the cells of the fill box that are level ghost cells of the
 *   patch (LevelGhostCells, restricted to the physical domain).
 *
 * In each cell, every population gets nbrPartPerCell particles of weight f_s n / nbrPartPerCell,
 * uniform positions and an isotropic Maxwellian of thermal velocity sqrt(T / m_s), as
 * MaxwellianParticleInitializer does. A cell draws from its own generator, keyed by the
 * population seed and name, the level, the AMR cell (core::cell_key), the index of the MHD state
 * (the number of MHD steps whose end state it is, see setTarget) and whether the particles are
 * domain or level ghost ones: two patches holding the same cell hold the same particles whatever
 * the patch layout and the number of ranks, successive coarse steps draw independently, and the old
 * level ghost particles made at a regrid are the new ones the last coarse step made from the same
 * state.
 *
 * rho <= 0 or Pi <= 0 in a cell is an error, reported with the level, cell and time, which stops
 * every rank (stopCoupledRun).
 */
template<typename MHDModel, typename HybridModel>
class MHDHybridSpawnPatchStrategy : public SAMRAI::xfer::RefinePatchStrategy
{
    using MHDLayout      = MHDModel::gridlayout_type;
    using MHDField       = MHDModel::field_type;
    using MHDVecField    = MHDModel::vecfield_type;
    using MHDResMan      = MHDModel::resources_manager_type;
    using HybResMan      = HybridModel::resources_manager_type;
    using IonsT          = HybridModel::ions_type;
    using ParticlesDataT = ParticlesData<typename IonsT::particle_array_type>;
    using Scalar         = core::MHDQuantity::Scalar;

    static constexpr std::size_t dimension = MHDLayout::dimension;

    using Box_t          = core::Box<int, dimension>;
    using LevelGhosts_t  = core::LevelGhostCells<dimension>;
    using ParticleT      = core::Particle<dimension>;
    using ElectronClosed = std::function<double(double)>;

public:
    struct ShadowNames
    {
        std::string rho, rhoV, Etot, B;
    };

    MHDHybridSpawnPatchStrategy(std::shared_ptr<MHDResMan> mhdResourcesManager,
                                std::shared_ptr<HybResMan> hybridResourcesManager,
                                ShadowNames const& shadow, double const gamma,
                                ElectronClosed electronPressure,
                                std::vector<SpawnPopulation> populations)
        : mhdRM_{std::move(mhdResourcesManager)}
        , hybRM_{std::move(hybridResourcesManager)}
        , rho_{shadow.rho, core::MHDQuantity::Scalar::rho}
        , rhoV_{shadow.rhoV, core::MHDQuantity::Vector::rhoV}
        , Etot_{shadow.Etot, core::MHDQuantity::Scalar::Etot}
        , B_{shadow.B, core::MHDQuantity::Vector::B}
        , gamma_{gamma}
        , electronPressure_{std::move(electronPressure)}
        , populations_{std::move(populations)}
    {
        if (populations_.empty())
            throw std::runtime_error("MHD-hybrid particle spawn: no ion population");
        meanMass_          = 0;
        chargePerNumber_   = 0;
        double fractionSum = 0;
        for (auto const& pop : populations_)
        {
            meanMass_ += pop.fraction * pop.mass;
            chargePerNumber_ += pop.fraction * pop.charge;
            fractionSum += pop.fraction;
            populationKeys_.push_back(core::fnv1a64(pop.name));
        }
        if (std::abs(fractionSum - 1.) > 1e-12)
            throw std::runtime_error("MHD-hybrid particle spawn: population fractions sum to "
                                     + std::to_string(fractionSum) + ", not 1");
    }


    /**
     * @brief What the next fills make: `set`, in the particles of `ions`, from the MHD state of
     * index `stateIndex` (the end state of the stateIndex-th MHD step, which keys the
     * generators) at `time` (for the error messages). levelGhostCells gives, per patch, the
     * level ghost cells (needed for the level ghost sets only).
     */
    void setTarget(SpawnSet const set, std::uint64_t const stateIndex, double const time,
                   IonsT* ions,
                   std::map<SAMRAI::hier::GlobalId, LevelGhosts_t> levelGhostCells = {})
    {
        if (set != SpawnSet::none and set != SpawnSet::recursionFrame and !ions)
            throw std::runtime_error("MHD-hybrid particle spawn: no ions to spawn into");
        set_             = set;
        stateIndex_      = stateIndex;
        time_            = time;
        ions_            = ions;
        levelGhostCells_ = std::move(levelGhostCells);
    }

    /**
     * @brief What the next fills of level destinationLevel make: in the temporary levels of
     * number frameLevel (the first hybrid level), the particles of the cells of the fill boxes
     * inside domainClip, into the domain particles the next split reads. They are keyed as the
     * level ghost particles of the first hybrid level from the MHD state of index stateIndex,
     * so a cell gets the particles that level's own level ghost cell gets from that state.
     * Every other frame of these fills is left as it is.
     */
    void setRecursionFrameTarget(std::uint64_t const stateIndex, double const time,
                                 int const frameLevel, int const destinationLevel,
                                 Box_t const& domainClip)
    {
        setTarget(SpawnSet::recursionFrame, stateIndex, time, nullptr);
        frameLevel_       = frameLevel;
        destinationLevel_ = destinationLevel;
        domainClip_       = domainClip;
    }

    void clearTarget() { setTarget(SpawnSet::none, 0, 0, nullptr); }

    SpawnSet target() const { return set_; }

    //! the electron density (ion charge density) per unit mass density: sum_s(q_s f_s) / sum_s(f_s
    //! m_s)
    double chargePerMass() const { return chargePerNumber_ / meanMass_; }


    //! the per cell conversion, see SpawnCellState
    SpawnCellState cellState(double const rho, std::array<double, 3> const& rhoV,
                             std::array<double, 3> const& B, double const Etot) const
    {
        SpawnCellState s;
        s.n  = rho / meanMass_;
        s.V  = {rhoV[0] / rho, rhoV[1] / rho, rhoV[2] / rho};
        s.P  = core::eosEtotToP(gamma_, rho, s.V[0], s.V[1], s.V[2], B[0], B[1], B[2], Etot);
        s.Pe = electronPressure_(chargePerNumber_ * s.n);
        s.Pi = s.P - s.Pe;
        s.T  = s.Pi / s.n;
        return s;
    }


    void setPhysicalBoundaryConditions(SAMRAI::hier::Patch&, double,
                                       SAMRAI::hier::IntVector const&) override
    {
    }

    SAMRAI::hier::IntVector
    getRefineOpStencilWidth(SAMRAI::tbox::Dimension const& dim) const override
    {
        return SAMRAI::hier::IntVector::getZero(dim);
    }

    void preprocessRefine(SAMRAI::hier::Patch&, SAMRAI::hier::Patch const&,
                          SAMRAI::hier::Box const&, SAMRAI::hier::IntVector const&) override
    {
    }

    void postprocessRefine(SAMRAI::hier::Patch& fine, SAMRAI::hier::Patch const& /*coarse*/,
                           SAMRAI::hier::Box const& fine_box,
                           SAMRAI::hier::IntVector const& /*ratio*/) override
    {
        if (set_ == SpawnSet::none)
            return;
        if (set_ == SpawnSet::recursionFrame)
        {
            // the frames of temporary levels at the first hybrid level's resolution only
            if (fine.getPatchLevelNumber() == frameLevel_ and frameLevel_ < destinationLevel_)
                spawnInFrame_(fine, fine_box);
            return;
        }

        auto const fillBox  = phare_box_from<dimension>(fine_box);
        auto const isDomain = set_ == SpawnSet::domain;
        auto const patchBox = phare_box_from<dimension>(fine.getBox());

        LevelGhosts_t const* levelGhosts = nullptr;
        if (!isDomain)
        {
            auto const it = levelGhostCells_.find(fine.getGlobalId());
            if (it == levelGhostCells_.end())
                throw std::runtime_error("MHD-hybrid particle spawn: no level ghost cells for "
                                         "patch "
                                         + to_string(fine.getGlobalId()));
            levelGhosts = &it->second;
        }

        auto const mhdOnPatch = mhdRM_->setOnPatch(fine, rho_, rhoV_, Etot_, B_);
        auto const hybOnPatch = hybRM_->setOnPatch(fine, *ions_);
        auto const layout     = layoutFromPatch<MHDLayout>(fine);

        core::for_each_point(fillBox, [&](auto const& point) {
            auto const cell = core::Point<int, dimension>{point};
            if (isDomain ? !core::isIn(cell, patchBox) : !levelGhosts->contains(cell))
                return;
            auto pop = std::begin(*ions_);
            spawnCell_(layout, fine.getPatchLevelNumber(), cell, isDomain,
                       [&](std::size_t) -> auto& { return bucket_(*pop++); });
        });
    }

private:
    // the particles of `cell`, appended for population ipop to bucketOf(ipop), called in the
    // order of the populations; the MHD state is set on the patch
    void spawnCell_(MHDLayout const& layout, int const level, auto const& cell, bool const isDomain,
                    auto&& bucketOf) const
    {
        auto const index = meshIndex_(layout.AMRToLocal(cell));
        auto const rho   = rho_(index);
        std::array<double, 3> const rhoV{rhoV_(core::Component::X)(index),
                                         rhoV_(core::Component::Y)(index),
                                         rhoV_(core::Component::Z)(index)};
        std::array<double, 3> const B{
            MHDLayout::template project<Scalar::Bx, Scalar::rho>(B_(core::Component::X), index),
            MHDLayout::template project<Scalar::By, Scalar::rho>(B_(core::Component::Y), index),
            MHDLayout::template project<Scalar::Bz, Scalar::rho>(B_(core::Component::Z), index)};

        auto const state = cellState(rho, rhoV, B, Etot_(index));
        if (!(rho > 0) or !(state.Pi > 0))
            stopCoupledRun(invalidCell_(level, cell, rho, state));

        auto const iCell = core::for_N_make_array<dimension>([&](auto i) { return int{cell[i]}; });

        for (std::size_t ipop = 0; ipop < populations_.size(); ++ipop)
        {
            auto const& spawnPop = populations_[ipop];
            auto& particles      = bucketOf(ipop);
            double const weight  = spawnPop.fraction * state.n / spawnPop.nbrPartPerCell;
            double const vth     = std::sqrt(state.T / spawnPop.mass);

            auto const key = core::hash_combine(
                core::hash_combine(
                    core::cell_key(spawnPop.seed, populationKeys_[ipop], level, iCell),
                    stateIndex_),
                static_cast<std::uint64_t>(isDomain ? 0 : 1));
            core::SplitMix64 randGen{key};
            core::ParticleDeltaDistribution<double> deltaDistrib;
            std::array<double, 3> velocity;

            for (std::uint32_t ipart = 0; ipart < spawnPop.nbrPartPerCell; ++ipart)
            {
                core::maxwellianVelocity(state.V, {vth, vth, vth}, randGen, velocity);
                auto const delta = core::for_N_make_array<dimension>(
                    [&](auto) { return deltaDistrib(randGen); });
                particles.emplace_back(ParticleT{weight, iCell, delta, velocity});
            }
        }
    }

    // see setRecursionFrameTarget
    void spawnInFrame_(SAMRAI::hier::Patch& fine, SAMRAI::hier::Box const& fine_box)
    {
        auto const mhdOnPatch = mhdRM_->setOnPatch(fine, rho_, rhoV_, Etot_, B_);
        auto const layout     = layoutFromPatch<MHDLayout>(fine);
        auto const cells      = phare_box_from<dimension>(fine_box) * domainClip_;
        if (!cells)
            return;

        std::vector<ParticlesDataT*> particles;
        for (auto const& pop : populations_)
        {
            auto const id = hybRM_->getID(pop.name);
            auto data
                = id ? std::dynamic_pointer_cast<ParticlesDataT>(fine.getPatchData(*id)) : nullptr;
            if (!data)
                throw std::runtime_error("MHD-hybrid particle spawn: no particles of population "
                                         + pop.name + " in a recursion frame");
            particles.push_back(data.get());
        }

        core::for_each_point(*cells, [&](auto const& point) {
            auto const cell = core::Point<int, dimension>{point};
            spawnCell_(
                layout, frameLevel_, cell, /*isDomain=*/false,
                [&](std::size_t const ipop) -> auto& { return particles[ipop]->domainParticles; });
        });
    }

    auto& bucket_(auto& pop) const
    {
        if (set_ == SpawnSet::domain)
            return pop.domainParticles();
        if (set_ == SpawnSet::levelGhostOld)
            return pop.levelGhostParticlesOld();
        return pop.levelGhostParticlesNew();
    }

    static auto meshIndex_(auto const& local)
    {
        if constexpr (dimension == 1)
            return core::make_index(local[0]);
        else if constexpr (dimension == 2)
            return core::make_index(local[0], local[1]);
        else
            return core::make_index(local[0], local[1], local[2]);
    }

    std::string invalidCell_(int const level, auto const& cell, double const rho,
                             SpawnCellState const& s) const
    {
        std::ostringstream ss;
        ss.precision(17);
        ss << "MHD-hybrid particle spawn: level " << level << ", cell (";
        for (std::size_t d = 0; d < dimension; ++d)
            ss << (d ? "," : "") << cell[d];
        ss << "), time " << time_ << ": ";
        if (!(rho > 0))
            ss << "mass density rho = " << rho << " <= 0";
        else
            ss << "ion pressure Pi = P - Pe = " << s.P << " - " << s.Pe << " = " << s.Pi << " <= 0";
        return ss.str();
    }

    std::shared_ptr<MHDResMan> mhdRM_;
    std::shared_ptr<HybResMan> hybRM_;
    IonsT* ions_ = nullptr;

    MHDField rho_;
    MHDVecField rhoV_;
    MHDField Etot_;
    MHDVecField B_;

    double gamma_;
    ElectronClosed electronPressure_;
    std::vector<SpawnPopulation> populations_;
    std::vector<std::uint64_t> populationKeys_;
    double meanMass_;        //!< sum_s f_s m_s
    double chargePerNumber_; //!< sum_s f_s q_s

    SpawnSet set_{SpawnSet::none};
    int frameLevel_       = -1;
    int destinationLevel_ = -1;
    Box_t domainClip_;
    std::uint64_t stateIndex_ = 0;
    double time_              = 0;
    std::map<SAMRAI::hier::GlobalId, LevelGhosts_t> levelGhostCells_;
};

} // namespace PHARE::amr

#endif
