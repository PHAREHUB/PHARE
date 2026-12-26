#ifndef PHARE_AMR_DATA_PARTICLES_COARSENING_PARTICLES_COARSEN_OPERATOR_HPP
#define PHARE_AMR_DATA_PARTICLES_COARSENING_PARTICLES_COARSEN_OPERATOR_HPP

#include "phare_mpi.hpp" // IWYU pragma: keep

#include "core/def.hpp"
#include "core/data/particles/particle_thinner.hpp"
#include "core/utilities/box/box.hpp"
#include "core/utilities/box/box_spans.hpp"
#include "core/utilities/random.hpp"

#include "amr/amr_constants.hpp"
#include "amr/data/particles/particles_data.hpp"

#include <SAMRAI/hier/CoarsenOperator.h>
#include <SAMRAI/hier/GlobalId.h>
#include <SAMRAI/hier/IntVector.h>
#include <SAMRAI/hier/Patch.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>


namespace PHARE::amr
{
/** @brief a particle of a fine level, expressed on the mesh of the next coarser one: same
 * position, same velocity, `coarseCell` being the cell it is in.
 *
 * A weight is a density in the volume of a cell, the coarse cell is larger.
 */
template<std::size_t dim>
NO_DISCARD core::Particle<dim> toCoarseGrid(core::Particle<dim> particle,
                                            std::array<int, dim> const& coarseCell)
{
    constexpr int ratio = refinementRatio;
    for (std::size_t i = 0; i < dim; ++i)
    {
        auto const fineCellInCoarse = particle.iCell[i] - ratio * coarseCell[i];
        particle.delta[i]           = (fineCellInCoarse + particle.delta[i]) / ratio;
        particle.weight /= ratio;
    }
    particle.iCell = coarseCell;
    return particle;
}


//! disjoint boxes of cells, for each patch of a level
template<std::size_t dim>
using PatchCells = std::map<SAMRAI::hier::GlobalId, std::vector<core::Box<int, dim>>>;


/** @brief Makes the domain particles of a coarse level from those of the next finer level.
 *
 * In each coarse cell, one fine particle is kept (see core::ParticleThinner) out of
 * `nbrRefinedParticles`, the number a coarse particle is split into: a particle that enters the
 * fine level and leaves it is one particle again, and the number per coarse cell does not drift.
 * Only the coarse cells in `cells` are treated, given for each patch of the fine level.
 *
 * SAMRAI calls coarsen() on the rank of the fine patch, for a temporary coarse patch, and sends
 * the result to the coarse patches. All the fine particles of a coarse cell are on one patch: the
 * fine patches do not cut coarse cells, and where patches overlap only one holds the particles.
 *
 * The random numbers depend on the population, the level, the time and the cell: neither on the
 * patches nor on the ranks, and nothing has to be saved for a restart.
 */
template<typename ParticleArray>
class ParticlesCoarsenOperator : public SAMRAI::hier::CoarsenOperator
{
    static constexpr auto dim = ParticleArray::dimension;
    using ParticlesData_t     = ParticlesData<ParticleArray>;
    using Particle_t          = core::Particle<dim>;

public:
    using Cells = std::shared_ptr<PatchCells<dim>>;

    ParticlesCoarsenOperator(std::string const& population, std::size_t const nbrRefinedParticles,
                             Cells cells)
        : SAMRAI::hier::CoarsenOperator{"ParticlesCoarsenOperator"}
        , populationKey_{core::fnv1a64(population)}
        , nbrRefinedParticles_{nbrRefinedParticles}
        , cells_{std::move(cells)}
    {
    }

    int getOperatorPriority() const override { return 0; }

    SAMRAI::hier::IntVector getStencilWidth(SAMRAI::tbox::Dimension const& dimension) const override
    {
        return SAMRAI::hier::IntVector::getZero(dimension);
    }

    void coarsen(SAMRAI::hier::Patch& coarse, SAMRAI::hier::Patch const& fine,
                 int const coarseDataId, int const fineDataId,
                 SAMRAI::hier::Box const& /*coarseBox*/,
                 SAMRAI::hier::IntVector const& /*ratio*/) const override
    {
        auto const& fineData = dynamic_cast<ParticlesData_t const&>(*fine.getPatchData(fineDataId));
        auto& coarseParticles
            = dynamic_cast<ParticlesData_t&>(*coarse.getPatchData(coarseDataId)).domainParticles;
        auto const& fineParticles = fineData.domainParticles;

        auto const timeKey = timeKey_(fineData.getTime());
        auto const level   = fine.getPatchLevelNumber();

        core::ParticleThinner<dim> thin;
        std::vector<Particle_t> inCell;
        for (auto const& box : cells_->at(fine.getGlobalId()))
            core::for_each_point(box, [&](auto const& cell) {
                auto const coarseCell = cell.toArray();
                auto const fineCells  = fineCellsOf_(cell);

                inCell.clear();
                fineParticles.export_particles(fineCells, inCell, [&](auto const& particle) {
                    return toCoarseGrid(particle, coarseCell);
                });

                // rounded up: a cell with particles keeps one at least
                auto const nbrKept
                    = (inCell.size() + nbrRefinedParticles_ - 1) / nbrRefinedParticles_;
                thin(inCell, nbrKept,
                     core::SplitMix64{core::cell_key(timeKey, populationKey_, level, coarseCell)},
                     [&](auto const& particle) { coarseParticles.push_back(particle); });
            });
    }


private:
    // in units of 1e-9: a restarted run may have its times differ by the last digits
    static std::uint64_t timeKey_(double const time)
    {
        return static_cast<std::uint64_t>(std::llround(time * 1e9));
    }

    static auto fineCellsOf_(core::Point<int, dim> const& coarseCell)
    {
        constexpr int ratio = refinementRatio;
        auto const first    = coarseCell * ratio;
        return core::Box<int, dim>{first, first + (ratio - 1)};
    }

    std::uint64_t populationKey_;
    std::size_t nbrRefinedParticles_;
    Cells cells_;
};

} // namespace PHARE::amr

#endif
