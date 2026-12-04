#ifndef PHARE_PARTICLES_DATA_SPLIT_HPP
#define PHARE_PARTICLES_DATA_SPLIT_HPP


#include "core/def.hpp"
#include "phare_mpi.hpp" // IWYU pragma: keep

#include "amr/amr_constants.hpp"
#include "amr/utilities/box/amr_box.hpp"
#include "amr/resources_manager/amr_utils.hpp"
#include "amr/data/particles/particles_data.hpp"

#include "split.hpp" // IWYU pragma: keep
#include "refined_particle_counts.hpp"

#include <SAMRAI/hier/Box.h>
#include <SAMRAI/pdat/CellOverlap.h>
#include <SAMRAI/hier/RefineOperator.h>
#include <SAMRAI/geom/CartesianPatchGeometry.h>


namespace PHARE
{
namespace amr
{
    enum class ParticlesDataSplitType : std::uint8_t {
        coarseBoundary = 0,
        interior,
        coarseBoundaryOld,
        coarseBoundaryNew
    };


    template<std::size_t interp, typename Particle>
    NO_DISCARD Particle toFineGrid(Particle toFine)
    {
        constexpr auto dim   = Particle::dimension;
        constexpr auto ratio = PHARE::amr::refinementRatio;

        for (size_t iDim = 0; iDim < dim; ++iDim)
        {
            auto fineDelta     = toFine.delta[iDim] * ratio;
            int fineDeltaInt   = static_cast<int>(fineDelta);
            toFine.iCell[iDim] = toFine.iCell[iDim] * ratio + fineDeltaInt;
            toFine.delta[iDim] = fineDelta - fineDeltaInt;
        }

        return toFine;
    }


    /** \brief the ParticlesRefineOperator is the concrete RefineOperator PHARE provides to
     * SAMRAI to refine particles from coarse to fine levels.
     */
    template<typename ParticleArray, ParticlesDataSplitType splitType, std::size_t interp>
    class ParticlesRefineOperator : public SAMRAI::hier::RefineOperator
    {
        using Particle_t = ParticleArray::value_type;
        static constexpr bool putParticlesInCoarseBoundary
            = splitType == ParticlesDataSplitType::coarseBoundary
              || splitType == ParticlesDataSplitType::coarseBoundaryOld
              || splitType == ParticlesDataSplitType::coarseBoundaryNew;

    public:
        static constexpr auto dim         = Particle_t::dimension;
        static constexpr auto interpOrder = interp;

        explicit ParticlesRefineOperator(std::size_t const nbRefinedPart)
            : SAMRAI::hier::RefineOperator{"ParticlesDataSplit_" + splitName_(splitType)}
            , nbRefinedPart_{nbRefinedPart}
        {
            core::Constexprifier{RefinedParticleCount<dim, interp>{nbRefinedPart_}}(
                []<std::size_t>() {});
        }

        virtual ~ParticlesRefineOperator() = default;

        /** @brief a priority of 0 means that this operator
         * will be applied first
         */
        virtual int getOperatorPriority() const override { return 0; }

        virtual SAMRAI::hier::IntVector
        getStencilWidth(SAMRAI::tbox::Dimension const& dimension) const override
        {
            return SAMRAI::hier::IntVector{dimension, ghostWidthForParticles<interpOrder>()};
        }

        /** @brief perform a split and keep those that are inside a fineOverlap
         *
         */
        virtual void refine(SAMRAI::hier::Patch& destination, SAMRAI::hier::Patch const& source,
                            int const destinationComponent, int const sourceComponent,
                            SAMRAI::hier::BoxOverlap const& fineOverlap,
                            SAMRAI::hier::IntVector const& /*ratio*/) const override
        {
            // For the particles we index them as a CellIndex (for the iCell)
            // ie the particles in the iCell live between lower left node of the iCell
            // and upper right of the same iCell
            auto const& destinationFieldOverlap
                = dynamic_cast<SAMRAI::pdat::CellOverlap const&>(fineOverlap);


            // We then need to get our ParticlesData from the patch
            auto destinationParticlesData = std::dynamic_pointer_cast<ParticlesData<ParticleArray>>(
                destination.getPatchData(destinationComponent));

            auto const sourceParticlesData
                = std::dynamic_pointer_cast<ParticlesData<ParticleArray>>(
                    source.getPatchData(sourceComponent));

            // Finaly we need the cartesion geometry of both patch.
            auto patchGeomDestination
                = std::dynamic_pointer_cast<SAMRAI::geom::CartesianPatchGeometry>(
                    destination.getPatchGeometry());

            auto patchGeomSource = std::dynamic_pointer_cast<SAMRAI::geom::CartesianPatchGeometry>(
                source.getPatchGeometry());



            TBOX_ASSERT(destinationParticlesData);
            TBOX_ASSERT(sourceParticlesData);
            TBOX_ASSERT(patchGeomDestination);
            TBOX_ASSERT(patchGeomSource);



            // We have a correct data type, we can now perform the refine
            core::Constexprifier{RefinedParticleCount<dim, interp>{nbRefinedPart_}}(
                [&]<std::size_t N>() {
                    refine_<N>(*destinationParticlesData, *sourceParticlesData,
                               destinationFieldOverlap);
                });
        }

    private:
        template<std::size_t N>
        using Splitter_t = Splitter<core::DimConst<dim>, core::InterpConst<interpOrder>,
                                    core::RefinedParticlesConst<N>>;

        std::string splitName_(ParticlesDataSplitType splitTypeUsed)
        {
            switch (splitTypeUsed)
            {
                case ParticlesDataSplitType::coarseBoundary: return "coarseBoundary";
                case ParticlesDataSplitType::interior: return "interior";
                case ParticlesDataSplitType::coarseBoundaryOld: return "coarseBoundaryOld";
                case ParticlesDataSplitType::coarseBoundaryNew: return "coarseBoundaryNew";
                default: throw std::runtime_error("End of enum class possible range");
            }
        }

        template<std::size_t N, typename Fn>
        static void reserve_(ParticleArray& particles, Fn&& counter)
        { // only reserve for regular refinement of domain to start with
          // on top of what's there, e.g. particles copied from the old level on regrid
            if constexpr (!putParticlesInCoarseBoundary)
                particles.reserve(particles.size() + counter() * N);
        }

        /** @brief given two ParticlesData (destination and source),
         * an overlap, a ratio and the geometry of both patches, perform the
         * splitting of coarse particles onto the destination patch
         */
        template<std::size_t N>
        void refine_(ParticlesData<ParticleArray>& destParticlesData,
                     ParticlesData<ParticleArray> const& srcParticlesData,
                     SAMRAI::pdat::CellOverlap const& destFieldOverlap) const
        {
            // the source PatchData is a possible restriction of a "real" patchdata
            // (typically if the original patchdata is on a distant MPI rank, the one we are
            // given would b a copy of the data in the region of interest only)
            // particles to be split only ever come from domain array
            // even if they are from a temporary patchdata created by streaming
            // remote particles locally. This is to be consistent with
            // ParticleData::unpack_cell_overlap which only puts particle in domain array.
            auto const& srcInteriorParticles = srcParticlesData.domainParticles;

            // the particle refine operator's job is to fill either domain (during initialization of
            // new patches) or coarse to fine boundaries (during advance), so we need references to
            // these arrays on the destination. We don't fill patch ghost particles with this
            // operator
            auto const& destBoxes = destFieldOverlap.getDestinationBoxContainer();

            // used when initializing a new patch
            auto& destDomainParticles = destParticlesData.domainParticles;

            // used when filling level ghost boundaries
            auto& destCoarseBoundaryParticles    = destParticlesData.levelGhostParticles;
            auto& destCoarseBoundaryOldParticles = destParticlesData.levelGhostParticlesOld;
            auto& destCoarseBoundaryNewParticles = destParticlesData.levelGhostParticlesNew;


            // We get the source box that contains ghost region in order to get local index later
            // same for destinationGhostBox and destinationDomainBox the later will allow to get an
            // index relative to the interior

            auto const count_expected = [&]() {
                std::size_t incoming_estimate = 0;
                for (auto const& destinationBox : destBoxes)
                    incoming_estimate += srcInteriorParticles.nbr_particles_in(
                        coarsen(phare_box_from<dim>(getSplitBox<N>(destinationBox))));
                return incoming_estimate;
            };
            reserve_<N>(destDomainParticles, count_expected);

            Splitter_t<N> split;

            // The PatchLevelFillPattern had compute boxes that correspond to the expected filling.
            // In case of a coarseBoundary it will most likely give multiple boxes
            // in case of interior, this will be just one box usually
            for (auto const& destinationBox : destBoxes)
            {
                auto const splitBox = getSplitBox<N>(destinationBox);

                auto const isInDest = [&destinationBox](auto const& particle) {
                    return isInBox(destinationBox, particle);
                };


                for (auto const& particle : srcInteriorParticles)
                {
                    std::array<Particle_t, N> refinedParticles;
                    auto particleRefinedPos = toFineGrid<interpOrder>(particle);

                    if (isInBox(splitBox, particleRefinedPos))
                    {
                        split(particleRefinedPos, refinedParticles);


                        // we need to know in which of interior or levelGhostParticlesXXXX
                        // arrays we must put particles



                        if constexpr (putParticlesInCoarseBoundary)
                        {
                            if constexpr (splitType == ParticlesDataSplitType::coarseBoundary)
                            {
                                /*std::cout << "copying " << refinedParticles.size()
                                          << " particles into levelGhost\n";*/
                                std::copy_if(
                                    std::begin(refinedParticles), std::end(refinedParticles),
                                    std::back_inserter(destCoarseBoundaryParticles), isInDest);
                            }
                            else if constexpr (splitType
                                               == ParticlesDataSplitType::coarseBoundaryOld)
                            {
                                /*std::cout << "copying " << refinedParticles.size()
                                          << " particles into levelGhostOld\n";*/
                                std::copy_if(
                                    std::begin(refinedParticles), std::end(refinedParticles),
                                    std::back_inserter(destCoarseBoundaryOldParticles), isInDest);
                            }
                            else //  splitType is coarseBoundaryNew
                            {
                                /*std::cout << "copying " << refinedParticles.size()
                                          << " particles into levelGhostNew\n";*/
                                std::copy_if(
                                    std::begin(refinedParticles), std::end(refinedParticles),
                                    std::back_inserter(destCoarseBoundaryNewParticles), isInDest);
                            }
                        }

                        else
                        {
                            /*std::cout << "copying " << refinedParticles.size()
                                      << " particles into domain\n";*/
                            std::copy_if(std::begin(refinedParticles), std::end(refinedParticles),
                                         std::back_inserter(destDomainParticles), isInDest);
                        }
                    } // end is candidate for split
                } // end loop on source particle arrays
            } // loop on destination box
        }


        template<std::size_t N>
        SAMRAI::hier::Box getSplitBox(SAMRAI::hier::Box const& destinationBox) const
        {
            SAMRAI::hier::Box splitBox{destinationBox};
            SAMRAI::tbox::Dimension dimension{dim};
            auto growingVec = SAMRAI::hier::IntVector::getZero(dimension);

            for (auto iDim = 0u; iDim < dim; ++iDim)
            {
                growingVec[iDim] = splitBoxGrowth<Splitter_t<N>>();
            }
            splitBox.grow(growingVec);

            return splitBox;
        }

        std::size_t nbRefinedPart_;
    };

} // namespace amr
} // namespace PHARE


namespace PHARE::amr
{
template<typename ParticleArray, std::size_t interp>
struct RefinementParams
{
    using InteriorParticleRefineOp
        = ParticlesRefineOperator<ParticleArray, ParticlesDataSplitType::interior, interp>;

    using CoarseToFineRefineOpOld
        = ParticlesRefineOperator<ParticleArray, ParticlesDataSplitType::coarseBoundaryOld, interp>;

    using CoarseToFineRefineOpNew
        = ParticlesRefineOperator<ParticleArray, ParticlesDataSplitType::coarseBoundaryNew, interp>;
};

} // namespace PHARE::amr


#endif
