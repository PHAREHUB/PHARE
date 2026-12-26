#ifndef PHARE_SRC_AMR_PARTICLES_PARTICLES_VARIABLE_FILL_PATTERN_HPP
#define PHARE_SRC_AMR_PARTICLES_PARTICLES_VARIABLE_FILL_PATTERN_HPP

#include "core/logger.hpp"
#include "core/data/grid/gridlayout.hpp"
#include "phare_mpi.hpp" // IWYU pragma: keep

#include <amr/utilities/box/amr_box.hpp>

#include <SAMRAI/pdat/CellOverlap.h>
#include <SAMRAI/hier/BoxContainer.h>
#include <SAMRAI/pdat/CellGeometry.h>
#include <SAMRAI/hier/RefineOperator.h>
#include "SAMRAI/xfer/VariableFillPattern.h"

#include <cassert>
#include <stdexcept>

namespace PHARE::amr
{

/** ParticlesDomainOverlap is used as a signal in particles_data.hpp
  that we are performing an export from the patch ghost layer
  of one patch, to the domain of adjacent patch which is the analogue
  of the original patch ghost layer
  */
class ParticlesDomainOverlap : public SAMRAI::pdat::CellOverlap
{
    using Super = SAMRAI::pdat::CellOverlap;

public:
    ParticlesDomainOverlap(SAMRAI::hier::BoxContainer const& boxes,
                           SAMRAI::hier::Transformation const& transformation)
        : Super{boxes, transformation}
    {
    }

    ~ParticlesDomainOverlap() = default;
};



/**
 * \brief VariableFillPattern that is used to grab particles leaving neighboring patches
 *
 * This pattern is only used to grab incoming particles and not in refinement operations.
 * Thus, only calculateOverlap is implemented. computeFillBoxesOverlap, only used in refinement
 * is not to be used.
 *
 * Particles leaving the source domain are kept in its patch ghost array, and lie at most
 * particle_ghost_width cells away from the source box. The overlap is therefore the source
 * box grown by that width, intersected with the destination domain. When same-level patches
 * overlap, this region also contains the cells shared by both domains.
 */
template<typename GridLayout_t>
class ParticleDomainFromGhostFillPattern : public SAMRAI::xfer::VariableFillPattern
{
    std::size_t constexpr static dim = GridLayout_t::dimension;

    // SAMRAI creates a transaction only if the source box is within the particle data ghost
    // width of the destination, which must therefore cover how far leaving particles go
    static_assert(core::ghostWidthForParticles<GridLayout_t::options.interp_order>()
                  >= GridLayout_t::options.particle_ghost_width);

public:
    ParticleDomainFromGhostFillPattern() {}

    virtual ~ParticleDomainFromGhostFillPattern() {}

    std::shared_ptr<SAMRAI::hier::BoxOverlap>
    calculateOverlap(SAMRAI::hier::BoxGeometry const& /*dst_geometry*/,
                     SAMRAI::hier::BoxGeometry const& src_geometry,
                     SAMRAI::hier::Box const& dst_patch_box, SAMRAI::hier::Box const& src_mask,
                     SAMRAI::hier::Box const& /*fill_box*/, bool const /*overwrite_interior*/,
                     SAMRAI::hier::Transformation const& transformation) const override
    {
        PHARE_LOG_SCOPE(3, "ParticleDomainFromGhostFillPattern::calculateOverlap");
        TBOX_ASSERT_OBJDIM_EQUALITY2(dst_patch_box, src_mask);

        SAMRAI::hier::Box src_box
            = dynamic_cast<SAMRAI::pdat::CellGeometry const&>(src_geometry).getBox();
        transformation.transform(src_box);

        SAMRAI::hier::BoxContainer boxes;
        if (auto const domain_overlap
            = grow(phare_box_from<dim>(src_box), GridLayout_t::options.particle_ghost_width)
              * phare_box_from<dim>(dst_patch_box))
            boxes.pushBack(samrai_box_from(*domain_overlap));

        return std::make_shared<ParticlesDomainOverlap>(boxes, transformation);
    }

    std::string const& getPatternName() const override { return s_name_id; }

private:
    ParticleDomainFromGhostFillPattern(ParticleDomainFromGhostFillPattern const&) = delete;
    ParticleDomainFromGhostFillPattern& operator=(ParticleDomainFromGhostFillPattern const&)
        = delete;

    static inline std::string const s_name_id = "BOX_GEOMETRY_FILL_PATTERN";

    SAMRAI::hier::IntVector const& getStencilWidth() override
    {
        TBOX_ERROR("getStencilWidth() should not be\n"
                   << "called.  This pattern creates overlaps based on\n"
                   << "the BoxGeometry objects and is not restricted to a\n"
                   << "specific stencil.\n");

        return SAMRAI::hier::IntVector::getZero(SAMRAI::tbox::Dimension(1));
    }


    std::shared_ptr<SAMRAI::hier::BoxOverlap>
    computeFillBoxesOverlap(SAMRAI::hier::BoxContainer const& fill_boxes,
                            SAMRAI::hier::BoxContainer const& node_fill_boxes,
                            SAMRAI::hier::Box const& patch_box, SAMRAI::hier::Box const& data_box,
                            SAMRAI::hier::PatchDataFactory const& pdf) const override
    {
        PHARE_LOG_SCOPE(2, "ParticleDomainFromGhostFillPattern::computeFillBoxesOverlap");

        throw std::runtime_error("no refinement supported or expected");
    }
};



/**
 * \brief VariableFillPattern used to send coarsened domain particles to the domain of the coarse
 * patches.
 *
 * The default overlap also covers the ghost cells of the destination, and ParticlesData puts all
 * it receives in its domain array: the particles near a patch border would be held twice.
 */
template<std::size_t dim>
class ParticleDomainFillPattern : public SAMRAI::xfer::VariableFillPattern
{
public:
    std::shared_ptr<SAMRAI::hier::BoxOverlap>
    calculateOverlap(SAMRAI::hier::BoxGeometry const& dst_geometry,
                     SAMRAI::hier::BoxGeometry const& src_geometry,
                     SAMRAI::hier::Box const& /*dst_patch_box*/,
                     SAMRAI::hier::Box const& /*src_mask*/, SAMRAI::hier::Box const& /*fill_box*/,
                     bool const /*overwrite_interior*/,
                     SAMRAI::hier::Transformation const& transformation) const override
    {
        auto const dst_box = dynamic_cast<SAMRAI::pdat::CellGeometry const&>(dst_geometry).getBox();
        auto src_box       = dynamic_cast<SAMRAI::pdat::CellGeometry const&>(src_geometry).getBox();
        transformation.transform(src_box);

        SAMRAI::hier::BoxContainer boxes;
        if (auto const overlap = src_box * dst_box; !overlap.empty())
            boxes.pushBack(overlap);

        return std::make_shared<SAMRAI::pdat::CellOverlap>(boxes, transformation);
    }

    std::string const& getPatternName() const override { return s_name_id; }

private:
    static inline std::string const s_name_id = "PARTICLE_DOMAIN_FILL_PATTERN";

    SAMRAI::hier::IntVector const& getStencilWidth() override
    {
        return SAMRAI::hier::IntVector::getZero(SAMRAI::tbox::Dimension{dim});
    }

    std::shared_ptr<SAMRAI::hier::BoxOverlap>
    computeFillBoxesOverlap(SAMRAI::hier::BoxContainer const& /*fill_boxes*/,
                            SAMRAI::hier::BoxContainer const& /*node_fill_boxes*/,
                            SAMRAI::hier::Box const& /*patch_box*/,
                            SAMRAI::hier::Box const& /*data_box*/,
                            SAMRAI::hier::PatchDataFactory const& /*pdf*/) const override
    {
        throw std::runtime_error("ParticleDomainFillPattern is not for refinement");
    }
};

} // namespace PHARE::amr

#endif /* PHARE_SRC_AMR_PARTICLES_PARTICLES_VARIABLE_FILL_PATTERN_H */
