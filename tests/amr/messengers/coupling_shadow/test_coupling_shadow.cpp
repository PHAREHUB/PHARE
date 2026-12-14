// Feasibility experiment for the "shadow" MHD -> hybrid coupling design (B2).
// Not production code.
//
// Real PHARE patchdata (MHD and hybrid field families, particles) on a
// hand-built SAMRAI hierarchy (fixed boxes, ratio 2, 2D, no tagging, no
// messengers/solvers). Master's refine operators and the magnetic touch-up
// strategy are wrapped to log every call: the level each refine reads from and
// writes to (identified by mesh size), the fill box, the patchdata id. Results
// go to stdout and to coupling_feas_results.txt in the working directory.

#include "phare_mpi.hpp"

#include "phare_core.hpp"
#include "simulator/simulator_def.hpp"

#include "core/boundary/boundary_manager.hpp"

#include "amr/data/field/field_data.hpp"
#include "amr/data/field/field_variable.hpp"
#include "amr/data/field/field_variable_fill_pattern.hpp"
#include "amr/data/field/refine/composite_field_refiner.hpp"
#include "amr/data/field/refine/field_refine_operator.hpp"
#include "amr/data/field/refine/magnetic_composite_refiner.hpp"
#include "amr/data/field/refine/magnetic_refine_patch_strategy.hpp"
#include "amr/data/particles/particles_data.hpp"
#include "amr/data/particles/particles_variable.hpp"
#include "amr/data/particles/refine/particles_data_split.hpp"
#include "amr/data/particles/refine/splitter.hpp"
#include "amr/data/tensorfield/tensor_field_data.hpp"
#include "amr/data/tensorfield/tensor_field_variable.hpp"
#include "amr/resources_manager/amr_utils.hpp"

#include <SAMRAI/geom/CartesianGridGeometry.h>
#include <SAMRAI/geom/CartesianPatchGeometry.h>
#include <SAMRAI/hier/BoxContainer.h>
#include <SAMRAI/hier/BoxLevel.h>
#include <SAMRAI/hier/BoxLevelConnectorUtils.h>
#include <SAMRAI/hier/PatchHierarchy.h>
#include <SAMRAI/hier/RefineOperator.h>
#include <SAMRAI/hier/VariableDatabase.h>
#include <SAMRAI/tbox/DatabaseBox.h>
#include <SAMRAI/tbox/MemoryDatabase.h>
#include <SAMRAI/tbox/SAMRAIManager.h>
#include <SAMRAI/tbox/SAMRAI_MPI.h>
#include <SAMRAI/xfer/PatchLevelBorderFillPattern.h>
#include <SAMRAI/xfer/PatchLevelInteriorFillPattern.h>
#include <SAMRAI/xfer/RefineAlgorithm.h>
#include <SAMRAI/xfer/RefinePatchStrategy.h>

#include "gtest/gtest.h"

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cmath>
#include <cstdlib>
#include <iterator>
#include <tuple>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <numbers>
#include <set>
#include <sstream>
#include <string>
#include <vector>

using namespace PHARE;
using namespace PHARE::amr;
using PHARE::core::HybridQuantity;
using PHARE::core::MHDQuantity;

namespace
{
constexpr std::size_t dim = 2;
SAMRAI::tbox::Dimension const sdim{dim};
constexpr int nCellsL0 = 64; // L0 dx = 1
constexpr double L     = nCellsL0;

// ------------------------------------------------------------------------------------------------
// output
// ------------------------------------------------------------------------------------------------
std::ofstream& out()
{
    static std::ofstream f{"coupling_feas_results.txt", std::ios::app};
    return f;
}
int mpiRank()
{
    return SAMRAI::tbox::SAMRAI_MPI::getSAMRAIWorld().getRank();
}
int mpiSize()
{
    return SAMRAI::tbox::SAMRAI_MPI::getSAMRAIWorld().getSize();
}
void emit(std::string const& line)
{
    if (mpiRank() != 0)
        return;
    std::cout << "FEAS| " << line << "\n";
    out() << line << "\n";
    out().flush();
}

std::string str(SAMRAI::hier::Box const& b)
{
    std::ostringstream o;
    o << "[" << b.lower(0) << "," << b.upper(0) << "]x[" << b.lower(1) << "," << b.upper(1) << "]";
    return o.str();
}

// level of a patch, from its mesh size (temporary coarse-interp levels carry
// real geometry)
int levelOf(SAMRAI::hier::Patch const& patch)
{
    auto geom
        = std::dynamic_pointer_cast<SAMRAI::geom::CartesianPatchGeometry>(patch.getPatchGeometry());
    return static_cast<int>(std::lround(-std::log2(geom->getDx()[0])));
}

// ------------------------------------------------------------------------------------------------
// operator / strategy log
// ------------------------------------------------------------------------------------------------
struct Event
{
    std::string tag;  // which operator or strategy
    std::string kind; // refine | pre | post | bc
    int fineLevel;
    int coarseLevel;
    int dstId;
    std::string fineBox;        // patch box (refine) or fill box (pre/post) or patch box (bc)
    std::array<int, 4> fill{};  // pre/post: fill box, xlo xhi ylo yhi
    std::array<int, 4> patch{}; // pre/post: fine patch box
    int fineLn   = -99;         // Patch::getPatchLevelNumber() of the fine / coarse patch
    int coarseLn = -99;
};
std::array<int, 4> arr(SAMRAI::hier::Box const& b)
{
    return {b.lower(0), b.upper(0), b.lower(1), b.upper(1)};
}
std::vector<Event> g_log;

class LoggingRefineOp : public SAMRAI::hier::RefineOperator
{
public:
    LoggingRefineOp(std::string tag, std::shared_ptr<SAMRAI::hier::RefineOperator> inner)
        : SAMRAI::hier::RefineOperator{"feas_log_" + tag}
        , tag_{std::move(tag)}
        , inner_{std::move(inner)}
    {
    }
    int getOperatorPriority() const override { return inner_->getOperatorPriority(); }
    SAMRAI::hier::IntVector getStencilWidth(SAMRAI::tbox::Dimension const& d) const override
    {
        return inner_->getStencilWidth(d);
    }
    void refine(SAMRAI::hier::Patch& fine, SAMRAI::hier::Patch const& coarse, int const dst,
                int const src, SAMRAI::hier::BoxOverlap const& overlap,
                SAMRAI::hier::IntVector const& ratio) const override
    {
        g_log.push_back({tag_, "refine", levelOf(fine), levelOf(coarse), dst, str(fine.getBox()),
                         arr(fine.getBox()), arr(fine.getBox()), fine.getPatchLevelNumber(),
                         coarse.getPatchLevelNumber()});
        inner_->refine(fine, coarse, dst, src, overlap, ratio);
    }

private:
    std::string tag_;
    std::shared_ptr<SAMRAI::hier::RefineOperator> inner_;
};

class LoggingStrategy : public SAMRAI::xfer::RefinePatchStrategy
{
public:
    explicit LoggingStrategy(std::string tag,
                             std::shared_ptr<SAMRAI::xfer::RefinePatchStrategy> inner = nullptr)
        : tag_{std::move(tag)}
        , inner_{std::move(inner)}
    {
    }
    // physical boundary conditions are out of scope: logged, not applied
    void setPhysicalBoundaryConditions(SAMRAI::hier::Patch& patch, double const,
                                       SAMRAI::hier::IntVector const&) override
    {
        g_log.push_back({tag_, "bc", levelOf(patch), -1, -1, str(patch.getBox())});
    }
    SAMRAI::hier::IntVector getRefineOpStencilWidth(SAMRAI::tbox::Dimension const& d) const override
    {
        return inner_ ? inner_->getRefineOpStencilWidth(d) : SAMRAI::hier::IntVector::getZero(d);
    }
    void preprocessRefine(SAMRAI::hier::Patch& fine, SAMRAI::hier::Patch const& coarse,
                          SAMRAI::hier::Box const& box, SAMRAI::hier::IntVector const& r) override
    {
        g_log.push_back({tag_, "pre", levelOf(fine), levelOf(coarse), -1, str(box), arr(box),
                         arr(fine.getBox()), fine.getPatchLevelNumber(),
                         coarse.getPatchLevelNumber()});
        if (inner_)
            inner_->preprocessRefine(fine, coarse, box, r);
    }
    void postprocessRefine(SAMRAI::hier::Patch& fine, SAMRAI::hier::Patch const& coarse,
                           SAMRAI::hier::Box const& box, SAMRAI::hier::IntVector const& r) override
    {
        g_log.push_back({tag_, "post", levelOf(fine), levelOf(coarse), -1, str(box), arr(box),
                         arr(fine.getBox()), fine.getPatchLevelNumber(),
                         coarse.getPatchLevelNumber()});
        if (inner_)
            inner_->postprocessRefine(fine, coarse, box, r);
    }

private:
    std::string tag_;
    std::shared_ptr<SAMRAI::xfer::RefinePatchStrategy> inner_;
};


// F2: emulates a spawn from the fluid into the recursion frame. In every postprocessRefine whose
// fine patch is NOT on the schedule's destination level (a coarse-interp temporary), adds 4
// particles per fill-box cell to the temporary's domainParticles, the bucket the next split reads.
template<typename ParticleArray>
class RecursionSpawnStrategy : public SAMRAI::xfer::RefinePatchStrategy
{
public:
    RecursionSpawnStrategy(int partId, int dstLevelNumber, int dstRefinementLevel)
        : partId_{partId}
        , dstLn_{dstLevelNumber}
        , dstRes_{dstRefinementLevel}
    {
    }
    void setPhysicalBoundaryConditions(SAMRAI::hier::Patch&, double const,
                                       SAMRAI::hier::IntVector const&) override
    {
    }
    SAMRAI::hier::IntVector getRefineOpStencilWidth(SAMRAI::tbox::Dimension const& d) const override
    {
        return SAMRAI::hier::IntVector::getZero(d);
    }
    void preprocessRefine(SAMRAI::hier::Patch&, SAMRAI::hier::Patch const&,
                          SAMRAI::hier::Box const&, SAMRAI::hier::IntVector const&) override
    {
    }
    void postprocessRefine(SAMRAI::hier::Patch& fine, SAMRAI::hier::Patch const& coarse,
                           SAMRAI::hier::Box const& box, SAMRAI::hier::IntVector const&) override
    {
        bool const temporary = levelOf(fine) != dstRes_; // resolution test, see report F2
        g_log.push_back({"spawn.strat", temporary ? "post(temporary)" : "post(destination)",
                         levelOf(fine), levelOf(coarse), -1, str(box), arr(box), arr(fine.getBox()),
                         fine.getPatchLevelNumber(), coarse.getPatchLevelNumber()});
        if (!temporary)
            return;
        auto pd
            = std::dynamic_pointer_cast<ParticlesData<ParticleArray>>(fine.getPatchData(partId_));
        for (int i = box.lower(0); i <= box.upper(0); ++i)
            for (int j = box.lower(1); j <= box.upper(1); ++j)
                for (double dxp : {0.25, 0.75})
                    for (double dyp : {0.25, 0.75})
                        pd->domainParticles.push_back(typename ParticleArray::value_type{
                            1.0, {i, j}, {dxp, dyp}, {0., 0., 0.}});
        spawned_ += 4 * box.size();
    }
    std::size_t spawned_ = 0;

private:
    int partId_, dstLn_, dstRes_;
};

struct LogSummary
{
    int deepestCoarse = 99; // smallest level number a refine op read from
    int nRefine       = 0;
    int nRefineFromL0 = 0;
    int nPost         = 0;
    int nBc           = 0;
};
LogSummary summarize(std::string const& tagPrefix = "")
{
    LogSummary s;
    for (auto const& e : g_log)
    {
        if (!tagPrefix.empty() && e.tag.rfind(tagPrefix, 0) != 0)
            continue;
        if (e.kind == "refine")
        {
            ++s.nRefine;
            s.deepestCoarse = std::min(s.deepestCoarse, e.coarseLevel);
            if (e.coarseLevel == 0)
                ++s.nRefineFromL0;
        }
        if (e.kind == "post")
            ++s.nPost;
        if (e.kind == "bc")
            ++s.nBc;
    }
    return s;
}
void dumpLog(std::string const& header, std::size_t maxLines = 40)
{
    emit("  log " + header + " (" + std::to_string(g_log.size()) + " events)");
    std::size_t n = 0;
    for (auto const& e : g_log)
    {
        if (n++ >= maxLines)
        {
            emit("    ...");
            break;
        }
        emit("    " + e.tag + " " + e.kind + " fineL=" + std::to_string(e.fineLevel)
             + " coarseL=" + std::to_string(e.coarseLevel) + " id=" + std::to_string(e.dstId)
             + " box=" + e.fineBox);
    }
}

// ------------------------------------------------------------------------------------------------
// types
// ------------------------------------------------------------------------------------------------
template<std::size_t interp, MHDOpts::ReconstructionType recon = MHDOpts::ReconstructionType::WENOZ>
struct Types
{
    static constexpr SimOpts opts{.dimension           = dim,
                                  .interp_order        = interp,
                                  .nbRefinedPart       = 4,
                                  .reconstruction_type = recon,
                                  .slope_limiter_type  = MHDOpts::SlopeLimiterType::None,
                                  .riemann_solver_type = MHDOpts::RiemannSolverType::Rusanov};
    using core_t = PHARE::core::PHARE_Types<opts>;

    using HLayout = core_t::Hybrid::GridLayout_t;
    using HGrid   = core_t::Hybrid::Grid_t;
    using HField  = core_t::Hybrid::Field_t;
    using MLayout = core_t::MHD::GridLayout_t;
    using MGrid   = core_t::MHD::Grid_t;
    using MField  = core_t::MHD::Field_t;

    using HVecData   = TensorFieldData<1, HLayout, HGrid, HybridQuantity>;
    using MVecData   = TensorFieldData<1, MLayout, MGrid, MHDQuantity>;
    using HFieldData = FieldData<HLayout, HGrid>;
    using MFieldData = FieldData<MLayout, MGrid>;

    using ParticleArray = core_t::Hybrid::ParticleArray_t;
    using Splitter      = PHARE::amr::Splitter<core::DimConst<dim>, core::InterpConst<interp>,
                                               core::RefinedParticlesConst<4>>;
    using RefParams     = RefinementParams<ParticleArray, Splitter>;

    using MBoundaryManager = core::BoundaryManager<MLayout, MField>;
    using HBoundaryManager = core::BoundaryManager<HLayout, HField>;

    static constexpr std::size_t interp_order = interp;
    static std::string prefix()
    {
        return "feas_i" + std::to_string(interp) + "_r" + std::to_string(static_cast<int>(recon))
               + "_";
    }
};

struct Ids
{
    int mB, mRho, mRhoV, mEtot;
    int hB, hE, hRho, hV;
    int part;
};

template<typename T>
Ids const& idsFor()
{
    static Ids const ids = [] {
        auto* vdb       = SAMRAI::hier::VariableDatabase::getDatabase();
        auto ctx        = vdb->getContext("feasibility");
        auto const zero = SAMRAI::hier::IntVector::getZero(sdim);
        auto const p    = T::prefix();
        auto const reg  = [&](auto var) { return vdb->registerVariableAndContext(var, ctx, zero); };
        using MVecVar = TensorFieldVariable<1, typename T::MLayout, typename T::MGrid, MHDQuantity>;
        using HVecVar
            = TensorFieldVariable<1, typename T::HLayout, typename T::HGrid, HybridQuantity>;
        using MFieldVar = FieldVariable<typename T::MLayout, typename T::MGrid>;
        using HFieldVar = FieldVariable<typename T::HLayout, typename T::HGrid>;
        using PartVar   = ParticlesVariable<typename T::ParticleArray, T::interp_order>;
        Ids r;
        r.mB    = reg(std::make_shared<MVecVar>(p + "mhd_B", MHDQuantity::Vector::B));
        r.mRho  = reg(std::make_shared<MFieldVar>(p + "mhd_rho", MHDQuantity::Scalar::rho));
        r.mRhoV = reg(std::make_shared<MVecVar>(p + "mhd_rhoV", MHDQuantity::Vector::rhoV));
        r.mEtot = reg(std::make_shared<MFieldVar>(p + "mhd_Etot", MHDQuantity::Scalar::Etot));
        r.hB    = reg(std::make_shared<HVecVar>(p + "hyb_B", HybridQuantity::Vector::B));
        r.hE    = reg(std::make_shared<HVecVar>(p + "hyb_E", HybridQuantity::Vector::E));
        r.hRho  = reg(std::make_shared<HFieldVar>(p + "hyb_rho", HybridQuantity::Scalar::rho));
        r.hV    = reg(std::make_shared<HVecVar>(p + "hyb_V", HybridQuantity::Vector::V));
        r.part  = reg(std::make_shared<PartVar>(p + "hyb_particles"));
        return r;
    }();
    return ids;
}

// ------------------------------------------------------------------------------------------------
// analytic fields
// ------------------------------------------------------------------------------------------------
// B = curl(A z): sampled as differences of A between the face's two edge nodes,
// so the discrete divergence of B is zero up to round-off on any level filled
// directly from it.
enum class FieldShape { quadratic, periodic };
FieldShape g_shape = FieldShape::quadratic;

double potentialA(double x, double y)
{
    if (g_shape == FieldShape::quadratic)
        return 0.7 * y - 0.4 * x + 0.05 * x * y + 0.02 * y * y - 0.03 * x * x;
    auto const k = 2 * std::numbers::pi / L;
    return 3.0 * std::sin(k * x) * std::sin(2 * k * y) + 1.5 * std::cos(3 * k * x);
}
double affine(int q, double x, double y)
{
    if (g_shape == FieldShape::quadratic)
        return 1.0 + q + 0.01 * (q + 1) * x + 0.02 * (q + 3) * y;
    auto const k = 2 * std::numbers::pi / L;
    return 2.0 + q + std::sin(k * x + q) * std::cos(k * y);
}

template<typename Qty>
double analytic(Qty qty, double x, double y, double dx, double dy)
{
    using S = std::decay_t<Qty>;
    if (qty == S::Bx)
        return (potentialA(x, y + dy / 2) - potentialA(x, y - dy / 2)) / dy;
    if (qty == S::By)
        return -(potentialA(x + dx / 2, y) - potentialA(x - dx / 2, y)) / dx;
    return affine(static_cast<int>(qty), x, y);
}

// generic visitor over the 4 field patchdata types of a Types<> instantiation
template<typename T, typename Fn>
void visitFields(SAMRAI::hier::Patch const& patch, int id, Fn&& fn)
{
    auto pd = patch.getPatchData(id);
    if (auto d = std::dynamic_pointer_cast<typename T::MVecData>(pd))
    {
        for (auto& g : d->grids)
            fn(g, d->gridLayout);
        return;
    }
    if (auto d = std::dynamic_pointer_cast<typename T::HVecData>(pd))
    {
        for (auto& g : d->grids)
            fn(g, d->gridLayout);
        return;
    }
    if (auto d = std::dynamic_pointer_cast<typename T::MFieldData>(pd))
    {
        fn(d->field, d->gridLayout);
        return;
    }
    if (auto d = std::dynamic_pointer_cast<typename T::HFieldData>(pd))
    {
        fn(d->field, d->gridLayout);
        return;
    }
    throw std::runtime_error("visitFields: unknown patchdata for id " + std::to_string(id));
}

template<typename T>
void setAnalytic(SAMRAI::hier::PatchLevel& level, int id, bool ghostsToNaN = false)
{
    for (auto& patch : level)
        visitFields<T>(*patch, id, [&](auto& field, auto const& layout) {
            auto const [dx, dy] = layout.meshSize();
            auto const amrBox   = layout.AMRBoxFor(field);
            core::for_each_point(layout.AMRGhostBoxFor(field), [&](auto const& amrIdx) {
                auto const pos   = layout.fieldNodeCoordinates(field, amrIdx);
                auto const local = layout.AMRToLocal(amrIdx);
                bool const ghost = !core::isIn(amrIdx, amrBox);
                field(local)     = (ghostsToNaN && ghost)
                                       ? std::numeric_limits<double>::quiet_NaN()
                                       : analytic(field.physicalQuantity(), pos[0], pos[1], dx, dy);
            });
        });
}

template<typename T>
void setNaN(SAMRAI::hier::PatchLevel& level, int id)
{
    for (auto& patch : level)
        visitFields<T>(*patch, id, [&](auto& field, auto const&) {
            for (auto& v : field)
                v = std::numeric_limits<double>::quiet_NaN();
        });
}

struct CheckResult
{
    std::size_t checked = 0, nan = 0, skipped = 0;
    double maxErr = 0;
    std::string worst;
};

// compares every node of the field ghost box to the analytic function; nodes
// outside the domain (physical boundary) or within `seam` coarse cells of a
// periodic edge are skipped
template<typename T>
CheckResult checkAnalytic(SAMRAI::hier::PatchLevel& level, int id, bool periodicX,
                          bool ghostsOnly = false)
{
    CheckResult r;
    double const seam = 3.0; // L0 cells
    for (auto& patch : level)
        visitFields<T>(*patch, id, [&](auto& field, auto const& layout) {
            auto const [dx, dy] = layout.meshSize();
            auto const amrBox   = layout.AMRBoxFor(field);
            core::for_each_point(layout.AMRGhostBoxFor(field), [&](auto const& amrIdx) {
                bool const ghost = !core::isIn(amrIdx, amrBox);
                if (ghostsOnly && !ghost)
                    return;
                auto const pos     = layout.fieldNodeCoordinates(field, amrIdx);
                bool const outside = pos[0] < 0 || pos[0] > L || pos[1] < 0 || pos[1] > L;
                bool const nearSeam
                    = pos[0] < seam || pos[0] > L - seam || pos[1] < seam || pos[1] > L - seam;
                if ((!periodicX && outside) || (g_shape == FieldShape::quadratic && nearSeam))
                {
                    ++r.skipped;
                    return;
                }
                auto const v = field(layout.AMRToLocal(amrIdx));
                ++r.checked;
                if (std::isnan(v))
                {
                    ++r.nan;
                    return;
                }
                auto const err
                    = std::abs(v - analytic(field.physicalQuantity(), pos[0], pos[1], dx, dy));
                if (err > r.maxErr)
                {
                    r.maxErr = err;
                    std::ostringstream o;
                    o << field.name() << "@(" << amrIdx[0] << "," << amrIdx[1] << ")"
                      << (ghost ? "g" : "i");
                    r.worst = o.str();
                }
            });
        });
    return r;
}
std::string str(CheckResult const& c)
{
    std::ostringstream o;
    o << "checked=" << c.checked << " nan=" << c.nan << " skipped=" << c.skipped
      << " maxErr=" << c.maxErr << (c.worst.empty() ? "" : " worst=" + c.worst);
    return o.str();
}

// max |div B| over cells whose four faces are allocated; `region` restricts to
// cells inside
std::string g_divWhere;
template<typename VecData>
double maxDivB(SAMRAI::hier::PatchLevel& level, int id, bool interiorOnly,
               std::function<bool(int, int)> const& cellFilter = nullptr)
{
    double maxDiv = 0;
    for (auto& patch : level)
    {
        auto d              = std::dynamic_pointer_cast<VecData>(patch->getPatchData(id));
        auto const& layout  = d->gridLayout;
        auto const& bx      = d->grids[0];
        auto const& by      = d->grids[1];
        auto const [dx, dy] = layout.meshSize();
        auto const box      = patch->getBox();
        int const g = interiorOnly ? 0 : static_cast<int>(layout.options.field_ghost_width) - 1;
        for (int i = box.lower(0) - g; i <= box.upper(0) + g; ++i)
            for (int j = box.lower(1) - g; j <= box.upper(1) + g; ++j)
            {
                if (cellFilter && !cellFilter(i, j))
                    continue;
                using P = core::Point<int, dim>;
                auto const div
                    = (bx(layout.AMRToLocal(P{i + 1, j})) - bx(layout.AMRToLocal(P{i, j}))) / dx
                      + (by(layout.AMRToLocal(P{i, j + 1})) - by(layout.AMRToLocal(P{i, j}))) / dy;
                auto const a
                    = std::isnan(div) ? std::numeric_limits<double>::infinity() : std::abs(div);
                if (a > maxDiv)
                {
                    maxDiv     = a;
                    g_divWhere = "cell(" + std::to_string(i) + "," + std::to_string(j) + ") patch "
                                 + str(box);
                }
            }
    }
    return maxDiv;
}

// ------------------------------------------------------------------------------------------------
// hierarchy
// ------------------------------------------------------------------------------------------------
using IBox = std::array<int, 4>; // xlo, xhi, ylo, yhi in the level's own index space

SAMRAI::hier::Box makeBox(IBox const& b)
{
    return SAMRAI::hier::Box{SAMRAI::hier::Index{b[0], b[2]}, SAMRAI::hier::Index{b[1], b[3]},
                             SAMRAI::hier::BlockId{0}};
}

struct Hierarchy
{
    std::shared_ptr<SAMRAI::geom::CartesianGridGeometry> geom;
    std::shared_ptr<SAMRAI::hier::PatchHierarchy> hier;
    bool periodicX;
};

Hierarchy makeHierarchy(bool periodicX)
{
    // input-database form, as amr/wrappers/hierarchy.hpp builds it: periodicity must be known
    // at construction (initializePeriodicShift afterwards leaves levels without periodic images)
    static int counter     = 0;
    auto gdb               = std::make_shared<SAMRAI::tbox::MemoryDatabase>("feas_geom_db");
    int const lowerCell[2] = {0, 0};
    int const upperCell[2] = {nCellsL0 - 1, nCellsL0 - 1};
    std::vector<SAMRAI::tbox::DatabaseBox> dbBoxes{
        SAMRAI::tbox::DatabaseBox(sdim, lowerCell, upperCell)};
    gdb->putDatabaseBoxVector("domain_boxes", dbBoxes);
    double const lo[2] = {0., 0.};
    double const up[2] = {L, L};
    gdb->putDoubleArray("x_lo", lo, 2);
    gdb->putDoubleArray("x_up", up, 2);
    int const periodic[2] = {periodicX ? 1 : 0, 1};
    gdb->putIntegerArray("periodic_dimension", periodic, 2);
    auto geom = std::make_shared<SAMRAI::geom::CartesianGridGeometry>(
        sdim, "feas_geom_" + std::to_string(counter), gdb);

    auto db = std::make_shared<SAMRAI::tbox::MemoryDatabase>("feas_hier");
    db->putInteger("max_levels", 4);
    auto ratio       = db->putDatabase("ratio_to_coarser");
    int const two[2] = {2, 2};
    ratio->putIntegerArray("level_1", two, 2);
    ratio->putIntegerArray("level_2", two, 2);
    ratio->putIntegerArray("level_3", two, 2);
    auto hier = std::make_shared<SAMRAI::hier::PatchHierarchy>(
        "feas_hier_" + std::to_string(counter++), geom, db);
    return {geom, hier, periodicX};
}

// box k is owned by rank k % nranks (nranks = 1: everything on this rank)
void makeLevel(Hierarchy& h, int ln, std::vector<IBox> const& boxes, int nranks = 1)
{
    SAMRAI::hier::BoxContainer container;
    int const rank     = mpiRank();
    static int localId = 0; // same sequence on every rank: ids stay unique
    for (std::size_t k = 0; k < boxes.size(); ++k)
    {
        int const owner = nranks == 1 ? rank : static_cast<int>(k) % nranks;
        auto box        = makeBox(boxes[k]);
        box.setId(SAMRAI::hier::BoxId{SAMRAI::hier::LocalId{localId++}, owner});
        if (owner == rank)
            container.pushBack(box);
    }
    SAMRAI::hier::BoxLevel boxLevel{container, SAMRAI::hier::IntVector{sdim, 1 << ln}, h.geom};
    // GriddingAlgorithm adds the periodic images of a new level's boxes (GriddingAlgorithm.cpp:543,
    // 3700); without them nothing fills a ghost region across a periodic edge
    SAMRAI::hier::BoxLevelConnectorUtils{}.addPeriodicImages(
        boxLevel, h.geom->getDomainSearchTree(),
        SAMRAI::hier::IntVector::max(h.hier->getRequiredConnectorWidth(ln, ln, true),
                                     SAMRAI::hier::IntVector{sdim, 8}));
    h.hier->makeNewPatchLevel(ln, boxLevel);
    // a GriddingAlgorithm caches these; RefineSchedule::createCoarseInterpPatchLevel needs the
    // dst<==>coarser connectors when the schedule has no source level (RefineSchedule.cpp:1689)
    auto level = h.hier->getPatchLevel(ln);
    level->findConnector(*level, h.hier->getRequiredConnectorWidth(ln, ln, true),
                         SAMRAI::hier::CONNECTOR_CREATE, true);
    if (ln > 0)
        level->findConnectorWithTranspose(*h.hier->getPatchLevel(ln - 1),
                                          h.hier->getRequiredConnectorWidth(ln, ln - 1, true),
                                          h.hier->getRequiredConnectorWidth(ln - 1, ln, true),
                                          SAMRAI::hier::CONNECTOR_CREATE, true);
}

void allocate(SAMRAI::hier::PatchLevel& level, std::vector<int> const& ids)
{
    for (auto id : ids)
        level.allocatePatchData(id, 0.);
}

// ------------------------------------------------------------------------------------------------
// particles
// ------------------------------------------------------------------------------------------------
template<typename T>
void fillDomainParticles(SAMRAI::hier::PatchLevel& level, int id)
{
    for (auto& patch : level)
    {
        auto pd = std::dynamic_pointer_cast<ParticlesData<typename T::ParticleArray>>(
            patch->getPatchData(id));
        auto box = patch->getBox();
        for (int i = box.lower(0); i <= box.upper(0); ++i)
            for (int j = box.lower(1); j <= box.upper(1); ++j)
                for (double dxp : {0.25, 0.75})
                    for (double dyp : {0.25, 0.75})
                        pd->domainParticles.push_back(typename T::ParticleArray::value_type{
                            1.0, {i, j}, {dxp, dyp}, {0., 0., 0.}});
    }
}

struct PartCount
{
    std::size_t total = 0, cells = 0, deficient = 0, empty = 0;
    std::size_t mode = 0;
};

// per-cell counts of a bucket over the given cells; "deficient" = below the
// most common count
template<typename T>
PartCount countParticles(SAMRAI::hier::PatchLevel& level, int id, bool levelGhostOld,
                         bool periodicX)
{
    std::vector<SAMRAI::hier::Box> interiors;
    for (auto& patch : level)
        interiors.push_back(patch->getBox());
    int const nDom = nCellsL0 << level.getLevelNumber();

    std::map<std::size_t, std::size_t> histogram;
    std::vector<std::size_t> perCell;
    PartCount pc;
    for (auto& patch : level)
    {
        auto pd = std::dynamic_pointer_cast<ParticlesData<typename T::ParticleArray>>(
            patch->getPatchData(id));
        auto const& parts = levelGhostOld ? pd->levelGhostParticlesOld : pd->domainParticles;
        std::map<std::pair<int, int>, std::size_t> counts;
        for (auto const& p : parts)
            ++counts[{p.iCell[0], p.iCell[1]}];
        pc.total += parts.size();

        auto const box = patch->getBox();
        auto const gbox
            = levelGhostOld ? SAMRAI::hier::Box::grow(box, pd->getGhostCellWidth()) : box;
        for (int i = gbox.lower(0); i <= gbox.upper(0); ++i)
            for (int j = gbox.lower(1); j <= gbox.upper(1); ++j)
            {
                // a cell across a periodic edge is covered if its periodic image is
                auto const wrap = [&](int k) { return ((k % nDom) + nDom) % nDom; };
                SAMRAI::hier::Index idx{periodicX ? wrap(i) : i, wrap(j)};
                if (levelGhostOld)
                {
                    bool inLevel = false;
                    for (auto const& ib : interiors)
                        inLevel = inLevel || ib.contains(idx);
                    if (inLevel)
                        continue;
                    if (!periodicX && (i < 0 || i >= nDom))
                        continue;
                }
                auto const c = counts.count({i, j}) ? counts[{i, j}] : 0;
                perCell.push_back(c);
                ++histogram[c];
            }
    }
    std::size_t best = 0;
    for (auto const& [c, n] : histogram)
        if (n > best)
        {
            best    = n;
            pc.mode = c;
        }
    pc.cells = perCell.size();
    for (auto c : perCell)
    {
        pc.deficient += c < pc.mode;
        pc.empty += c == 0;
    }
    return pc;
}
std::string str(PartCount const& p)
{
    return "total=" + std::to_string(p.total) + " cells=" + std::to_string(p.cells) + " modeCount="
           + std::to_string(p.mode) + " deficientCells=" + std::to_string(p.deficient)
           + " emptyCells=" + std::to_string(p.empty);
}

// ------------------------------------------------------------------------------------------------
// operators and strategies, wrapped
// ------------------------------------------------------------------------------------------------
template<typename T>
struct Ops
{
    using RefOp                 = std::shared_ptr<SAMRAI::hier::RefineOperator>;
    static constexpr auto order = FieldRefinementOrder::Linear;

    RefOp mB = std::make_shared<LoggingRefineOp>(
        "mhd.B", std::make_shared<KernelVecFieldRefineOperator<typename T::MVecData>>(
                     makeMagneticRefineKernel<typename T::MLayout, typename T::MGrid>(order)));
    RefOp mScalar = std::make_shared<LoggingRefineOp>(
        "mhd.scalar",
        std::make_shared<KernelFieldRefineOperator<typename T::MLayout, typename T::MGrid>>(
            makeRefineKernel<typename T::MLayout, typename T::MGrid>(order)));
    RefOp mVec = std::make_shared<LoggingRefineOp>(
        "mhd.vec", std::make_shared<KernelVecFieldRefineOperator<typename T::MVecData>>(
                       makeRefineKernel<typename T::MLayout, typename T::MGrid>(order)));
    RefOp hB = std::make_shared<LoggingRefineOp>(
        "hyb.B", std::make_shared<KernelVecFieldRefineOperator<typename T::HVecData>>(
                     makeMagneticRefineKernel<typename T::HLayout, typename T::HGrid>(order)));
    RefOp hE = std::make_shared<LoggingRefineOp>(
        "hyb.E", std::make_shared<KernelVecFieldRefineOperator<typename T::HVecData>>(
                     makeRefineKernel<typename T::HLayout, typename T::HGrid>(order)));
    RefOp pInterior = std::make_shared<LoggingRefineOp>(
        "hyb.partInterior", std::make_shared<typename T::RefParams::InteriorParticleRefineOp>());
    RefOp pLevelGhostOld = std::make_shared<LoggingRefineOp>(
        "hyb.partLevelGhostOld",
        std::make_shared<typename T::RefParams::CoarseToFineRefineOpOld>());

    PHARE::initializer::PHAREDict noBcs;
    typename T::MBoundaryManager mBm{noBcs, {}, {}};
    typename T::HBoundaryManager hBm{noBcs, {}, {}};

    std::shared_ptr<SAMRAI::xfer::RefinePatchStrategy> mhdStrategy(int bId, std::string tag)
    {
        auto mag = std::make_shared<
            MagneticRefinePatchStrategy<typename T::MVecData, typename T::MBoundaryManager>>(mBm);
        mag->registerIDs(bId);
        return std::make_shared<LoggingStrategy>(tag, mag);
    }
    std::shared_ptr<SAMRAI::xfer::RefinePatchStrategy> hybStrategy(int bId, std::string tag)
    {
        auto mag = std::make_shared<
            MagneticRefinePatchStrategy<typename T::HVecData, typename T::HBoundaryManager>>(hBm);
        mag->registerIDs(bId);
        return std::make_shared<LoggingStrategy>(tag, mag);
    }

    std::shared_ptr<SAMRAI::xfer::VariableFillPattern> tfNonOverwrite
        = std::make_shared<TensorFieldFillPattern<dim>>();
    std::shared_ptr<SAMRAI::xfer::VariableFillPattern> tfOverwrite
        = std::make_shared<TensorFieldFillPattern<dim, 1, true>>();
    std::shared_ptr<SAMRAI::xfer::VariableFillPattern> fNonOverwrite
        = std::make_shared<FieldFillPattern<dim>>();
};

// shadow (MHD-typed) schedules L0 -> L1, built as mhd_messenger.hpp builds its
// own: init = stateInitRefiners_ (InitField form, B overwrite-interior, moments
// default pattern) ghost = stateGhostsRefiners_ (GhostField form,
// non-overwrite-interior patterns; static here)
template<typename T>
struct ShadowAlgos
{
    SAMRAI::xfer::RefineAlgorithm init, ghost, regrid;
    std::shared_ptr<SAMRAI::xfer::RefinePatchStrategy> initStrat, ghostStrat, regridStrat;

    ShadowAlgos(Ops<T>& ops, Ids const& ids)
    {
        initStrat   = ops.mhdStrategy(ids.mB, "shadowInit.strat");
        ghostStrat  = ops.mhdStrategy(ids.mB, "shadowGhost.strat");
        regridStrat = ops.mhdStrategy(ids.mB, "shadowRegrid.strat");
        for (auto* algo : {&init, &regrid})
        {
            algo->registerRefine(ids.mB, ids.mB, ids.mB, ops.mB, ops.tfOverwrite);
            algo->registerRefine(ids.mRho, ids.mRho, ids.mRho, ops.mScalar);
            algo->registerRefine(ids.mRhoV, ids.mRhoV, ids.mRhoV, ops.mVec);
            algo->registerRefine(ids.mEtot, ids.mEtot, ids.mEtot, ops.mScalar);
        }
        ghost.registerRefine(ids.mB, ids.mB, ids.mB, ops.mB, ops.tfNonOverwrite);
        ghost.registerRefine(ids.mRho, ids.mRho, ids.mRho, ops.mScalar, ops.fNonOverwrite);
        ghost.registerRefine(ids.mRhoV, ids.mRhoV, ids.mRhoV, ops.mVec, ops.tfNonOverwrite);
        ghost.registerRefine(ids.mEtot, ids.mEtot, ids.mEtot, ops.mScalar, ops.fNonOverwrite);
    }

    void fillInit(Hierarchy& h, int ln)
    {
        init.createSchedule(h.hier->getPatchLevel(ln), nullptr, ln - 1, h.hier, initStrat.get())
            ->fillData(0.);
    }
    void fillGhosts(Hierarchy& h, int ln)
    {
        ghost.createSchedule(h.hier->getPatchLevel(ln), ln - 1, h.hier, ghostStrat.get())
            ->fillData(0.);
    }
};

std::vector<int> shadowIds(Ids const& ids)
{
    return {ids.mB, ids.mRho, ids.mRhoV, ids.mEtot};
}
std::vector<int> hybridFieldIds(Ids const& ids)
{
    return {ids.hB, ids.hE, ids.hRho, ids.hV};
}

// ------------------------------------------------------------------------------------------------
// layouts (boxes in each level's own index space; L1 index = 2 x L0, L2 = 2 x
// L1)
// ------------------------------------------------------------------------------------------------
struct Layout
{
    std::string name;
    bool periodicX;
    std::vector<IBox> l1;
    std::function<std::vector<IBox>(int b)> l2InL1Index; // L2 boxes at nesting distance b
};

IBox refine(IBox const& b)
{
    return {2 * b[0], 2 * b[1] + 1, 2 * b[2], 2 * b[3] + 1};
}

std::vector<Layout> layouts()
{
    return {
        {"1_min_nesting",
         true,
         {{32, 95, 32, 95}},
         [](int b) { return std::vector<IBox>{{32 + b, 95 - b, 32 + b, 95 - b}}; }},
        {"2_abutting_L1_junction",
         true,
         {{32, 63, 32, 95}, {64, 95, 32, 95}},
         [](int b) { return std::vector<IBox>{{32 + b, 95 - b, 32 + b, 95 - b}}; }},
        {"3_periodic_edge",
         true,
         {{0, 31, 32, 95}, {96, 127, 32, 95}},
         [](int b) {
             return std::vector<IBox>{{0, 31 - b, 32 + b, 95 - b}, {96 + b, 127, 32 + b, 95 - b}};
         }},
        {"4_physical_boundary",
         false,
         {{0, 63, 32, 95}},
         [](int b) { return std::vector<IBox>{{0, 63 - b, 32 + b, 95 - b}}; }},
        {"5_overlapping_L1",
         true,
         {{32, 79, 32, 95}, {48, 95, 32, 95}},
         [](int b) { return std::vector<IBox>{{32 + b, 95 - b, 32 + b, 95 - b}}; }},
    };
}

std::vector<IBox> l2Boxes(Layout const& lay, int b)
{
    std::vector<IBox> r;
    for (auto const& box : lay.l2InL1Index(b))
        r.push_back(refine(box));
    return r;
}

// ------------------------------------------------------------------------------------------------
// Q1: L0 MHD, L1 hybrid + shadow; shadow filled by MHD -> MHD schedules
// ------------------------------------------------------------------------------------------------
template<typename T>
void runQ1(Layout const& lay, std::string const& widthLabel)
{
    auto const& ids = idsFor<T>();
    Ops<T> ops;
    ShadowAlgos<T> algos{ops, ids};
    g_shape = FieldShape::quadratic;

    auto h = makeHierarchy(lay.periodicX);
    makeLevel(h, 0, {{0, nCellsL0 - 1, 0, nCellsL0 - 1}});
    makeLevel(h, 1, lay.l1);
    auto& l0 = *h.hier->getPatchLevel(0);
    auto& l1 = *h.hier->getPatchLevel(1);

    allocate(l0, shadowIds(ids));
    allocate(l1, shadowIds(ids));
    allocate(l1, hybridFieldIds(ids));
    allocate(l1, {ids.part});
    for (auto id : shadowIds(ids))
        setAnalytic<T>(l0, id);

    g_log.clear();
    algos.fillInit(h, 1);
    auto const sInit = summarize();

    std::string head = "Q1 layout=" + lay.name + " interp=" + std::to_string(T::interp_order)
                       + " shadowGhost=" + widthLabel;
    emit(head + " init: refineCalls=" + std::to_string(sInit.nRefine) + " deepestCoarse=L"
         + std::to_string(sInit.deepestCoarse) + " post=" + std::to_string(sInit.nPost)
         + " bc=" + std::to_string(sInit.nBc));
    for (auto [id, name] : std::vector<std::pair<int, std::string>>{
             {ids.mB, "B"}, {ids.mRho, "rho"}, {ids.mRhoV, "rhoV"}, {ids.mEtot, "Etot"}})
        emit("  after init  " + name + ": " + str(checkAnalytic<T>(l1, id, lay.periodicX)));

    // ghosts "each step": poison L1 shadow ghosts, refill with the ghost schedule
    for (auto id : shadowIds(ids))
        for (auto& patch : l1)
            visitFields<T>(*patch, id, [&](auto& field, auto const& layout) {
                auto const amrBox = layout.AMRBoxFor(field);
                core::for_each_point(layout.AMRGhostBoxFor(field), [&](auto const& amrIdx) {
                    if (!core::isIn(amrIdx, amrBox))
                        field(layout.AMRToLocal(amrIdx)) = std::numeric_limits<double>::quiet_NaN();
                });
            });
    g_log.clear();
    algos.fillGhosts(h, 1);
    auto const sGhost = summarize();
    emit(head + " ghost: refineCalls=" + std::to_string(sGhost.nRefine) + " deepestCoarse=L"
         + std::to_string(sGhost.deepestCoarse) + " post=" + std::to_string(sGhost.nPost)
         + " bc=" + std::to_string(sGhost.nBc));
    for (auto [id, name] : std::vector<std::pair<int, std::string>>{
             {ids.mB, "B"}, {ids.mRho, "rho"}, {ids.mRhoV, "rhoV"}, {ids.mEtot, "Etot"}})
        emit("  after ghost " + name + " (ghost nodes): "
             + str(checkAnalytic<T>(l1, id, lay.periodicX, /*ghostsOnly=*/true)));
    {
        int const fine = 2 * nCellsL0;
        auto const noSeam
            = [&](int i, int j) { return i >= 6 && i < fine - 6 && j >= 6 && j < fine - 6; };
        auto const all      = maxDivB<typename T::MVecData>(l1, ids.mB, true);
        auto const whereAll = g_divWhere;
        auto const away     = maxDivB<typename T::MVecData>(l1, ids.mB, true, noSeam);
        emit("  divB shadow L1 (interior cells) = " + std::to_string(all) + " at " + whereAll
             + " | excluding cells within 3 L0 cells of the domain edge = " + std::to_string(away)
             + (away > 0 ? " at " + g_divWhere : ""));
    }
}

// ------------------------------------------------------------------------------------------------
// Q2/Q3: L0 MHD (+ optional hybrid mirror), L1 hybrid + shadow, L2 hybrid
// ------------------------------------------------------------------------------------------------
enum class L0Mirror { none, nanFields, analyticFields };

struct Q2Row
{
    std::string schedule;
    LogSummary s;
    std::string extra;
};

template<typename T>
std::vector<Q2Row> runL1toL2(Layout const& lay, int b, L0Mirror mirror, bool l0Particles,
                             std::vector<std::string> const& which, bool verbose = false,
                             bool spawnInRecursion = false)
{
    auto const& ids = idsFor<T>();
    Ops<T> ops;
    g_shape = FieldShape::quadratic;

    auto h = makeHierarchy(lay.periodicX);
    makeLevel(h, 0, {{0, nCellsL0 - 1, 0, nCellsL0 - 1}});
    makeLevel(h, 1, lay.l1);
    makeLevel(h, 2, l2Boxes(lay, b));
    auto& l0 = *h.hier->getPatchLevel(0);
    auto& l1 = *h.hier->getPatchLevel(1);
    auto& l2 = *h.hier->getPatchLevel(2);

    allocate(l0, shadowIds(ids));
    for (auto id : shadowIds(ids))
        setAnalytic<T>(l0, id);
    if (mirror != L0Mirror::none)
    {
        allocate(l0, {ids.hB, ids.hE, ids.part});
        for (auto id : {ids.hB, ids.hE})
            mirror == L0Mirror::analyticFields ? setAnalytic<T>(l0, id) : setNaN<T>(l0, id);
        if (l0Particles)
            fillDomainParticles<T>(l0, ids.part);
    }
    allocate(l1, shadowIds(ids));
    allocate(l1, hybridFieldIds(ids));
    allocate(l1, {ids.part});
    for (auto id : {ids.hB, ids.hE})
        setAnalytic<T>(l1, id); // as if converted from the shadow
    fillDomainParticles<T>(l1, ids.part);
    allocate(l2, hybridFieldIds(ids));
    allocate(l2, {ids.part});

    std::vector<Q2Row> rows;
    auto run = [&](std::string const& name, auto&& makeAndFill, auto&& post) {
        if (std::find(which.begin(), which.end(), name) == which.end())
            return;
        g_log.clear();
        makeAndFill();
        rows.push_back({name, summarize(), post()});
        if (verbose)
            dumpLog(name);
    };

    // fields ghost (GhostField form, refiner.hpp:97-101)
    SAMRAI::xfer::RefineAlgorithm bGhost, eGhost, bInit, eInit, pInterior, pLevelGhost;
    auto bGhostStrat = ops.hybStrategy(ids.hB, "hybBGhost.strat");
    auto bInitStrat  = ops.hybStrategy(ids.hB, "hybBInit.strat");
    auto eStrat      = std::make_shared<LoggingStrategy>("hybE.strat");
    std::shared_ptr<SAMRAI::xfer::RefinePatchStrategy> pStrat
        = spawnInRecursion ? std::shared_ptr<SAMRAI::xfer::RefinePatchStrategy>{std::make_shared<
                                 RecursionSpawnStrategy<typename T::ParticleArray>>(ids.part, 2, 2)}
                           : std::make_shared<LoggingStrategy>("hybPart.strat");
    bGhost.registerRefine(ids.hB, ids.hB, ids.hB, ops.hB, ops.tfNonOverwrite);
    eGhost.registerRefine(ids.hE, ids.hE, ids.hE, ops.hE, ops.tfNonOverwrite);
    bInit.registerRefine(ids.hB, ids.hB, ids.hB, ops.hB, ops.tfOverwrite);
    eInit.registerRefine(ids.hE, ids.hE, ids.hE, ops.hE);
    pInterior.registerRefine(ids.part, ids.part, ids.part, ops.pInterior);
    pLevelGhost.registerRefine(ids.part, ids.part, ids.part, ops.pLevelGhostOld);

    auto l2p = h.hier->getPatchLevel(2);
    auto fieldChk
        = [&](int id) { return [&, id] { return str(checkAnalytic<T>(l2, id, lay.periodicX)); }; };

    run(
        "fieldsInit.B",
        [&] { bInit.createSchedule(l2p, nullptr, 1, h.hier, bInitStrat.get())->fillData(0.); },
        fieldChk(ids.hB));
    run(
        "fieldsInit.E",
        [&] { eInit.createSchedule(l2p, nullptr, 1, h.hier, eStrat.get())->fillData(0.); },
        fieldChk(ids.hE));
    run(
        "fieldsGhost.B",
        [&] { bGhost.createSchedule(l2p, 1, h.hier, bGhostStrat.get())->fillData(0.); },
        fieldChk(ids.hB));
    run(
        "fieldsGhost.E", [&] { eGhost.createSchedule(l2p, 1, h.hier, eStrat.get())->fillData(0.); },
        fieldChk(ids.hE));
    run(
        "particles.interior",
        [&] {
            pInterior
                .createSchedule(std::make_shared<SAMRAI::xfer::PatchLevelInteriorFillPattern>(),
                                l2p, nullptr, 1, h.hier, pStrat.get())
                ->fillData(0.);
        },
        [&] { return str(countParticles<T>(l2, ids.part, false, lay.periodicX)); });
    run(
        "particles.levelGhostOld",
        [&] {
            pLevelGhost
                .createSchedule(std::make_shared<SAMRAI::xfer::PatchLevelBorderFillPattern>(), l2p,
                                nullptr, 1, h.hier, pStrat.get())
                ->fillData(0.);
        },
        [&] { return str(countParticles<T>(l2, ids.part, true, lay.periodicX)); });
    return rows;
}

std::vector<std::string> const allSchedules{"fieldsInit.B",       "fieldsInit.E",
                                            "fieldsGhost.B",      "fieldsGhost.E",
                                            "particles.interior", "particles.levelGhostOld"};

template<typename T>
void runQ2Q3(Layout const& lay)
{
    // recursion depth vs nesting distance b; L0 carries an analytic hybrid mirror
    // and particles so that a recursion has data to read (the log records whether
    // it happened)
    std::map<std::string, int> firstNoRecursion;
    std::map<std::string, std::string> atDefault;
    for (int b = 1; b <= 8; ++b)
    {
        auto rows = runL1toL2<T>(lay, b, L0Mirror::analyticFields, true, allSchedules);
        for (auto const& r : rows)
        {
            auto const line = "Q2 layout=" + lay.name + " interp=" + std::to_string(T::interp_order)
                              + " b=" + std::to_string(b) + " " + r.schedule + " deepestCoarse=L"
                              + std::to_string(r.s.deepestCoarse)
                              + " refineFromL0=" + std::to_string(r.s.nRefineFromL0) + "/"
                              + std::to_string(r.s.nRefine) + " | " + r.extra;
            emit(line);
            if (b == 1)
                atDefault[r.schedule] = r.s.deepestCoarse == 0 ? "L0" : "L1";
            if (r.s.deepestCoarse >= 1 && !firstNoRecursion.count(r.schedule))
                firstNoRecursion[r.schedule] = b;
        }
    }
    for (auto const& name : allSchedules)
        emit("TABLE layout=" + lay.name + " interp=" + std::to_string(T::interp_order) + " " + name
             + " deepestAtDefaultBuffer1=" + atDefault[name] + " minBufferNoRecursion="
             + (firstNoRecursion.count(name) ? std::to_string(firstNoRecursion[name]) : ">8"));

    // exit (2) at the default buffer: what lands in L2 when L0 holds a mirror
    for (auto [mirror, l0Parts, label] : std::vector<std::tuple<L0Mirror, bool, std::string>>{
             {L0Mirror::analyticFields, true, "mirror=analytic,L0particles=filled"},
             {L0Mirror::nanFields, false, "mirror=NaN(allocated,unconverted),L0particles=empty"}})
    {
        auto rows = runL1toL2<T>(lay, 1, mirror, l0Parts, allSchedules);
        for (auto const& r : rows)
            emit("Q3exit2 layout=" + lay.name + " interp=" + std::to_string(T::interp_order)
                 + " b=1 " + label + " " + r.schedule + " deepestCoarse=L"
                 + std::to_string(r.s.deepestCoarse) + " | " + r.extra);
    }
    // reference: same L2 far from the L1 border (b = 8): no recursion expected
    auto rows = runL1toL2<T>(lay, 8, L0Mirror::nanFields, false, allSchedules);
    for (auto const& r : rows)
        emit("Q3ref layout=" + lay.name + " interp=" + std::to_string(T::interp_order)
             + " b=8 mirror=NaN,L0particles=empty " + r.schedule + " deepestCoarse=L"
             + std::to_string(r.s.deepestCoarse) + " | " + r.extra);
}

// ------------------------------------------------------------------------------------------------
// Q4: regrid of the first hybrid level, shadow refilled through a regrid-form
// schedule
// ------------------------------------------------------------------------------------------------
template<typename T>
void runQ4(bool perturbOldLevel, bool restrictToL0 = false)
{
    auto const& ids = idsFor<T>();
    Ops<T> ops;
    ShadowAlgos<T> algos{ops, ids};
    g_shape = FieldShape::periodic;

    auto h = makeHierarchy(true);
    makeLevel(h, 0, {{0, nCellsL0 - 1, 0, nCellsL0 - 1}});
    IBox const oldBox{32, 95, 32, 95}, newBox{40, 103, 36, 99};
    makeLevel(h, 1, {oldBox});
    auto& l0 = *h.hier->getPatchLevel(0);
    allocate(l0, shadowIds(ids));
    for (auto id : shadowIds(ids))
        setAnalytic<T>(l0, id);
    auto oldL1 = h.hier->getPatchLevel(1);
    allocate(*oldL1, shadowIds(ids));
    allocate(*oldL1, hybridFieldIds(ids));
    allocate(*oldL1, {ids.part});
    algos.fillInit(h, 1);
    algos.fillGhosts(h, 1);

    std::string const head
        = std::string{"Q4 interp="} + std::to_string(T::interp_order)
          + (perturbOldLevel ? " oldL1=perturbed(div-free)" : " oldL1=as-refined")
          + (restrictToL0 ? "+restrictedOntoL0(E-reflux-equivalent)" : "");
    emit(head + " divB L0 (interior) = "
         + std::to_string(maxDivB<typename T::MVecData>(l0, ids.mB, true)));

    if (perturbOldLevel)
    {
        // add a fine-scale div-free perturbation (curl of a node potential) on the
        // old L1 only
        for (auto& patch : *oldL1)
        {
            auto d = std::dynamic_pointer_cast<typename T::MVecData>(patch->getPatchData(ids.mB));
            auto const& layout  = d->gridLayout;
            auto const [dx, dy] = layout.meshSize();
            auto ap             = [](double x, double y) { // keep in sync with restriction below
                return 0.3 * std::sin(2 * std::numbers::pi * 5 * x / L)
                       * std::sin(2 * std::numbers::pi * 7 * y / L);
            };
            for (int c : {0, 1})
            {
                auto& f = d->grids[c];
                core::for_each_point(layout.AMRGhostBoxFor(f), [&](auto const& amrIdx) {
                    auto const p = layout.fieldNodeCoordinates(f, amrIdx);
                    f(layout.AMRToLocal(amrIdx))
                        += c == 0 ? (ap(p[0], p[1] + dy / 2) - ap(p[0], p[1] - dy / 2)) / dy
                                  : -(ap(p[0] + dx / 2, p[1]) - ap(p[0] - dx / 2, p[1])) / dx;
                });
            }
        }
    }
    if (perturbOldLevel && restrictToL0)
    {
        // Coarse B under L1 as a real run leaves it: master has no B coarsen op; the MHD
        // messenger coarsens the time-summed fine E onto coarse edges (refluxAlgo_,
        // ElectricFieldCoarsenOp, mhd_messenger.hpp:218,357-361) and the coarse level redoes
        // Faraday. In 2D that adds to L0 the curl of the fine node potential sampled at the coarse
        // nodes under L1 (boundary nodes included): face averages of the fine B under L1, and the
        // matching change of the outer coarse faces that share a boundary node (div B stays 0).
        auto ap = [](double x, double y) {
            return 0.3 * std::sin(2 * std::numbers::pi * 5 * x / L)
                   * std::sin(2 * std::numbers::pi * 7 * y / L);
        };
        int const nlo = oldBox[0] / 2, nhi = (oldBox[1] + 1) / 2; // coarse nodes under L1, x
        int const mlo = oldBox[2] / 2, mhi = (oldBox[3] + 1) / 2; // y
        auto apC = [&](int I, int J) {
            return (I >= nlo && I <= nhi && J >= mlo && J <= mhi) ? ap(I * 1.0, J * 1.0) : 0.0;
        };
        for (auto& patch : l0)
        {
            auto d = std::dynamic_pointer_cast<typename T::MVecData>(patch->getPatchData(ids.mB));
            auto const& layout = d->gridLayout;
            for (int c : {0, 1})
            {
                auto& f = d->grids[c];
                core::for_each_point(layout.AMRBoxFor(f), [&](auto const& q) {
                    int const I = q[0], J = q[1];
                    f(layout.AMRToLocal(q))
                        += c == 0 ? (apC(I, J + 1) - apC(I, J)) : -(apC(I + 1, J) - apC(I, J));
                });
            }
        }
        // check: coarse faces under L1 now equal the face average of the fine faces
        double maxRestrictErr = 0;
        for (auto& cp : l0)
            for (auto& fp : *oldL1)
            {
                auto dc = std::dynamic_pointer_cast<typename T::MVecData>(cp->getPatchData(ids.mB));
                auto df = std::dynamic_pointer_cast<typename T::MVecData>(fp->getPatchData(ids.mB));
                using P = core::Point<int, dim>;
                for (int I = nlo; I <= nhi; ++I)
                    for (int J = mlo; J < mhi; ++J)
                    {
                        auto const fine
                            = 0.5
                              * (df->grids[0](df->gridLayout.AMRToLocal(P{2 * I, 2 * J}))
                                 + df->grids[0](df->gridLayout.AMRToLocal(P{2 * I, 2 * J + 1})));
                        maxRestrictErr = std::max(
                            maxRestrictErr,
                            std::abs(dc->grids[0](dc->gridLayout.AMRToLocal(P{I, J})) - fine));
                    }
            }
        emit(head + " after restriction: divB L0 (interior) = "
             + std::to_string(maxDivB<typename T::MVecData>(l0, ids.mB, true))
             + " max|coarse Bx - face average of fine Bx| under L1 = "
             + std::to_string(maxRestrictErr));
    }
    emit(head + " divB old L1 before regrid: interior="
         + std::to_string(maxDivB<typename T::MVecData>(*oldL1, ids.mB, true))
         + " withGhosts=" + std::to_string(maxDivB<typename T::MVecData>(*oldL1, ids.mB, false)));

    // new shifted L1, old level kept alive
    h.hier->removePatchLevel(1); // PatchHierarchy.cpp:851 refuses to overwrite a level
    makeLevel(h, 1, {newBox});
    auto newL1 = h.hier->getPatchLevel(1);
    EXPECT_NE(newL1.get(), oldL1.get());
    allocate(*newL1, shadowIds(ids));
    allocate(*newL1, hybridFieldIds(ids));
    allocate(*newL1, {ids.part});
    for (auto id : shadowIds(ids))
        setNaN<T>(*newL1, id);

    g_log.clear();
    algos.regrid.createSchedule(newL1, oldL1, 0, h.hier, algos.regridStrat.get())->fillData(0.);
    emit(head + " regrid schedule (new " + str(makeBox(newBox)) + ", old " + str(makeBox(oldBox))
         + "):");
    // boxes the refine ops and the postprocess hook ran on
    std::set<std::string> refineBoxes, postBoxes;
    for (auto const& e : g_log)
    {
        if (e.kind == "post")
            postBoxes.insert("fineL" + std::to_string(e.fineLevel) + " " + e.fineBox);
        if (e.kind == "refine")
            refineBoxes.insert("fineL" + std::to_string(e.fineLevel) + "<-L"
                               + std::to_string(e.coarseLevel) + " patch " + e.fineBox);
    }
    for (auto const& b : postBoxes)
        emit("  postprocessRefine fill box: " + b);
    for (auto const& b : refineBoxes)
        emit("  refine op on: " + b);
    auto const s = summarize();
    emit("  refineCalls=" + std::to_string(s.nRefine) + " post=" + std::to_string(s.nPost));

    // div B: everywhere, then split into old-covered / newly-refined / interface
    // cells
    auto const inOld = [&](int i, int j) {
        return i >= oldBox[0] && i <= oldBox[1] && j >= oldBox[2] && j <= oldBox[3];
    };
    auto const nearInterface = [&](int i, int j) {
        for (int di = -1; di <= 1; ++di)
            for (int dj = -1; dj <= 1; ++dj)
                if (inOld(i, j) != inOld(i + di, j + dj))
                    return true;
        return false;
    };
    using VD = typename T::MVecData;
    {
        auto const m = maxDivB<typename T::MVecData>(*newL1, ids.mB, true);
        emit(head + " divB new L1 interior max " + std::to_string(m) + " at " + g_divWhere);
    }
    emit(head + " divB new L1 after regrid: interior="
         + std::to_string(maxDivB<VD>(*newL1, ids.mB, true)) + " copiedCells="
         + std::to_string(
             maxDivB<VD>(*newL1, ids.mB, true,
                         [&](int i, int j) { return inOld(i, j) && !nearInterface(i, j); }))
         + " refinedCells="
         + std::to_string(
             maxDivB<VD>(*newL1, ids.mB, true,
                         [&](int i, int j) { return !inOld(i, j) && !nearInterface(i, j); }))
         + " interfaceCells=" + std::to_string(maxDivB<VD>(*newL1, ids.mB, true, nearInterface))
         + " withGhosts=" + std::to_string(maxDivB<VD>(*newL1, ids.mB, false)));
    for (auto [id, name] : std::vector<std::pair<int, std::string>>{
             {ids.mRho, "rho"}, {ids.mRhoV, "rhoV"}, {ids.mEtot, "Etot"}, {ids.mB, "B"}})
    {
        auto const c = checkAnalytic<T>(*newL1, id, true);
        emit("  new L1 " + name + " NaN count=" + std::to_string(c.nan) + " of "
             + std::to_string(c.checked) + " maxErr vs analytic=" + std::to_string(c.maxErr));
    }
}


// ------------------------------------------------------------------------------------------------
// Q5: cells SAMRAI hands to the L0 -> L1 shadow ghost fill hooks vs cells the ion updater
// treats as level ghost (ion_updater.hpp:131-132,170-172 on amr_utils.hpp makeNonLevelGhostBoxFor)
// ------------------------------------------------------------------------------------------------
template<typename T>
void runQ5(Layout const& lay)
{
    auto const& ids = idsFor<T>();
    Ops<T> ops;
    ShadowAlgos<T> algos{ops, ids};
    g_shape = FieldShape::quadratic;

    auto h = makeHierarchy(lay.periodicX);
    makeLevel(h, 0, {{0, nCellsL0 - 1, 0, nCellsL0 - 1}});
    makeLevel(h, 1, lay.l1);
    auto& l0 = *h.hier->getPatchLevel(0);
    auto& l1 = *h.hier->getPatchLevel(1);
    allocate(l0, shadowIds(ids));
    allocate(l1, shadowIds(ids));
    for (auto id : shadowIds(ids))
        setAnalytic<T>(l0, id);
    algos.fillInit(h, 1);
    g_log.clear();
    algos.fillGhosts(h, 1);

    int const pgw        = static_cast<int>(T::HLayout::options.particle_ghost_width);
    int const nDom       = 2 * nCellsL0;
    auto const neighbors = amr::makeSameLevelNeighbors(*h.hier, 1);
    using Cell           = std::pair<int, int>;
    auto const cellStr   = [&](Cell const& c) {
        bool const out = !lay.periodicX && (c.first < 0 || c.first >= nDom);
        return "(" + std::to_string(c.first) + "," + std::to_string(c.second) + ")"
               + (out ? "out" : "");
    };
    std::size_t totalAminusB = 0, totalBminusA = 0;
    for (auto& patch : l1)
    {
        auto const pb         = patch->getBox();
        auto const P          = arr(pb);
        auto const inGhostBox = [&](int i, int j) {
            return i >= P[0] - pgw && i <= P[1] + pgw && j >= P[2] - pgw && j <= P[3] + pgw;
        };
        std::set<Cell> A, Araw;
        for (auto const& e : g_log)
            if (e.kind == "post" && e.fineLevel == 1 && e.patch == P)
                for (int i = e.fill[0]; i <= e.fill[1]; ++i)
                    for (int j = e.fill[2]; j <= e.fill[3]; ++j)
                    {
                        Araw.insert({i, j});
                        if (inGhostBox(i, j))
                            A.insert({i, j});
                    }
        // B: the ion updater's level ghost cells; C: the same restricted to the physical
        // domain, the cells the spawn makes particles in. Both from one function.
        auto const updaterCells
            = amr::makeLevelGhostCellsFor<typename T::HLayout>(*patch, neighbors);
        auto const spawnCells = amr::makeLevelGhostCellsFor<typename T::HLayout>(
            *patch, neighbors, amr::physicalDomainClipFor<dim>(*h.hier, l1));
        std::set<Cell> B, C;
        for (int i = P[0] - pgw; i <= P[1] + pgw; ++i)
            for (int j = P[2] - pgw; j <= P[3] + pgw; ++j)
            {
                if (updaterCells.contains(core::Point<int, dim>{i, j}))
                    B.insert({i, j});
                if (spawnCells.contains(core::Point<int, dim>{i, j}))
                    C.insert({i, j});
            }
        EXPECT_EQ(A, C) << "layout " << lay.name << " interp " << T::interp_order << " patch "
                        << str(pb);
        std::vector<Cell> AmB, BmA;
        std::set_difference(A.begin(), A.end(), B.begin(), B.end(), std::back_inserter(AmB));
        std::set_difference(B.begin(), B.end(), A.begin(), A.end(), std::back_inserter(BmA));
        totalAminusB += AmB.size();
        totalBminusA += BmA.size();
        std::string ex1, ex2;
        for (std::size_t k = 0; k < std::min<std::size_t>(6, AmB.size()); ++k)
            ex1 += cellStr(AmB[k]) + " ";
        for (std::size_t k = 0; k < std::min<std::size_t>(6, BmA.size()); ++k)
            ex2 += cellStr(BmA[k]) + " ";
        std::size_t outB = 0;
        for (auto const& c : BmA)
            outB += !lay.periodicX && (c.first < 0 || c.first >= nDom);
        EXPECT_EQ(outB, BmA.size()) << "updater level ghost cells inside the domain not filled";
        EXPECT_TRUE(AmB.empty());
        emit("Q5 layout=" + lay.name + " interp=" + std::to_string(T::interp_order)
             + " pgw=" + std::to_string(pgw) + " patch " + str(pb) + " fillCells(raw, ring "
             + std::to_string(T::MLayout::options.field_ghost_width)
             + ")=" + std::to_string(Araw.size()) + " fillCellsInParticleGhostRing="
             + std::to_string(A.size()) + " updaterLevelGhostCells=" + std::to_string(B.size())
             + " inFillNotUpdater=" + std::to_string(AmB.size()) + " [" + ex1
             + "] inUpdaterNotFill=" + std::to_string(BmA.size()) + " (outside domain "
             + std::to_string(outB) + ") [" + ex2 + "]");
    }
    emit("Q5SUM layout=" + lay.name + " interp=" + std::to_string(T::interp_order)
         + " inFillNotUpdater=" + std::to_string(totalAminusB)
         + " inUpdaterNotFill=" + std::to_string(totalBminusA));
}

// ------------------------------------------------------------------------------------------------
// Q6: bitwise equality of the filled shadow values in ghost nodes shared by two L1 patches
// ------------------------------------------------------------------------------------------------
template<typename T>
void runQ6(Layout const& lay)
{
    auto const& ids = idsFor<T>();
    Ops<T> ops;
    ShadowAlgos<T> algos{ops, ids};
    g_shape          = FieldShape::periodic; // non-trivial bits everywhere
    int const nranks = mpiSize();

    auto h = makeHierarchy(lay.periodicX);
    makeLevel(h, 0, {{0, nCellsL0 - 1, 0, nCellsL0 - 1}}, nranks);
    makeLevel(h, 1, lay.l1, nranks);
    auto& l0 = *h.hier->getPatchLevel(0);
    auto& l1 = *h.hier->getPatchLevel(1);
    allocate(l0, shadowIds(ids));
    allocate(l1, shadowIds(ids));
    for (auto id : shadowIds(ids))
        setAnalytic<T>(l0, id);
    for (auto id : shadowIds(ids))
        setNaN<T>(l1, id);
    algos.fillInit(h, 1);
    algos.fillGhosts(h, 1);

    std::string const base = "q6_" + lay.name + "_np" + std::to_string(nranks);
    {
        std::ofstream f{base + "_rank" + std::to_string(mpiRank()) + ".txt"};
        for (auto& patch : l1)
            for (auto id : shadowIds(ids))
                visitFields<T>(*patch, id, [&](auto& field, auto const& layout) {
                    auto const amrBox = layout.AMRBoxFor(field);
                    core::for_each_point(layout.AMRGhostBoxFor(field), [&](auto const& p) {
                        f << str(patch->getBox()) << " " << mpiRank() << " " << field.name() << " "
                          << p[0] << " " << p[1] << " " << core::isIn(p, amrBox) << " "
                          << std::hexfloat << field(layout.AMRToLocal(p)) << std::defaultfloat
                          << "\n";
                    });
                });
    }
    SAMRAI::tbox::SAMRAI_MPI::getSAMRAIWorld().Barrier();
    if (mpiRank() != 0)
        return;

    struct Entry
    {
        std::string patch;
        int rank;
        bool interior;
        std::string hex;
    };
    std::map<std::tuple<std::string, int, int>, std::vector<Entry>> nodes;
    for (int r = 0; r < nranks; ++r)
    {
        std::ifstream f{base + "_rank" + std::to_string(r) + ".txt"};
        std::string patch, name, hex;
        int rank, i, j, interior;
        while (f >> patch >> rank >> name >> i >> j >> interior >> hex)
            nodes[{name, i, j}].push_back({patch, rank, interior != 0, hex});
    }
    std::map<std::string, std::array<std::size_t, 4>> stats; // compared, mismatch, crossRank, nan
    double maxDiff = 0;
    std::string worst;
    for (auto const& [key, entries] : nodes)
    {
        if (entries.size() < 2)
            continue;
        bool allGhost = true, allInterior = true;
        for (auto const& e : entries)
        {
            allGhost    = allGhost && !e.interior;
            allInterior = allInterior && e.interior;
        }
        auto const cls = allGhost      ? "levelGhost(shared by >=2 patches)"
                         : allInterior ? "interior(overlapping patches)"
                                       : "patchGhost(ghost of one, interior of other)";
        auto& st       = stats[cls];
        for (std::size_t a = 1; a < entries.size(); ++a)
        {
            ++st[0];
            st[2] += entries[a].rank != entries[0].rank;
            if (entries[a].hex != entries[0].hex)
            {
                ++st[1];
                auto const va = std::strtod(entries[a].hex.c_str(), nullptr);
                auto const v0 = std::strtod(entries[0].hex.c_str(), nullptr);
                if (std::isnan(va) || std::isnan(v0))
                    ++st[3];
                else if (std::abs(va - v0) > maxDiff)
                {
                    maxDiff = std::abs(va - v0);
                    worst   = std::get<0>(key) + "@(" + std::to_string(std::get<1>(key)) + ","
                            + std::to_string(std::get<2>(key)) + ") " + entries[0].patch + " vs "
                            + entries[a].patch;
                }
            }
        }
    }
    for (auto const& [cls, st] : stats)
        emit("Q6 layout=" + lay.name + " np=" + std::to_string(nranks) + " " + cls
             + ": nodePairsCompared=" + std::to_string(st[0]) + " bitwiseMismatch="
             + std::to_string(st[1]) + " crossRankPairs=" + std::to_string(st[2])
             + " nanMismatch=" + std::to_string(st[3]));
    emit("Q6 layout=" + lay.name + " np=" + std::to_string(nranks)
         + " maxAbsDiff=" + std::to_string(maxDiff) + (worst.empty() ? "" : " worst=" + worst));
}

// ------------------------------------------------------------------------------------------------
// F5: can a strategy hook READ the shadow (rho, rhoV, Etot, B) over the fill box it is handed?
// The probe wraps the logging magnetic strategy and, after its postprocessRefine (B touch-up),
// reads every shadow component on the fine patch over the fill box (primal directions extended by
// one, so a cell-centred B can be formed from the faces on the fill-box boundary).
// ------------------------------------------------------------------------------------------------
struct ProbeStat
{
    std::size_t values = 0, nan = 0, skipped = 0, outsideGhostBox = 0, unallocated = 0;
    double maxErr = 0;
    std::string worst;
};
using ProbeKey = std::tuple<std::string, std::string, int, int>; // patch box, component, i, j

// nodes skipped as in checkAnalytic: outside the domain without periodicity, or near the seam of
// the non-periodic quadratic test field
bool skipNode(double x, double y, bool periodicX)
{
    double const seam  = 3.0;
    bool const outside = x < 0 || x > L || y < 0 || y > L;
    bool const near    = x < seam || x > L - seam || y < seam || y > L - seam;
    return (!periodicX && outside) || (g_shape == FieldShape::quadratic && near);
}

// fn(group, componentName, field, layout) for every shadow component allocated on the patch;
// missing(group) for an unallocated id
template<typename T, typename Fn, typename Missing>
void forEachShadowComponent(SAMRAI::hier::Patch& patch, Ids const& ids, Fn&& fn, Missing&& missing)
{
    for (auto [id, name] : std::vector<std::pair<int, std::string>>{
             {ids.mB, "B"}, {ids.mRho, "rho"}, {ids.mRhoV, "rhoV"}, {ids.mEtot, "Etot"}})
    {
        if (!patch.checkAllocated(id))
        {
            missing(name);
            continue;
        }
        auto pd = patch.getPatchData(id);
        if (auto d = std::dynamic_pointer_cast<typename T::MVecData>(pd))
        {
            for (std::size_t c = 0; c < 3; ++c)
                fn(name, name + "xyz"[c], d -> grids[c], d -> gridLayout);
        }
        else if (auto d = std::dynamic_pointer_cast<typename T::MFieldData>(pd))
            fn(name, name, d->field, d->gridLayout);
    }
}

template<typename T>
class ShadowProbeStrategy : public SAMRAI::xfer::RefinePatchStrategy
{
public:
    ShadowProbeStrategy(Ids const& ids, int dstRes, bool periodicX,
                        std::shared_ptr<SAMRAI::xfer::RefinePatchStrategy> inner)
        : ids_{ids}
        , dstRes_{dstRes}
        , periodicX_{periodicX}
        , inner_{std::move(inner)}
    {
    }
    void setPhysicalBoundaryConditions(SAMRAI::hier::Patch& p, double const t,
                                       SAMRAI::hier::IntVector const& g) override
    {
        inner_->setPhysicalBoundaryConditions(p, t, g);
    }
    SAMRAI::hier::IntVector getRefineOpStencilWidth(SAMRAI::tbox::Dimension const& d) const override
    {
        return inner_->getRefineOpStencilWidth(d);
    }
    void preprocessRefine(SAMRAI::hier::Patch& fine, SAMRAI::hier::Patch const& coarse,
                          SAMRAI::hier::Box const& box, SAMRAI::hier::IntVector const& r) override
    {
        inner_->preprocessRefine(fine, coarse, box, r);
    }
    void postprocessRefine(SAMRAI::hier::Patch& fine, SAMRAI::hier::Patch const& coarse,
                           SAMRAI::hier::Box const& box, SAMRAI::hier::IntVector const& r) override
    {
        inner_->postprocessRefine(fine, coarse, box, r);
        probe(fine, box);
    }

    std::map<std::string, ProbeStat> stats; // "<frame> <group>"
    std::map<std::string, std::size_t> posts;
    std::map<ProbeKey, double> hookValues; // destination frames only

private:
    void probe(SAMRAI::hier::Patch& fine, SAMRAI::hier::Box const& box)
    {
        bool const temporary    = levelOf(fine) != dstRes_;
        std::string const frame = temporary ? "temporary" : "destination";
        ++posts[frame];
        forEachShadowComponent<T>(
            fine, ids_,
            [&](std::string const& group, std::string const& comp, auto& field,
                auto const& layout) {
                auto& st            = stats[frame + " " + group];
                auto const [dx, dy] = layout.meshSize();
                auto const ghostBox = layout.AMRGhostBoxFor(field);
                auto const c        = layout.centering(field);
                int const di        = c[0] == core::QtyCentering::primal ? 1 : 0;
                int const dj        = c[1] == core::QtyCentering::primal ? 1 : 0;
                for (int i = box.lower(0); i <= box.upper(0) + di; ++i)
                    for (int j = box.lower(1); j <= box.upper(1) + dj; ++j)
                    {
                        core::Point<int, dim> const idx{i, j};
                        if (!core::isIn(idx, ghostBox))
                        {
                            ++st.outsideGhostBox;
                            continue;
                        }
                        auto const pos = layout.fieldNodeCoordinates(field, idx);
                        if (skipNode(pos[0], pos[1], periodicX_))
                        {
                            ++st.skipped;
                            continue;
                        }
                        auto const v = field(layout.AMRToLocal(idx));
                        ++st.values;
                        if (!temporary)
                            hookValues[{str(fine.getBox()), comp, i, j}] = v;
                        if (std::isnan(v))
                        {
                            ++st.nan;
                            continue;
                        }
                        auto const err = std::abs(
                            v - analytic(field.physicalQuantity(), pos[0], pos[1], dx, dy));
                        if (err > st.maxErr)
                        {
                            st.maxErr = err;
                            st.worst  = comp + "@(" + std::to_string(i) + "," + std::to_string(j)
                                       + ") fill " + str(box);
                        }
                    }
            },
            [&](std::string const& group) { ++stats[frame + " " + group].unallocated; });
    }

    Ids ids_;
    int dstRes_;
    bool periodicX_;
    std::shared_ptr<SAMRAI::xfer::RefinePatchStrategy> inner_;
};

template<typename T>
void emitProbe(std::string const& head, ShadowProbeStrategy<T> const& p)
{
    for (auto const& [frame, n] : p.posts)
        emit(head + " frame=" + frame + " postprocessRefine calls=" + std::to_string(n));
    for (auto const& [key, s] : p.stats)
    {
        std::ostringstream o;
        o << head << " " << key << ": values=" << s.values << " nan=" << s.nan
          << " maxErr=" << s.maxErr << " outsideGhostBox=" << s.outsideGhostBox
          << " skipped=" << s.skipped << " unallocated=" << s.unallocated
          << (s.worst.empty() ? "" : " worst=" + s.worst);
        emit(o.str());
    }
}

// hook values (destination frames) vs the values left on the level after fillData: same bits?
template<typename T>
std::string compareHookToFinal(SAMRAI::hier::PatchLevel& level, Ids const& ids,
                               std::map<ProbeKey, double> const& hook)
{
    std::map<std::string, std::shared_ptr<SAMRAI::hier::Patch>> byBox;
    for (auto& patch : level)
        byBox[str(patch->getBox())] = patch;
    std::size_t same = 0, differ = 0;
    std::string firstDiff;
    for (auto const& [key, v] : hook)
    {
        auto const& [boxStr, comp, i, j] = key;
        forEachShadowComponent<T>(
            *byBox.at(boxStr), ids,
            [&](std::string const&, std::string const& c, auto& field, auto const& layout) {
                if (c != comp)
                    return;
                auto const f  = field(layout.AMRToLocal(core::Point<int, dim>{i, j}));
                bool const eq = std::bit_cast<std::uint64_t>(f) == std::bit_cast<std::uint64_t>(v);
                eq ? ++same : ++differ;
                if (!eq && firstDiff.empty())
                    firstDiff = comp + "@(" + std::to_string(i) + "," + std::to_string(j) + ")";
            },
            [](std::string const&) {});
    }
    return "hookVsFinal same=" + std::to_string(same) + " differ=" + std::to_string(differ)
           + (firstDiff.empty() ? "" : " first=" + firstDiff);
}

// call order inside one schedule, consecutive identical events collapsed
void emitSequence(std::string const& head, Ids const& ids, std::size_t maxLines = 60)
{
    std::map<int, std::string> idName{{ids.mB, "B"},
                                      {ids.mRho, "rho"},
                                      {ids.mRhoV, "rhoV"},
                                      {ids.mEtot, "Etot"},
                                      {ids.part, "particles"}};
    std::vector<std::pair<std::string, int>> seq;
    for (auto const& e : g_log)
    {
        std::string tok = e.kind == "refine" ? "refine(" + idName[e.dstId] + ")" : e.kind;
        tok += " fineRes=L" + std::to_string(e.fineLevel) + " patch=" + str(makeBox(e.patch));
        if (e.kind != "refine")
            tok += " fill=" + e.fineBox;
        if (!seq.empty() && seq.back().first == tok)
            ++seq.back().second;
        else
            seq.push_back({tok, 1});
    }
    emit(head + " sequence (" + std::to_string(g_log.size()) + " events)");
    std::size_t n = 0;
    for (auto const& [tok, k] : seq)
    {
        if (n++ >= maxLines)
        {
            emit("    ...");
            break;
        }
        emit("    " + tok + (k > 1 ? " x" + std::to_string(k) : ""));
    }
}

// F5a: L0 -> L1 shadow ghost schedule, the four shadow items together (non-recursive)
template<typename T>
void runF5a(Layout const& lay)
{
    auto const& ids = idsFor<T>();
    Ops<T> ops;
    g_shape = FieldShape::quadratic;
    auto h  = makeHierarchy(lay.periodicX);
    makeLevel(h, 0, {{0, nCellsL0 - 1, 0, nCellsL0 - 1}});
    makeLevel(h, 1, lay.l1);
    auto& l0 = *h.hier->getPatchLevel(0);
    auto& l1 = *h.hier->getPatchLevel(1);
    allocate(l0, shadowIds(ids));
    allocate(l1, shadowIds(ids));
    for (auto id : shadowIds(ids))
    {
        setAnalytic<T>(l0, id);
        setAnalytic<T>(l1, id, /*ghostsToNaN=*/true);
    }
    SAMRAI::xfer::RefineAlgorithm ghost;
    ghost.registerRefine(ids.mB, ids.mB, ids.mB, ops.mB, ops.tfNonOverwrite);
    ghost.registerRefine(ids.mRho, ids.mRho, ids.mRho, ops.mScalar, ops.fNonOverwrite);
    ghost.registerRefine(ids.mRhoV, ids.mRhoV, ids.mRhoV, ops.mVec, ops.tfNonOverwrite);
    ghost.registerRefine(ids.mEtot, ids.mEtot, ids.mEtot, ops.mScalar, ops.fNonOverwrite);
    auto probe = std::make_shared<ShadowProbeStrategy<T>>(ids, 1, lay.periodicX,
                                                          ops.mhdStrategy(ids.mB, "f5a.strat"));

    g_log.clear();
    ghost.createSchedule(h.hier->getPatchLevel(1), 0, h.hier, probe.get())->fillData(0.);

    auto const head = "F5a layout=" + lay.name + " interp=" + std::to_string(T::interp_order);
    emitProbe(head, *probe);
    emit(head + " " + compareHookToFinal<T>(l1, ids, probe->hookValues));
    for (auto [id, name] : std::vector<std::pair<int, std::string>>{
             {ids.mB, "B"}, {ids.mRho, "rho"}, {ids.mRhoV, "rhoV"}, {ids.mEtot, "Etot"}})
        emit(head + " after fillData " + name + " (ghost nodes): "
             + str(checkAnalytic<T>(l1, id, lay.periodicX, /*ghostsOnly=*/true)));
    if (lay.name == "1_min_nesting" || lay.name == "2_abutting_L1_junction")
        emitSequence(head, ids);
}

// F5b: L2 level-ghost particle schedule at buffer b, shadow items co-registered in the same
// RefineAlgorithm; shadow ids allocated on L2 or not
template<typename T>
void runF5b(Layout const& lay, int b, bool shadowOnL2)
{
    auto const& ids = idsFor<T>();
    Ops<T> ops;
    g_shape = FieldShape::quadratic;
    auto h  = makeHierarchy(lay.periodicX);
    makeLevel(h, 0, {{0, nCellsL0 - 1, 0, nCellsL0 - 1}});
    makeLevel(h, 1, lay.l1);
    makeLevel(h, 2, l2Boxes(lay, b));
    auto& l0 = *h.hier->getPatchLevel(0);
    auto& l1 = *h.hier->getPatchLevel(1);
    auto& l2 = *h.hier->getPatchLevel(2);
    allocate(l0, shadowIds(ids));
    allocate(l0, {ids.part}); // empty: src of the particle item in the recursion
    allocate(l1, shadowIds(ids));
    allocate(l1, {ids.part});
    for (auto id : shadowIds(ids))
    {
        setAnalytic<T>(l0, id);
        setAnalytic<T>(l1, id); // L1 shadow ghosts valid, as after the L1 shadow ghost fill
    }
    fillDomainParticles<T>(l1, ids.part);
    allocate(l2, {ids.part});
    if (shadowOnL2)
    {
        allocate(l2, shadowIds(ids));
        for (auto id : shadowIds(ids))
            setNaN<T>(l2, id);
    }

    SAMRAI::xfer::RefineAlgorithm algo;
    algo.registerRefine(ids.part, ids.part, ids.part, ops.pLevelGhostOld);
    algo.registerRefine(ids.mB, ids.mB, ids.mB, ops.mB, ops.tfNonOverwrite);
    algo.registerRefine(ids.mRho, ids.mRho, ids.mRho, ops.mScalar, ops.fNonOverwrite);
    algo.registerRefine(ids.mRhoV, ids.mRhoV, ids.mRhoV, ops.mVec, ops.tfNonOverwrite);
    algo.registerRefine(ids.mEtot, ids.mEtot, ids.mEtot, ops.mScalar, ops.fNonOverwrite);
    auto probe = std::make_shared<ShadowProbeStrategy<T>>(ids, 2, lay.periodicX,
                                                          ops.mhdStrategy(ids.mB, "f5b.strat"));

    auto const head = "F5b layout=" + lay.name + " interp=" + std::to_string(T::interp_order)
                      + " b=" + std::to_string(b)
                      + (shadowOnL2 ? " shadowOnL2=allocated" : " shadowOnL2=absent");
    emit(head + " start");
    g_log.clear();
    algo.createSchedule(std::make_shared<SAMRAI::xfer::PatchLevelBorderFillPattern>(),
                        h.hier->getPatchLevel(2), nullptr, 1, h.hier, probe.get())
        ->fillData(0.);
    auto const s = summarize();
    emit(head + " ran: deepestCoarse=L" + std::to_string(s.deepestCoarse)
         + " refineFromL0=" + std::to_string(s.nRefineFromL0) + "/" + std::to_string(s.nRefine)
         + " | L2 levelGhostOld " + str(countParticles<T>(l2, ids.part, true, lay.periodicX)));
    emitProbe(head, *probe);
    emit(head + " shadow allocated on L2 after fillData: "
         + std::string(l2.checkAllocated(ids.mB) ? "yes" : "no"));
    if (shadowOnL2)
    {
        emit(head + " " + compareHookToFinal<T>(l2, ids, probe->hookValues));
        emit(head + " after fillData B (L2 ghost nodes): "
             + str(checkAnalytic<T>(l2, ids.mB, lay.periodicX, true)));
    }
    emitSequence(head, ids, 200);
}
} // namespace

// ================================================================================================

TEST(CouplingShadowFeasibility, Q1_shadowFilledFromMHDLevelBelow)
{
    for (auto const& lay : layouts())
    {
        runQ1<Types<1>>(lay, "a=b=4(WENOZ)");
        runQ1<Types<2>>(lay, "a=b=4(WENOZ)");
        runQ1<Types<3>>(lay, "a=b=4(WENOZ)");
        runQ1<Types<2, MHDOpts::ReconstructionType::Constant>>(lay, "a=2(Constant)");
    }
}

TEST(CouplingShadowFeasibility, Q2Q3_hybridL1toL2Recursion)
{
    for (auto const& lay : layouts())
    {
        runQ2Q3<Types<1>>(lay);
        runQ2Q3<Types<2>>(lay);
        runQ2Q3<Types<3>>(lay);
    }
}

TEST(CouplingShadowFeasibility, Q2_verboseLogAtDefaultBuffer)
{
    auto const lay = layouts()[0];
    runL1toL2<Types<2>>(lay, 1, L0Mirror::analyticFields, true,
                        {"fieldsGhost.B", "particles.levelGhostOld"}, true);
}

TEST(CouplingShadowFeasibility, Q4_regridShadow)
{
    runQ4<Types<1>>(false);
    runQ4<Types<1>>(true);
    runQ4<Types<2>>(false);
    runQ4<Types<2>>(true);
}


TEST(CouplingShadowFeasibility, F2_spawnIntoRecursionFrame)
{
    for (auto const& lay : layouts())
    {
        auto run = [&](auto tag, int b, bool spawn) {
            using T   = decltype(tag);
            auto rows = runL1toL2<T>(lay, b, L0Mirror::nanFields, false,
                                     {"particles.levelGhostOld"}, false, spawn);
            std::set<std::string> frames;
            for (auto const& e : g_log)
                frames.insert(e.tag + " " + e.kind + " fineRes=L" + std::to_string(e.fineLevel)
                              + " coarseRes=L" + std::to_string(e.coarseLevel)
                              + " fine.getPatchLevelNumber()=" + std::to_string(e.fineLn)
                              + " coarse.getPatchLevelNumber()=" + std::to_string(e.coarseLn));
            for (auto const& r : rows)
                emit("F2 layout=" + lay.name + " interp=" + std::to_string(T::interp_order)
                     + " b=" + std::to_string(b) + (spawn ? " spawnInRecursion" : " splitOnly")
                     + " | " + r.extra);
            if (lay.name == "1_min_nesting" && spawn)
                for (auto const& f : frames)
                    emit("  frame: " + f);
        };
        run(Types<2>{}, 1, false);
        run(Types<2>{}, 1, true);
        run(Types<3>{}, 1, false);
        run(Types<3>{}, 1, true);
        run(Types<2>{}, 3, false);
    }
}

TEST(CouplingShadowFeasibility, F1_regridAfterRestriction)
{
    runQ4<Types<1>>(true, true);
    runQ4<Types<2>>(true, true);
}

// exit (3): no hybrid data on L0. Expected to crash; run one at a time with
// GTEST_ALSO_RUN_DISABLED_TESTS=1 GTEST_FILTER=*Exit3_<name>* and record the
// failure.
TEST(CouplingShadowFeasibility, DISABLED_Exit3_fieldsGhostB)
{
    runL1toL2<Types<2>>(layouts()[0], 1, L0Mirror::none, false, {"fieldsGhost.B"}, true);
}
TEST(CouplingShadowFeasibility, DISABLED_Exit3_fieldsInitE)
{
    runL1toL2<Types<2>>(layouts()[0], 1, L0Mirror::none, false, {"fieldsInit.E"}, true);
}
TEST(CouplingShadowFeasibility, DISABLED_Exit3_particlesLevelGhost)
{
    runL1toL2<Types<2>>(layouts()[0], 1, L0Mirror::none, false, {"particles.levelGhostOld"}, true);
}
TEST(CouplingShadowFeasibility, DISABLED_Exit3_particlesInterior)
{
    runL1toL2<Types<2>>(layouts()[0], 1, L0Mirror::none, false, {"particles.interior"}, true);
}


TEST(CouplingShadowFeasibility, Q5_levelGhostCellSets)
{
    for (auto const& lay : layouts())
    {
        runQ5<Types<1>>(lay);
        runQ5<Types<2>>(lay);
        runQ5<Types<3>>(lay);
    }
}

// run with mpirun -n 1 and -n 2; FEAS_EXPECT_NP asserts the size actually launched
TEST(CouplingShadowFeasibility, Q6_sharedGhostBitwise)
{
    if (auto const* np = std::getenv("FEAS_EXPECT_NP"))
    {
        ASSERT_EQ(mpiSize(), std::atoi(np));
    }
    emit("Q6 MPI size = " + std::to_string(mpiSize()));
    auto const all = layouts();
    runQ6<Types<2>>(all[1]); // abutting
    runQ6<Types<2>>(all[4]); // overlapping
}

TEST(CouplingShadowFeasibility, F5a_hookReadsShadowGhostFill)
{
    for (auto const& lay : layouts())
        runF5a<Types<2>>(lay);
}

TEST(CouplingShadowFeasibility, F5b_hookReadsShadowInRecursion_allocatedOnL2)
{
    runF5b<Types<2>>(layouts()[0], 1, true);
    runF5b<Types<2>>(layouts()[1], 1, true);
}

TEST(CouplingShadowFeasibility, F5b_hookReadsShadowInRecursion_absentOnL2)
{
    runF5b<Types<2>>(layouts()[0], 1, false);
}

int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    SAMRAI::tbox::SAMRAI_MPI::init(&argc, &argv);
    SAMRAI::tbox::SAMRAIManager::initialize();
    SAMRAI::tbox::SAMRAIManager::startup();
    int const result = RUN_ALL_TESTS();
    SAMRAI::tbox::SAMRAIManager::shutdown();
    SAMRAI::tbox::SAMRAIManager::finalize();
    SAMRAI::tbox::SAMRAI_MPI::finalize();
    return result;
}
