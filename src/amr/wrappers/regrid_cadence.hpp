#ifndef PHARE_AMR_REGRID_CADENCE_HPP
#define PHARE_AMR_REGRID_CADENCE_HPP

// EXPERIMENT (issue #1439): wraps SAMRAI's GriddingAlgorithm to decide, at each regrid offer
// of the TimeRefinementIntegrator, whether to regrid, from which level, or to skip.
// Driven by environment variables so that one build serves every variant; default = master.
//   PHARE_REGRID_MODE   stock (default) | never | every | auto
//   PHARE_REGRID_N      every: rebuild level j+1 every N steps of level j (dt_j = dt0 / 4^j)
//   PHARE_REGRID_MARGIN auto: regrid when a tagged level-j cell is closer than this many
//                       level-j cells to the edge of level j+1 (default 1)
//   PHARE_REGRID_WASTE  auto: also regrid when level j+1 covers more than WASTE times the cells
//                       a fresh regrid would need (tags grown by tag_buffer); 0 = off (default)
//   PHARE_REGRID_PERSIST auto: 1 = trigger only on a cell found tagged within the margin at two
//                       consecutive probes of its level (filters threshold flicker); 0 = off
//                       (default)
//   PHARE_REGRID_ATTACH  auto: 1 = an edge tag counts only if another tag lies within tag_buffer
//                       of it (isolated noise cells ignored); 0 = off
//   Isolated noise tags are removed by the tag filter (PHARE_TAG_FILTER, tag_filter.hpp) before
//   both this probe and SAMRAI see them, so the probe decides on the tags SAMRAI will refine.
//   Tags of level j+1 that it can't refine (too close to level j's edge) trigger a regrid
//   rooted at j ("ratchet"), so that level j grows first.
//   PHARE_REGRID_COST   auto: 1 = replaces WASTE by a cost balance: rebuild level j+1 when the
//                       time lost to its cells beyond what a fresh regrid would give, summed
//                       since its last rebuild, exceeds the time one regrid rooted at j takes.
//                       Both are timed on rank 0 and broadcast, so all ranks decide the same
//   PHARE_REGRID_LOG    CSV file written by rank 0, one line per offer (turns the probe on in
//                       every mode, so stock can be measured too)

#include "phare_mpi.hpp" // IWYU pragma: keep

#include <SAMRAI/hier/BoxContainer.h>
#include <SAMRAI/hier/PatchHierarchy.h>
#include <SAMRAI/hier/PatchLevel.h>
#include <SAMRAI/hier/VariableDatabase.h>
#include <SAMRAI/mesh/GriddingAlgorithm.h>
#include <SAMRAI/mesh/GriddingAlgorithmStrategy.h>
#include <SAMRAI/mesh/StandardTagAndInitStrategy.h>
#include <SAMRAI/pdat/CellData.h>
#include <SAMRAI/pdat/CellVariable.h>
#include <SAMRAI/tbox/SAMRAI_MPI.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <stdexcept>
#include <iomanip>
#include <memory>
#include <string>
#include <vector>

namespace PHARE::amr
{
class RegridCadenceGridding : public SAMRAI::mesh::GriddingAlgorithmStrategy
{
    using Clock = std::chrono::steady_clock;

    static std::string env_(char const* name, std::string const& dflt)
    {
        auto const* v = std::getenv(name);
        return v ? std::string{v} : dflt;
    }

    struct LevelProbe
    {
        long tags = 0, outside = 0, near = 0, need = 0, unnest = 0, persist = 0, att = 0, uatt = 0,
             ain  = 0;
        long fine = 0; // level j+1 cells / r^dim
        long rdim = 1; // r^dim, level j+1 cells per level-j cell
    };

public:
    RegridCadenceGridding(std::shared_ptr<SAMRAI::mesh::GriddingAlgorithm> gridding,
                          std::shared_ptr<SAMRAI::hier::PatchHierarchy> hierarchy,
                          SAMRAI::mesh::StandardTagAndInitStrategy* tagger, double dt0,
                          int tagBuffer)
        : gridding_{gridding}
        , hierarchy_{hierarchy}
        , tagger_{tagger}
        , dt0_{dt0}
        , tagBuffer_{tagBuffer}
        , mode_{env_("PHARE_REGRID_MODE", "stock")}
        , N_{std::stoi(env_("PHARE_REGRID_N", "2"))}
        , margin_{std::stoi(env_("PHARE_REGRID_MARGIN", "1"))}
        , waste_{std::stod(env_("PHARE_REGRID_WASTE", "0"))}
        , persist_{env_("PHARE_REGRID_PERSIST", "0") == "1"}
        , attach_{env_("PHARE_REGRID_ATTACH", "0") == "1"}
        , cost_{env_("PHARE_REGRID_COST", "0") == "1"}
        , logPath_{env_("PHARE_REGRID_LOG", "")}
        , lastRegrid_(hierarchy->getMaxNumberOfLevels(), 0.)
        , wasteRef_(hierarchy->getMaxNumberOfLevels(), 0.)
        , fresh_(hierarchy->getMaxNumberOfLevels(), 1)
        , resetPrev_(hierarchy->getMaxNumberOfLevels(), 1)
        , lost_(hierarchy->getMaxNumberOfLevels(), 0.)
        , lastProbe_(hierarchy->getMaxNumberOfLevels(), -1.)
        , regridCost_(hierarchy->getMaxNumberOfLevels(), 0.)
    {
        // every rank must take the same branches: check the settings agree
        {
            double h[2]
                = {static_cast<double>(
                       std::hash<std::string>{}(
                           mode_ + "|" + std::to_string(N_) + "|" + std::to_string(margin_) + "|"
                           + std::to_string(waste_) + "|" + (logPath_.empty() ? "0" : "1")
                           + (persist_ ? "p" : "") + (attach_ ? "a" : "") + (cost_ ? "c" : ""))
                       % 1000003),
                   0.};
            h[1] = -h[0];
            SAMRAI::tbox::SAMRAI_MPI::getSAMRAIWorld().AllReduce(h, 2, MPI_MAX);
            if (h[0] != -h[1])
                throw std::runtime_error("PHARE_REGRID_* differ between MPI ranks");
        }
        auto const dim = hierarchy->getDim();
        auto* vardb    = SAMRAI::hier::VariableDatabase::getDatabase();
        auto var  = std::make_shared<SAMRAI::pdat::CellVariable<int>>(dim, "RegridCadenceTags", 1);
        tagIdx_   = vardb->registerVariableAndContext(var, vardb->getContext("RegridCadence"),
                                                      SAMRAI::hier::IntVector::getZero(dim));
        auto prev = std::make_shared<SAMRAI::pdat::CellVariable<int>>(dim, "RegridCadencePrev", 1);
        prevIdx_  = vardb->registerVariableAndContext(prev, vardb->getContext("RegridCadence"),
                                                      SAMRAI::hier::IntVector::getZero(dim));
        if (rank_() == 0 and !logPath_.empty())
        {
            log_.open(logPath_);
            log_ << "t,offer,root,probe_s,regrid_s";
            for (int j = 0; j < hierarchy->getMaxNumberOfLevels() - 1; ++j)
                log_ << ",tags" << j << ",out" << j << ",near" << j << ",need" << j << ",fine" << j
                     << ",unnest" << j << ",pers" << j << ",att" << j << ",uatt" << j << ",ain"
                     << j;
            log_ << ",finest,why,w";
            for (int j = 0; j < hierarchy->getMaxNumberOfLevels() - 1; ++j)
                log_ << ",lost" << j << ",C" << j;
            log_ << "\n";
        }
    }

    void makeCoarsestLevel(double const level_time) override
    {
        gridding_->makeCoarsestLevel(level_time);
    }

    void makeFinerLevel(int const tag_buffer, bool const initial_cycle, int const cycle,
                        double const level_time, double const regrid_start_time) override
    {
        auto const t0 = Clock::now();
        auto const ln = hierarchy_->getFinestLevelNumber();
        gridding_->makeFinerLevel(tag_buffer, initial_cycle, cycle, level_time, regrid_start_time);
        // first guess of a regrid's cost at that level, until one is measured: building the
        // level from scratch also loads particles, so it errs on the safe side (fewer regrids)
        if (cost_ and hierarchy_->getFinestLevelNumber() > ln and regridCost_[ln] == 0)
            regridCost_[ln] = std::chrono::duration<double>(Clock::now() - t0).count();
        for (auto& t : lastRegrid_)
            t = level_time;
    }

    void regridAllFinerLevels(int const level_number, std::vector<int> const& tag_buffer,
                              int const cycle, double const level_time,
                              std::vector<double> const& regrid_start_time,
                              bool const level_is_coarsest_to_sync) override
    {
        bool const probing = mode_ == "auto" or !logPath_.empty();
        auto const finest  = hierarchy_->getFinestLevelNumber();
        auto const maxLvl  = hierarchy_->getMaxNumberOfLevels();

        std::vector<LevelProbe> probes(maxLvl);
        auto const t0 = Clock::now();
        if (cost_)
            measureCosts_(level_number, level_time, t0);
        if (probing)
            for (int j = level_number; j <= finest and j < maxLvl - 1; ++j)
                probes[j] = probe_(j, level_time);
        double const probe_s = std::chrono::duration<double>(Clock::now() - t0).count();

        // fine/need right after a rebuild is the reference for the waste trigger
        if (probing)
            for (int j = level_number; j < finest and j < maxLvl - 1; ++j)
                if (fresh_[j] and probes[j].need > 0)
                {
                    wasteRef_[j] = static_cast<double>(probes[j].fine) / probes[j].need;
                    fresh_[j]    = 0;
                }

        // time lost to level j+1's cells beyond what a fresh regrid would give, since its last
        // rebuild: signed so that probe noise cancels, floored at 0 so that credit can't pile up
        if (cost_)
            for (int j = level_number; j < finest and j < maxLvl - 1; ++j)
            {
                auto const& p = probes[j];
                if (wasteRef_[j] > 0 and lastProbe_[j] >= 0)
                {
                    double const excess   = (p.fine - wasteRef_[j] * p.need) * p.rdim; // cells
                    double const substeps = substeps_(j + 1) * (level_time - lastProbe_[j]) / dt0_;
                    lost_[j] = std::max(0., lost_[j] + excess * substeps * secondsPerCellStep_);
                }
                lastProbe_[j] = level_time;
            }

        int root = -1;
        int why  = 0; // bits of the trigger that fired: edge, ratchet, no tags, waste, cost
        if (mode_ == "stock")
            root = level_number;
        else if (mode_ == "every")
        {
            for (int j = level_number; j <= finest and j < maxLvl - 1 and root < 0; ++j)
            {
                double const dtj = dt0_ / std::pow(4., j);
                if (level_time - lastRegrid_[j] >= N_ * dtj * (1. - 1e-6))
                    root = j;
            }
        }
        else if (mode_ == "auto")
        {
            for (int j = level_number; j <= finest and j < maxLvl - 1 and root < 0; ++j)
            {
                auto const& p     = probes[j];
                bool const hasFin = j < finest;
                bool const wasted = waste_ > 0 and !fresh_[j] and p.need > 0
                                    and p.fine > waste_ * wasteRef_[j] * p.need;
                bool const edge = attach_ ? p.att > 0 : persist_ ? p.persist > 0 : p.near > 0;
                // level j+1 can't grow into level j's nesting zone unless level j grows first
                auto const& q      = probes[j + 1];
                long const unn     = attach_ ? q.uatt : q.unnest;
                bool const ratchet = j + 1 <= finest and j + 1 < maxLvl - 1 and unn > 0;
                bool const costly  = cost_ and regridCost_[j] > 0 and lost_[j] >= regridCost_[j];
                bool const need
                    = hasFin ? (edge or ratchet or p.tags == 0 or wasted or costly) : p.tags > 0;
                if (need)
                {
                    root = j;
                    why  = edge | ratchet << 1 | (p.tags == 0) << 2 | wasted << 3 | costly << 4;
                }
            }
        }
        // "never": root stays -1

        auto const t1 = Clock::now();
        if (root >= 0)
        {
            gridding_->regridAllFinerLevels(root, tag_buffer, cycle, level_time, regrid_start_time,
                                            level_is_coarsest_to_sync);
            for (int j = root; j < maxLvl; ++j)
            {
                lastRegrid_[j] = level_time;
                fresh_[j]      = 1;
                resetPrev_[j]  = 1;
            }
        }
        double const regrid_s = std::chrono::duration<double>(Clock::now() - t1).count();
        auto const lostBefore = lost_;
        if (cost_)
        {
            if (root >= 0)
            {
                // rank 0's value is broadcast at the next offer; x 1.25 for the cost outside the
                // call (new level's first substeps, schedules): 17-30 % on Harris runs
                if (rank_() == 0)
                {
                    auto& C        = regridCost_[root];
                    double const c = 1.25 * regrid_s;
                    C              = C > 0 ? 0.8 * C + 0.2 * c : c;
                }
                for (int j = root; j < maxLvl; ++j)
                {
                    lost_[j]      = 0;
                    lastProbe_[j] = level_time;
                }
            }
            spentSince_ += probe_s + regrid_s;
        }

        if (log_.is_open())
        {
            log_ << std::setprecision(10) << level_time << "," << level_number << "," << root << ","
                 << probe_s << "," << regrid_s;
            for (int j = 0; j < maxLvl - 1; ++j)
                log_ << "," << probes[j].tags << "," << probes[j].outside << "," << probes[j].near
                     << "," << probes[j].need << "," << probes[j].fine << "," << probes[j].unnest
                     << "," << probes[j].persist << "," << probes[j].att << "," << probes[j].uatt
                     << "," << probes[j].ain;
            log_ << "," << hierarchy_->getFinestLevelNumber() << "," << why << ","
                 << secondsPerCellStep_;
            for (int j = 0; j < maxLvl - 1; ++j)
                log_ << "," << lostBefore[j] << "," << regridCost_[j];
            log_ << "\n";
            log_.flush();
        }
    }

    std::shared_ptr<SAMRAI::mesh::TagAndInitializeStrategy>
    getTagAndInitializeStrategy() const override
    {
        return gridding_->getTagAndInitializeStrategy();
    }

    std::shared_ptr<SAMRAI::hier::PatchHierarchy> getPatchHierarchy() const override
    {
        return gridding_->getPatchHierarchy();
    }

private:
    static int rank_() { return SAMRAI::tbox::SAMRAI_MPI::getSAMRAIWorld().getRank(); }

    // substeps of level k per level-0 step: a finer level's dt is its coarser level's / r^2
    double substeps_(int const k) const
    {
        double s = 1;
        for (int i = 1; i <= k; ++i)
        {
            auto const r = hierarchy_->getRatioToCoarserLevel(i)[0];
            s *= r * r;
        }
        return s;
    }

    // At each level-0 offer, rank 0 measures the wall time per cell-substep since the previous
    // one (regrids and probes excluded), then broadcasts it with its regrid costs, so that every
    // rank takes the same decisions
    void measureCosts_(int const level_number, double const time, Clock::time_point const now)
    {
        auto const maxLvl = hierarchy_->getMaxNumberOfLevels();
        if (level_number == 0)
        {
            double cellSteps = 0; // per level-0 step, all levels
            for (int k = 0; k <= hierarchy_->getFinestLevelNumber(); ++k)
                cellSteps += hierarchy_->getPatchLevel(k)->getGlobalNumberOfCells() * substeps_(k);
            if (rank_() == 0 and lastL0Time_ >= 0 and time > lastL0Time_)
            {
                double const wall
                    = std::chrono::duration<double>(now - lastL0Wall_).count() - spentSince_;
                double const sample = wall / (cellSteps * (time - lastL0Time_) / dt0_);
                secondsPerCellStep_
                    = secondsPerCellStep_ > 0 ? 0.9 * secondsPerCellStep_ + 0.1 * sample : sample;
            }
            lastL0Wall_ = now;
            lastL0Time_ = time;
            spentSince_ = 0;
        }
        std::vector<double> buf(1 + maxLvl);
        buf[0] = secondsPerCellStep_;
        std::copy(regridCost_.begin(), regridCost_.end(), buf.begin() + 1);
        SAMRAI::tbox::SAMRAI_MPI::getSAMRAIWorld().Bcast(buf.data(), static_cast<int>(buf.size()),
                                                         MPI_DOUBLE, 0);
        secondsPerCellStep_ = buf[0];
        std::copy(buf.begin() + 1, buf.end(), regridCost_.begin());
    }

    // Tags level j with PHARE's own tagger into a scratch variable, then counts, over all ranks:
    // tagged cells, those outside level j+1, those within margin_ of its edge (or outside), the
    // cells a fresh regrid would need (tags grown by tag_buffer), and level j+1's size.
    LevelProbe probe_(int const j, double const time)
    {
        using namespace SAMRAI;
        auto const dim = hierarchy_->getDim();
        auto level     = hierarchy_->getPatchLevel(j);
        bool hasFiner  = j < hierarchy_->getFinestLevelNumber();

        // adds the periodic images of level-j boxes, so that tests see across periodic edges
        auto addImages = [&](hier::BoxContainer& boxes) {
            auto const shift
                = hierarchy_->getGridGeometry()->getPeriodicShift(level->getRatioToLevelZero());
            int const nd = dim.getValue();
            hier::BoxContainer images;
            int n3 = 1;
            for (int d = 0; d < nd; ++d)
                n3 *= 3;
            for (int code = 0; code < n3; ++code)
            {
                hier::IntVector sh{dim, 0};
                bool ok = true, zero = true;
                for (int d = 0, c = code; d < nd; ++d, c /= 3)
                {
                    int const k = c % 3 - 1;
                    ok          = ok and (k == 0 or shift[d] != 0);
                    zero        = zero and k == 0;
                    sh[d]       = k * shift[d];
                }
                if (ok and !zero)
                    for (auto b : boxes)
                    {
                        b.shift(sh);
                        images.pushBack(b);
                    }
            }
            for (auto const& b : images)
                boxes.pushBack(b);
        };

        hier::BoxContainer fine; // level j+1 boxes in level-j index space, unordered
        LevelProbe p;
        if (hasFiner)
        {
            auto finer       = hierarchy_->getPatchLevel(j + 1);
            auto const ratio = finer->getRatioToCoarserLevel();
            for (auto const& b : finer->getBoxes())
                fine.pushBack(b);
            fine.coarsen(ratio);
            addImages(fine);
            long r = 1;
            for (int d = 0; d < dim.getValue(); ++d)
                r *= ratio[d];
            p.fine = static_cast<long>(finer->getGlobalNumberOfCells()) / r;
            p.rdim = r;
        }
        hier::BoxContainer domain;
        for (auto const& b : level->getPhysicalDomain(hier::BlockId(0)))
            domain.pushBack(b);
        // tags closer than the nesting buffer to the edge of level j can't be refined: SAMRAI
        // drops them, so they must not trigger a regrid
        hier::BoxContainer periodicDomain{domain}; // grown by margin_ in periodic directions
        {
            auto const shift
                = hierarchy_->getGridGeometry()->getPeriodicShift(level->getRatioToLevelZero());
            hier::IntVector g{dim, 0};
            for (int d = 0; d < dim.getValue(); ++d)
                g[d] = shift[d] != 0 ? margin_ : 0;
            periodicDomain.grow(g);
        }
        hier::BoxContainer levelBoxes;
        for (auto const& b : level->getBoxes())
            levelBoxes.pushBack(b);
        hier::BoxContainer levelTree{levelBoxes}; // + periodic images, for neighbour lookups
        addImages(levelTree);
        levelTree.makeTree(hierarchy_->getGridGeometry().get());
        hier::BoxContainer fineTree{fine};
        if (hasFiner)
            fineTree.makeTree(hierarchy_->getGridGeometry().get());
        hier::IntVector const nb{dim, j > 0 ? hierarchy_->getProperNestingBuffer(j) : 0};

        level->allocatePatchData(tagIdx_, time);
        for (auto& patch : *level)
            std::dynamic_pointer_cast<pdat::CellData<int>>(patch->getPatchData(tagIdx_))->fill(0);
        tagger_->applyGradientDetector(hierarchy_, j, time, tagIdx_, false, false);

        // last probe's tagged cells within the margin; new patches (level j rebuilt) start empty,
        // and so does every patch once level j+1 has been rebuilt
        for (auto& patch : *level)
            if (!patch->checkAllocated(prevIdx_) or resetPrev_[j])
            {
                if (!patch->checkAllocated(prevIdx_))
                    patch->allocatePatchData(prevIdx_, time);
                std::dynamic_pointer_cast<pdat::CellData<int>>(patch->getPatchData(prevIdx_))
                    ->fill(0);
            }
        resetPrev_[j] = 0;

        hier::IntVector const m{dim, margin_};
        hier::IntVector const tb{dim, tagBuffer_};
        double counts[9] = {};
        for (auto& patch : *level)
        {
            auto const& box = patch->getBox();
            auto pd = std::dynamic_pointer_cast<pdat::CellData<int>>(patch->getPatchData(tagIdx_));
            auto* tag = pd->getPointer();
            auto* prv
                = std::dynamic_pointer_cast<pdat::CellData<int>>(patch->getPatchData(prevIdx_))
                      ->getPointer();

            // mask: 0 inside and away from the edge, 1 within margin of the edge, 2 outside,
            // 3 too close to the edge of level j to be refined
            std::vector<char> mask(box.size(), 0);
            std::vector<char> grown(box.size(), 0);
            auto mark = [&](hier::BoxContainer const& boxes, std::vector<char>& v, char val) {
                for (auto const& b : boxes)
                {
                    auto ib = b * box;
                    for (auto it = ib.begin(), end = ib.end(); it != end; ++it)
                        v[box.offset(*it)] = std::max(v[box.offset(*it)], val);
                }
            };
            if (hasFiner)
            {
                hier::BoxContainer compl_{hier::Box::grow(box, m)};
                compl_.intersectBoxes(periodicDomain);
                compl_.removeIntersections(fine);
                hier::BoxContainer near{compl_};
                near.grow(m);
                mark(near, mask, 1);
                mark(compl_, mask, 2);
            }
            if (j > 0)
            {
                hier::BoxContainer outsideJ{hier::Box::grow(box, nb)};
                outsideJ.intersectBoxes(domain);
                outsideJ.removeIntersections(levelBoxes);
                outsideJ.grow(nb);
                mark(outsideJ, mask, 3);
            }
            // another tag within tag_buffer (insideFine: one inside level j+1); a neighbour in
            // another patch of level j may be tagged (not seen here), so it counts
            auto attached = [&](hier::Index const& c, bool insideFine) {
                hier::Box const nbh{hier::Box::grow(hier::Box(c, c, box.getBlockId()), tb)};
                for (auto it = nbh.begin(), end = nbh.end(); it != end; ++it)
                {
                    if (*it == c)
                        continue;
                    if (box.contains(*it))
                    {
                        auto const o = box.offset(*it);
                        if (tag[o] == 1 and (!insideFine or mask[o] == 0))
                            return true;
                    }
                    else
                    {
                        hier::Box const n{*it, *it, box.getBlockId()};
                        if (levelTree.hasOverlap(n) and (!insideFine or fineTree.hasOverlap(n)))
                            return true;
                    }
                }
                return false;
            };
            hier::BoxContainer tagGrown; // cells within tag_buffer of a tag
            for (auto it = box.begin(), end = box.end(); it != end; ++it)
            {
                auto const o       = box.offset(*it);
                bool const wasNear = prv[o] == 1;
                prv[o]             = 0;
                if (tag[o] != 1)
                    continue;
                if (mask[o] == 3)
                {
                    ++counts[4];
                    counts[7] += attached(*it, false);
                    continue;
                }
                ++counts[0];
                counts[1] += mask[o] == 2;
                counts[2] += mask[o] >= 1;
                if (mask[o] >= 1)
                {
                    counts[6] += attached(*it, false);
                    counts[8] += hasFiner and attached(*it, true);
                    counts[5] += wasNear;
                    prv[o] = 1;
                }
                tagGrown.pushBack(hier::Box::grow(hier::Box(*it, *it, box.getBlockId()), tb));
            }
            mark(tagGrown, grown, 1);
            for (auto g : grown)
                counts[3] += g;
        }
        level->deallocatePatchData(tagIdx_);

        tbox::SAMRAI_MPI::getSAMRAIWorld().AllReduce(counts, 9, MPI_SUM);
        p.tags    = static_cast<long>(counts[0]);
        p.outside = static_cast<long>(counts[1]);
        p.near    = static_cast<long>(counts[2]);
        p.need    = static_cast<long>(counts[3]);
        p.unnest  = static_cast<long>(counts[4]);
        p.persist = static_cast<long>(counts[5]);
        p.att     = static_cast<long>(counts[6]);
        p.uatt    = static_cast<long>(counts[7]);
        p.ain     = static_cast<long>(counts[8]);
        return p;
    }

    std::shared_ptr<SAMRAI::mesh::GriddingAlgorithm> gridding_;
    std::shared_ptr<SAMRAI::hier::PatchHierarchy> hierarchy_;
    SAMRAI::mesh::StandardTagAndInitStrategy* tagger_;
    double const dt0_;
    int const tagBuffer_;
    std::string const mode_;
    int const N_;
    int const margin_;
    double const waste_;
    bool const persist_;
    bool const attach_;
    bool const cost_;
    std::string const logPath_;
    std::vector<double> lastRegrid_;
    std::vector<double> wasteRef_;
    std::vector<char> fresh_;
    std::vector<char> resetPrev_;
    std::vector<double> lost_;       // seconds lost to level j+1's excess cells since its rebuild
    std::vector<double> lastProbe_;  // simulation time of level j's last probe
    std::vector<double> regridCost_; // seconds per regrid rooted at j, smoothed
    double secondsPerCellStep_ = 0;  // wall seconds per cell per substep, smoothed
    Clock::time_point lastL0Wall_;
    double lastL0Time_ = -1;
    double spentSince_ = 0; // probe and regrid seconds since the last level-0 offer
    int tagIdx_        = -1;
    int prevIdx_       = -1;
    std::ofstream log_;
};
} // namespace PHARE::amr

#endif
