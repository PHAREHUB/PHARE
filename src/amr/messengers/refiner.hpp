#ifndef PHARE_REFINER_HPP
#define PHARE_REFINER_HPP

#include "communicator.hpp"

#include "amr/messengers/field_border_sum.hpp"
#include "amr/messengers/field_operate_transaction.hpp"
#include "core/utilities/array.hpp"
#include "core/data/field/field_traits.hpp"

#include <map>
#include <memory>
#include <string>
#include <stdexcept>
#include <type_traits>


namespace PHARE::amr
{

enum class RefinerType {
    GhostField,
    InitField,
    InitInteriorPart,
    LevelBorderField,
    LevelBorderParticles,
    PatchGhostField,
    PatchFieldBorderSum,
    PatchVecFieldBorderSum,
    PatchTensorFieldBorderSum,
    PatchIonPopBorderSum, // particle density (Field) and flux (VecField) of a population
    PatchVecFieldBorderMax,
    ExteriorGhostParticles
};


// border sums add up the deposits on the ghost box nodes shared by the patches of a level, see
// BorderSumRefiner
constexpr bool isBorderSum(RefinerType const type)
{
    return type == RefinerType::PatchFieldBorderSum or type == RefinerType::PatchVecFieldBorderSum
           or type == RefinerType::PatchTensorFieldBorderSum
           or type == RefinerType::PatchIonPopBorderSum;
}



/** One item of a multi-item Refiner. told/tnew are only used when timeOp is set. */
struct RefineItem
{
    std::string dst, src;
    std::string told{}, tnew{};
    std::shared_ptr<SAMRAI::hier::RefineOperator> refineOp;
    std::shared_ptr<SAMRAI::hier::TimeInterpolateOperator> timeOp  = nullptr;
    std::shared_ptr<SAMRAI::xfer::VariableFillPattern> fillPattern = nullptr;
};



template<typename ResourcesManager, RefinerType Type>
class Refiner : private Communicator<RefinerTypes, ResourcesManager::dimension>
{
    using FieldData_t = ResourcesManager::UserField_t::patch_data_type;

    using SetMaxOp = core::SetMax<typename FieldData_t::value_type>;

    // hard coded rank cause there's no real tensorfields that use this code yet
    using TensorFieldData_t = ResourcesManager::template UserTensorField_t<2>::patch_data_type;
    using VecFieldData_t    = ResourcesManager::template UserTensorField_t<1>::patch_data_type;

    std::shared_ptr<SAMRAI::xfer::RefinePatchStrategy> patchStrat_ = nullptr;

private:
    // builds (does not store) the schedule for this Refiner's Type on the given level
    std::shared_ptr<SAMRAI::xfer::RefineSchedule>
    makeSchedule_(std::shared_ptr<SAMRAI::hier::PatchHierarchy> const& hierarchy,
                  std::shared_ptr<SAMRAI::hier::PatchLevel> const& level,
                  std::unique_ptr<SAMRAI::xfer::RefineAlgorithm> const& algo) const
    {
        auto const levelNumber = level->getLevelNumber();

        // for GhostField we need schedules that take on the level where there is an
        // overlap (there is always for patches lying inside the level) and goes to
        // coarser level where there is not (patch lying on the level border) Create a
        // communication schedule that communicates data within a single level and
        // interpolates data from coarser hierarchy levels where needed.

        // Data will be communicated from the interiors of the source data on the given
        // level to the interiors and ghosts of destination data on the same level where
        // those sources and destinations overlap. Where they do not overlap,
        // data will be interpolated from source data on coarser levels in the patch
        // hierarchy. Data is time interpolated between old and new sources on coarser
        // levels when and where time interpolation is needed and copied from the source
        // components on the patch level into the destination components otherwise. Note
        // that the next coarser level number must correspond to a level in the
        // hierarchy that represents a region of coarser index space than the
        // destination level. Note that the schedule remains valid as long as the levels
        // involved in its creation do not change; thus, it can be used for multiple
        // data communication cycles.
        if constexpr (Type == RefinerType::GhostField)
        {
            return algo->createSchedule(level, level->getNextCoarserHierarchyLevelNumber(),
                                        hierarchy, patchStrat_.get());
        }

        else if constexpr (Type == RefinerType::PatchGhostField)
        {
            return algo->createSchedule(level, patchStrat_.get());
        }


        // sets each node of the overlaps to the max of the copies the patches hold
        else if constexpr (Type == RefinerType::PatchVecFieldBorderMax)
        {
            return algo->createSchedule(
                level, patchStrat_.get(),
                std::make_shared<FieldBorderOpTransactionFactory<VecFieldData_t, SetMaxOp>>());
        }

        // this createSchedule overload is used to initialize fields.
        // note that here we must take that createsSchedule() overload and put nullptr
        // as src since we want to take from coarser level everywhere. using the
        // createSchedule overload that takes level, next_coarser_level only would
        // result in interior ghost nodes to be filled with interior of neighbor patches
        // but there is nothing there.
        else if constexpr (Type == RefinerType::InitField)
        {
            return algo->createSchedule(level, nullptr, levelNumber - 1, hierarchy,
                                        patchStrat_.get());
        }


        // here we create the schedule that will intialize the particles that lie within
        // the interior of the patches (no ghost, no coarse to fine). We take almost the
        // same overload as for fields above but the version that takes a
        // PatchLevelFillPattern. Here the PatchLevelInteriorFillPattern is used because
        // we want to fill particles only within the interior of the patches of the
        // level. The reason is that filling the their ghost regions with refined
        // particles would not ensure the ghosts to be clones of neighbor patches
        // particles if the splitting from coarser levels is not deterministic.
        else if constexpr (Type == RefinerType::InitInteriorPart)
        {
            return algo->createSchedule(
                std::make_shared<SAMRAI::xfer::PatchLevelInteriorFillPattern>(), level, nullptr,
                levelNumber - 1, hierarchy, patchStrat_.get());
        }


        // this will fill ghosts on level border only (i.e. not patch ghost nodes)
        // it is not used at the moment but would be useful if the moment ghosts
        // are filled on level border (see Note in hybhyb)
        else if constexpr (Type == RefinerType::LevelBorderField)
        {
            return algo->createSchedule(
                std::make_shared<SAMRAI::xfer::PatchLevelBorderFillPattern>(), level,
                level->getNextCoarserHierarchyLevelNumber(), hierarchy, patchStrat_.get());
        }


        // here we create a schedule that will refine particles from coarser level and
        // put them into the level coarse to fine boundary. These are the
        // levelGhostParticlesOld particles. we thus take the same createSchedule
        // overload as above but pass it a PatchLevelBorderFillPattern.
        else if constexpr (Type == RefinerType::LevelBorderParticles)
        {
            return algo->createSchedule(
                std::make_shared<SAMRAI::xfer::PatchLevelBorderFillPattern>(), level, nullptr,
                levelNumber - 1, hierarchy, patchStrat_.get());
        }


        else if constexpr (Type == RefinerType::ExteriorGhostParticles)
        {
            return algo->createSchedule(level, patchStrat_.get());
        }

        else
        {
            throw std::runtime_error("No Schedule for RefinerType");
        }
    }


public:
    void registerLevel(std::shared_ptr<SAMRAI::hier::PatchHierarchy> const& hierarchy,
                       std::shared_ptr<SAMRAI::hier::PatchLevel> const& level)
    {
        auto levelNumber = level->getLevelNumber();

        for (auto& algo : this->algos)
            this->add(algo, makeSchedule_(hierarchy, level, algo), levelNumber);
    }


    /** @brief builds the schedules for the level, fills once and discards them. */
    void fillTransient(std::shared_ptr<SAMRAI::hier::PatchHierarchy> const& hierarchy,
                       std::shared_ptr<SAMRAI::hier::PatchLevel> const& level,
                       double const fillTime) const
    {
        if (this->algos.size() == 0)
            throw std::runtime_error("Algorithms are not configured");

        for (auto const& algo : this->algos)
            makeSchedule_(hierarchy, level, algo)->fillData(fillTime);
    }


    void removeLevel(int const levelNumber)
    {
        Communicator<RefinerTypes, ResourcesManager::dimension>::removeLevel(levelNumber);
    }


    void regrid(std::shared_ptr<SAMRAI::hier::PatchHierarchy> const& hierarchy,
                int const levelNumber, std::shared_ptr<SAMRAI::hier::PatchLevel> const& oldLevel,
                double const initDataTime)
    {
        for (auto& algo : this->algos)
        {
            auto const& level = hierarchy->getPatchLevel(levelNumber);

            if constexpr (Type == RefinerType::InitInteriorPart)
            {
                auto schedule = algo->createSchedule(
                    std::make_shared<SAMRAI::xfer::PatchLevelInteriorFillPattern>(), level,
                    oldLevel, level->getNextCoarserHierarchyLevelNumber(), hierarchy,
                    patchStrat_.get());
                schedule->fillData(initDataTime);
            }
            else
            {
                auto schedule = algo->createSchedule(level, oldLevel,
                                                     level->getNextCoarserHierarchyLevelNumber(),
                                                     hierarchy, patchStrat_.get());
                schedule->fillData(initDataTime);
            }
        }
    }


    void fill(int const levelNumber, double const initDataTime) const
    {
        if (this->algos.size() == 0)
            throw std::runtime_error("Algorithms are not configured");

        for (auto const& algo : this->algos)
            this->findSchedule(algo, levelNumber)->fillData(initDataTime);
    }

    template<typename VecFieldT>
    void fill(VecFieldT& vec, int const levelNumber, double const fillTime)
    {
        for (auto const& algo : this->algos)
            this->findSchedule(algo, levelNumber)->fillData(fillTime);
    }




    /**
     * @brief creates a Refiner for a scalar quantity with time refinement
     */
    Refiner(std::string const& ghost, std::string const& model, std::string const& oldModel,
            std::shared_ptr<ResourcesManager> const& rm,
            std::shared_ptr<SAMRAI::hier::RefineOperator> refineOp,
            std ::shared_ptr<SAMRAI::hier::TimeInterpolateOperator> timeOp,
            std::shared_ptr<SAMRAI::xfer::VariableFillPattern> variableFillPattern = nullptr,
            std::shared_ptr<SAMRAI::xfer::RefinePatchStrategy> patchStrat          = nullptr)
    {
        constexpr auto dimension = ResourcesManager::dimension;

        patchStrat_ = patchStrat;

        register_time_interpolated_resource( //
            rm, ghost, ghost, oldModel, model, refineOp, timeOp, variableFillPattern);
    }




    Refiner(std::string const& dst, std::string const& src,
            std::shared_ptr<ResourcesManager> const& rm,
            std::shared_ptr<SAMRAI::hier::RefineOperator> refineOp,
            std::shared_ptr<SAMRAI::xfer::VariableFillPattern> fillPattern = nullptr,
            std::shared_ptr<SAMRAI::xfer::RefinePatchStrategy> patchStrat  = nullptr)
    {
        patchStrat_ = patchStrat;

        auto&& [idDst, idSrc] = rm->getIDsList(dst, src);
        this->add_algorithm()->registerRefine(idDst, idSrc, idDst, refineOp, fillPattern);
    }



    /**
     * @brief creates a Refiner with a single algorithm holding all the given items, so that they
     * are filled by one schedule. Items of different centerings have different factory types
     * (centered_factory.hpp), so SAMRAI does not give one the overlaps of another.
     */
    Refiner(std::vector<RefineItem> const& items, std::shared_ptr<ResourcesManager> const& rm,
            std::shared_ptr<SAMRAI::xfer::RefinePatchStrategy> patchStrat = nullptr)
    {
        patchStrat_ = patchStrat;

        auto& algo = this->add_algorithm();
        for (auto const& item : items)
        {
            if (item.timeOp)
            {
                auto&& [idDst, idSrc, idTold, idTnew]
                    = rm->getIDsList(item.dst, item.src, item.told, item.tnew);
                algo->registerRefine(idDst, idSrc, idTold, idTnew, idDst, item.refineOp,
                                     item.timeOp, item.fillPattern);
            }
            else
            {
                auto&& [idDst, idSrc] = rm->getIDsList(item.dst, item.src);
                algo->registerRefine(idDst, idSrc, idDst, item.refineOp, item.fillPattern);
            }
        }
    }



    /**
     * @brief This overload of makeRefiner creates a Refiner for communication from one
     * scalar quantity to itself without time interpolation.
     */
    Refiner(std::string const& name, std::shared_ptr<ResourcesManager> const& rm,
            std::shared_ptr<SAMRAI::hier::RefineOperator> refineOp)
        : Refiner{name, name, rm, refineOp}
    {
    }



    auto& register_resource(auto& rm, auto& dst, auto& src, auto& scratch, auto&&... args)
    {
        auto&& [idDst, idSrc, idScrtch] = rm->getIDsList(dst, src, scratch);
        this->add_algorithm()->registerRefine(idDst, idSrc, idScrtch, args...);
        return *this;
    }


    auto& register_time_interpolated_resource(auto& rm, auto& dst, auto& src, auto& told,
                                              auto& tnew, auto&&... args)
    {
        auto&& [idDst, idSrc, idTold, idTnew] = rm->getIDsList(dst, src, told, tnew);
        this->add_algorithm()->registerRefine(idDst, idSrc, idTold, idTnew, idDst, args...);
        return *this;
    }


    auto& register_vector_field(auto& rm, auto& dst, auto& src, auto& refOp, auto& fillPat)
    {
        return (*this)
            .register_resource(rm, dst.xName, src.xName, dst.xName, refOp, fillPat)
            .register_resource(rm, dst.yName, src.yName, dst.yName, refOp, fillPat)
            .register_resource(rm, dst.zName, src.zName, dst.zName, refOp, fillPat);
    }


    auto& register_time_interpolated_vector_field(auto& rm, auto& dst, auto& src, auto& told,
                                                  auto& tnew, auto&&... args)
    {
        return (*this)
            .register_time_interpolated_resource(rm, dst.xName, src.xName, told.xName, tnew.xName,
                                                 args...)
            .register_time_interpolated_resource(rm, dst.yName, src.yName, told.yName, tnew.yName,
                                                 args...)
            .register_time_interpolated_resource(rm, dst.zName, src.zName, told.zName, tnew.zName,
                                                 args...);
    }
};




/** @brief Refiner of a border sum (field_border_sum.hpp), for population moments: per level, a
 * schedule whose transactions store the contributions to the ghost box nodes shared by the
 * patches, and the BorderSums that adds them up once the schedule has run.
 */
template<typename ResourcesManager, RefinerType Type>
class BorderSumRefiner
{
    static_assert(isBorderSum(Type));

    using FieldData_t       = ResourcesManager::UserField_t::patch_data_type;
    using VecFieldData_t    = ResourcesManager::template UserTensorField_t<1>::patch_data_type;
    using TensorFieldData_t = ResourcesManager::template UserTensorField_t<2>::patch_data_type;
    // the PatchData types the schedule sums, see FieldBorderSumTransactionFactory
    using Factory_t = std::conditional_t<
        Type == RefinerType::PatchIonPopBorderSum,
        FieldBorderSumTransactionFactory<FieldData_t, VecFieldData_t>,
        std::conditional_t<Type == RefinerType::PatchTensorFieldBorderSum,
                           FieldBorderSumTransactionFactory<TensorFieldData_t>,
                           std::conditional_t<Type == RefinerType::PatchVecFieldBorderSum,
                                              FieldBorderSumTransactionFactory<VecFieldData_t>,
                                              FieldBorderSumTransactionFactory<FieldData_t>>>>;

    struct LevelSum
    {
        std::shared_ptr<SAMRAI::hier::PatchLevel> level;
        std::shared_ptr<SAMRAI::xfer::RefineSchedule> schedule;
        std::shared_ptr<Factory_t> sums;

        void fill(double const fillTime) const
        {
            schedule->fillData(fillTime);
            sums->fold(*level);
        }
    };

    LevelSum makeLevelSum_(std::shared_ptr<SAMRAI::hier::PatchLevel> level) const
    {
        auto sums     = std::make_shared<Factory_t>();
        auto schedule = algo_->createSchedule(level, patchStrat_.get(), sums);
        sums->finalize(*level);
        return {std::move(level), std::move(schedule), std::move(sums)};
    }

    std::unique_ptr<SAMRAI::xfer::RefineAlgorithm> algo_
        = std::make_unique<SAMRAI::xfer::RefineAlgorithm>();
    std::shared_ptr<SAMRAI::xfer::RefinePatchStrategy> patchStrat_;
    std::map<int, LevelSum> levels_;

public:
    BorderSumRefiner(std::string const& dst, std::string const& src,
                     std::shared_ptr<ResourcesManager> const& rm,
                     std::shared_ptr<SAMRAI::hier::RefineOperator> refineOp,
                     std::shared_ptr<SAMRAI::xfer::VariableFillPattern> fillPattern = nullptr,
                     std::shared_ptr<SAMRAI::xfer::RefinePatchStrategy> patchStrat  = nullptr)
        : BorderSumRefiner{
              {{.dst = dst, .src = src, .refineOp = refineOp, .fillPattern = fillPattern}},
              rm,
              patchStrat}
    {
    }

    // all the items summed by one schedule
    BorderSumRefiner(std::vector<RefineItem> const& items,
                     std::shared_ptr<ResourcesManager> const& rm,
                     std::shared_ptr<SAMRAI::xfer::RefinePatchStrategy> patchStrat = nullptr)
        : patchStrat_{patchStrat}
    {
        for (auto const& item : items)
        {
            auto&& [idDst, idSrc] = rm->getIDsList(item.dst, item.src);
            algo_->registerRefine(idDst, idSrc, idDst, item.refineOp, item.fillPattern);
        }
    }

    void registerLevel(std::shared_ptr<SAMRAI::hier::PatchHierarchy> const& /*hierarchy*/,
                       std::shared_ptr<SAMRAI::hier::PatchLevel> const& level)
    {
        levels_.insert_or_assign(level->getLevelNumber(), makeLevelSum_(level));
    }

    void removeLevel(int const levelNumber) { levels_.erase(levelNumber); }

    // a new level gets its border sum from registerLevel, nothing comes from the level it replaces
    void regrid(std::shared_ptr<SAMRAI::hier::PatchHierarchy> const& /*hierarchy*/,
                int const /*levelNumber*/,
                std::shared_ptr<SAMRAI::hier::PatchLevel> const& /*oldLevel*/,
                double const /*initDataTime*/)
    {
        throw std::runtime_error("BorderSumRefiner: border sums are not regridded");
    }

    void fill(int const levelNumber, double const fillTime) const
    {
        levels_.at(levelNumber).fill(fillTime);
    }

    // builds the schedule for the level, fills once and discards it
    void fillTransient(std::shared_ptr<SAMRAI::hier::PatchHierarchy> const& /*hierarchy*/,
                       std::shared_ptr<SAMRAI::hier::PatchLevel> const& level,
                       double const fillTime) const
    {
        makeLevelSum_(level).fill(fillTime);
    }
};


} // namespace PHARE::amr

#endif
