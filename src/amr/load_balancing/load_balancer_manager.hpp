#ifndef PHARE_LOAD_BALANCER_MANAGER_HPP
#define PHARE_LOAD_BALANCER_MANAGER_HPP

#include "initializer/data_provider.hpp"
#include "load_balancer_estimator.hpp"

#include "amr/samrai.hpp"

#include <SAMRAI/hier/PatchLevel.h>
#include <SAMRAI/pdat/CellVariable.h>

#include <algorithm>
#include <memory>
#include <vector>

namespace PHARE::amr
{


template<std::size_t dim>
class LoadBalancerManager
{
public:
    LoadBalancerManager(PHARE::initializer::PHAREDict const& dict)
        : dim_{SAMRAI::tbox::Dimension{dim}}
        , loadBalancerVar_{std::make_shared<SAMRAI::pdat::CellVariable<double>>(
              dim_, "LoadBalancerVariable")}
        , variableDatabase_{SamraiLifeCycle::getDatabase()}
        , context_{variableDatabase_->getContext("default")}
        , id_{variableDatabase_->registerVariableAndContext(loadBalancerVar_, context_,
                                                            SAMRAI::hier::IntVector::getZero(dim_))}
        , maxLevelNumber_{dict["simulation"]["AMR"]["max_nbr_levels"].template to<int>()}
        , loadBalancerEstimators_(maxLevelNumber_) {};

    ~LoadBalancerManager() { variableDatabase_->removeVariable("LoadBalancerVariable"); };

    int getId() const { return id_; }

    void addLoadBalancerEstimator(int const iLevel_min, int const iLevel_max,
                                  std::shared_ptr<amr::LoadBalancerEstimator> lbe);

    void setLoadBalancer(std::shared_ptr<SAMRAI::mesh::CascadePartitioner> loadBalancer)
    {
        loadBalancer_ = loadBalancer;

        // Without a workload SAMRAI balances the number of cells. With one it balances twice at
        // each regrid, first the cells then the workload: when all cells weigh the same, the
        // second pass only cuts slivers off patches that were balanced within the tolerance.
        // The workload is for all levels or none: SAMRAI cannot exempt the coarse levels.
        if (std::ranges::any_of(loadBalancerEstimators_,
                                [](auto const& lbe) { return lbe && !lbe->isUniform(); }))
            loadBalancer_->setWorkloadPatchDataIndex(id_);
    }

    void allocate(SAMRAI::hier::Patch& patch, double const allocateTime);

    void estimate(SAMRAI::hier::PatchLevel& level,
                  PHARE::solver::IPhysicalModel<PHARE::amr::SAMRAI_Types>& model);


private:
    SAMRAI::tbox::Dimension dim_;
    std::shared_ptr<SAMRAI::pdat::CellVariable<double>> loadBalancerVar_;
    SAMRAI::hier::VariableDatabase* variableDatabase_;
    std::shared_ptr<SAMRAI::hier::VariableContext> context_;
    int const id_;
    int const maxLevelNumber_;
    std::vector<std::shared_ptr<amr::LoadBalancerEstimator>> loadBalancerEstimators_;
    std::shared_ptr<SAMRAI::mesh::CascadePartitioner> loadBalancer_;
};




template<std::size_t dim>
void LoadBalancerManager<dim>::addLoadBalancerEstimator(
    int const iLevel_min, int const iLevel_max, std::shared_ptr<amr::LoadBalancerEstimator> lbe)
{
    for (auto ilevel = iLevel_min; ilevel <= iLevel_max; ++ilevel)
    {
        loadBalancerEstimators_[ilevel] = lbe;
    }
}




template<std::size_t dim>
void LoadBalancerManager<dim>::allocate(SAMRAI::hier::Patch& patch, double const allocateTime)
{
    patch.allocatePatchData(id_, allocateTime);
}



template<std::size_t dim>
void LoadBalancerManager<dim>::estimate(
    SAMRAI::hier::PatchLevel& level, PHARE::solver::IPhysicalModel<PHARE::amr::SAMRAI_Types>& model)
{
    if (auto lbe = loadBalancerEstimators_[level.getLevelNumber()])
        lbe->estimate(level, model);
}


} // namespace PHARE::amr


#endif
