
#ifndef PHARE_LOAD_BALANCER_HYBRID_STRATEGY_HPP
#define PHARE_LOAD_BALANCER_HYBRID_STRATEGY_HPP

#include <SAMRAI/hier/PatchLevel.h>

#include "amr/physical_models/physical_model.hpp"
#include "amr/types/amr_types.hpp"



namespace PHARE::amr
{
template<typename Model>
class LoadBalancerStrategy
{
    using amr_types = Model::amr_types;
    using level_t   = amr_types::level_t;

public:
    virtual ~LoadBalancerStrategy() {}

    // whether every cell of a level weighs the same, i.e. the load is the number of cells
    virtual bool isUniform() const { return false; }

    virtual void compute(level_t& level, PHARE::solver::IPhysicalModel<amr_types>& model) = 0;
};


} // namespace PHARE::amr

#endif
