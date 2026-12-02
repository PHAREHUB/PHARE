#ifndef PHARE_TEST_AMR_HIERARCHY_FIXTURES_HPP
#define PHARE_TEST_AMR_HIERARCHY_FIXTURES_HPP

#include "phare_solver.hpp"
#include "amr/types/amr_types.hpp"

#include "tests/initializer/init_functions.hpp"
#include "tests/amr/messengers/test_hybrid_hybrid_messenger_strategy.hpp"
#include "tests/amr/messengers/test_integrator_strat.hpp"
#include "tests/amr/messengers/test_messenger_tag_strategy.hpp"
#include "tests/amr/test_solver.hpp"

#include <cstddef>
#include <memory>
#include <optional>
#include <string>

template<std::size_t dim>
auto initFunction()
{
    return PHARE::initializer::InitFunction<dim>{makeSharedPtr<dim>()};
}

template<std::size_t dim>
void setPopulation(PHARE::initializer::PHAREDict& dict, std::string const& popKey,
                   std::string const& name, std::size_t const seed, int const ppc)
{
    auto& pop   = dict["ions"][popKey];
    pop["name"] = name;
    pop["mass"] = 1.;

    auto& init                = pop["particle_initializer"];
    init["name"]              = std::string{"maxwellian"};
    init["nbr_part_per_cell"] = ppc;
    init["charge"]            = -1.;
    init["basis"]             = std::string{"cartesian"};
    init["init"]["seed"]      = std::optional<std::size_t>(seed);
    for (auto const* key : {"density", "bulk_velocity_x", "bulk_velocity_y", "bulk_velocity_z",
                            "thermal_velocity_x", "thermal_velocity_y", "thermal_velocity_z"})
        init[key] = initFunction<dim>();
}

template<std::size_t dim>
PHARE::initializer::PHAREDict createDict(int const ppc = 100)
{
    PHARE::initializer::PHAREDict dict;
    dict["ions"]["nbrPopulations"] = std::size_t{2};
    setPopulation<dim>(dict, "pop0", "protons", /*seed*/ 1337, ppc);
    setPopulation<dim>(dict, "pop1", "alpha", /*seed*/ 7113, ppc);

    auto& em               = dict["electromag"];
    em["name"]             = std::string{"EM"};
    em["electric"]["name"] = std::string{"E"};
    em["magnetic"]["name"] = std::string{"B"};

    auto& bInit = em["magnetic"]["initializer"];
    for (auto const* component : {"x_component", "y_component", "z_component"})
        bInit[component] = initFunction<dim>();

    auto& closure   = dict["electrons"]["pressure_closure"];
    closure["name"] = std::string{"isothermal"};
    closure["Te"]   = 0.12;

    return dict;
}

class BasicHierarchy
{
public:
    BasicHierarchy(
        int const ratio, short unsigned const dimension,
        SAMRAI::mesh::StandardTagAndInitStrategy* tagStrat,
        std::shared_ptr<SAMRAI::algs::TimeRefinementLevelStrategy> const& integratorStrat,
        std::string const& inputConfigFile, int ppc = 100)
        : inputDatabase_{SAMRAI::tbox::InputManager::getManager()->parseInputFile(inputConfigFile)}
        , patchHierarchyDatabase_{inputDatabase_->getDatabase("PatchHierarchy")}
        , dimension_{dimension}
        , gridGeometry_{std::make_shared<SAMRAI::geom::CartesianGridGeometry>(
              dimension_, "cartesian", inputDatabase_->getDatabase("CartesianGridGeometry"))}
        , hierarchy_{std::make_shared<SAMRAI::hier::PatchHierarchy>("PatchHierarchy", gridGeometry_,
                                                                    patchHierarchyDatabase_)}
        , loadBalancer_{std::make_shared<SAMRAI::mesh::TreeLoadBalancer>(
              dimension_, "LoadBalancer", inputDatabase_->getDatabase("LoadBalancer"))}
        , standardTag_{std::make_shared<SAMRAI::mesh::StandardTagAndInitialize>(
              "StandardTagAndInitialize", tagStrat,
              inputDatabase_->getDatabase("StandardTagAndInitialize"))}
        , clustering_{std::make_shared<SAMRAI::mesh::BergerRigoutsos>(
              dimension_, inputDatabase_->getDatabaseWithDefault(
                              "BergerRigoutsos", std::shared_ptr<SAMRAI::tbox::Database>()))}
        , gridding{std::make_shared<SAMRAI::mesh::GriddingAlgorithm>(
              hierarchy_, "GriddingAlgorithm", inputDatabase_->getDatabase("GriddingAlgorithm"),
              standardTag_, clustering_, loadBalancer_)}
        , integrator{std::make_shared<SAMRAI::algs::TimeRefinementIntegrator>(
              "TimeRefinementIntegrator", inputDatabase_->getDatabase("TimeRefinementIntegrator"),
              hierarchy_, integratorStrat, gridding)}
    {
        integrator->initializeHierarchy();
    }

    SAMRAI::hier::PatchHierarchy& getHierarchy() { return *hierarchy_; }
    auto& hierarchy() { return hierarchy_; }

private:
    std::shared_ptr<SAMRAI::tbox::Database> inputDatabase_;
    std::shared_ptr<SAMRAI::tbox::Database> patchHierarchyDatabase_;
    SAMRAI::tbox::Dimension dimension_;
    std::shared_ptr<SAMRAI::geom::CartesianGridGeometry> gridGeometry_;
    std::shared_ptr<SAMRAI::hier::PatchHierarchy> hierarchy_;
    std::shared_ptr<SAMRAI::mesh::TreeLoadBalancer> loadBalancer_;
    std::shared_ptr<SAMRAI::mesh::StandardTagAndInitialize> standardTag_;
    std::shared_ptr<SAMRAI::mesh::BergerRigoutsos> clustering_;

public:
    std::shared_ptr<SAMRAI::mesh::GriddingAlgorithm> gridding;
    std::shared_ptr<SAMRAI::algs::TimeRefinementIntegrator> integrator;
};

template<auto opts>
struct AfullHybridBasicHierarchy
{
    auto static constexpr dim = opts.dimension;

    using Phare_solver_Types = PHARE::solver::PHARE_Types<opts>;
    using HybridModelT       = Phare_solver_Types::Hybrid::Model_t;
    using ResourcesManagerT  = HybridModelT::resources_manager_type;

    int const firstHybLevel{0};
    int const ratio{2};

    using HybridHybridT = PHARE::amr::test::TestHybridHybridMessengerStrategy<
        HybridModelT, typename Phare_solver_Types::Hybrid::RefinementParams_t>;

    AfullHybridBasicHierarchy(std::string const& inputConfigFile, int ppc = 100)
        : dict{createDict<dim>(ppc)}
    {
        hybridModel->resourcesManager->registerResources(*hybridModel);
        solver->registerResources(*hybridModel);
        tagStrat   = std::make_shared<TagStrategy<HybridModelT>>(hybridModel, solver, messenger);
        integrator = std::make_shared<TestIntegratorStrat>();
        basicHierarchy = std::make_shared<BasicHierarchy>(ratio, dim, tagStrat.get(), integrator,
                                                          inputConfigFile);
    }

    PHARE::initializer::PHAREDict dict;

    std::shared_ptr<ResourcesManagerT> resourcesManagerHybrid{
        std::make_shared<ResourcesManagerT>()};
    std::shared_ptr<HybridModelT> hybridModel{
        std::make_shared<HybridModelT>(dict, resourcesManagerHybrid)};

    // the messenger owns the strategy, kept here to look inside it
    std::unique_ptr<HybridHybridT> strategy_{std::make_unique<HybridHybridT>(
        hybridModel->resourcesManager, hybridModel->boundaryManager, firstHybLevel)};
    HybridHybridT* strategy = strategy_.get();
    std::shared_ptr<HybridMessenger<HybridModelT>> messenger{
        std::make_shared<HybridMessenger<HybridModelT>>(std::move(strategy_))};

    // not SolverPPC: nothing here advances, see test_solver.hpp
    using Solver_t = PHARE::amr::test::TestSolver<HybridModelT, SAMRAI_Types>;
    std::shared_ptr<Solver_t> solver{std::make_shared<Solver_t>()};

    std::shared_ptr<TagStrategy<HybridModelT>> tagStrat;
    std::shared_ptr<TestIntegratorStrat> integrator;
    std::shared_ptr<BasicHierarchy> basicHierarchy;
};

#endif /*PHARE_TEST_AMR_HIERARCHY_FIXTURES_HPP*/
