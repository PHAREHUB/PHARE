#ifndef PHARE_TEST_SIMULATOR_PER_TEST_HPP
#define PHARE_TEST_SIMULATOR_PER_TEST_HPP

#include "phare_solver.hpp"
#include "simulator/simulator_def.hpp"

#include "simulator/simulator.hpp"
#include "initializer/python_data_provider.hpp"

#include "gtest/gtest.h"

using SimOpts = PHARE::SimOpts;

namespace
{
using PHARE::has_hybrid_v;
using PHARE::has_mhd_v;
namespace MHDOpts = PHARE::MHDOpts;

static_assert(has_hybrid_v<SimOpts{}> && !has_mhd_v<SimOpts{}>); // 3-field

static constexpr SimOpts coupledO2{2,
                                   1,
                                   4,
                                   MHDOpts::MHDOrder::O2,
                                   MHDOpts::ReconstructionType::WENOZ,
                                   MHDOpts::SlopeLimiterType::None,
                                   MHDOpts::RiemannSolverType::Rusanov}; // 7-field
static constexpr SimOpts mhdO2{2,
                               0,
                               0,
                               MHDOpts::MHDOrder::O2,
                               MHDOpts::ReconstructionType::WENOZ,
                               MHDOpts::SlopeLimiterType::None,
                               MHDOpts::RiemannSolverType::Rusanov}; // 5-field
static constexpr SimOpts mhdO4{2,
                               0,
                               0,
                               MHDOpts::MHDOrder::O4,
                               MHDOpts::ReconstructionType::WENOZ,
                               MHDOpts::SlopeLimiterType::None,
                               MHDOpts::RiemannSolverType::Rusanov};

static_assert(has_hybrid_v<coupledO2> && has_mhd_v<coupledO2>);
static_assert(!has_hybrid_v<mhdO2> && has_mhd_v<mhdO2>);
static_assert(!has_hybrid_v<mhdO4> && has_mhd_v<mhdO4>);
static_assert(coupledO2.mhd_axes_consistent() && mhdO2.mhd_axes_consistent()
              && mhdO4.mhd_axes_consistent());
static_assert(SimOpts{}.mhd_axes_consistent());
} // namespace

struct __attribute__((visibility("hidden"))) StaticIntepreter
{
    static inline std::shared_ptr<PHARE::initializer::PythonDataProvider> input{nullptr};

    static StaticIntepreter& INSTANCE()
    {
        static StaticIntepreter i;
        return i;
    }
};


template<std::size_t _dim>
struct HierarchyMaker
{
    HierarchyMaker(PHARE::initializer::PHAREDict& dict)
        : hierarchy{std::make_shared<PHARE::amr::DimHierarchy<_dim>>(dict)}
    {
    }
    std::shared_ptr<PHARE::amr::Hierarchy> hierarchy;
};



// Bool-specialized selectors: naming PHARETypes::Hybrid::Model_t (or ::MHD::Model_t) at class
// scope unconditionally would force instantiation of the disabled model's empty stack — same
// trap solved for Simulator itself via HybridSimState/MHDSimState.
template<auto opts, bool enabled = PHARE::has_hybrid_v<opts>>
struct HybridModelSelector
{
    using type = void;
};
template<auto opts>
struct HybridModelSelector<opts, true>
{
    using type = PHARE::solver::PHARE_Types<opts>::Hybrid::Model_t;
};

template<auto opts, bool enabled = PHARE::has_mhd_v<opts>>
struct MHDModelSelector
{
    using type = void;
};
template<auto opts>
struct MHDModelSelector<opts, true>
{
    using type = PHARE::solver::PHARE_Types<opts>::MHD::Model_t;
};

template<auto opts>
struct SimulatorTestParam : private HierarchyMaker<opts.dimension>, public PHARE::Simulator<opts>
{
    static constexpr std::size_t dim = opts.dimension;

    using Simulator   = PHARE::Simulator<opts>;
    using PHARETypes  = PHARE::solver::PHARE_Types<opts>;
    using Hierarchy   = PHARE::amr::Hierarchy;
    using HybridModel = HybridModelSelector<opts>::type;
    using MHDModel    = MHDModelSelector<opts>::type;
    using HierarchyMaker<dim>::hierarchy;
    using Simulator::integrator_;

    auto& dict(std::string job_py)
    {
        auto& input = StaticIntepreter::INSTANCE().input;
        if (!input)
        {
            input = std::make_shared<PHARE::initializer::PythonDataProvider>(job_py);
            input->read();
        }
        SAMRAI::hier::VariableDatabase::getDatabase();
        return PHARE::initializer::PHAREDictHandler::INSTANCE().dict();
    }

    SimulatorTestParam(std::string job_py = "job")
        : HierarchyMaker<dim>{dict(job_py)}
        , Simulator{this->hierarchy}
    {
        Simulator::setup(dict(job_py));
        Simulator::initialize();
    }

    void reset_dman() { Simulator::reset_dman(); }
};


template<typename SimulatorParam>
struct SimulatorTest : public ::testing::Test
{
};

using Simulators = testing::Types<SimulatorTestParam<SimOpts{1, 1, 2}>>;
TYPED_TEST_SUITE(SimulatorTest, Simulators);


template<std::size_t dim, std::size_t interp, std::size_t... nbRefinedParts>
using SimulatorTestParams
    = testing::Types<SimulatorTestParam<SimOpts{dim, interp, nbRefinedParts}>...>;

// one set per dim/interp so each test binary instantiates only a few simulators
//  to prevent OOM when compiling, all permutations of a dim in a single source file can
//  exceed CI memory limits, see tests/diagnostic/CMakeLists.txt
template<std::size_t dim, std::size_t interp>
struct SimulatorPermutations;

// clang-format off
template<> struct SimulatorPermutations<1, 1> { using type = SimulatorTestParams<1, 1, 2, 3>; };
template<> struct SimulatorPermutations<1, 2> { using type = SimulatorTestParams<1, 2, 2, 3, 4>; };
template<> struct SimulatorPermutations<1, 3> { using type = SimulatorTestParams<1, 3, 2, 3, 4, 5>; };

template<> struct SimulatorPermutations<2, 1> { using type = SimulatorTestParams<2, 1, 4, 5, 8, 9>; };
template<> struct SimulatorPermutations<2, 2> { using type = SimulatorTestParams<2, 2, 4, 5, 8, 9, 16>; };
template<> struct SimulatorPermutations<2, 3> { using type = SimulatorTestParams<2, 3, 4, 5, 8, 25>; };

template<> struct SimulatorPermutations<3, 1> { using type = SimulatorTestParams<3, 1, 6>; };
template<> struct SimulatorPermutations<3, 2> { using type = SimulatorTestParams<3, 2, 6>; };
template<> struct SimulatorPermutations<3, 3> { using type = SimulatorTestParams<3, 3, 6>; };
// clang-format on


#endif /* PHARE_TEST_SIMULATOR_PER_TEST_H */
