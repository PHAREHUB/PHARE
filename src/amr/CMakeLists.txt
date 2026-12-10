cmake_minimum_required (VERSION 3.20.1)
project(phare_amr)

set( SOURCES_INC
     data/particles/refine/particles_data_split.hpp
     data/particles/refine/split.hpp
     data/particles/particles_data.hpp
     data/particles/particles_data_factory.hpp
     data/particles/particles_variable.hpp
     data/field/coarsening/field_coarsen_operator.hpp
     data/field/coarsening/field_coarsen_index_weight.hpp
     data/field/coarsening/coarsen_weighter.hpp
     data/field/coarsening/default_field_coarsener.hpp
     data/field/coarsening/electric_field_coarsener.hpp
     data/field/coarsening/mhd_flux_coarsener.hpp
     data/field/field_data.hpp
     data/field/field_data_factory.hpp
     data/field/field_data_traits.hpp
     data/field/field_geometry.hpp
     data/field/field_overlap.hpp
     data/field/field_variable.hpp
     data/field/refine/field_refine_operator.hpp
     data/field/refine/field_refiner_kernel.hpp
     data/field/refine/composite_field_refiner.hpp
     data/field/refine/sweep_field_refiner.hpp
     data/field/refine/total_energy_refiner.hpp
     data/field/refine/total_energy_refine_operator.hpp
     data/field/refine/coarse_cell_round_out.hpp
     data/field/refine/magnetic_composite_refiner.hpp
     data/field/refine/field_refine_patch_strategy.hpp
     data/field/refine/magnetic_refine_patch_strategy.hpp
     data/field/time_interpolate/field_linear_time_interpolate.hpp
     data/tensorfield/tensor_field_data.hpp
     data/tensorfield/tensor_field_data_traits.hpp
     resources_manager/field_resource.hpp
     resources_manager/particle_resource.hpp
     resources_manager/amr_utils.hpp
     resources_manager/resources_manager.hpp
     resources_manager/resources_manager_utilities.hpp
     resources_manager/resources_guards.hpp
     messengers/communicator.hpp
     messengers/refiner_pool.hpp
     messengers/refiner.hpp
     messengers/synchronizer_pool.hpp
     messengers/synchronizer.hpp
     messengers/messenger.hpp
     messengers/hybrid_messenger.hpp
     messengers/hybrid_messenger_strategy.hpp
     messengers/hybrid_hybrid_messenger_strategy.hpp
     messengers/mhd_hybrid_messenger_strategy.hpp
     messengers/mhd_messenger.hpp
     messengers/mhd_temporal_transfer.hpp
     messengers/mc2011_temporal_transfer.hpp
     messengers/mhd_messenger_fwd.hpp
     messengers/messenger_factory.hpp
     messengers/messenger_info.hpp
     messengers/hybrid_messenger_info.hpp
     messengers/mhd_messenger_info.hpp
     types/amr_types.hpp
     wrappers/hierarchy.hpp
     wrappers/integrator.hpp
     tagging/tagger.hpp
     tagging/tagger_factory.hpp
     tagging/concrete_tagger.hpp
     tagging/tagger_strategy.hpp
     tagging/per_quantity_tagger_strategy.hpp
     tagging/tagging_quantities.hpp
     tagging/default_tagger_strategy.hpp
     tagging/gradient_scale_tagger_strategy.hpp
     tagging/lohner_parameters.hpp
     tagging/lohner_per_direction_tagger_strategy.hpp
     tagging/lohner_cross_derivatives_tagger_strategy.hpp
     solvers/solver.hpp
     solvers/solver_ppc.hpp
     solvers/solver_mhd.hpp
     physical_models/physical_model.hpp
     physical_models/hybrid_model.hpp
     physical_models/mhd_model.hpp
     multiphysics_integrator.hpp
     messenger_registration.hpp
     level_initializer/level_initializer.hpp
     level_initializer/hybrid_level_initializer.hpp
     level_initializer/level_initializer_factory.hpp
     data/field/field_variable_fill_pattern.hpp
     load_balancing/load_balancer_manager.hpp
     load_balancing/load_balancer_estimator.hpp
     load_balancing/load_balancer_estimator_hybrid.hpp
     load_balancing/load_balancer_estimator_mhd.hpp
     load_balancing/load_balancer_hybrid_strategy_factory.hpp
     load_balancing/load_balancer_strategy.hpp
     load_balancing/concrete_load_balancer_strategy_homogeneous.hpp
     load_balancing/concrete_load_balancer_strategy_nppc.hpp
     samrai.hpp
   )
set( SOURCES_CPP
     resources_manager/amr_utils.cpp
     data/field/coarsening/field_coarsen.cpp
     messengers/messenger_factory.cpp
     samrai.cpp
   )

# single source of entry for static SAMRAI things
add_library(${PROJECT_NAME} SHARED ${SOURCES_INC} ${SOURCES_CPP})
target_compile_options(${PROJECT_NAME} PRIVATE ${PHARE_WERROR_FLAGS})
set_property(TARGET ${PROJECT_NAME} PROPERTY INTERPROCEDURAL_OPTIMIZATION ${PHARE_INTERPROCEDURAL_OPTIMIZATION})

target_link_directories(${PROJECT_NAME} PUBLIC ${MPI_LIBRARY_PATH})
target_link_libraries(${PROJECT_NAME} PUBLIC
  phare_core
  phare_mpi
  phare_initializer
  SAMRAI_algs
  SAMRAI_appu
  SAMRAI_geom
  SAMRAI_hier
  SAMRAI_math
  SAMRAI_mesh
  SAMRAI_pdat
  SAMRAI_solv
  SAMRAI_tbox
  SAMRAI_xfer
  MPI::MPI_C
  cppdict
)

if (HighFive) # SAMRAI USES HDF5 so we need this here
  target_link_libraries(${PROJECT_NAME} PUBLIC HDF5::HDF5)
endif()

set_property(TARGET ${PROJECT_NAME} APPEND_STRING PROPERTY LINK_FLAGS " ${PHARE_LINK_FLAGS}")
