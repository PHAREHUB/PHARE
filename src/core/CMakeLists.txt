cmake_minimum_required (VERSION 3.20.1)
project(phare_core)

set( SOURCES_INC
     data/electromag/electromag.hpp
     data/field/field.hpp
     data/field/field_scratch.hpp
     data/field/field_traits.hpp
     data/field/recentered_field.hpp
     data/grid/gridlayoutdefs.hpp
     data/grid/gridlayout.hpp
     data/grid/gridlayout_impl.hpp
     data/grid/gridlayoutimplyee.hpp
     data/ndarray/ndarray_vector.hpp
     data/particles/particle.hpp
     data/particles/particle_utilities.hpp
     data/particles/particle_array.hpp
     data/ions/ion_population/particle_pack.hpp
     data/ions/ion_population/ion_population.hpp
     data/ions/ions.hpp
     data/electrons/electrons.hpp
     data/ions/particle_initializers/particle_initializer.hpp
     data/ions/particle_initializers/maxwellian_particle_initializer.hpp
     data/ions/particle_initializers/particle_initializer_factory.hpp
     data/tensorfield/tensorfield.hpp
     data/tensorfield/tensorfield_traits.hpp
     data/vecfield/vecfield.hpp
     data/vecfield/vecfield_component.hpp
     data/vecfield/vecfield_initializer.hpp
     data/vecfield/vecfield_traits.hpp
     boundary/boundary.hpp
     boundary/boundary_defs.hpp
     boundary/boundary_factory.hpp
     boundary/boundary_manager.hpp
     numerics/boundary_condition/boundary_condition.hpp
     numerics/boundary_condition/field_boundary_condition.hpp
     numerics/boundary_condition/field_boundary_condition_resolver.hpp
     numerics/boundary_condition/field_boundary_condition_none.hpp
     numerics/boundary_condition/field_boundary_condition_neumann.hpp
     numerics/boundary_condition/field_boundary_condition_dirichlet.hpp
     numerics/boundary_condition/field_boundary_condition_symmetric.hpp
     numerics/boundary_condition/field_boundary_condition_antisymmetric.hpp
     numerics/boundary_condition/field_boundary_condition_divergence_free_transverse_neumann.hpp
     numerics/interpolator/interpolator.hpp
     numerics/pusher/boris.hpp
     numerics/pusher/pusher.hpp
     numerics/pusher/pusher_factory.hpp
     numerics/ampere/ampere.hpp
     numerics/faraday/faraday.hpp
     numerics/ohm/ohm.hpp
     numerics/moments/moments.hpp
     numerics/ion_updater/ion_updater.hpp
     models/physical_state.hpp
     models/hybrid_state.hpp
     models/mhd_state.hpp
     models/quantities/hybrid_quantities.hpp
     models/quantities/mhd_quantities.hpp
     utilities/box/box.hpp
     utilities/algorithm.hpp
     utilities/constants.hpp
     utilities/fixed_fma.hpp
     utilities/index/index.hpp
     utilities/meta/type_equality_meta.hpp
     utilities/meta/constexprifier.hpp
     utilities/meta/container_meta.hpp
     utilities/meta/enum_meta.hpp
     utilities/partitionner/partitionner.hpp
     utilities/point/point.hpp
     utilities/range/range.hpp
     utilities/array.hpp
     utilities/env.hpp
     utilities/logic.hpp
     utilities/numeric.hpp
     utilities/strings.hpp
     utilities/tuple.hpp
     utilities/meta/for_N.hpp
     utilities/meta/type_meta.hpp
   )

set( SOURCES_CPP
     data/field/field_scratch.cpp
     data/ions/particle_initializers/maxwellian_particle_initializer.cpp
     utilities/index/index.cpp
    )

set( CORE_EXTRA_SOURCES_CPP )
if (withPhlop)
  set( CORE_EXTRA_SOURCES_CPP ${PHARE_PROJECT_DIR}/subprojects/phlop/src/phlop/timing/scope_timer.cpp
                              ${PHARE_PROJECT_DIR}/subprojects/phlop/src/phlop/timing/common_threaded_timer.cpp
   )
endif(withPhlop)

add_library(${PROJECT_NAME}  ${SOURCES_INC} ${SOURCES_CPP} ${CORE_EXTRA_SOURCES_CPP} )
target_compile_options(${PROJECT_NAME}  PRIVATE ${PHARE_WERROR_FLAGS})
target_link_libraries(${PROJECT_NAME}  PRIVATE phare_initializer
    PUBLIC cppdict ${PHARE_BASE_LIBS}
  )



set_property(TARGET ${PROJECT_NAME} PROPERTY INTERPROCEDURAL_OPTIMIZATION ${PHARE_INTERPROCEDURAL_OPTIMIZATION})
set_property(TARGET ${PROJECT_NAME} APPEND_STRING PROPERTY LINK_FLAGS " ${PHARE_LINK_FLAGS}")
