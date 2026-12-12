option(ASTR_MB8_TEST_NUMERICS "Use the MB8 NR1/NR2/NR4 candidates in local CUDA validation" OFF)
set(air5_candidate_sources chemistry_convection.cu chemistry_filter.cu chemistry_boundary.cu)
if(ASTR_MB8_TEST_NUMERICS)
  if(NOT BUILD_TESTING OR NOT ASTR_BUILD_GPU_BACKEND_PROBES OR NOT ASTR_WITH_AIR5_CHEMISTRY
      OR NOT ASTR_GPU_CPP_BACKEND STREQUAL "cuda" OR NOT ASTR_NUMERICAL_PRECISION STREQUAL "fp64")
    message(FATAL_ERROR "ASTR_MB8_TEST_NUMERICS requires CUDA C++ FP64 AIR5 and the backend tests")
  endif()
  include("${CMAKE_SOURCE_DIR}/tests/gpu_backend/air5_mb8_test_kernels.cmake")
endif()

set(air5_chemistry_dispatch chemistry_coupling.cu)
if(ASTR_GPU_CPP_BACKEND STREQUAL "gpufusion" AND ASTR_WITH_AIR5_CHEMISTRY)
  # The gfx906 chemistry kernel faults at -O2/-O3 in the standalone context
  # probe. Keep this self-contained device image out of the solver's LTO.
  add_library(astr_air5_chemistry_dispatch OBJECT EXCLUDE_FROM_ALL chemistry_coupling.cu)
  set_target_properties(astr_air5_chemistry_dispatch PROPERTIES CUDA_STANDARD 14
    CUDA_STANDARD_REQUIRED YES CUDA_SEPARABLE_COMPILATION OFF POSITION_INDEPENDENT_CODE YES)
  target_include_directories(astr_air5_chemistry_dispatch PRIVATE "${CMAKE_SOURCE_DIR}/src")
  target_compile_options(astr_air5_chemistry_dispatch PRIVATE
    "$<$<COMPILE_LANGUAGE:CUDA>:--fmad=false;-O1>")
  set(air5_chemistry_dispatch "$<TARGET_OBJECTS:astr_air5_chemistry_dispatch>")
endif()

add_library(astr_device_state STATIC EXCLUDE_FROM_ALL
  device_state.cu device_state.F90 device_halo.cu device_halo.F90
  halo_transport.cu halo_transport.F90
  fluid_explicit.cu fluid_explicit.F90 fluid_step.F90 fluid_diagnostics.cu
  chemistry_properties.cu chemistry_properties.F90
  ${air5_chemistry_dispatch} chemistry_coupling.F90
  chemistry_transport.cu chemistry_transport.F90 chemistry_faces.cu chemistry_diffusion.cu ${air5_candidate_sources}
  chemistry_convection_budget.cu
  chemistry_boundary.F90 chemistry_step.F90
  chemistry_statistics.cu chemistry_statistics.F90
  shock_sensor.cu shock_sensor.F90
  sponge_operator.cu sponge_operator.F90
  production_statistics.cu production_statistics.F90
  crashfix_operator.cu crashfix_operator.F90
  upwind_operator.cu upwind_operator.F90
  mp_positivity_operator.cu mp_positivity_operator.F90
  compact_line_solver.cu compact_operator.cu keep_operator.cu me6opti_operator.cu keep_w1_operator.cu
  boundary_state.cu boundary_state.F90 insitu_sampling.cu insitu_sampling.F90 insitu_index.cu insitu_index.F90
  insitu_moments.cu insitu_moments.F90 insitu_wall.cu insitu_wall.F90)
set(ASTR_DEVICE_STATE_MODULES "${CMAKE_CURRENT_BINARY_DIR}/state_modules")
file(MAKE_DIRECTORY "${ASTR_DEVICE_STATE_MODULES}")
set_target_properties(astr_device_state PROPERTIES CUDA_STANDARD 14
  CUDA_STANDARD_REQUIRED YES CUDA_SEPARABLE_COMPILATION ON POSITION_INDEPENDENT_CODE YES
  Fortran_MODULE_DIRECTORY "${ASTR_DEVICE_STATE_MODULES}")
target_include_directories(astr_device_state PUBLIC
  "${CMAKE_CURRENT_SOURCE_DIR}" "${CMAKE_SOURCE_DIR}/src" "${ASTR_DEVICE_STATE_MODULES}")
target_compile_options(astr_device_state PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:--fmad=false>")
if(ASTR_GPU_CPP_BACKEND STREQUAL "gpufusion" AND ASTR_NUMERICAL_PRECISION STREQUAL "fp64")
  set_property(SOURCE fluid_explicit.cu APPEND PROPERTY COMPILE_DEFINITIONS ASTR_GPUFUSION_PERIODIC_CONVECTION)
endif()
set_source_files_properties(
  chemistry_properties.cu chemistry_coupling.cu chemistry_transport.cu chemistry_faces.cu
  ${air5_candidate_sources} chemistry_diffusion.cu chemistry_convection_budget.cu
  chemistry_statistics.cu halo_transport.cu
  PROPERTIES COMPILE_OPTIONS "${ASTR_AIR5_FP_OPTIONS}")
if(BUILD_TESTING)
  set_property(SOURCE chemistry_step.F90 chemistry_convection_budget.cu
    APPEND PROPERTY COMPILE_DEFINITIONS ASTR_BUILD_TESTING)
endif()
target_link_libraries(astr_device_state PUBLIC MPI::MPI_C MPI::MPI_Fortran)

if(ASTR_SINGLE_TEMPERATURE_MECHANISM_DIR)
  if(ASTR_BUILD_GPU_BACKEND_PROBES)
    set_property(SOURCE single_temperature_convection.cu APPEND PROPERTY COMPILE_DEFINITIONS ASTR_BUILD_TESTING)
  endif()
  option(ASTR_ST4_COUNTS "Record fixed single-temperature CUDA diagnostic counts, not for timing" OFF)
  if(ASTR_ST4_COUNTS)
    if(NOT ASTR_GPU_CPP_BACKEND STREQUAL "cuda")
      message(FATAL_ERROR "ASTR_ST4_COUNTS is a local CUDA diagnostic")
    endif()
    set_property(SOURCE single_temperature_state.cu single_temperature_convection.cu
      APPEND PROPERTY COMPILE_DEFINITIONS ASTR_ST4_COUNTS)
  endif()
  add_library(astr_single_temperature_device STATIC EXCLUDE_FROM_ALL
    single_temperature_mechanism.cu single_temperature_state.cu single_temperature_convection.cu
    single_temperature_diffusion.cu single_temperature_state.F90
    "${ASTR_SINGLE_TEMPERATURE_MECHANISM_DIR}/single_temperature_mechanism_data.F90")
  set(single_temperature_modules "${CMAKE_CURRENT_BINARY_DIR}/single_temperature_modules")
  file(MAKE_DIRECTORY "${single_temperature_modules}")
  set_target_properties(astr_single_temperature_device PROPERTIES CUDA_STANDARD 14 CUDA_STANDARD_REQUIRED YES
    CUDA_SEPARABLE_COMPILATION ON CUDA_RESOLVE_DEVICE_SYMBOLS ON
    POSITION_INDEPENDENT_CODE YES Fortran_MODULE_DIRECTORY "${single_temperature_modules}")
  target_include_directories(astr_single_temperature_device
    PUBLIC "${single_temperature_modules}" PRIVATE "${ASTR_SINGLE_TEMPERATURE_MECHANISM_DIR}"
    "${ASTR_DEVICE_STATE_MODULES}" "${CMAKE_BINARY_DIR}/src" "${CMAKE_SOURCE_DIR}/src")
  target_compile_options(astr_single_temperature_device PRIVATE
    "$<$<COMPILE_LANGUAGE:CUDA>:--fmad=false;${ASTR_AIR5_FP_OPTIONS}>")
  if(ASTR_GPU_CPP_BACKEND STREQUAL "gpufusion")
    target_compile_definitions(astr_single_temperature_device PRIVATE ASTR_SINGLE_TEMPERATURE_LOCAL_TABLES)
    set_property(SOURCE single_temperature_state.cu APPEND PROPERTY
      COMPILE_DEFINITIONS ASTR_SINGLE_TEMPERATURE_DCU_WORKSPACE)
  endif()
  add_dependencies(astr_single_temperature_device astr_device_state)
endif()
