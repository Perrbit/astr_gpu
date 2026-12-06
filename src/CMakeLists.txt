message(STATUS "CMAKE_SOURCE_DIR: ${CMAKE_SOURCE_DIR}")
message(STATUS "PROJECT_BINARY_DIR: ${PROJECT_BINARY_DIR}")

enable_language(C)
enable_language(CXX)
add_library(astr_insitu_vortex STATIC insitu_vortex.cpp)
set_target_properties(astr_insitu_vortex PROPERTIES CXX_STANDARD 17 CXX_STANDARD_REQUIRED YES)
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
  target_compile_options(astr_insitu_vortex PRIVATE -ffp-contract=off)
endif()
if(ASTR_WITH_CUDA)
  if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES)
    set(CMAKE_CUDA_ARCHITECTURES native CACHE STRING "CUDA C++ compute capabilities")
  endif()
  enable_language(CUDA)
  target_sources(astr_insitu_vortex PRIVATE ../src_gpu/insitu_vortex.cu)
  set_target_properties(astr_insitu_vortex PROPERTIES CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED YES)
  target_compile_options(astr_insitu_vortex PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:--fmad=false>")
endif()
add_library(astr_catalog_json STATIC insitu_catalog_json.c vendor/yyjson/yyjson.c)
set_target_properties(astr_catalog_json PROPERTIES C_STANDARD 99 C_STANDARD_REQUIRED YES)
target_compile_definitions(astr_catalog_json PRIVATE YYJSON_DISABLE_FILE=1)
# Parallel HDF5 headers include mpi.h; use the selected Fortran MPI installation.
if(NOT MPI_C_COMPILER)
  get_filename_component(ASTR_MPI_BINDIR "${MPI_Fortran_COMPILER}" DIRECTORY)
  if(EXISTS "${ASTR_MPI_BINDIR}/mpicc")
    set(MPI_C_COMPILER "${ASTR_MPI_BINDIR}/mpicc" CACHE FILEPATH "Matching MPI C wrapper")
  endif()
endif()
find_package(MPI REQUIRED COMPONENTS C)
if(ASTR_BUILD_GPU_BACKEND_PROBES OR NOT ASTR_GPU_CPP_BACKEND STREQUAL "none")
  set(ASTR_AIR5_FP_OPTIONS --ftz=false)
  if(ASTR_GPU_CPP_BACKEND STREQUAL "gpufusion")
    set(ASTR_AIR5_FP_OPTIONS -ffp-contract=off "-fdenormal-fp-math=ieee$<COMMA>ieee")
  endif()
  enable_language(CUDA)
  add_subdirectory(../src_gpu ${PROJECT_BINARY_DIR}/gpu_cpp)
endif()
set(ASTR_DCU_GRAPHICS_MESA_ROOT "" CACHE PATH "Private Mesa/libdrm prefix for DCU in-situ device rendering")
if(ASTR_DCU_GRAPHICS_MESA_ROOT)
  if(NOT ASTR_GPU_CPP_BACKEND STREQUAL "gpufusion")
    message(FATAL_ERROR "ASTR_DCU_GRAPHICS_MESA_ROOT requires the GPUFusion backend")
  endif()
  include(insitu_dcu_graphics.cmake)
endif()
if(ASTR_BUILD_GPU_BACKEND_PROBES)
  add_subdirectory(../tests/gpu_backend ${PROJECT_BINARY_DIR}/gpu_backend)
endif()
add_library(astr_checkpoint_filesystem STATIC checkpoint_filesystem.c checkpoint_hdf5_resources.c index_slice_hdf5.c)
target_include_directories(astr_checkpoint_filesystem PRIVATE ${HDF5_INCLUDE_DIRS})
target_link_libraries(astr_checkpoint_filesystem PRIVATE ${HDF5_LIBRARIES} MPI::MPI_C)
set_target_properties(astr_checkpoint_filesystem PROPERTIES C_STANDARD 99 C_STANDARD_REQUIRED YES)

# Prefer native no-replace; unsupported filesystems use exclusive mkdir reservation.
include(CheckFortranSourceCompiles)
check_fortran_source_compiles("
      program check_renameat2
      use iso_c_binding
      interface
        function ren(a,b,c,d,e) bind(C,name='renameat2') result(status)
          import c_int,c_char
          integer(c_int),value :: a,c,e
          character(c_char) :: b(*),d(*)
          integer(c_int) :: status
        end function
      end interface
      print *,ren(-100_c_int,'a'//c_null_char,-100_c_int,'b'//c_null_char,1_c_int)
      end program
" ASTR_HAS_RENAMEAT2)
if(ASTR_HAS_RENAMEAT2 AND CMAKE_SYSTEM_NAME STREQUAL "Linux")
  target_compile_definitions(astr_checkpoint_filesystem PRIVATE ASTR_HAS_RENAMEAT2)
else()
  message(STATUS "Checkpoint publication uses exclusive destination reservation (no native renameat2)")
endif()

set(ASTR_SOURCES
  astr_precision.F90
  astr_precision_mpi.F90
  grid_count_math.F90
  keep_operator.F90
  keep_sbp63.F90
  keep_sbp63_runtime.F90
  keep_w1_cpu.cpp
  keep_geometry.F90
  me6opti_operator.F90
  me6opti_halo.F90
  me6opti_runtime.F90
  numerical_forms.F90
  boundary_high_order.F90
  astr.F90
  bc.F90
  nscbc_incident.F90
  wall_blowing_random.F90
  CMakeLists.txt
  cmdefne.F90
  commarray.F90
  comsolver.F90
  commcal.F90
  cfl_spectrum.F90
  timestep_control.F90
  run_control_config.F90
  run_control_runtime.F90
  case_model_options.F90
  mean_statistics_math.F90
  mean_statistics_schedule.F90
  commfunc.F90
  commtype.F90
  commvar.F90
  compact_line_solver.F90
  compact_operator.F90
  compact_runtime.F90
  benchmark_runtime.F90
  constdef.F90
  derivative.F90
  fdnn.F90
  filter.F90
  fludyna.F90
  flux.F90
  geom.F90
  gridgeneration.F90
  hdf5io.F90
  ibmethod.F90
  initialisation.F90
  insitu_runtime.F90
  insitu_resource_budget.F90
  insitu_run_config.F90
  insitu_catalog.F90
  insitu_config_collective.F90
  insitu_fields.F90
  insitu_geometry.F90
  insitu_session.F90
  insitu_schedule.F90
  adaptive_output.F90
  insitu_product_schedule.F90
  insitu_checkpoint_batch.F90
  insitu_time_integral.F90
  insitu_temporal_analysis.F90
  insitu_temporal_history.F90
  insitu_velocity_statistics.F90
  insitu_sample_moments.F90
  insitu_boundary_layer.F90
  insitu_selected_statistics.F90
  insitu_selected_runtime.F90
  insitu_wall_statistics.F90
  insitu_wall_separation.F90
  insitu_air5_statistics.F90
  insitu_spatial_statistics.F90
  interp.F90
  mainloop.F90
  output_config.F90
  output_input_resources.F90
  parallel_slab_io.F90
  output_fields.F90
  index_slice_stencil.F90
  index_slice_source.F90
  index_slice_provider.F90
  index_slice_archive.F90
  insitu_temporal_runtime.F90
  insitu_catalog_render.F90
  insitu_catalog_wall.F90
  insitu_catalog_m12.F90
  output_lineage.F90
  output_archive.F90
  output_runtime.F90
  checkpoint_state_io.F90
  checkpoint_bundle.F90
  models.F90
  mpiio.F90
  parallel.F90
  pp.F90
  readwrite.F90
  riemann.F90
  singleton.F90
  solver.F90
  perfect_gas_boundary.F90
  conservative_boundary_config.F90
  conservative_boundary_runtime.F90
  rectilinear_metric_halo.F90
  conservative_boundary_faces.F90
  perfect_gas_transport.F90
  sponge_layer.F90
  statistic.F90
  stlaio.F90
  strings.F90
  tecio.F90
  test.F90
  thermchem.F90
  ${ASTR_USERDEFINE_SOURCE}
  utility.F90
  validation_io.F90
  vtkio.F90)

if(BUILD_TESTING)
  list(APPEND ASTR_SOURCES ../tests/gpu_validation/boundary_rhs_manufactured.F90)
endif()

if(ASTR_WITH_CUDA)
  set(ASTR_GPU_SOURCES
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/compact_line_solver_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/compact_derivative_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/compact_filter_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/compact_operator_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/compact_transport_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/compact_distributed_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/gpu_check.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/keep_operator_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/keep_sbp63_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/keep_sbp63_runtime_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/me6opti_operator_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/me6opti_halo_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/me6opti_runtime_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/gpu_phase_timing.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/device_runtime_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/inflow_interpolation_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/inflow_timeseries_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/precision_mode_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/mixed_candidate_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/upwind_flux_mode_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/commarray_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/checkpoint_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/checkpoint_state_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/output_fields_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/index_slice_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/production_statistics_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/commvar_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/qswap_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/halo_transport_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/device_mpi_transport_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/halo_exchange_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/nscbc_characteristic_policy_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/nscbc_incident_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/boundary_high_order_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/boundary_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/perfect_gas_boundary_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/conservative_boundary_faces_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/conservative_boundary_stage_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/sponge_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/case_capability_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/statistic_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/cfl_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/gradcal_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/shock_sensor_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/solver_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/mp_positivity_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/crashfix_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/mainloop_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/gpu_runtime.cuf)
  list(APPEND ASTR_GPU_SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/insitu_sample_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/insitu_m12_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/insitu_sbli_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/insitu_products_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/output_derivatives_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/insitu_device_velocity.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/insitu_wall_fields_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/insitu_boundary_layer_gpu.cuf)
  if(BUILD_TESTING)
    list(APPEND ASTR_GPU_SOURCES
      ${CMAKE_CURRENT_SOURCE_DIR}/../tests/gpu_validation/nscbc_physics_probe.cuf)
  endif()
endif()

if(ASTR_WITH_CUDA)
  list(APPEND ASTR_GPU_SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/insitu_statistics_gpu.cuf)
  list(APPEND ASTR_GPU_SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/insitu_sample_moments_gpu.cuf)
  list(APPEND ASTR_GPU_SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/insitu_wall_statistics_gpu.cuf)
  list(APPEND ASTR_GPU_SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/insitu_air5_statistics_gpu.cuf)
endif()

if(ASTR_WITH_AIR5_CHEMISTRY)
  list(APPEND ASTR_SOURCES
    chemistry_air5_data.F90
    chemistry_core.F90
    chemistry_properties.F90
    chemistry_kinetics.F90
    chemistry_characteristic.F90
    chemistry_boundary_state.F90
    chemistry_boundary.F90
    chemistry_runtime.F90
    chemistry_compensation.F90
    chemistry_filter_math.F90
    chemistry_filter_operator.F90
    chemistry_monitor.F90
    chemistry_solver.F90)
endif()

if(ASTR_WITH_CUDA AND ASTR_WITH_AIR5_CHEMISTRY)
  list(APPEND ASTR_GPU_SOURCES
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/chemistry_launch_policy.F90
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/chemistry_launch_tuning_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/chemistry_flux_exchange_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/chemistry_compensation_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/chemistry_monitor_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/chemistry_core_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/chemistry_flow_state_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/chemistry_transport_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/chemistry_relaxation_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/chemistry_kinetics_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/chemistry_boundary_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/chemistry_solver_gpu.cuf
    ${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/chemistry_coupling_gpu.cuf)
endif()

add_executable(astr ${ASTR_SOURCES} ${ASTR_GPU_SOURCES})
if(NOT ASTR_GPU_CPP_BACKEND STREQUAL "none")
  set_target_properties(astr_checkpoint_filesystem astr_catalog_json astr_insitu_vortex
    PROPERTIES POSITION_INDEPENDENT_CODE YES)
  target_sources(astr PRIVATE ../src_gpu/fluid_runtime.F90 ../src_gpu/compact_line_solver.F90
    ../src_gpu/inflow_timeseries.F90
    ../src_gpu/crashfix_runtime.F90
    ../src_gpu/production_statistics_runtime.F90
    ../src_gpu/chemistry_statistics_runtime.F90
    ../src_gpu/compact_operator.F90 ../src_gpu/me6opti_operator.F90 ../src_gpu/insitu_index_runtime.F90
    ../src_gpu/insitu_statistics_runtime.F90 ../src_gpu/insitu_selected_device.F90
    ../src_gpu/insitu_wall_runtime.F90 ../src_gpu/insitu_m12_runtime.F90)
  if(ASTR_WITH_CATALYST AND ASTR_WITH_INSITU_DEVICE)
    target_sources(astr PRIVATE ../src_gpu/insitu_preview_runtime.F90)
  endif()
  if(ASTR_WITH_AIR5_CHEMISTRY)
    target_sources(astr PRIVATE ../src_gpu/chemistry_runtime_cpp.F90 ../src_gpu/chemistry_conservation_runtime.F90)
  endif()
  target_compile_definitions(astr PRIVATE ASTR_GPU_CPP ASTR_GPU_CPP_NAME="${ASTR_GPU_CPP_BACKEND}")
  if(ASTR_SINGLE_TEMPERATURE_MECHANISM_DIR)
    target_sources(astr PRIVATE ../src_gpu/single_temperature_runtime.F90)
    target_compile_definitions(astr PRIVATE ASTR_FIXED_SINGLE_TEMPERATURE)
    target_link_libraries(astr PRIVATE astr_device_state astr_single_temperature_device)
  else()
    target_link_libraries(astr PRIVATE astr_device_state)
  endif()
  set_target_properties(astr PROPERTIES POSITION_INDEPENDENT_CODE YES LINKER_LANGUAGE CUDA
    CUDA_RESOLVE_DEVICE_SYMBOLS ON BUILD_RPATH "${CMAKE_Fortran_IMPLICIT_LINK_DIRECTORIES}")
  if(CMAKE_Fortran_COMPILER_ID MATCHES "NVHPC|PGI")
    find_file(ASTR_CPP_FORTRAN_MAIN f90main.o
      PATHS ${CMAKE_Fortran_IMPLICIT_LINK_DIRECTORIES} NO_DEFAULT_PATH REQUIRED)
    target_sources(astr PRIVATE ${ASTR_CPP_FORTRAN_MAIN})
  endif()
endif()
if(ASTR_WITH_CUDA AND ASTR_WITH_AIR5_CHEMISTRY)
  target_include_directories(astr PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu")
endif()
option(ASTR_CUDA_LINEINFO "Add CUDA Fortran source line information without disabling optimization" OFF)
if(ASTR_WITH_CUDA AND ASTR_CUDA_LINEINFO AND CMAKE_Fortran_COMPILER_ID MATCHES "NVHPC|PGI")
  target_compile_options(astr PRIVATE $<$<COMPILE_LANGUAGE:Fortran>:-gpu=lineinfo>)
endif()
if(BUILD_TESTING)
  enable_language(CXX)
  add_executable(parallel_slab_io_probe EXCLUDE_FROM_ALL
    parallel_slab_io.F90 ../tests/gpu_validation/parallel_slab_io_probe.F90)
  target_include_directories(parallel_slab_io_probe PRIVATE ${HDF5_INCLUDE_DIRS})
  target_link_libraries(parallel_slab_io_probe PRIVATE MPI::MPI_Fortran ${HDF5_Fortran_LIBRARIES})
  add_executable(keep_operator_probe EXCLUDE_FROM_ALL
    astr_precision.F90 keep_operator.F90 ../tests/gpu_validation/keep_operator_probe.F90)
  add_executable(keep_sbp63_probe EXCLUDE_FROM_ALL
    astr_precision.F90 keep_operator.F90 keep_sbp63.F90 ../tests/gpu_validation/keep_sbp63_probe.F90)
  add_executable(keep_wall_probe EXCLUDE_FROM_ALL
    astr_precision.F90 keep_operator.F90 ../tests/gpu_validation/keep_wall_probe.F90)
  set_target_properties(keep_wall_probe PROPERTIES Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/keep_wall_modules")
  target_include_directories(keep_wall_probe PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/keep_wall_modules")
  add_executable(numerical_forms_probe EXCLUDE_FROM_ALL
    numerical_forms.F90 ../tests/gpu_validation/numerical_forms_probe.F90)
  add_executable(me6opti_symbol_audit EXCLUDE_FROM_ALL
    astr_precision.F90 ../tests/gpu_validation/me6opti_symbol_audit.F90)
  add_executable(me6opti_candidate_probe EXCLUDE_FROM_ALL
    astr_precision.F90 me6opti_operator.F90 ../tests/gpu_validation/me6opti_candidate_probe.F90)
  add_executable(me6opti_mapped_probe EXCLUDE_FROM_ALL
    astr_precision.F90 me6opti_operator.F90 ../tests/gpu_validation/me6opti_mapped_probe.F90)
  set_target_properties(me6opti_mapped_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/me6opti_mapped_modules")
  target_include_directories(me6opti_mapped_probe PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/me6opti_mapped_modules" ${HDF5_INCLUDE_DIRS})
  target_link_libraries(me6opti_mapped_probe PRIVATE MPI::MPI_Fortran ${HDF5_Fortran_LIBRARIES})
  add_executable(me6opti_halo_probe EXCLUDE_FROM_ALL
    astr_precision.F90 astr_precision_mpi.F90 me6opti_halo.F90 ../tests/gpu_validation/me6opti_halo_probe.F90)
  set_target_properties(me6opti_halo_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/me6opti_halo_modules")
  target_include_directories(me6opti_halo_probe PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/me6opti_halo_modules")
  target_link_libraries(me6opti_halo_probe PRIVATE MPI::MPI_Fortran)
  add_executable(keep_split_probe EXCLUDE_FROM_ALL
    astr_precision.F90 keep_operator.F90 compact_line_solver.F90 compact_operator.F90
    ../tests/gpu_validation/keep_split_probe.F90)
  add_executable(keep_geometry_probe EXCLUDE_FROM_ALL
    astr_precision.F90 keep_operator.F90 compact_line_solver.F90 compact_operator.F90
    ../tests/gpu_validation/keep_geometry_probe.F90)
  set_target_properties(keep_geometry_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/keep_geometry_modules")
  target_include_directories(keep_geometry_probe PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/keep_geometry_modules" ${HDF5_INCLUDE_DIRS})
  target_link_libraries(keep_geometry_probe PRIVATE MPI::MPI_Fortran ${HDF5_Fortran_LIBRARIES})
  if(ASTR_WITH_CUDA)
    add_executable(keep_sbp63_gpu_probe EXCLUDE_FROM_ALL
      astr_precision.F90 keep_operator.F90 keep_sbp63.F90 ../src_gpu/keep_operator_gpu.cuf
      ../src_gpu/keep_sbp63_gpu.cuf ../tests/gpu_validation/keep_sbp63_probe.F90)
    target_compile_definitions(keep_sbp63_gpu_probe PRIVATE TEST_CUDA)
    target_compile_options(keep_sbp63_gpu_probe PRIVATE -cuda -gpu=lineinfo)
    add_executable(keep_operator_gpu_probe EXCLUDE_FROM_ALL
      astr_precision.F90 keep_operator.F90 ../src_gpu/keep_operator_gpu.cuf
      ../tests/gpu_validation/keep_operator_probe.F90)
    target_compile_definitions(keep_operator_gpu_probe PRIVATE TEST_CUDA)
    target_compile_options(keep_operator_gpu_probe PRIVATE -cuda -gpu=lineinfo)
    add_executable(keep_wall_gpu_probe EXCLUDE_FROM_ALL
      astr_precision.F90 keep_operator.F90 ../src_gpu/keep_operator_gpu.cuf
      ../tests/gpu_validation/keep_wall_probe.F90)
    target_compile_definitions(keep_wall_gpu_probe PRIVATE TEST_CUDA)
    target_compile_options(keep_wall_gpu_probe PRIVATE -cuda -gpu=lineinfo)
    set_target_properties(keep_wall_gpu_probe PROPERTIES Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/keep_wall_gpu_modules")
    target_include_directories(keep_wall_gpu_probe PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/keep_wall_gpu_modules")
    add_executable(me6opti_gpu_probe EXCLUDE_FROM_ALL
      astr_precision.F90 me6opti_operator.F90 ../src_gpu/me6opti_operator_gpu.cuf
      ../tests/gpu_validation/me6opti_gpu_probe.cuf)
    target_compile_options(me6opti_gpu_probe PRIVATE -cuda -gpu=lineinfo)
    add_executable(me6opti_mapped_gpu_probe EXCLUDE_FROM_ALL
      astr_precision.F90 me6opti_operator.F90 ../src_gpu/me6opti_operator_gpu.cuf
      ../tests/gpu_validation/me6opti_mapped_probe.F90)
    target_compile_definitions(me6opti_mapped_gpu_probe PRIVATE TEST_CUDA)
    target_compile_options(me6opti_mapped_gpu_probe PRIVATE -cuda -gpu=lineinfo)
    set_target_properties(me6opti_mapped_gpu_probe PROPERTIES
      Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/me6opti_mapped_gpu_modules")
    target_include_directories(me6opti_mapped_gpu_probe PRIVATE
      "${CMAKE_CURRENT_BINARY_DIR}/me6opti_mapped_gpu_modules" ${HDF5_INCLUDE_DIRS})
    target_link_libraries(me6opti_mapped_gpu_probe PRIVATE MPI::MPI_Fortran ${HDF5_Fortran_LIBRARIES})
    add_executable(me6opti_halo_gpu_probe EXCLUDE_FROM_ALL
      astr_precision.F90 astr_precision_mpi.F90 me6opti_halo.F90
      ../src_gpu/gpu_check.cuf ../src_gpu/halo_transport_gpu.cuf ../src_gpu/device_mpi_transport_gpu.cuf
      ../src_gpu/me6opti_halo_gpu.cuf ../tests/gpu_validation/me6opti_halo_probe.F90)
    target_compile_definitions(me6opti_halo_gpu_probe PRIVATE TEST_CUDA)
    if(ASTR_HAS_MPI_CUDA_QUERY)
      target_compile_definitions(me6opti_halo_gpu_probe PRIVATE ASTR_MPI_CUDA_AWARE_QUERY)
    endif()
    set_target_properties(me6opti_halo_gpu_probe PROPERTIES
      Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/me6opti_halo_gpu_modules")
    target_include_directories(me6opti_halo_gpu_probe PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/me6opti_halo_gpu_modules")
    target_compile_options(me6opti_halo_gpu_probe PRIVATE -cuda -gpu=lineinfo)
    target_link_libraries(me6opti_halo_gpu_probe PRIVATE MPI::MPI_Fortran)
  endif()
  add_library(insitu_temporal_fault_preload SHARED EXCLUDE_FROM_ALL
    ../tests/gpu_validation/insitu_temporal_fault_preload.c)
  target_link_libraries(insitu_temporal_fault_preload PRIVATE ${CMAKE_DL_LIBS})
  add_executable(insitu_temporal_analysis_probe EXCLUDE_FROM_ALL astr_precision.F90 singleton.F90
    insitu_temporal_analysis.F90 ../tests/gpu_validation/insitu_temporal_analysis_probe.F90)
  set_target_properties(insitu_temporal_analysis_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/insitu_temporal_analysis_modules")
  target_include_directories(insitu_temporal_analysis_probe PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/insitu_temporal_analysis_modules")
  add_executable(insitu_catalog_probe EXCLUDE_FROM_ALL astr_precision.F90
    insitu_schedule.F90 adaptive_output.F90 insitu_run_config.F90 insitu_catalog.F90 insitu_product_schedule.F90
    ../tests/gpu_validation/insitu_catalog_probe.F90)
  set_target_properties(insitu_catalog_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/insitu_catalog_modules")
  target_include_directories(insitu_catalog_probe PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/insitu_catalog_modules")
  target_link_libraries(insitu_catalog_probe PRIVATE astr_catalog_json)
  add_executable(insitu_catalog_state_probe EXCLUDE_FROM_ALL astr_precision.F90
    insitu_schedule.F90 adaptive_output.F90 insitu_run_config.F90 insitu_catalog.F90 insitu_product_schedule.F90
    singleton.F90 insitu_temporal_analysis.F90 insitu_temporal_history.F90
    ../tests/gpu_validation/insitu_catalog_state_probe.F90)
  set_target_properties(insitu_catalog_state_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/insitu_catalog_state_modules")
  target_include_directories(insitu_catalog_state_probe PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/insitu_catalog_state_modules")
  target_link_libraries(insitu_catalog_state_probe PRIVATE astr_catalog_json)
  add_executable(insitu_catalog_mpi_probe EXCLUDE_FROM_ALL astr_precision.F90
    insitu_schedule.F90 adaptive_output.F90 insitu_run_config.F90 insitu_catalog.F90 insitu_product_schedule.F90
    ../tests/gpu_validation/insitu_catalog_mpi_probe.F90)
  set_target_properties(insitu_catalog_mpi_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/insitu_catalog_mpi_modules")
  target_include_directories(insitu_catalog_mpi_probe PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/insitu_catalog_mpi_modules")
  target_link_libraries(insitu_catalog_mpi_probe PRIVATE astr_catalog_json)
  add_executable(native_precision_probe EXCLUDE_FROM_ALL astr_precision.F90
    commtype.F90 commvar.F90 commarray.F90 constdef.F90
    ../tests/gpu_validation/native_precision_probe.F90
    ../tests/gpu_validation/native_precision_probe.cpp)
  set_target_properties(native_precision_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/native_precision_modules"
    CXX_STANDARD 11 CXX_STANDARD_REQUIRED YES LINKER_LANGUAGE Fortran)
  target_include_directories(native_precision_probe PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}"
    "${CMAKE_CURRENT_BINARY_DIR}/native_precision_modules")
  add_executable(native_precision_rk45_probe EXCLUDE_FROM_ALL
    ../tests/gpu_validation/native_precision_rk45_probe.cpp)
  add_executable(insitu_wall_trace_probe EXCLUDE_FROM_ALL
    ../tests/gpu_validation/insitu_wall_trace_probe.cpp)
  set_target_properties(insitu_wall_trace_probe PROPERTIES CXX_STANDARD 17 CXX_STANDARD_REQUIRED YES)
  target_include_directories(insitu_wall_trace_probe PRIVATE . ../src_gpu)
  add_library(insitu_wall_trace_reference SHARED EXCLUDE_FROM_ALL
    ../tests/gpu_validation/insitu_wall_trace_reference.cpp)
  set_target_properties(insitu_wall_trace_reference PROPERTIES CXX_STANDARD 17 CXX_STANDARD_REQUIRED YES)
  target_include_directories(insitu_wall_trace_reference PRIVATE . ../src_gpu)
  add_library(insitu_vortex_math_cpu_probe SHARED EXCLUDE_FROM_ALL
    ../tests/gpu_validation/insitu_vortex_math_probe.cpp)
  set_target_properties(insitu_vortex_math_cpu_probe PROPERTIES CXX_STANDARD 17 CXX_STANDARD_REQUIRED YES)
  target_include_directories(insitu_vortex_math_cpu_probe PRIVATE .)
  if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    target_compile_options(insitu_wall_trace_probe PRIVATE -ffp-contract=off)
    target_compile_options(insitu_wall_trace_reference PRIVATE -ffp-contract=off)
    target_compile_options(insitu_vortex_math_cpu_probe PRIVATE -ffp-contract=off)
  endif()
  set_target_properties(native_precision_rk45_probe PROPERTIES CXX_STANDARD 11 CXX_STANDARD_REQUIRED YES)
  target_include_directories(native_precision_rk45_probe PRIVATE . ../src_gpu)
  if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    target_compile_options(native_precision_rk45_probe PRIVATE -ffp-contract=off -Wdouble-promotion -Werror=double-promotion)
  endif()
  add_executable(native_precision_mpi_probe EXCLUDE_FROM_ALL astr_precision.F90
    astr_precision_mpi.F90 ../tests/gpu_validation/native_precision_mpi_probe.F90)
  set_target_properties(native_precision_mpi_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/native_precision_mpi_modules")
  target_include_directories(native_precision_mpi_probe PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/native_precision_mpi_modules")
  target_link_libraries(native_precision_mpi_probe PRIVATE MPI::MPI_Fortran)
  add_executable(legacy_wall_random_probe EXCLUDE_FROM_ALL wall_blowing_random.F90
    ../tests/gpu_validation/legacy_wall_random_probe.F90)
  set_target_properties(legacy_wall_random_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/wall_random_probe_modules")
  target_include_directories(legacy_wall_random_probe PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/wall_random_probe_modules")
  if(ASTR_WITH_AIR5_CHEMISTRY)
    add_executable(air5_density_padding_probe EXCLUDE_FROM_ALL
      commtype.F90 commvar.F90 commarray.F90 ../tests/gpu_validation/air5_density_padding_probe.F90)
    set_target_properties(air5_density_padding_probe PROPERTIES
      Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/air5_density_padding_modules")
    target_include_directories(air5_density_padding_probe PRIVATE
      "${CMAKE_CURRENT_BINARY_DIR}/air5_density_padding_modules")
    target_compile_definitions(air5_density_padding_probe PRIVATE ASTR_AIR5_CHEMISTRY)
  endif()
  if(ASTR_WITH_CUDA)
    add_executable(legacy_wall_upload_probe EXCLUDE_FROM_ALL wall_blowing_random.F90
      ../tests/gpu_validation/legacy_wall_upload_probe.cuf)
    set_target_properties(legacy_wall_upload_probe PROPERTIES
      Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/wall_upload_probe_modules")
    target_include_directories(legacy_wall_upload_probe PRIVATE
      "${CMAKE_CURRENT_BINARY_DIR}/wall_upload_probe_modules")
  endif()
endif()
target_link_libraries(astr PRIVATE astr_checkpoint_filesystem astr_catalog_json astr_insitu_vortex)
if(ASTR_GPU_CPP_BACKEND STREQUAL "none")
  set_target_properties(astr PROPERTIES LINKER_LANGUAGE Fortran)
endif()

if(ASTR_WITH_INSITU_DEVICE OR (BUILD_TESTING AND ASTR_BUILD_INSITU_DEVICE_PROBES))
    if(CMAKE_VERSION VERSION_LESS 3.24)
      message(FATAL_ERROR "Device in-situ products/probes require CMake 3.24 or later")
    endif()
    if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES)
      set(CMAKE_CUDA_ARCHITECTURES native CACHE STRING "CUDA C++ compute capabilities")
    endif()
    enable_language(CUDA)
    if(ASTR_GPU_CPP_BACKEND STREQUAL "gpufusion")
      # The DTK wrapper needs include paths directly on the CUDA command line.
      set(CMAKE_CUDA_USE_RESPONSE_FILE_FOR_INCLUDES OFF)
      set(CMAKE_NO_SYSTEM_FROM_IMPORTED ON)
    endif()
    if(ASTR_WITH_INSITU_DEVICE OR Viskores_DIR)
      find_package(Viskores CONFIG REQUIRED)
      add_library(astr_insitu_device_analysis INTERFACE)
      target_include_directories(astr_insitu_device_analysis INTERFACE
        "${CMAKE_CURRENT_SOURCE_DIR}" "${CMAKE_SOURCE_DIR}/src_gpu")
      target_link_libraries(astr_insitu_device_analysis INTERFACE
        viskores::cont viskores::worklet viskores::cuda MPI::MPI_C)
      if(ASTR_GPU_CPP_BACKEND STREQUAL "gpufusion")
        get_filename_component(_astr_insitu_cxx_bin "${CMAKE_CXX_COMPILER}" DIRECTORY)
        get_filename_component(_astr_insitu_cxx_root "${_astr_insitu_cxx_bin}" DIRECTORY)
        # GPUFusion does not carry its compile-time GCC selection into the link rule.
        set(_astr_insitu_dcu_link "$<$<LINK_LANGUAGE:CUDA>:--gcc-toolchain=${_astr_insitu_cxx_root}>")
        target_link_options(astr_insitu_device_analysis INTERFACE "${_astr_insitu_dcu_link}")
      endif()
      if(ASTR_INSITU_FLYING_EDGES_SOURCE)
        if(NOT EXISTS "${ASTR_INSITU_FLYING_EDGES_SOURCE}")
          message(FATAL_ERROR "ASTR_INSITU_FLYING_EDGES_SOURCE does not exist")
        endif()
        add_library(astr_insitu_flying_edges STATIC "${ASTR_INSITU_FLYING_EDGES_SOURCE}")
        set_source_files_properties("${ASTR_INSITU_FLYING_EDGES_SOURCE}" PROPERTIES LANGUAGE CUDA)
        set_target_properties(astr_insitu_flying_edges PROPERTIES CUDA_STANDARD 17
          CUDA_STANDARD_REQUIRED YES CUDA_ARCHITECTURES "${CMAKE_CUDA_ARCHITECTURES}")
        target_compile_definitions(astr_insitu_flying_edges PRIVATE viskores_filter_contour_EXPORTS)
        target_compile_options(astr_insitu_flying_edges PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:--fmad=false>")
        target_link_libraries(astr_insitu_flying_edges PRIVATE viskores::cont viskores::worklet
          viskores::cuda viskores::filter_core viskores::filter_vector_analysis)
        if(ASTR_WITH_INSITU_DEVICE_RENDERING)
          # The selected minimal Viskores source build also needs native surface clipping.
          get_filename_component(ASTR_CONTOUR_SOURCE_DIR "${ASTR_INSITU_FLYING_EDGES_SOURCE}" DIRECTORY)
          set(ASTR_SURFACE_FILTER_SOURCES "${ASTR_CONTOUR_SOURCE_DIR}/ClipWithField.cxx"
            "${ASTR_CONTOUR_SOURCE_DIR}/../geometry_refinement/Triangulate.cxx")
          foreach(source IN LISTS ASTR_SURFACE_FILTER_SOURCES)
            if(NOT EXISTS "${source}")
              message(FATAL_ERROR "Selected Viskores source build is missing ${source}")
            endif()
          endforeach()
          add_library(astr_insitu_surface_filters STATIC ${ASTR_SURFACE_FILTER_SOURCES})
          set_source_files_properties(${ASTR_SURFACE_FILTER_SOURCES} PROPERTIES LANGUAGE CUDA)
          set_target_properties(astr_insitu_surface_filters PROPERTIES CUDA_STANDARD 17
            CUDA_STANDARD_REQUIRED YES CUDA_ARCHITECTURES "${CMAKE_CUDA_ARCHITECTURES}")
          target_compile_definitions(astr_insitu_surface_filters PRIVATE
            viskores_filter_contour_EXPORTS viskores_filter_geometry_refinement_EXPORTS)
          target_compile_options(astr_insitu_surface_filters PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:--fmad=false>")
          target_link_libraries(astr_insitu_surface_filters PRIVATE viskores::cont viskores::worklet
            viskores::cuda viskores::filter_core)
        endif()
      endif()
    endif()
endif()
if(BUILD_TESTING AND ASTR_BUILD_INSITU_DEVICE_PROBES)
  include(insitu_analysis_probes.cmake)
endif()

if(ASTR_WITH_CATALYST)
  set_target_properties(astr PROPERTIES ENABLE_EXPORTS YES)
  add_library(astr_catalyst_adapter STATIC catalyst_adapter.cpp insitu_mesh_adapter.cpp)
  target_include_directories(astr_catalyst_adapter PRIVATE .)
  if(ASTR_NATIVE_CUDA)
    target_compile_definitions(astr PRIVATE ASTR_INSITU_RESOURCE_OBSERVER)
    find_path(ASTR_EGL_INCLUDE_DIR EGL/eglext.h REQUIRED)
    find_package(Threads REQUIRED)
    get_filename_component(ASTR_COMPILER_BIN "${CMAKE_Fortran_COMPILER}" DIRECTORY)
    find_path(ASTR_NVML_INCLUDE_DIR nvml.h HINTS "${ASTR_COMPILER_BIN}/../../cuda/include" REQUIRED)
    target_sources(astr_catalyst_adapter PRIVATE insitu_device_map.cpp insitu_resource_observer.cpp)
    target_link_libraries(astr_catalyst_adapter PRIVATE Threads::Threads)
    target_compile_definitions(astr_catalyst_adapter PRIVATE ASTR_CUDA_RENDERER)
    target_include_directories(astr_catalyst_adapter PRIVATE ${ASTR_EGL_INCLUDE_DIR})
    target_include_directories(astr_catalyst_adapter PRIVATE ${ASTR_NVML_INCLUDE_DIR})
  elseif(ASTR_GPU_CPP_BACKEND STREQUAL "gpufusion" AND ASTR_WITH_INSITU_DEVICE_RENDERING)
    if(NOT TARGET astr_insitu_dcu_graphics)
      message(FATAL_ERROR "GPUFusion device rendering requires ASTR_DCU_GRAPHICS_MESA_ROOT")
    endif()
    target_compile_definitions(astr PRIVATE ASTR_INSITU_RESOURCE_OBSERVER)
    target_sources(astr_catalyst_adapter PRIVATE insitu_resource_observer.cpp)
    target_compile_definitions(astr_catalyst_adapter PRIVATE ASTR_DCU_RENDERER ASTR_INSITU_DCU_OBSERVER)
    target_include_directories(astr_catalyst_adapter PRIVATE ../src_gpu
      "${ASTR_DCU_GRAPHICS_INCLUDE}" "${ASTR_DCU_RUNTIME_INCLUDE}")
    target_link_libraries(astr_catalyst_adapter PRIVATE astr_insitu_dcu_graphics "${ASTR_DCU_RUNTIME_LIBRARY}")
  endif()
  set_target_properties(astr_catalyst_adapter PROPERTIES CXX_STANDARD 11 CXX_STANDARD_REQUIRED YES)
  target_compile_definitions(astr_catalyst_adapter INTERFACE ASTR_WITH_CATALYST)
  target_link_libraries(astr_catalyst_adapter PRIVATE catalyst::catalyst MPI::MPI_C ${CMAKE_DL_LIBS})
  target_link_libraries(astr PRIVATE astr_catalyst_adapter)
  if(BUILD_TESTING)
    add_executable(native_insitu_abi_probe EXCLUDE_FROM_ALL astr_precision.F90
      ../tests/gpu_validation/native_insitu_abi_probe.F90)
    set_target_properties(native_insitu_abi_probe PROPERTIES LINKER_LANGUAGE Fortran
      Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/native_insitu_abi_modules")
    target_include_directories(native_insitu_abi_probe PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/native_insitu_abi_modules")
    target_link_libraries(native_insitu_abi_probe PRIVATE astr_catalyst_adapter)
  endif()
  if(ASTR_WITH_INSITU_DEVICE_RENDERING)
    target_compile_definitions(astr PRIVATE ASTR_INSITU_DEVICE_RENDERING)
    if(ASTR_NATIVE_CUDA)
      find_package(CUDAToolkit REQUIRED)
      target_include_directories(astr_catalyst_adapter PRIVATE ${CUDAToolkit_INCLUDE_DIRS})
      target_link_libraries(astr_catalyst_adapter PRIVATE CUDA::cudart)
    endif()
    find_package(ParaView 6.1 REQUIRED COMPONENTS RemotingViews)
    find_package(VTK REQUIRED COMPONENTS RenderingOpenGL2 AcceleratorsVTKmCore IOCatalystConduit
      FiltersCore FiltersGeneral FiltersFlowPaths FiltersParallelFlowPaths)
    target_sources(astr_catalyst_adapter PRIVATE insitu_host_products.cpp)
    if(BUILD_TESTING)
      set_source_files_properties(insitu_host_products.cpp PROPERTIES COMPILE_DEFINITIONS ASTR_BUILD_TESTING)
    endif()
    set_target_properties(astr_catalyst_adapter PROPERTIES CXX_STANDARD 17)
    target_compile_definitions(astr_catalyst_adapter PRIVATE ASTR_INSITU_DEVICE_RENDERING)
    target_include_directories(astr_catalyst_adapter PRIVATE ../src_gpu)
    target_link_libraries(astr_catalyst_adapter PRIVATE VTK::RenderingOpenGL2
      VTK::AcceleratorsVTKmCore VTK::IOCatalystConduit ParaView::RemotingViews
      VTK::FiltersCore VTK::FiltersGeneral VTK::FiltersFlowPaths VTK::FiltersParallelFlowPaths)
    if(NOT ASTR_GPU_CPP_BACKEND STREQUAL "none")
      find_package(Python3 REQUIRED COMPONENTS Development.Embed)
      target_link_libraries(astr PRIVATE Python3::Python)
      if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
        # Match the render probes: ParaView's Python DSOs resolve through the host.
        target_link_options(astr PRIVATE "LINKER:--no-as-needed")
      endif()
    endif()
    vtk_module_autoinit(TARGETS astr_catalyst_adapter MODULES VTK::RenderingOpenGL2)
    # Python's narrow control bridge resolves only these exported local entry points.
    set_target_properties(astr PROPERTIES ENABLE_EXPORTS YES)
  endif()
  if(ASTR_WITH_INSITU_DEVICE)
    target_compile_definitions(astr_catalyst_adapter PRIVATE ASTR_INSITU_DEVICE_PRODUCTS)
    target_include_directories(astr_catalyst_adapter PRIVATE "${CUDAToolkit_INCLUDE_DIRS}")
    set(_astr_insitu_product_sources ../src_gpu/insitu_device_products.cu
      ../src_gpu/insitu_plane_products.cu)
    if(ASTR_WITH_INSITU_DEVICE_RENDERING)
      list(APPEND _astr_insitu_product_sources ../src_gpu/insitu_device_line_products.cu
        ../src_gpu/insitu_device_line_cartesian.cu ../src_gpu/insitu_device_line_physical.cu
        ../src_gpu/insitu_device_wall_trace_products.cu)
    endif()
    add_library(astr_insitu_device_products STATIC ${_astr_insitu_product_sources})
    if(BUILD_TESTING)
      set_source_files_properties(${_astr_insitu_product_sources} PROPERTIES
        COMPILE_DEFINITIONS ASTR_BUILD_TESTING)
    endif()
    set_target_properties(astr_insitu_device_products PROPERTIES CUDA_STANDARD 17
      CUDA_STANDARD_REQUIRED YES CUDA_ARCHITECTURES "${CMAKE_CUDA_ARCHITECTURES}")
    target_include_directories(astr_insitu_device_products PRIVATE . ../src_gpu)
    target_compile_options(astr_insitu_device_products PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:--fmad=false>")
    target_link_libraries(astr_insitu_device_products PRIVATE astr_catalyst_adapter astr_catalog_json
      astr_insitu_device_analysis viskores::filter_core)
    if(ASTR_WITH_INSITU_DEVICE_RENDERING)
      if(TARGET astr_insitu_surface_filters)
        target_link_libraries(astr_insitu_device_products PRIVATE astr_insitu_surface_filters)
      else()
        target_link_libraries(astr_insitu_device_products PRIVATE
          viskores::filter_contour viskores::filter_geometry_refinement)
      endif()
    endif()
    if(TARGET astr_insitu_flying_edges)
      target_link_libraries(astr_insitu_device_products PRIVATE astr_insitu_flying_edges)
    else()
      target_link_libraries(astr_insitu_device_products PRIVATE viskores::filter_contour)
    endif()
    target_compile_definitions(astr PRIVATE ASTR_INSITU_DEVICE_PRODUCTS)
    if(ASTR_WITH_INSITU_DEVICE_RENDERING)
      target_compile_definitions(astr_insitu_device_products PRIVATE ASTR_INSITU_DEVICE_RENDERING)
      if(ASTR_GPU_CPP_BACKEND STREQUAL "gpufusion")
        target_compile_definitions(astr_insitu_device_products PRIVATE ASTR_DCU_RENDERER)
        target_link_options(astr PRIVATE "${_astr_insitu_dcu_link}")
        # GPUFusion's standalone -dlink is a placeholder; register the image at the final link.
        string(REGEX MATCHALL "--offload-arch=[^ \t]+" _astr_insitu_dcu_arch "${CMAKE_CUDA_FLAGS}")
        target_link_options(astr PRIVATE "$<HOST_LINK:-rdc=true;${_astr_insitu_dcu_arch}>")
      endif()
    endif()
    target_link_libraries(astr PRIVATE astr_insitu_device_products)
    if(BUILD_TESTING AND ASTR_WITH_INSITU_DEVICE_RENDERING)
      find_package(Python3 REQUIRED COMPONENTS Development.Embed)
      add_executable(insitu_runtime_plane_probe EXCLUDE_FROM_ALL ../tests/gpu_validation/insitu_runtime_plane_probe.cu)
      set_target_properties(insitu_runtime_plane_probe PROPERTIES CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED YES
        CUDA_ARCHITECTURES "${CMAKE_CUDA_ARCHITECTURES}")
      target_include_directories(insitu_runtime_plane_probe PRIVATE . ../src_gpu)
      target_compile_options(insitu_runtime_plane_probe PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:--fmad=false>")
      target_link_libraries(insitu_runtime_plane_probe PRIVATE astr_insitu_device_products
        viskores::cont viskores::worklet viskores::cuda MPI::MPI_C Python3::Python)
      if(ASTR_GPU_CPP_BACKEND STREQUAL "gpufusion")
        target_link_options(insitu_runtime_plane_probe PRIVATE "${_astr_insitu_dcu_link}")
      endif()
      if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
        # Match the existing wall probe: retain Python for ParaView's module DSOs.
        target_link_options(insitu_runtime_plane_probe PRIVATE "LINKER:--no-as-needed")
      endif()
    endif()
  endif()
  if(BUILD_TESTING)
    if(ASTR_BUILD_INSITU_DEVICE_PROBES)
      find_package(VTK REQUIRED COMPONENTS CommonCore CommonMath)
      find_package(VTK REQUIRED COMPONENTS RenderingOpenGL2)
      add_executable(insitu_graphics_interop_probe EXCLUDE_FROM_ALL
        ../tests/gpu_validation/insitu_graphics_interop_probe.cu insitu_device_map.cpp)
      set_target_properties(insitu_graphics_interop_probe PROPERTIES CUDA_STANDARD 17
        CUDA_STANDARD_REQUIRED YES CUDA_ARCHITECTURES "${CMAKE_CUDA_ARCHITECTURES}")
      target_include_directories(insitu_graphics_interop_probe PRIVATE ../src_gpu ${ASTR_EGL_INCLUDE_DIR})
      target_link_libraries(insitu_graphics_interop_probe PRIVATE VTK::RenderingOpenGL2 ${CMAKE_DL_LIBS})
      if(ASTR_BUILD_INSITU_RENDER_PROBES)
        find_package(VTK REQUIRED COMPONENTS AcceleratorsVTKmCore IOCatalystConduit)
        add_executable(insitu_standard_device_probe EXCLUDE_FROM_ALL
          ../tests/gpu_validation/insitu_standard_device_probe.cu insitu_device_map.cpp)
        set_target_properties(insitu_standard_device_probe PROPERTIES CUDA_STANDARD 17
          CUDA_STANDARD_REQUIRED YES CUDA_ARCHITECTURES "${CMAKE_CUDA_ARCHITECTURES}")
        target_include_directories(insitu_standard_device_probe PRIVATE ../src_gpu ${ASTR_EGL_INCLUDE_DIR})
        target_compile_options(insitu_standard_device_probe PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:--fmad=false>")
        if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
          # Match the solver: allow an explicitly selected rendering library overlay.
          target_link_options(insitu_standard_device_probe PRIVATE "LINKER:--enable-new-dtags")
        endif()
        target_link_libraries(insitu_standard_device_probe PRIVATE VTK::RenderingOpenGL2
          VTK::AcceleratorsVTKmCore VTK::IOCatalystConduit catalyst::catalyst
          viskores::cont viskores::cuda ${CMAKE_DL_LIBS})
        vtk_module_autoinit(TARGETS insitu_standard_device_probe MODULES VTK::RenderingOpenGL2)
      endif()
      add_executable(insitu_device_compiler_probe EXCLUDE_FROM_ALL
        ../tests/gpu_validation/insitu_device_compiler_probe.cu)
      add_executable(insitu_device_rk45_probe EXCLUDE_FROM_ALL
        ../tests/gpu_validation/insitu_device_rk45_probe.cu)
      add_executable(native_precision_rk45_gpu_probe EXCLUDE_FROM_ALL
        ../tests/gpu_validation/native_precision_rk45_probe.cu)
      add_executable(insitu_wall_trace_gpu_probe EXCLUDE_FROM_ALL
        ../tests/gpu_validation/insitu_wall_trace_probe.cu)
      add_library(insitu_vortex_math_gpu_probe SHARED EXCLUDE_FROM_ALL
        ../tests/gpu_validation/insitu_vortex_math_probe.cu)
      set_target_properties(insitu_vortex_math_gpu_probe PROPERTIES CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED YES
        CUDA_ARCHITECTURES "${CMAKE_CUDA_ARCHITECTURES}")
      target_include_directories(insitu_vortex_math_gpu_probe PRIVATE .)
      target_compile_options(insitu_vortex_math_gpu_probe PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:--fmad=false>")
      target_include_directories(insitu_wall_trace_gpu_probe PRIVATE . ../src_gpu)
      add_executable(insitu_device_trace_probe EXCLUDE_FROM_ALL
        ../tests/gpu_validation/insitu_device_trace_probe.cu)
      add_executable(insitu_device_peer_probe EXCLUDE_FROM_ALL
        ../tests/gpu_validation/insitu_device_peer_probe.cu)
      target_include_directories(insitu_device_trace_probe PRIVATE . ../src_gpu)
      foreach(probe insitu_device_compiler_probe insitu_device_rk45_probe native_precision_rk45_gpu_probe insitu_wall_trace_gpu_probe
          insitu_device_trace_probe insitu_device_peer_probe)
        set_target_properties(${probe} PROPERTIES CUDA_STANDARD 17
          CUDA_STANDARD_REQUIRED YES CUDA_ARCHITECTURES "${CMAKE_CUDA_ARCHITECTURES}")
        target_compile_options(${probe} PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:--fmad=false>")
      endforeach()
      target_include_directories(native_precision_rk45_gpu_probe PRIVATE . ../src_gpu)
      target_include_directories(insitu_device_rk45_probe PRIVATE . ../src_gpu)
      target_link_libraries(insitu_device_rk45_probe PRIVATE VTK::CommonMath VTK::CommonCore VTK::vtksys)
      add_executable(insitu_vtk_length_audit EXCLUDE_FROM_ALL
        ../tests/gpu_validation/insitu_vtk_length_audit.cpp)
      target_link_libraries(insitu_vtk_length_audit PRIVATE VTK::CommonMath VTK::CommonCore VTK::vtksys)
      if(ASTR_INSITU_PATCHED_STREAMTRACER_SOURCE)
        find_package(VTK REQUIRED COMPONENTS FiltersFlowPaths)
        add_executable(insitu_streamtracer_length_probe EXCLUDE_FROM_ALL
          ../tests/gpu_validation/insitu_streamtracer_length_probe.cpp)
        add_executable(insitu_streamtracer_length_fixed_probe EXCLUDE_FROM_ALL
          ../tests/gpu_validation/insitu_streamtracer_length_probe.cpp
          "${ASTR_INSITU_PATCHED_STREAMTRACER_SOURCE}")
        foreach(probe insitu_streamtracer_length_probe insitu_streamtracer_length_fixed_probe)
          target_link_libraries(${probe} PRIVATE VTK::FiltersFlowPaths)
        endforeach()
        # Link the patched translation unit only into the private reference probe.
        # It does not overwrite or install any validated VTK library.
        target_compile_definitions(insitu_streamtracer_length_fixed_probe PRIVATE vtkFiltersFlowPaths_EXPORTS)
      endif()
      if(Viskores_DIR)
        find_package(VTK REQUIRED COMPONENTS CommonDataModel IOXML)
        target_compile_definitions(insitu_device_geometry_probe PRIVATE ASTR_INSITU_VTK_ORACLE)
        target_link_libraries(insitu_device_geometry_probe PRIVATE VTK::CommonDataModel VTK::IOXML)
        add_executable(insitu_allocation_guard_probe EXCLUDE_FROM_ALL
          ../tests/gpu_validation/insitu_allocation_guard_probe.cu)
        set_target_properties(insitu_allocation_guard_probe PROPERTIES CUDA_STANDARD 17
          CUDA_STANDARD_REQUIRED YES CUDA_ARCHITECTURES "${CMAKE_CUDA_ARCHITECTURES}")
        target_link_libraries(insitu_allocation_guard_probe PRIVATE viskores::cont viskores::cuda)
        add_executable(insitu_shared_allocation_probe EXCLUDE_FROM_ALL
          ../tests/gpu_validation/insitu_shared_allocation_probe.cpp)
        set_target_properties(insitu_shared_allocation_probe PROPERTIES CXX_STANDARD 11
          CXX_STANDARD_REQUIRED YES ENABLE_EXPORTS YES)
        target_link_libraries(insitu_shared_allocation_probe PRIVATE astr_catalyst_adapter
          viskores::cont VTK::RenderingOpenGL2 MPI::MPI_C)
        if(ASTR_GPU_CPP_BACKEND STREQUAL "gpufusion" AND ASTR_WITH_INSITU_DEVICE_RENDERING)
          target_include_directories(insitu_shared_allocation_probe PRIVATE "${ASTR_DCU_RUNTIME_INCLUDE}")
          target_link_libraries(insitu_shared_allocation_probe PRIVATE "${ASTR_DCU_RUNTIME_LIBRARY}")
        else()
          target_link_libraries(insitu_shared_allocation_probe PRIVATE CUDA::cudart)
        endif()
        add_executable(insitu_viskores_rk45_probe EXCLUDE_FROM_ALL
          ../tests/gpu_validation/insitu_viskores_rk45_probe.cu)
        set_target_properties(insitu_viskores_rk45_probe PROPERTIES CUDA_STANDARD 17
          CUDA_STANDARD_REQUIRED YES CUDA_ARCHITECTURES "${CMAKE_CUDA_ARCHITECTURES}")
        target_include_directories(insitu_viskores_rk45_probe PRIVATE . ../src_gpu)
        target_compile_options(insitu_viskores_rk45_probe PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:--fmad=false>")
        target_link_libraries(insitu_viskores_rk45_probe PRIVATE viskores::cont viskores::worklet viskores::cuda)
        add_executable(insitu_viskores_trace_probe EXCLUDE_FROM_ALL
          ../tests/gpu_validation/insitu_viskores_trace_probe.cu)
        set_target_properties(insitu_viskores_trace_probe PROPERTIES CUDA_STANDARD 17
          CUDA_STANDARD_REQUIRED YES CUDA_ARCHITECTURES "${CMAKE_CUDA_ARCHITECTURES}")
        target_include_directories(insitu_viskores_trace_probe PRIVATE . ../src_gpu)
        target_compile_options(insitu_viskores_trace_probe PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:--fmad=false>")
        target_link_libraries(insitu_viskores_trace_probe PRIVATE
          viskores::cont viskores::worklet viskores::cuda MPI::MPI_C)
        add_executable(insitu_curve_inverse_probe EXCLUDE_FROM_ALL
          ../tests/gpu_validation/insitu_curve_inverse_probe.cu)
        set_target_properties(insitu_curve_inverse_probe PROPERTIES CUDA_STANDARD 17
          CUDA_STANDARD_REQUIRED YES CUDA_ARCHITECTURES "${CMAKE_CUDA_ARCHITECTURES}")
        target_include_directories(insitu_curve_inverse_probe PRIVATE . ../src_gpu)
        target_compile_options(insitu_curve_inverse_probe PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:--fmad=false>")
        target_link_libraries(insitu_curve_inverse_probe PRIVATE viskores::cont viskores::worklet viskores::cuda)
        add_executable(insitu_device_wall_probe EXCLUDE_FROM_ALL
          ../tests/gpu_validation/insitu_device_wall_probe.cu)
        set_target_properties(insitu_device_wall_probe PROPERTIES CUDA_STANDARD 17
          CUDA_STANDARD_REQUIRED YES CUDA_ARCHITECTURES "${CMAKE_CUDA_ARCHITECTURES}")
        target_include_directories(insitu_device_wall_probe PRIVATE . ../src_gpu)
        target_compile_options(insitu_device_wall_probe PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:--fmad=false>")
        find_package(Python3 REQUIRED COMPONENTS Development.Embed)
        target_link_libraries(insitu_device_wall_probe PRIVATE
          viskores::cont viskores::worklet viskores::cuda MPI::MPI_C astr_catalyst_adapter Python3::Python)
        if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
          # ParaView's Python module DSOs resolve through the embedding process.
          target_link_options(insitu_device_wall_probe PRIVATE "LINKER:--no-as-needed")
        endif()
      endif()
    endif()
    add_library(insitu_allocation_fault SHARED EXCLUDE_FROM_ALL ../tests/gpu_validation/insitu_allocation_fault.cpp)
    target_link_libraries(insitu_allocation_fault PRIVATE ${CMAKE_DL_LIBS})
    if(ASTR_WITH_CUDA)
      add_executable(insitu_device_map_probe EXCLUDE_FROM_ALL ../tests/gpu_validation/insitu_device_map_probe.cuf)
      set_target_properties(insitu_device_map_probe PROPERTIES LINKER_LANGUAGE Fortran)
      target_link_libraries(insitu_device_map_probe PRIVATE astr_catalyst_adapter MPI::MPI_Fortran)
    endif()
  endif()
  # Keep NVHPC's CUDA Fortran device-link path authoritative.
  if(ASTR_GPU_CPP_BACKEND STREQUAL "none")
    set_target_properties(astr PROPERTIES LINKER_LANGUAGE Fortran)
  endif()
endif()

if(ASTR_WITH_AIR5_CHEMISTRY)
  target_compile_definitions(astr PRIVATE ASTR_AIR5_CHEMISTRY)
endif()

set(ASTR_AIR5_REFERENCE_LEVEL "off" CACHE STRING "Test-only CPU full-flow chemistry reference: off, 11 or 12")
set_property(CACHE ASTR_AIR5_REFERENCE_LEVEL PROPERTY STRINGS off 11 12)
if(NOT ASTR_AIR5_REFERENCE_LEVEL STREQUAL "off")
  if(NOT ASTR_AIR5_REFERENCE_LEVEL MATCHES "^(11|12)$" OR
     NOT BUILD_TESTING OR NOT ASTR_WITH_AIR5_CHEMISTRY OR ASTR_WITH_CUDA)
    message(FATAL_ERROR "AIR5 reference levels 11/12 require a CPU-only AIR5 test build")
  endif()
  target_compile_definitions(astr PRIVATE ASTR_AIR5_REFERENCE_LEVEL=${ASTR_AIR5_REFERENCE_LEVEL})
endif()

# This capability is needed by the production transport, not only its probes.
if(ASTR_WITH_CUDA)
  include(CheckFortranSourceCompiles)
  include(CMakePushCheckState)
  cmake_push_check_state(RESET)
  set(CMAKE_REQUIRED_LIBRARIES MPI::MPI_Fortran)
  check_fortran_source_compiles("
      program cuda_query_link_test
      use iso_c_binding, only: c_int
      interface
        function query() bind(C,name='MPIX_Query_cuda_support')
          import c_int
          integer(c_int) :: query
        end function query
      end interface
      print *, query()
      end program cuda_query_link_test
  " ASTR_HAS_MPI_CUDA_QUERY)
  cmake_pop_check_state()
  if(ASTR_HAS_MPI_CUDA_QUERY)
    target_compile_definitions(astr PRIVATE ASTR_MPI_CUDA_AWARE_QUERY)
  else()
    message(STATUS "CUDA-aware query unavailable; host transport remains supported")
  endif()
  if(BUILD_TESTING AND ASTR_WITH_CATALYST)
    add_executable(insitu_device_velocity_probe EXCLUDE_FROM_ALL
      constdef.F90 ../src_gpu/output_derivatives_gpu.cuf
      ../src_gpu/insitu_device_velocity.cuf ../tests/gpu_validation/insitu_device_velocity_probe.cuf)
    set_target_properties(insitu_device_velocity_probe PROPERTIES LINKER_LANGUAGE Fortran
      Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/insitu_device_velocity_modules")
    target_include_directories(insitu_device_velocity_probe PRIVATE
      "${CMAKE_CURRENT_BINARY_DIR}/insitu_device_velocity_modules")
    target_link_libraries(insitu_device_velocity_probe PRIVATE MPI::MPI_Fortran)
    add_executable(insitu_device_fields_probe EXCLUDE_FROM_ALL
      constdef.F90 ../src_gpu/output_derivatives_gpu.cuf ../src_gpu/insitu_device_velocity.cuf
      ../tests/gpu_validation/insitu_device_fields_probe.cuf)
    set_target_properties(insitu_device_fields_probe PROPERTIES LINKER_LANGUAGE Fortran
      Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/insitu_device_fields_modules")
    target_include_directories(insitu_device_fields_probe PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/insitu_device_fields_modules")
    target_link_libraries(insitu_device_fields_probe PRIVATE MPI::MPI_Fortran)
    add_executable(insitu_device_boundary_probe EXCLUDE_FROM_ALL
      constdef.F90 ../src_gpu/output_derivatives_gpu.cuf ../src_gpu/insitu_device_velocity.cuf
      ../tests/gpu_validation/insitu_device_boundary_probe.cuf)
    set_target_properties(insitu_device_boundary_probe PROPERTIES LINKER_LANGUAGE Fortran
      Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/insitu_device_boundary_modules")
    target_include_directories(insitu_device_boundary_probe PRIVATE
      "${CMAKE_CURRENT_BINARY_DIR}/insitu_device_boundary_modules")
    target_link_libraries(insitu_device_boundary_probe PRIVATE MPI::MPI_Fortran)
    if(ASTR_INSITU_VELOCITY_DEBUG)
      target_compile_definitions(insitu_device_velocity_probe PRIVATE ASTR_INSITU_VELOCITY_DEBUG)
    endif()
    if(ASTR_HAS_MPI_CUDA_QUERY)
      target_compile_definitions(insitu_device_velocity_probe PRIVATE ASTR_MPI_CUDA_AWARE_QUERY)
      target_compile_definitions(insitu_device_fields_probe PRIVATE ASTR_MPI_CUDA_AWARE_QUERY)
      target_compile_definitions(insitu_device_boundary_probe PRIVATE ASTR_MPI_CUDA_AWARE_QUERY)
    endif()
  endif()
endif()

if(BUILD_TESTING)
  target_compile_definitions(astr PRIVATE ASTR_BUILD_TESTING)

  add_executable(checkpoint_bundle_probe EXCLUDE_FROM_ALL
    insitu_checkpoint_batch.F90 checkpoint_bundle.F90 ../tests/gpu_validation/checkpoint_bundle_probe.F90)
  set_target_properties(checkpoint_bundle_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/checkpoint_bundle_modules")
  target_include_directories(checkpoint_bundle_probe PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/checkpoint_bundle_modules")
  target_link_libraries(checkpoint_bundle_probe PRIVATE MPI::MPI_Fortran astr_checkpoint_filesystem)

  add_library(checkpoint_slab_fault SHARED EXCLUDE_FROM_ALL ../tests/gpu_validation/checkpoint_slab_fault.c)
  target_include_directories(checkpoint_slab_fault PRIVATE ${HDF5_INCLUDE_DIRS})
  target_link_libraries(checkpoint_slab_fault PRIVATE MPI::MPI_C ${HDF5_LIBRARIES} ${CMAKE_DL_LIBS})

  add_executable(checkpoint_state_probe EXCLUDE_FROM_ALL
    parallel_slab_io.F90 checkpoint_state_io.F90 insitu_time_integral.F90 insitu_velocity_statistics.F90
    ../tests/gpu_validation/checkpoint_probe_mpi_counts.F90
    ../tests/gpu_validation/checkpoint_state_probe.F90)
  set_target_properties(checkpoint_state_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/checkpoint_state_modules")
  target_include_directories(checkpoint_state_probe PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/checkpoint_state_modules")
  target_link_libraries(checkpoint_state_probe PRIVATE MPI::MPI_Fortran)

  add_executable(output_config_probe EXCLUDE_FROM_ALL
    insitu_schedule.F90 adaptive_output.F90 output_config.F90 ../tests/gpu_validation/output_config_probe.F90)
  set_target_properties(output_config_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/output_config_modules")
  target_include_directories(output_config_probe PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/output_config_modules")
  target_link_libraries(output_config_probe PRIVATE MPI::MPI_Fortran)

  add_executable(output_config_collective_probe EXCLUDE_FROM_ALL
    insitu_schedule.F90 adaptive_output.F90 output_config.F90 ../tests/gpu_validation/output_config_collective_probe.F90)
  set_target_properties(output_config_collective_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/output_collective_modules")
  target_include_directories(output_config_collective_probe PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/output_collective_modules")
  target_link_libraries(output_config_collective_probe PRIVATE MPI::MPI_Fortran)

  add_executable(insitu_checkpoint_batch_probe EXCLUDE_FROM_ALL
    insitu_checkpoint_batch.F90 ../tests/gpu_validation/insitu_checkpoint_batch_probe.F90)
  set_target_properties(insitu_checkpoint_batch_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/insitu_batch_modules")
  target_include_directories(insitu_checkpoint_batch_probe PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/insitu_batch_modules")
  target_link_libraries(insitu_checkpoint_batch_probe PRIVATE MPI::MPI_Fortran)

  add_executable(insitu_spatial_statistics_probe EXCLUDE_FROM_ALL
    insitu_time_integral.F90 insitu_velocity_statistics.F90 insitu_spatial_statistics.F90
    ../tests/gpu_validation/insitu_spatial_statistics_probe.F90)
  set_target_properties(insitu_spatial_statistics_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/insitu_spatial_modules")
  target_include_directories(insitu_spatial_statistics_probe PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/insitu_spatial_modules")
  target_link_libraries(insitu_spatial_statistics_probe PRIVATE MPI::MPI_Fortran)

  add_executable(insitu_sample_moments_probe EXCLUDE_FROM_ALL astr_precision.F90
    insitu_time_integral.F90 insitu_velocity_statistics.F90 insitu_sample_moments.F90
    ../tests/gpu_validation/insitu_sample_moments_probe.F90)
  set_target_properties(insitu_sample_moments_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/insitu_sample_moments_modules")
  target_include_directories(insitu_sample_moments_probe PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/insitu_sample_moments_modules")
  target_link_libraries(insitu_sample_moments_probe PRIVATE MPI::MPI_Fortran)
  if(ASTR_WITH_CUDA)
    target_sources(insitu_sample_moments_probe PRIVATE ../src_gpu/gpu_check.cuf
      ../src_gpu/insitu_sample_moments_gpu.cuf)
  endif()

  add_executable(insitu_boundary_layer_probe EXCLUDE_FROM_ALL astr_precision.F90
    insitu_time_integral.F90 insitu_boundary_layer.F90 index_slice_stencil.F90
    ../tests/gpu_validation/insitu_boundary_layer_probe.F90)
  set_target_properties(insitu_boundary_layer_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/insitu_boundary_layer_modules")
  target_include_directories(insitu_boundary_layer_probe PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/insitu_boundary_layer_modules")
  target_link_libraries(insitu_boundary_layer_probe PRIVATE MPI::MPI_Fortran)
  if(ASTR_WITH_CUDA)
    target_sources(insitu_boundary_layer_probe PRIVATE ../src_gpu/gpu_check.cuf
      ../src_gpu/insitu_boundary_layer_gpu.cuf)
  endif()

  add_executable(insitu_selected_statistics_probe EXCLUDE_FROM_ALL astr_precision.F90
    insitu_schedule.F90 adaptive_output.F90 insitu_run_config.F90 index_slice_stencil.F90
    insitu_time_integral.F90 insitu_velocity_statistics.F90 insitu_sample_moments.F90
    insitu_selected_statistics.F90 ../tests/gpu_validation/insitu_selected_statistics_probe.F90)
  set_target_properties(insitu_selected_statistics_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/insitu_selected_modules")
  target_include_directories(insitu_selected_statistics_probe PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/insitu_selected_modules")
  target_link_libraries(insitu_selected_statistics_probe PRIVATE MPI::MPI_Fortran)
  if(ASTR_WITH_CUDA)
    target_sources(insitu_selected_statistics_probe PRIVATE ../src_gpu/gpu_check.cuf
      ../src_gpu/insitu_sample_moments_gpu.cuf)
  endif()

  add_executable(insitu_geometry_probe EXCLUDE_FROM_ALL
    insitu_geometry.F90 ../tests/gpu_validation/insitu_geometry_probe.F90)
  set_target_properties(insitu_geometry_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/insitu_geometry_modules")
  target_include_directories(insitu_geometry_probe PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/insitu_geometry_modules")

  add_executable(insitu_velocity_statistics_probe EXCLUDE_FROM_ALL
    insitu_time_integral.F90 insitu_velocity_statistics.F90
    ../tests/gpu_validation/insitu_velocity_statistics_probe.F90)
  set_target_properties(insitu_velocity_statistics_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/insitu_velocity_modules")
  target_include_directories(insitu_velocity_statistics_probe PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/insitu_velocity_modules")

  add_executable(insitu_time_integral_probe EXCLUDE_FROM_ALL
    insitu_time_integral.F90 ../tests/gpu_validation/insitu_time_integral_probe.F90)
  set_target_properties(insitu_time_integral_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/insitu_integral_modules")
  target_include_directories(insitu_time_integral_probe PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/insitu_integral_modules")

  add_executable(insitu_wall_separation_probe EXCLUDE_FROM_ALL
    insitu_wall_separation.F90 ../tests/gpu_validation/insitu_wall_separation_probe.F90)
  set_target_properties(insitu_wall_separation_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/insitu_separation_modules")
  target_include_directories(insitu_wall_separation_probe PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/insitu_separation_modules")

  add_executable(insitu_schedule_probe EXCLUDE_FROM_ALL
    insitu_schedule.F90 ../tests/gpu_validation/insitu_schedule_probe.F90)
  set_target_properties(insitu_schedule_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/insitu_schedule_modules")
  target_include_directories(insitu_schedule_probe PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/insitu_schedule_modules")

  add_executable(adaptive_output_probe EXCLUDE_FROM_ALL
    insitu_schedule.F90 adaptive_output.F90 ../tests/gpu_validation/adaptive_output_probe.F90)
  set_target_properties(adaptive_output_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/adaptive_output_modules")
  target_include_directories(adaptive_output_probe PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/adaptive_output_modules")
  target_link_libraries(adaptive_output_probe PRIVATE MPI::MPI_Fortran)

  add_executable(insitu_product_schedule_probe EXCLUDE_FROM_ALL
    insitu_schedule.F90 adaptive_output.F90 insitu_run_config.F90 insitu_product_schedule.F90
    ../tests/gpu_validation/insitu_product_schedule_probe.F90)
  set_target_properties(insitu_product_schedule_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/insitu_product_schedule_modules")
  target_include_directories(insitu_product_schedule_probe PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/insitu_product_schedule_modules")
  target_link_libraries(insitu_product_schedule_probe PRIVATE MPI::MPI_Fortran)

  add_executable(insitu_resource_budget_probe EXCLUDE_FROM_ALL
    insitu_resource_budget.F90 ../tests/gpu_validation/insitu_resource_budget_probe.F90)
  set_target_properties(insitu_resource_budget_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/insitu_resource_modules")
  target_include_directories(insitu_resource_budget_probe PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/insitu_resource_modules")

  add_executable(insitu_run_config_probe EXCLUDE_FROM_ALL
    insitu_schedule.F90 adaptive_output.F90 insitu_run_config.F90 ../tests/gpu_validation/insitu_run_config_probe.F90)
  set_target_properties(insitu_run_config_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/insitu_config_modules")
  target_include_directories(insitu_run_config_probe PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/insitu_config_modules")
  target_link_libraries(insitu_run_config_probe PRIVATE MPI::MPI_Fortran)

  add_executable(insitu_config_collective_probe EXCLUDE_FROM_ALL
    insitu_schedule.F90 adaptive_output.F90 insitu_run_config.F90 insitu_config_collective.F90
    ../tests/gpu_validation/insitu_config_collective_probe.F90)
  set_target_properties(insitu_config_collective_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/insitu_collective_modules")
  target_include_directories(insitu_config_collective_probe PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/insitu_collective_modules")
  target_link_libraries(insitu_config_collective_probe PRIVATE MPI::MPI_Fortran)

  add_executable(insitu_runtime_probe EXCLUDE_FROM_ALL
    insitu_runtime.F90 ../tests/gpu_validation/insitu_runtime_probe.F90)
  set_target_properties(insitu_runtime_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/insitu_probe_modules"
    LINKER_LANGUAGE Fortran)
  target_include_directories(insitu_runtime_probe PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/insitu_probe_modules")
  target_link_libraries(insitu_runtime_probe PRIVATE MPI::MPI_Fortran)
  if(ASTR_WITH_CATALYST)
    target_link_libraries(insitu_runtime_probe PRIVATE astr_catalyst_adapter)
  endif()

if(ASTR_WITH_AIR5_CHEMISTRY)
  add_executable(air5_frozen_source_probe EXCLUDE_FROM_ALL
    chemistry_air5_data.F90 chemistry_core.F90 chemistry_properties.F90
    chemistry_kinetics.F90
    ../tests/gpu_validation/air5_frozen_source_probe.F90)
  if(ASTR_WITH_CUDA)
    target_sources(air5_frozen_source_probe PRIVATE
      ../src_gpu/gpu_check.cuf ../src_gpu/chemistry_core_gpu.cuf
      ../src_gpu/chemistry_relaxation_gpu.cuf ../src_gpu/chemistry_kinetics_gpu.cuf)
  endif()
  set_target_properties(air5_frozen_source_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/frozen_source_mod")
  target_include_directories(air5_frozen_source_probe PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/frozen_source_mod")
  target_link_libraries(air5_frozen_source_probe PRIVATE MPI::MPI_Fortran)
  add_executable(chemistry_compensation_lifecycle_probe EXCLUDE_FROM_ALL
    chemistry_compensation.F90
    ../tests/gpu_validation/chemistry_compensation_lifecycle_probe.F90)
  set_target_properties(chemistry_compensation_lifecycle_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/compensation_lifecycle_modules")
  target_include_directories(chemistry_compensation_lifecycle_probe PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/compensation_lifecycle_modules")
  target_link_libraries(chemistry_compensation_lifecycle_probe PRIVATE MPI::MPI_Fortran)
  add_executable(chemistry_ros2_roundoff_probe EXCLUDE_FROM_ALL
    chemistry_air5_data.F90 chemistry_core.F90 chemistry_properties.F90
    chemistry_kinetics.F90
    ../tests/gpu_validation/chemistry_ros2_roundoff_probe.F90)
  set_target_properties(chemistry_ros2_roundoff_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/chemistry_ros2_roundoff_probe_modules")
  target_include_directories(chemistry_ros2_roundoff_probe PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/chemistry_ros2_roundoff_probe_modules")
endif()

if(ASTR_WITH_AIR5_CHEMISTRY)
  add_executable(air5_characteristic_thermo_probe EXCLUDE_FROM_ALL
    chemistry_air5_data.F90 chemistry_core.F90 chemistry_properties.F90
    chemistry_characteristic.F90
    ../tests/gpu_validation/air5_characteristic_thermo_probe.F90)
  set_target_properties(air5_characteristic_thermo_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/characteristic_thermo_mod")
  target_include_directories(air5_characteristic_thermo_probe PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/characteristic_thermo_mod")
  add_executable(air5_pressure_outlet_probe EXCLUDE_FROM_ALL
    chemistry_air5_data.F90 chemistry_core.F90 chemistry_properties.F90
    chemistry_boundary_state.F90
    ../tests/gpu_validation/air5_pressure_outlet_probe.F90)
  set_target_properties(air5_pressure_outlet_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/pressure_outlet_mod")
  target_include_directories(air5_pressure_outlet_probe PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/pressure_outlet_mod")
  add_executable(air5_transport_roundoff_probe EXCLUDE_FROM_ALL
    chemistry_air5_data.F90 chemistry_core.F90
    ../tests/gpu_validation/air5_transport_roundoff_probe.F90)
  set_target_properties(air5_transport_roundoff_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/transport_roundoff_mod")
  target_include_directories(air5_transport_roundoff_probe PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/transport_roundoff_mod")
endif()

add_executable(boundary_contract_cpu_probe EXCLUDE_FROM_ALL
  perfect_gas_boundary.F90 ../tests/gpu_validation/boundary_contract_probe.F90)
set_target_properties(boundary_contract_cpu_probe PROPERTIES
  Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/boundary_contract_cpu_modules")
target_include_directories(boundary_contract_cpu_probe PRIVATE
  "${CMAKE_CURRENT_BINARY_DIR}/boundary_contract_cpu_modules")

add_executable(nscbc_incident_cpu_probe EXCLUDE_FROM_ALL
  nscbc_incident.F90 ../tests/gpu_validation/nscbc_incident_probe.F90)
set_target_properties(nscbc_incident_cpu_probe PROPERTIES
  Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/nscbc_incident_cpu_modules")
target_include_directories(nscbc_incident_cpu_probe PRIVATE
  "${CMAKE_CURRENT_BINARY_DIR}/nscbc_incident_cpu_modules")

if(BUILD_TESTING)
  # Isolate probe modules from the production boundary modules.
  add_executable(high_order_boundary_cpu_probe EXCLUDE_FROM_ALL
    boundary_high_order.F90 ../tests/gpu_validation/high_order_boundary_probe.F90)
  target_compile_definitions(high_order_boundary_cpu_probe PRIVATE ASTR_BUILD_TESTING)
  set_target_properties(high_order_boundary_cpu_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/high_order_boundary_cpu_modules")
  target_include_directories(high_order_boundary_cpu_probe PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/high_order_boundary_cpu_modules")
  if(ASTR_WITH_CUDA)
    add_executable(high_order_boundary_gpu_probe EXCLUDE_FROM_ALL
      boundary_high_order.F90 ../src_gpu/boundary_high_order_gpu.cuf
      ../tests/gpu_validation/high_order_boundary_probe.F90)
    target_compile_definitions(high_order_boundary_gpu_probe PRIVATE TEST_CUDA ASTR_BUILD_TESTING)
    set_target_properties(high_order_boundary_gpu_probe PROPERTIES
      Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/high_order_boundary_gpu_modules")
    target_include_directories(high_order_boundary_gpu_probe PRIVATE
      "${CMAKE_CURRENT_BINARY_DIR}/high_order_boundary_gpu_modules")
  endif()
endif()

add_executable(conservative_boundary_config_probe EXCLUDE_FROM_ALL
  perfect_gas_boundary.F90 conservative_boundary_config.F90
  ../tests/gpu_validation/conservative_boundary_config_probe.F90)
set_target_properties(conservative_boundary_config_probe PROPERTIES
  Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/boundary_config_modules")
target_include_directories(conservative_boundary_config_probe PRIVATE
  "${CMAKE_CURRENT_BINARY_DIR}/boundary_config_modules")
add_executable(boundary_faces_cpu_probe EXCLUDE_FROM_ALL
  perfect_gas_boundary.F90 conservative_boundary_faces.F90
  ../tests/gpu_validation/boundary_faces_probe.F90)
set_target_properties(boundary_faces_cpu_probe PROPERTIES
  Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/boundary_faces_cpu_modules")
target_include_directories(boundary_faces_cpu_probe PRIVATE
  "${CMAKE_CURRENT_BINARY_DIR}/boundary_faces_cpu_modules")

add_executable(benchmark_runtime_probe EXCLUDE_FROM_ALL
  benchmark_runtime.F90 ../tests/gpu_validation/benchmark_runtime_probe.F90)
set_target_properties(benchmark_runtime_probe PROPERTIES
  Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/benchmark_runtime_probe_modules")
target_include_directories(benchmark_runtime_probe PRIVATE
  "${CMAKE_CURRENT_BINARY_DIR}/benchmark_runtime_probe_modules")
target_link_libraries(benchmark_runtime_probe PRIVATE MPI::MPI_Fortran)

if(BUILD_TESTING)
  add_executable(compact_line_cpu_probe EXCLUDE_FROM_ALL
    compact_line_solver.F90 ../tests/gpu_validation/compact_line_solver_probe.F90)
  set_target_properties(compact_line_cpu_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/compact_line_cpu_modules")
  target_include_directories(compact_line_cpu_probe PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/compact_line_cpu_modules")
  if(ASTR_WITH_CUDA)
    add_executable(compact_line_gpu_probe EXCLUDE_FROM_ALL
      compact_line_solver.F90 ../src_gpu/gpu_check.cuf
      ../src_gpu/compact_line_solver_gpu.cuf ../tests/gpu_validation/compact_line_solver_probe.F90)
    target_compile_definitions(compact_line_gpu_probe PRIVATE TEST_CUDA)
    target_compile_options(compact_line_gpu_probe PRIVATE -gpu=lineinfo)
    set_target_properties(compact_line_gpu_probe PROPERTIES
      Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/compact_line_gpu_modules")
    target_include_directories(compact_line_gpu_probe PRIVATE
      "${CMAKE_CURRENT_BINARY_DIR}/compact_line_gpu_modules")
    target_link_libraries(compact_line_gpu_probe PRIVATE MPI::MPI_Fortran)
    add_executable(compact_derivative_gpu_probe EXCLUDE_FROM_ALL
      constdef.F90 compact_line_solver.F90 compact_operator.F90 ../src_gpu/gpu_check.cuf
      ../src_gpu/compact_transport_gpu.cuf ../src_gpu/compact_distributed_gpu.cuf
      ../src_gpu/compact_line_solver_gpu.cuf ../src_gpu/compact_derivative_gpu.cuf
      ../tests/gpu_validation/compact_derivative_probe.F90)
    target_compile_options(compact_derivative_gpu_probe PRIVATE -gpu=lineinfo)
    set_target_properties(compact_derivative_gpu_probe PROPERTIES
      Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/compact_derivative_gpu_modules")
    target_include_directories(compact_derivative_gpu_probe PRIVATE
      "${CMAKE_CURRENT_BINARY_DIR}/compact_derivative_gpu_modules")
    target_link_libraries(compact_derivative_gpu_probe PRIVATE MPI::MPI_Fortran)
    add_executable(compact_filter_gpu_probe EXCLUDE_FROM_ALL
      constdef.F90 commtype.F90 commvar.F90 commfunc.F90 filter.F90 compact_line_solver.F90 compact_operator.F90
      ../src_gpu/compact_transport_gpu.cuf ../src_gpu/compact_distributed_gpu.cuf
      ../src_gpu/gpu_check.cuf ../src_gpu/compact_line_solver_gpu.cuf ../src_gpu/compact_filter_gpu.cuf
      ../tests/gpu_validation/compact_filter_probe.F90)
    target_compile_options(compact_filter_gpu_probe PRIVATE -gpu=lineinfo)
    set_target_properties(compact_filter_gpu_probe PROPERTIES
      Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/compact_filter_gpu_modules")
    target_include_directories(compact_filter_gpu_probe PRIVATE
      "${CMAKE_CURRENT_BINARY_DIR}/compact_filter_gpu_modules")
    target_link_libraries(compact_filter_gpu_probe PRIVATE MPI::MPI_Fortran)
    add_executable(compact_distributed_gpu_probe EXCLUDE_FROM_ALL
      compact_operator.F90 compact_line_solver.F90 ../src_gpu/gpu_check.cuf
      ../src_gpu/compact_line_solver_gpu.cuf ../src_gpu/compact_transport_gpu.cuf
      ../src_gpu/compact_distributed_gpu.cuf ../tests/gpu_validation/compact_distributed_probe.cuf)
    target_compile_options(compact_distributed_gpu_probe PRIVATE -gpu=lineinfo)
    if(ASTR_HAS_MPI_CUDA_QUERY)
      target_compile_definitions(compact_distributed_gpu_probe PRIVATE ASTR_MPI_CUDA_AWARE_QUERY)
    endif()
    set_target_properties(compact_distributed_gpu_probe PROPERTIES
      Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/compact_distributed_gpu_modules")
    target_include_directories(compact_distributed_gpu_probe PRIVATE
      "${CMAKE_CURRENT_BINARY_DIR}/compact_distributed_gpu_modules")
    target_link_libraries(compact_distributed_gpu_probe PRIVATE MPI::MPI_Fortran)
  endif()
endif()

if(ASTR_WITH_CUDA)
  add_executable(boundary_faces_gpu_probe EXCLUDE_FROM_ALL
    ../src_gpu/perfect_gas_boundary_gpu.cuf ../src_gpu/conservative_boundary_faces_gpu.cuf
    ../tests/gpu_validation/boundary_faces_probe.F90)
  target_compile_definitions(boundary_faces_gpu_probe PRIVATE TEST_CUDA)
  set_target_properties(boundary_faces_gpu_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/boundary_faces_gpu_modules")
  target_include_directories(boundary_faces_gpu_probe PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/boundary_faces_gpu_modules")
  add_executable(boundary_contract_gpu_probe EXCLUDE_FROM_ALL
    ../src_gpu/perfect_gas_boundary_gpu.cuf ../tests/gpu_validation/boundary_contract_probe.F90)
  target_compile_definitions(boundary_contract_gpu_probe PRIVATE TEST_CUDA)
  set_target_properties(boundary_contract_gpu_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/boundary_contract_gpu_modules")
  target_include_directories(boundary_contract_gpu_probe PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/boundary_contract_gpu_modules")
  add_executable(halo_transport_test EXCLUDE_FROM_ALL
    ../src_gpu/halo_transport_gpu.cuf
    ../tests/gpu_validation/halo_transport_test.F90)
  set_target_properties(halo_transport_test PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/halo_test_modules")
  target_include_directories(halo_transport_test PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/halo_test_modules")
  target_link_libraries(halo_transport_test PRIVATE MPI::MPI_Fortran)
  add_executable(halo_pinned_probe EXCLUDE_FROM_ALL
    ../tests/gpu_validation/halo_pinned_probe.cuf)
  add_executable(dynamic_inflow_interpolation_probe EXCLUDE_FROM_ALL
    ../src_gpu/inflow_interpolation_gpu.cuf
    ../tests/gpu_validation/dynamic_inflow_interpolation_probe.cuf)
  add_executable(compact_statistics_probe EXCLUDE_FROM_ALL
    ../src_gpu/production_statistics_gpu.cuf
    ../tests/gpu_validation/compact_statistics_probe.cuf)
  target_compile_definitions(compact_statistics_probe PRIVATE TEST_COMPACT_STATS)
  set_target_properties(compact_statistics_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/compact_statistics_probe_modules")
  target_include_directories(compact_statistics_probe PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/compact_statistics_probe_modules")
  add_executable(nscbc_characteristic_policy_probe EXCLUDE_FROM_ALL
    ../src_gpu/nscbc_characteristic_policy_gpu.cuf
    ../tests/gpu_validation/nscbc_characteristic_policy_probe.cuf)
  set_target_properties(nscbc_characteristic_policy_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/nscbc_policy_probe_modules")
  target_include_directories(nscbc_characteristic_policy_probe PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/nscbc_policy_probe_modules")
  add_executable(nscbc_incident_gpu_probe EXCLUDE_FROM_ALL
    nscbc_incident.F90 ../src_gpu/nscbc_incident_gpu.cuf
    ../tests/gpu_validation/nscbc_incident_probe.F90)
  target_compile_definitions(nscbc_incident_gpu_probe PRIVATE TEST_CUDA)
  set_target_properties(nscbc_incident_gpu_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/nscbc_incident_gpu_modules")
  target_include_directories(nscbc_incident_gpu_probe PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/nscbc_incident_gpu_modules")
  add_executable(precision_mode_setup_test EXCLUDE_FROM_ALL
    ../src_gpu/precision_mode_gpu.cuf
    ../tests/gpu_validation/precision_mode_setup_test.cuf)
  set_target_properties(precision_mode_setup_test PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/precision_mode_probe_modules")
  target_include_directories(precision_mode_setup_test PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/precision_mode_probe_modules")
  target_link_libraries(precision_mode_setup_test PRIVATE MPI::MPI_Fortran)
  add_executable(mixed_candidate_setup_test EXCLUDE_FROM_ALL
    ../src_gpu/precision_mode_gpu.cuf
    ../src_gpu/mixed_candidate_gpu.cuf
    ../tests/gpu_validation/mixed_candidate_setup_test.cuf)
  set_target_properties(mixed_candidate_setup_test PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/mixed_candidate_probe_modules")
  target_include_directories(mixed_candidate_setup_test PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/mixed_candidate_probe_modules")
  target_link_libraries(mixed_candidate_setup_test PRIVATE MPI::MPI_Fortran)
  add_executable(upwind_flux_mode_setup_test EXCLUDE_FROM_ALL
    ../src_gpu/upwind_flux_mode_gpu.cuf
    ../tests/gpu_validation/upwind_flux_mode_setup_test.cuf)
  set_target_properties(upwind_flux_mode_setup_test PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/upwind_flux_mode_probe_modules")
  target_include_directories(upwind_flux_mode_setup_test PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/upwind_flux_mode_probe_modules")
  target_link_libraries(upwind_flux_mode_setup_test PRIVATE MPI::MPI_Fortran)
  add_executable(halo_transport_setup_test EXCLUDE_FROM_ALL
    ../src_gpu/halo_transport_gpu.cuf
    ../tests/gpu_validation/halo_transport_setup_test.cuf)
  set_target_properties(halo_transport_setup_test PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/halo_setup_test_modules")
  target_include_directories(halo_transport_setup_test PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/halo_setup_test_modules")
  target_link_libraries(halo_transport_setup_test PRIVATE MPI::MPI_Fortran)
  add_executable(halo_overlap_probe EXCLUDE_FROM_ALL
    constdef.F90 ../tests/gpu_validation/halo_overlap_probe.cuf)
  set_target_properties(halo_overlap_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/overlap_probe_modules")
  target_include_directories(halo_overlap_probe PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/overlap_probe_modules")
  target_link_libraries(halo_overlap_probe PRIVATE MPI::MPI_Fortran)
  if(ASTR_HAS_MPI_CUDA_QUERY)
    add_executable(halo_cuda_aware_probe EXCLUDE_FROM_ALL
      ../tests/gpu_validation/halo_cuda_aware_probe.cuf)
    target_link_libraries(halo_cuda_aware_probe PRIVATE MPI::MPI_Fortran)
  endif()
endif()

if(ASTR_WITH_CUDA AND ASTR_WITH_AIR5_CHEMISTRY)
  add_executable(air5_flux_halo_probe EXCLUDE_FROM_ALL
    ../src_gpu/gpu_check.cuf ../src_gpu/halo_transport_gpu.cuf
    ../src_gpu/device_mpi_transport_gpu.cuf ../src_gpu/chemistry_flux_exchange_gpu.cuf
    ../tests/gpu_validation/air5_flux_halo_probe.cuf)
  set_target_properties(air5_flux_halo_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/air5_flux_halo_probe_modules")
  target_include_directories(air5_flux_halo_probe PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/air5_flux_halo_probe_modules")
  target_link_libraries(air5_flux_halo_probe PRIVATE MPI::MPI_Fortran)
  if(ASTR_HAS_MPI_CUDA_QUERY)
    target_compile_definitions(air5_flux_halo_probe PRIVATE ASTR_MPI_CUDA_AWARE_QUERY)
  endif()
  add_executable(chemistry_launch_policy_probe EXCLUDE_FROM_ALL
    ../src_gpu/chemistry_launch_policy.F90
    ../tests/gpu_validation/chemistry_launch_policy_probe.F90)
  set_target_properties(chemistry_launch_policy_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/chemistry_launch_policy_probe_modules")
  target_include_directories(chemistry_launch_policy_probe PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/chemistry_launch_policy_probe_modules")
  add_library(air5_packed_failure_inject SHARED EXCLUDE_FROM_ALL
    ../tests/gpu_validation/air5_packed_failure_inject.c)
  target_link_libraries(air5_packed_failure_inject PRIVATE MPI::MPI_C ${CMAKE_DL_LIBS})
  add_executable(air5_flux_gpu_probe EXCLUDE_FROM_ALL
    chemistry_air5_data.F90 chemistry_core.F90
    ../src_gpu/chemistry_core_gpu.cuf
    ../tests/gpu_validation/air5_flux_gpu_probe_wrappers.cuf
    ../tests/gpu_validation/air5_transport_roundoff_probe.F90)
  set_target_properties(air5_flux_gpu_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/air5_flux_gpu_probe_modules")
  target_include_directories(air5_flux_gpu_probe PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/air5_flux_gpu_probe_modules")
  target_compile_definitions(air5_flux_gpu_probe PRIVATE AIR5_FLUX_GPU_PROBE)
  add_executable(chemistry_flow_gpu_probe EXCLUDE_FROM_ALL
    chemistry_air5_data.F90
    chemistry_core.F90
    chemistry_properties.F90
    ../src_gpu/gpu_check.cuf
    ../src_gpu/chemistry_core_gpu.cuf
    ../src_gpu/chemistry_flow_state_gpu.cuf
    ../src_gpu/chemistry_transport_gpu.cuf
    ../tests/gpu_validation/chemistry_flow_gpu_probe.cuf)
  set_target_properties(chemistry_flow_gpu_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/chemistry_flow_gpu_probe_modules")
  target_include_directories(chemistry_flow_gpu_probe PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/chemistry_flow_gpu_probe_modules")
  target_link_libraries(chemistry_flow_gpu_probe PRIVATE MPI::MPI_Fortran)
  add_executable(chemistry_source_gpu_probe EXCLUDE_FROM_ALL
    chemistry_air5_data.F90
    chemistry_core.F90
    chemistry_properties.F90
    chemistry_kinetics.F90
    ../src_gpu/gpu_check.cuf
    ../src_gpu/chemistry_core_gpu.cuf
    ../src_gpu/chemistry_relaxation_gpu.cuf
    ../src_gpu/chemistry_kinetics_gpu.cuf
    ../tests/gpu_validation/chemistry_source_gpu_probe.cuf)
  set_target_properties(chemistry_source_gpu_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/chemistry_source_gpu_probe_modules")
  target_include_directories(chemistry_source_gpu_probe PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/chemistry_source_gpu_probe_modules")
  target_link_libraries(chemistry_source_gpu_probe PRIVATE MPI::MPI_Fortran)
  add_executable(chemistry_ros2_gpu_probe EXCLUDE_FROM_ALL
    chemistry_air5_data.F90
    chemistry_core.F90
    chemistry_properties.F90
    chemistry_kinetics.F90
    ../src_gpu/gpu_check.cuf
    ../src_gpu/chemistry_core_gpu.cuf
    ../src_gpu/chemistry_relaxation_gpu.cuf
    ../src_gpu/chemistry_kinetics_gpu.cuf
    ../tests/gpu_validation/chemistry_ros2_gpu_probe.cuf)
  set_target_properties(chemistry_ros2_gpu_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/chemistry_ros2_gpu_probe_modules")
  target_include_directories(chemistry_ros2_gpu_probe PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/chemistry_ros2_gpu_probe_modules")
  target_link_libraries(chemistry_ros2_gpu_probe PRIVATE MPI::MPI_Fortran)
  add_executable(chemistry_ros2_compensation_gpu_probe EXCLUDE_FROM_ALL
    chemistry_air5_data.F90 chemistry_core.F90 chemistry_properties.F90
    chemistry_kinetics.F90
    ../src_gpu/gpu_check.cuf ../src_gpu/chemistry_core_gpu.cuf
    ../src_gpu/chemistry_relaxation_gpu.cuf ../src_gpu/chemistry_kinetics_gpu.cuf
    ../tests/gpu_validation/chemistry_ros2_compensation_gpu_probe.cuf)
  set_target_properties(chemistry_ros2_compensation_gpu_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/chemistry_ros2_compensation_gpu_probe_modules")
  target_include_directories(chemistry_ros2_compensation_gpu_probe PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/chemistry_ros2_compensation_gpu_probe_modules")
  target_link_libraries(chemistry_ros2_compensation_gpu_probe PRIVATE MPI::MPI_Fortran)
  include("${CMAKE_SOURCE_DIR}/tests/gpu_validation/air5_ros2_residual_probe.cmake")
  add_executable(air5_acoustic_state_fortran_probe EXCLUDE_FROM_ALL
    chemistry_air5_data.F90 chemistry_core.F90 chemistry_properties.F90
    ../src_gpu/chemistry_core_gpu.cuf ../src_gpu/chemistry_flow_state_gpu.cuf
    ../tests/gpu_validation/air5_acoustic_state_fortran_probe.cuf)
  set_target_properties(air5_acoustic_state_fortran_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/air5_acoustic_state_fortran_probe_modules")
  target_include_directories(air5_acoustic_state_fortran_probe PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/air5_acoustic_state_fortran_probe_modules")
  target_link_libraries(air5_acoustic_state_fortran_probe PRIVATE MPI::MPI_Fortran)
  add_executable(air5_nr4_fortran_probe EXCLUDE_FROM_ALL
    chemistry_air5_data.F90 ../tests/gpu_validation/air5_nr4_fortran_probe.cuf)
  set_target_properties(air5_nr4_fortran_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/air5_nr4_fortran_probe_modules")
  target_include_directories(air5_nr4_fortran_probe PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/air5_nr4_fortran_probe_modules")
  target_compile_options(air5_nr4_fortran_probe PRIVATE -Kieee -Mnofma -gpu=nofma,noflushz)
  add_executable(air5_filter_flux_probe EXCLUDE_FROM_ALL
    chemistry_air5_data.F90 chemistry_core.F90 chemistry_properties.F90
    ../src_gpu/gpu_check.cuf ../src_gpu/chemistry_core_gpu.cuf
    ../tests/gpu_validation/air5_filter_flux_probe.cuf)
  set_target_properties(air5_filter_flux_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/air5_filter_flux_probe_modules")
  target_include_directories(air5_filter_flux_probe PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/air5_filter_flux_probe_modules")
  target_link_libraries(air5_filter_flux_probe PRIVATE MPI::MPI_Fortran)
  add_executable(air5_filter_boundary_probe EXCLUDE_FROM_ALL
    chemistry_air5_data.F90 chemistry_core.F90 chemistry_properties.F90
    ../src_gpu/gpu_check.cuf ../src_gpu/chemistry_core_gpu.cuf
    ../tests/gpu_validation/air5_filter_flux_probe.cuf)
  target_compile_definitions(air5_filter_boundary_probe PRIVATE ASTR_FILTER_BOUNDARY_PROBE)
  set_target_properties(air5_filter_boundary_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/air5_filter_boundary_probe_modules")
  target_include_directories(air5_filter_boundary_probe PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/air5_filter_boundary_probe_modules")
  target_link_libraries(air5_filter_boundary_probe PRIVATE MPI::MPI_Fortran)
  add_executable(air5_filter_multidim_probe EXCLUDE_FROM_ALL
    chemistry_air5_data.F90 chemistry_core.F90 chemistry_properties.F90 chemistry_compensation.F90
    ../src_gpu/gpu_check.cuf ../src_gpu/chemistry_core_gpu.cuf
    ../tests/gpu_validation/air5_filter_flux_probe.cuf
    ../tests/gpu_validation/air5_filter_multidim_probe.cuf)
  target_compile_definitions(air5_filter_multidim_probe PRIVATE ASTR_FILTER_MULTIDIM_PROBE)
  set_target_properties(air5_filter_multidim_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/air5_filter_multidim_probe_modules")
  target_include_directories(air5_filter_multidim_probe PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/air5_filter_multidim_probe_modules")
  target_link_libraries(air5_filter_multidim_probe PRIVATE MPI::MPI_Fortran)
  add_executable(air5_filter_predicate_probe EXCLUDE_FROM_ALL
    chemistry_air5_data.F90 chemistry_core.F90 chemistry_properties.F90
    ../src_gpu/gpu_check.cuf ../src_gpu/chemistry_core_gpu.cuf
    ../tests/gpu_validation/air5_filter_flux_probe.cuf
    ../tests/gpu_validation/air5_filter_predicate_probe.cuf)
  target_compile_definitions(air5_filter_predicate_probe PRIVATE ASTR_FILTER_MULTIDIM_PROBE)
  set_target_properties(air5_filter_predicate_probe PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/air5_filter_predicate_probe_modules")
  target_include_directories(air5_filter_predicate_probe PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/air5_filter_predicate_probe_modules")
  target_link_libraries(air5_filter_predicate_probe PRIVATE MPI::MPI_Fortran)
  foreach(probe air5_filter_flux_probe air5_filter_boundary_probe
                air5_filter_multidim_probe air5_filter_predicate_probe)
    target_sources(${probe} PRIVATE chemistry_filter_math.F90 chemistry_filter_operator.F90)
  endforeach()
endif()

endif() # BUILD_TESTING

# Error-free product/sum transformations require separate IEEE operations.
if(ASTR_WITH_AIR5_CHEMISTRY)
  if(CMAKE_Fortran_COMPILER_ID MATCHES "NVHPC|PGI")
    set_source_files_properties(chemistry_filter_math.F90 chemistry_filter_operator.F90
      PROPERTIES COMPILE_OPTIONS "-Kieee;-Mnofma")
    if(ASTR_WITH_CUDA)
      set_property(SOURCE chemistry_filter_math.F90 APPEND PROPERTY COMPILE_OPTIONS "-gpu=nofma,noflushz")
      set_property(SOURCE chemistry_filter_operator.F90 APPEND PROPERTY COMPILE_OPTIONS "-gpu=nofma,noflushz")
    endif()
  elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    set_source_files_properties(chemistry_filter_math.F90 chemistry_filter_operator.F90
      PROPERTIES COMPILE_OPTIONS "-ffp-contract=off")
  endif()
endif()

if (ASTR_WITH_CUDA AND (Fortran_COMPILER_NAME MATCHES "PGI" OR Fortran_COMPILER_NAME MATCHES "NVHPC"))
  set(ASTR_S0A_MAXREGCOUNT "128" CACHE STRING
      "NVHPC register cap for the controlled S0-A characteristic kernels")
  # The selective Roe kernel must retain the prescribed 512-thread x block.
  # Cap its register allocation so the launch is legal on Ada and later GPUs.
  set_source_files_properties(${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/solver_gpu.cuf
    PROPERTIES COMPILE_OPTIONS "-gpu=maxregcount:${ASTR_S0A_MAXREGCOUNT}")
  if(ASTR_WITH_AIR5_CHEMISTRY)
    set(ASTR_AIR5_MAXREGCOUNT "128" CACHE STRING
        "NVHPC register cap for fixed air5 C4 transport kernels")
    set_property(SOURCE chemistry_filter_math.F90 APPEND PROPERTY
      COMPILE_OPTIONS "-gpu=maxregcount:${ASTR_AIR5_MAXREGCOUNT}")
    set_property(SOURCE chemistry_filter_operator.F90 APPEND PROPERTY
      COMPILE_OPTIONS "-gpu=maxregcount:${ASTR_AIR5_MAXREGCOUNT}")
    # Keep the prescribed 512-thread directional blocks legal for the
    # higher-register 11-variable transport kernels.
    set_source_files_properties(${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/chemistry_solver_gpu.cuf
      PROPERTIES COMPILE_OPTIONS "-gpu=maxregcount:${ASTR_AIR5_MAXREGCOUNT}")
    set_source_files_properties(${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/chemistry_transport_gpu.cuf
      PROPERTIES COMPILE_OPTIONS "-gpu=maxregcount:${ASTR_AIR5_MAXREGCOUNT}")
    # Device callees must respect the launcher's register cap for RDC linking.
    set_source_files_properties(${CMAKE_CURRENT_SOURCE_DIR}/../src_gpu/chemistry_core_gpu.cuf
      PROPERTIES COMPILE_OPTIONS "-gpu=maxregcount:${ASTR_AIR5_MAXREGCOUNT}")
    set_source_files_properties(${CMAKE_CURRENT_SOURCE_DIR}/chemistry_characteristic.F90
      PROPERTIES COMPILE_OPTIONS "-gpu=maxregcount:${ASTR_AIR5_MAXREGCOUNT}")
  endif()
endif()
                    
target_link_libraries(astr)
if (MPI_FOUND)
  target_link_libraries(astr PRIVATE MPI::MPI_Fortran)
endif (MPI_FOUND)
if (CHEMISTRY)
  message(STATUS "CANTERA library: ${CTRDIR}/lib")
  target_link_libraries(astr PRIVATE -L${CTRDIR}/lib -lcantera_fortran -lcantera -lstdc++ -pthread)
endif (CHEMISTRY)

if(ASTR_WITH_CUDA AND BUILD_TESTING)
  target_sources(astr PRIVATE ../tests/gpu_validation/m12_insitu_diagnostic_check.cuf)
  # Recompile the production modules in isolation, without the ASTR main program.
  set(ASTR_HALO_CONTRACT_SOURCES ${ASTR_SOURCES})
  list(APPEND ASTR_HALO_CONTRACT_SOURCES ../tests/gpu_validation/m12_insitu_diagnostic_check.cuf)
  list(REMOVE_ITEM ASTR_HALO_CONTRACT_SOURCES astr.F90 CMakeLists.txt)
  add_executable(halo_exchange_contract_test EXCLUDE_FROM_ALL
    ${ASTR_HALO_CONTRACT_SOURCES} ${ASTR_GPU_SOURCES}
    ../tests/gpu_validation/halo_exchange_contract_test.cuf)
  set_target_properties(halo_exchange_contract_test PROPERTIES
    LINKER_LANGUAGE Fortran
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/halo_contract_modules")
  target_include_directories(halo_exchange_contract_test PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/halo_contract_modules")
  get_target_property(ASTR_HALO_CONTRACT_LIBRARIES astr LINK_LIBRARIES)
  target_link_libraries(halo_exchange_contract_test PRIVATE ${ASTR_HALO_CONTRACT_LIBRARIES})
  target_compile_definitions(halo_exchange_contract_test PRIVATE ASTR_BUILD_TESTING)
  add_executable(mp_ld_reconstruction_probe EXCLUDE_FROM_ALL
    ${ASTR_HALO_CONTRACT_SOURCES} ${ASTR_GPU_SOURCES}
    ../tests/gpu_validation/mp_ld_reconstruction_probe.cuf)
  # NVHPC 26.1 optimization crashes on the probe's FP64 host references.
  # Apply only to this test driver, not the production modules or kernels.
  set_source_files_properties(../tests/gpu_validation/mp_ld_reconstruction_probe.cuf
    PROPERTIES COMPILE_OPTIONS "-Mnofma;-Mnovect;-O0")
  set_target_properties(mp_ld_reconstruction_probe PROPERTIES
    LINKER_LANGUAGE Fortran
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/mp_ld_probe_modules")
  target_include_directories(mp_ld_reconstruction_probe PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/mp_ld_probe_modules")
  target_link_libraries(mp_ld_reconstruction_probe PRIVATE ${ASTR_HALO_CONTRACT_LIBRARIES})
  target_compile_definitions(mp_ld_reconstruction_probe PRIVATE ASTR_BUILD_TESTING)
  add_executable(sponge_reference_probe EXCLUDE_FROM_ALL
    ${ASTR_HALO_CONTRACT_SOURCES} ${ASTR_GPU_SOURCES}
    ../tests/gpu_validation/sponge_reference_probe.cuf)
  set_target_properties(sponge_reference_probe PROPERTIES LINKER_LANGUAGE Fortran
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/sponge_reference_modules")
  target_include_directories(sponge_reference_probe PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/sponge_reference_modules")
  target_link_libraries(sponge_reference_probe PRIVATE ${ASTR_HALO_CONTRACT_LIBRARIES})
  target_compile_definitions(sponge_reference_probe PRIVATE ASTR_BUILD_TESTING)
  add_executable(crashfix_reference_probe EXCLUDE_FROM_ALL
    ${ASTR_HALO_CONTRACT_SOURCES} ${ASTR_GPU_SOURCES}
    ../tests/gpu_validation/crashfix_reference_probe.cuf)
  set_target_properties(crashfix_reference_probe PROPERTIES LINKER_LANGUAGE Fortran
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/crashfix_reference_modules")
  target_include_directories(crashfix_reference_probe PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/crashfix_reference_modules")
  target_link_libraries(crashfix_reference_probe PRIVATE ${ASTR_HALO_CONTRACT_LIBRARIES})
  target_compile_definitions(crashfix_reference_probe PRIVATE ASTR_BUILD_TESTING)
  add_executable(native_filter_window_probe EXCLUDE_FROM_ALL
    ${ASTR_HALO_CONTRACT_SOURCES} ${ASTR_GPU_SOURCES}
    ../tests/gpu_validation/native_filter_window_replay.cuf)
  set_target_properties(native_filter_window_probe PROPERTIES
    LINKER_LANGUAGE Fortran
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/native_filter_window_modules")
  target_include_directories(native_filter_window_probe PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/native_filter_window_modules")
  target_link_libraries(native_filter_window_probe PRIVATE ${ASTR_HALO_CONTRACT_LIBRARIES})
  target_compile_definitions(native_filter_window_probe PRIVATE ASTR_BUILD_TESTING)
  if(ASTR_WITH_AIR5_CHEMISTRY)
    target_compile_definitions(halo_exchange_contract_test PRIVATE ASTR_AIR5_CHEMISTRY)
    target_compile_definitions(mp_ld_reconstruction_probe PRIVATE ASTR_AIR5_CHEMISTRY)
    target_compile_definitions(sponge_reference_probe PRIVATE ASTR_AIR5_CHEMISTRY)
    target_compile_definitions(crashfix_reference_probe PRIVATE ASTR_AIR5_CHEMISTRY)
    target_compile_definitions(native_filter_window_probe PRIVATE ASTR_AIR5_CHEMISTRY)
  endif()
  if(ASTR_HAS_MPI_CUDA_QUERY)
    target_compile_definitions(halo_exchange_contract_test PRIVATE ASTR_MPI_CUDA_AWARE_QUERY)
    target_compile_definitions(mp_ld_reconstruction_probe PRIVATE ASTR_MPI_CUDA_AWARE_QUERY)
    target_compile_definitions(sponge_reference_probe PRIVATE ASTR_MPI_CUDA_AWARE_QUERY)
    target_compile_definitions(crashfix_reference_probe PRIVATE ASTR_MPI_CUDA_AWARE_QUERY)
    target_compile_definitions(native_filter_window_probe PRIVATE ASTR_MPI_CUDA_AWARE_QUERY)
  endif()
endif()

option(ASTR_BUILD_MPI_COMPLETION_TRACE "Build optional MPI completion profiling interposer" OFF)
if(ASTR_BUILD_MPI_COMPLETION_TRACE AND NOT BUILD_TESTING)
  message(FATAL_ERROR "ASTR_BUILD_MPI_COMPLETION_TRACE requires BUILD_TESTING=ON")
endif()
if(ASTR_WITH_CUDA AND ASTR_BUILD_MPI_COMPLETION_TRACE)
  enable_language(C)
  get_filename_component(ASTR_COMPILER_BIN "${CMAKE_Fortran_COMPILER}" DIRECTORY)
  find_program(ASTR_NVFORTRAN nvfortran)
  get_filename_component(ASTR_NVFORTRAN_BIN "${ASTR_NVFORTRAN}" DIRECTORY)
  find_path(ASTR_NVTX3_INCLUDE nvtx3/nvToolsExt.h
    HINTS "${ASTR_COMPILER_BIN}/../include-stdpar"
          "${ASTR_NVFORTRAN_BIN}/../include-stdpar")
  if(NOT ASTR_NVTX3_INCLUDE)
    message(FATAL_ERROR "MPI completion tracing requires NVTX3 headers")
  endif()
  add_library(mpi_completion_trace SHARED EXCLUDE_FROM_ALL
    ../tests/gpu_validation/mpi_completion_trace.F90
    ../tests/gpu_validation/mpi_completion_trace.c)
  target_include_directories(mpi_completion_trace PRIVATE "${ASTR_NVTX3_INCLUDE}")
  target_link_libraries(mpi_completion_trace PRIVATE MPI::MPI_Fortran ${CMAKE_DL_LIBS})
  add_executable(mpi_completion_probe EXCLUDE_FROM_ALL
    ../tests/gpu_validation/mpi_completion_probe.F90)
  target_link_libraries(mpi_completion_probe PRIVATE MPI::MPI_Fortran)
endif()

install(TARGETS astr
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
        LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
)
install(FILES ../scripts/input/convert_legacy_input.py ../scripts/input/README.md
  DESTINATION ${CMAKE_INSTALL_DATADIR}/astr/input COMPONENT InputTools)
install(FILES
  ../scripts/output/export_checkpoint.py
  ../scripts/output/repair_series.py
  ../scripts/output/combine_series.py
  ../scripts/output/merge_statistics_segments.py
  ../scripts/output/input.output.tgv.example
  ../scripts/output/input.output.tgv.derived.example
  ../scripts/output/input.output.air5.derived.example
  ../scripts/output/input.products.tgv.example.jsonl
  ../scripts/output/input.products.air5.example.jsonl
  ../scripts/output/input.products.tgv.images.example.jsonl
  ../scripts/output/input.products.tgv.coordinates.example.jsonl
  ../scripts/output/input.products.tgv.station.example.jsonl
  ../scripts/output/input.products.wall.statistics.example.jsonl
  ../scripts/output/input.products.wall.references.example.jsonl
  ../scripts/output/input.products.wall.units.example.jsonl
  ../scripts/output/input.products.tgv.geometry.example.jsonl
  ../scripts/output/input.insitu.tgv.host.example
  ../scripts/output/input.products.channel.walls.example.jsonl
  ../scripts/output/input.products.channel.wall-charts.example.jsonl
  ../scripts/output/input.products.sbli.midspan.example.jsonl
  ../scripts/output/input.products.m12.short.example.jsonl
  ../scripts/output/RUNTIME_PRODUCTS.md
  ../scripts/output/INDEX_SLICE_ARCHIVES.md
  ../scripts/insitu/product_catalog.py
  ../scripts/insitu/slice_archive.py
  ../scripts/output/README.md
  DESTINATION ${CMAKE_INSTALL_DATADIR}/astr/output
  COMPONENT OutputTools)
if(ASTR_WITH_CATALYST)
  install(FILES
    ../scripts/insitu/tgv_pipeline.py
    ../scripts/insitu/tgv_streamlines.py
    ../scripts/insitu/egl_identity.py
    ../scripts/insitu/image_publication.py
    ../scripts/insitu/product_dispatch.py
    ../scripts/insitu/catalog_examples.py
    ../scripts/insitu/start_tgv_acceptance.py
    DESTINATION ${CMAKE_INSTALL_DATADIR}/astr/insitu
    COMPONENT InsituTools)
  install(FILES ../scripts/insitu/presets/tgv32/input.run ../scripts/insitu/presets/tgv32/input.case
    ../scripts/insitu/presets/tgv32/input.output ../scripts/insitu/presets/tgv32/insitu.nml.in
    DESTINATION ${CMAKE_INSTALL_DATADIR}/astr/insitu/presets/tgv32 COMPONENT InsituTools)
  if(ASTR_WITH_INSITU_DEVICE_RENDERING)
    install(FILES ../scripts/insitu/device_render_pipeline.py ../scripts/insitu/streamline_preview.py
      ../scripts/insitu/runtime_products.py ../scripts/insitu/runtime_geometry.py ../scripts/insitu/render_coordinates.py
      ../scripts/insitu/sbli_products.py
      DESTINATION ${CMAKE_INSTALL_DATADIR}/astr/insitu
      COMPONENT InsituTools)
  endif()
endif()

if(BUILD_TESTING)
add_library(adaptive_control_replay SHARED EXCLUDE_FROM_ALL ../tests/gpu_validation/checkpoint_fault_preload.c)
target_link_libraries(adaptive_control_replay PRIVATE ${CMAKE_DL_LIBS})

add_executable(transport_config_probe EXCLUDE_FROM_ALL
  perfect_gas_transport.F90 ../tests/gpu_validation/transport_config_probe.F90)

add_executable(mean_statistics_schedule_probe EXCLUDE_FROM_ALL
  timestep_control.F90 run_control_config.F90 insitu_schedule.F90 mean_statistics_schedule.F90
  ../tests/gpu_validation/mean_statistics_schedule_probe.F90)

add_executable(run_control_collective_probe EXCLUDE_FROM_ALL
  timestep_control.F90 run_control_config.F90 insitu_schedule.F90 mean_statistics_schedule.F90 run_control_runtime.F90
  ../tests/gpu_validation/run_control_collective_probe.F90)
set_target_properties(run_control_collective_probe PROPERTIES
  Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/run_control_collective_probe_modules")
target_include_directories(run_control_collective_probe PRIVATE
  "${CMAKE_CURRENT_BINARY_DIR}/run_control_collective_probe_modules")

add_executable(run_control_config_probe EXCLUDE_FROM_ALL
  timestep_control.F90 run_control_config.F90 ../tests/gpu_validation/run_control_config_probe.F90)
set_target_properties(run_control_config_probe PROPERTIES
  Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/run_control_config_probe_modules")
target_include_directories(run_control_config_probe PRIVATE
  "${CMAKE_CURRENT_BINARY_DIR}/run_control_config_probe_modules")

add_executable(timestep_control_probe EXCLUDE_FROM_ALL
  timestep_control.F90 ../tests/gpu_validation/timestep_control_probe.F90)
set_target_properties(timestep_control_probe PROPERTIES
  Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/timestep_control_probe_modules")
target_include_directories(timestep_control_probe PRIVATE
  "${CMAKE_CURRENT_BINARY_DIR}/timestep_control_probe_modules")

add_executable(rectilinear_metric_halo_probe EXCLUDE_FROM_ALL
  rectilinear_metric_halo.F90 ../tests/gpu_validation/rectilinear_metric_halo_probe.F90)
set_target_properties(rectilinear_metric_halo_probe PROPERTIES
  Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/metric_halo_probe_modules")
target_include_directories(rectilinear_metric_halo_probe PRIVATE
  "${CMAKE_CURRENT_BINARY_DIR}/metric_halo_probe_modules")

add_executable(cfl_spectrum_probe EXCLUDE_FROM_ALL
  cfl_spectrum.F90 ../tests/gpu_validation/cfl_spectrum_probe.F90)
set_target_properties(cfl_spectrum_probe PROPERTIES
  Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/cfl_probe_modules")
target_include_directories(cfl_spectrum_probe PRIVATE
  "${CMAKE_CURRENT_BINARY_DIR}/cfl_probe_modules")

add_executable(centered_diffusion_response_probe EXCLUDE_FROM_ALL
  constdef.F90 commtype.F90 commvar.F90 commfunc.F90 singleton.F90 derivative.F90
  ../tests/gpu_validation/centered_diffusion_response_probe.F90)
set_target_properties(centered_diffusion_response_probe PROPERTIES
  Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/diffusion_response_modules")
target_include_directories(centered_diffusion_response_probe PRIVATE
  "${CMAKE_CURRENT_BINARY_DIR}/diffusion_response_modules")
endif()

if(BUILD_TESTING)
  add_executable(checkpoint_logical_probe EXCLUDE_FROM_ALL
    ../tests/gpu_validation/checkpoint_logical_probe.F90)
endif()

# Standalone probes use the same kinds and startup options as production.
get_property(ASTR_LOCAL_TARGETS DIRECTORY PROPERTY BUILDSYSTEM_TARGETS)
foreach(ASTR_TARGET IN LISTS ASTR_LOCAL_TARGETS)
  get_target_property(ASTR_TARGET_SOURCES ${ASTR_TARGET} SOURCES)
  set(ASTR_TARGET_FORTRAN FALSE)
  foreach(ASTR_SOURCE IN LISTS ASTR_TARGET_SOURCES)
    if(ASTR_SOURCE MATCHES "\\.([Ff]90|[Cc][Uu][Ff])$")
      set(ASTR_TARGET_FORTRAN TRUE)
      break()
    endif()
  endforeach()
  if(ASTR_TARGET_FORTRAN)
    if("insitu_run_config.F90" IN_LIST ASTR_TARGET_SOURCES)
      target_link_libraries(${ASTR_TARGET} PRIVATE astr_catalog_json)
    endif()
    get_target_property(ASTR_TARGET_MODULES ${ASTR_TARGET} Fortran_MODULE_DIRECTORY)
    if(NOT ASTR_TARGET_MODULES AND NOT ASTR_TARGET STREQUAL "astr")
      set(ASTR_TARGET_MODULES "${CMAKE_CURRENT_BINARY_DIR}/${ASTR_TARGET}_modules")
      set_target_properties(${ASTR_TARGET} PROPERTIES Fortran_MODULE_DIRECTORY "${ASTR_TARGET_MODULES}")
      target_include_directories(${ASTR_TARGET} PRIVATE "${ASTR_TARGET_MODULES}")
    endif()
    if(NOT "astr_precision.F90" IN_LIST ASTR_TARGET_SOURCES)
      target_sources(${ASTR_TARGET} PRIVATE astr_precision.F90)
    endif()
    if(NOT "astr_precision_mpi.F90" IN_LIST ASTR_TARGET_SOURCES)
      target_sources(${ASTR_TARGET} PRIVATE astr_precision_mpi.F90)
    endif()
    if(NOT "astr_precision_io.F90" IN_LIST ASTR_TARGET_SOURCES)
      target_sources(${ASTR_TARGET} PRIVATE astr_precision_io.F90)
    endif()
    if(NOT "case_model_options.F90" IN_LIST ASTR_TARGET_SOURCES)
      target_sources(${ASTR_TARGET} PRIVATE case_model_options.F90)
    endif()
    target_link_libraries(${ASTR_TARGET} PRIVATE MPI::MPI_Fortran)
  endif()
endforeach()
