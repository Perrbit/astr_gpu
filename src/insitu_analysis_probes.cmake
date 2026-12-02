# Exercise the production extraction headers without a renderer or Catalyst.
set(insitu_analysis_probes insitu_device_plane_probe)
if(TARGET astr_insitu_device_analysis)
  list(APPEND insitu_analysis_probes insitu_device_geometry_probe insitu_device_structured_probe
    insitu_device_streamlines_probe insitu_wall_trace_worklet_probe)
endif()

foreach(probe IN LISTS insitu_analysis_probes)
  add_executable(${probe} EXCLUDE_FROM_ALL ../tests/gpu_validation/${probe}.cu)
  set_target_properties(${probe} PROPERTIES CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED YES
    CUDA_ARCHITECTURES "${CMAKE_CUDA_ARCHITECTURES}")
  target_compile_options(${probe} PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:--fmad=false>")
  if(probe STREQUAL "insitu_device_plane_probe")
    target_include_directories(${probe} PRIVATE . ../src_gpu)
    target_link_libraries(${probe} PRIVATE MPI::MPI_C)
  else()
    target_link_libraries(${probe} PRIVATE astr_insitu_device_analysis)
  endif()
endforeach()

if(ASTR_GPU_CPP_BACKEND STREQUAL "gpufusion")
  include(insitu_dcu_runtime.cmake)
  add_executable(insitu_dcu_resource_probe EXCLUDE_FROM_ALL
    ../tests/gpu_validation/insitu_dcu_resource_probe.cpp insitu_resource_observer.cpp)
  set_target_properties(insitu_dcu_resource_probe PROPERTIES CXX_STANDARD 17 CXX_STANDARD_REQUIRED YES)
  target_compile_definitions(insitu_dcu_resource_probe PRIVATE ASTR_INSITU_DCU_OBSERVER ASTR_INSITU_DEVICE_RENDERING)
  target_include_directories(insitu_dcu_resource_probe PRIVATE ../src_gpu "${ASTR_DCU_RUNTIME_INCLUDE}")
  target_link_libraries(insitu_dcu_resource_probe PRIVATE "${ASTR_DCU_RUNTIME_LIBRARY}" MPI::MPI_C ${CMAKE_DL_LIBS})
endif()

if(TARGET insitu_device_geometry_probe)
  if(TARGET astr_insitu_flying_edges)
    set(insitu_probe_contour astr_insitu_flying_edges)
  else()
    set(insitu_probe_contour viskores::filter_contour)
  endif()
  target_link_libraries(insitu_device_geometry_probe PRIVATE viskores::filter_core ${insitu_probe_contour})
  target_link_libraries(insitu_device_structured_probe PRIVATE ${insitu_probe_contour})
  # Keep the two RK45 template instantiations out of the probe's main TU.
  target_sources(insitu_device_streamlines_probe PRIVATE
    ../tests/gpu_validation/insitu_streamlines_probe_cartesian.cu
    ../tests/gpu_validation/insitu_streamlines_probe_physical.cu)
  if(NOT CMAKE_CUDA_FLAGS MATCHES "--Ofast-compile=max")
    target_compile_options(insitu_device_streamlines_probe PRIVATE "$<$<COMPILE_LANGUAGE:CUDA>:-Xptxas=-O1>")
  endif()
endif()
