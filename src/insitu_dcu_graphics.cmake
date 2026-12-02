include(insitu_dcu_runtime.cmake)
get_filename_component(_astr_dcu_sdk "${_astr_dcu_cuda_root}/../.." ABSOLUTE)
find_path(ASTR_DCU_GRAPHICS_INCLUDE EGL/egl.h
  PATHS "${ASTR_DCU_GRAPHICS_MESA_ROOT}/include" NO_DEFAULT_PATH REQUIRED)
find_path(ASTR_DCU_DRM_INCLUDE amdgpu.h
  PATHS "${ASTR_DCU_GRAPHICS_MESA_ROOT}/include/libdrm" NO_DEFAULT_PATH REQUIRED)
find_path(ASTR_DCU_HSA_INCLUDE hsa/hsa_ext_amd.h
  PATHS "${_astr_dcu_sdk}/.hyhal/include" "${_astr_dcu_sdk}/include" NO_DEFAULT_PATH REQUIRED)
find_library(ASTR_DCU_HSA_LIBRARY hsa-runtime64
  PATHS "${_astr_dcu_sdk}/lib" "${_astr_dcu_sdk}/lib64" NO_DEFAULT_PATH REQUIRED)
find_library(ASTR_DCU_EGL_LIBRARY EGL
  PATHS "${ASTR_DCU_GRAPHICS_MESA_ROOT}/lib64" "${ASTR_DCU_GRAPHICS_MESA_ROOT}/lib" NO_DEFAULT_PATH REQUIRED)
find_library(ASTR_DCU_DRM_LIBRARY drm_amdgpu
  PATHS "${ASTR_DCU_GRAPHICS_MESA_ROOT}/lib64" "${ASTR_DCU_GRAPHICS_MESA_ROOT}/lib" NO_DEFAULT_PATH REQUIRED)

add_library(astr_insitu_dcu_graphics SHARED EXCLUDE_FROM_ALL
  ../src_gpu/insitu_dcu_device_map.cpp ../src_gpu/insitu_dcu_graphics_buffer.cpp
  ../src_gpu/insitu_dcu_graphics_copy.cu)
set_target_properties(astr_insitu_dcu_graphics PROPERTIES CXX_STANDARD 17 CXX_STANDARD_REQUIRED YES
  CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED YES LINKER_LANGUAGE CXX)
target_include_directories(astr_insitu_dcu_graphics PRIVATE
  "${ASTR_DCU_GRAPHICS_INCLUDE}" "${ASTR_DCU_DRM_INCLUDE}"
  "${ASTR_DCU_RUNTIME_INCLUDE}" "${ASTR_DCU_HSA_INCLUDE}")
target_link_libraries(astr_insitu_dcu_graphics PRIVATE "${ASTR_DCU_RUNTIME_LIBRARY}"
  "${ASTR_DCU_HSA_LIBRARY}" "${ASTR_DCU_EGL_LIBRARY}" "${ASTR_DCU_DRM_LIBRARY}")
