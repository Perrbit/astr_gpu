# Resolve the CUDA ABI supplied by the selected GPUFusion compiler. Do not
# discover the unrelated NVIDIA static-tool libraries in FindCUDAToolkit.
get_filename_component(_astr_dcu_cuda_bin "${CMAKE_CUDA_COMPILER}" DIRECTORY)
get_filename_component(_astr_dcu_cuda_root "${_astr_dcu_cuda_bin}" DIRECTORY)
find_path(ASTR_DCU_RUNTIME_INCLUDE cuda_runtime_api.h
  PATHS "${_astr_dcu_cuda_root}/include" NO_DEFAULT_PATH REQUIRED)
find_library(ASTR_DCU_RUNTIME_LIBRARY cudart
  PATHS "${_astr_dcu_cuda_root}/lib64" "${_astr_dcu_cuda_root}/lib" NO_DEFAULT_PATH REQUIRED)
