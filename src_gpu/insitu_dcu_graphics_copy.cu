#include <cuda_runtime.h>
#include <cstddef>

namespace {
__global__ void copy_to_graphics(unsigned char* dest,const unsigned char* src,std::size_t bytes)
{
  const std::size_t stride=std::size_t(gridDim.x)*blockDim.x;
  for(std::size_t i=std::size_t(blockIdx.x)*blockDim.x+threadIdx.x;i<bytes;i+=stride)
    dest[i]=src[i];
}
}

extern "C" cudaError_t astr_insitu_dcu_copy_to_graphics(void* dest,const void* src,std::size_t bytes)
{
  constexpr unsigned int threads=256;
  const auto blocks=1+(bytes-1)/threads;
  copy_to_graphics<<<blocks<65535?blocks:65535,threads>>>(static_cast<unsigned char*>(dest),
    static_cast<const unsigned char*>(src),bytes);
  return cudaGetLastError();
}
