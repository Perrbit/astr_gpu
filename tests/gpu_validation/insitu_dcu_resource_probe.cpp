#include <cuda_runtime_api.h>
#include <mpi.h>
#include <cstdint>
#include <cstdio>
#include "insitu_allocation_budget.h"

extern "C" int astr_insitu_resource_begin(int,std::int64_t,std::int64_t,std::int64_t,int,const char*);
extern "C" int astr_insitu_resource_check(const char*);
extern "C" int astr_insitu_resource_finish();
extern "C" void astr_insitu_local_allocation_recovery(int);
extern "C" void astr_insitu_device_allocation_preflight(std::size_t,const char*);

static void require(bool ok,const char* message)
{
  if(!ok) {
    std::fprintf(stderr,"DCU observer probe: %s\n",message);
    MPI_Abort(MPI_COMM_WORLD,1);
  }
}

int main(int argc,char** argv)
{
  MPI_Init(&argc,&argv);
  int rank=0,devices=0;
  MPI_Comm_rank(MPI_COMM_WORLD,&rank);
  require(argc==2,"expected output directory");
  require(cudaGetDeviceCount(&devices)==cudaSuccess && devices>rank &&
    cudaSetDevice(rank)==cudaSuccess && cudaFree(nullptr)==cudaSuccess,"select and initialize DCU");
  constexpr std::int64_t mib=1<<20,budget=64*mib,request=8*mib;
  require(astr_insitu_resource_begin(MPI_Comm_c2f(MPI_COMM_WORLD),mib*1024,budget,mib*1024,0,argv[1])==0,
    "initialize observer");
  bool refused=false;
  astr_insitu_local_allocation_recovery(1);
  try { astr_insitu_device_allocation_preflight(budget+1,"over-budget probe"); }
  catch(const astr_insitu::AllocationBudgetExceeded&) { refused=true; }
  astr_insitu_local_allocation_recovery(0);
  require(refused,"refuse a request larger than the budget");
  astr_insitu_device_allocation_preflight(request,"live allocation probe");
  void* buffer=nullptr;
  require(cudaMalloc(&buffer,request)==cudaSuccess && cudaMemset(buffer,1,request)==cudaSuccess &&
    cudaDeviceSynchronize()==cudaSuccess,"allocate and touch device memory");
  require(astr_insitu_resource_check("live_allocation")==0,"record live allocation");
  require(cudaFree(buffer)==cudaSuccess,"release device memory");
  require(astr_insitu_resource_finish()==0,"finish observer");
  std::printf("MB9_DCU_OBSERVER_PASS rank=%d requested_bytes=%lld oversized_refused=1\n",rank,static_cast<long long>(request));
  MPI_Finalize();
}
