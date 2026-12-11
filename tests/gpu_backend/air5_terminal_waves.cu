#include <cuda_runtime.h>
#include "chemistry_ros2_math.cuh"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

namespace {
constexpr int threads=128,cells=2048;
struct Trial {double words[17],dt;int mode;};
struct Result {int status,accepted,rejected,projected;double high[6],carry[6];};

__global__ void trial_waves(const Trial *input,bool mixed,Result *result)
{
    using namespace astr::air5;
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    const auto &trial=input[mixed && (i&1)];
    const auto *q=trial.words;
    double high[6],carry[6],atol[6],flow_carry[5]{},suggested,history=0.;
    for(int v=0;v<6;++v) {
        atol[v]=1.e-13*(v<5?q[0]:fmax(fabs(q[10]),1.));
        carry[v]=q[11+v];
    }
    Ros2Counts counts;
    const int status=ros2_advance(q[0],q+1,q[4],q+5,trial.dt,trial.dt,1.e-9,atol,200000,
        high,suggested,counts,trial.mode,true,carry,&history,nullptr,nullptr,false,true,flow_carry);
    result[i].status=status;
    result[i].accepted=counts.accepted;
    result[i].rejected=counts.rejected;
    result[i].projected=counts.projected;
    for(int v=0;v<6;++v) {result[i].high[v]=high[v];result[i].carry[v]=carry[v];}
}

bool read_trial(const char *name,Trial &trial)
{
    std::FILE *file=std::fopen(name,"r");
    if(!file)return false;
    int n;
    bool valid=std::fscanf(file,"%d%lf%d",&n,&trial.dt,&trial.mode)==3 && n==1;
    for(double &value:trial.words)valid=valid && std::fscanf(file,"%lf",&value)==1;
    std::fclose(file);
    return valid;
}

void check(cudaError_t error)
{
    if(error==cudaSuccess)return;
    std::fprintf(stderr,"%s\n",cudaGetErrorString(error));
    std::exit(1);
}
}

int main(int argc,char **argv)
{
    if(argc!=4 || (std::strcmp(argv[1],"uniform")!=0 && std::strcmp(argv[1],"mixed")!=0))return 2;
    const bool mixed=std::strcmp(argv[1],"mixed")==0;
    Trial host[2]{};
    if(!read_trial(argv[2],host[0]) || !read_trial(argv[3],host[1]))return 2;
    Trial *input;Result *output;
    std::vector<Result> result(cells);
    check(cudaMalloc(&input,sizeof(host)));
    check(cudaMalloc(&output,result.size()*sizeof(Result)));
    check(cudaMemcpy(input,host,sizeof(host),cudaMemcpyHostToDevice));
    trial_waves<<<cells/threads,threads>>>(input,mixed,output);
    check(cudaGetLastError());check(cudaDeviceSynchronize());
    check(cudaMemcpy(result.data(),output,result.size()*sizeof(Result),cudaMemcpyDeviceToHost));
    check(cudaFree(output));check(cudaFree(input));
    int total=0;
    for(int i=0;i<cells;++i) {
        const auto &row=result[i],&first=result[mixed && (i&1)];
        if(row.status!=0 || row.accepted!=1 || row.rejected!=0 ||
           row.projected!=(mixed && (i&1)?0:1) ||
           std::memcmp(row.high,first.high,sizeof(row.high))!=0 ||
           std::memcmp(row.carry,first.carry,sizeof(row.carry))!=0) {
            std::fprintf(stderr,"cell %d status=%d accepted=%d rejected=%d projected=%d\n",
                i,row.status,row.accepted,row.rejected,row.projected);
            return 1;
        }
        for(int s=0;s<5;++s)if(!(row.high[s]>=row.carry[s]))return 1;
        total+=row.projected;
    }
    std::printf("mode=%s cells=%d block=%d projected=%d\n",argv[1],cells,threads,total);
    return 0;
}
