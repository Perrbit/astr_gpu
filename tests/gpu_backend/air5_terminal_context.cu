#include "chemistry_half_step.cuh"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

namespace {
struct Trial {double words[17],dt;int mode;};
struct Field {AstrDeviceView view{};std::vector<double> host;};
constexpr int block=128;
// Rank 0's first region from the recorded DCU dispatch.
constexpr ChemistryBox box={{1,1,0},{8,15,17},2040};

void check(cudaError_t error)
{
    if(error==cudaSuccess)return;
    std::fprintf(stderr,"%s\n",cudaGetErrorString(error));
    std::exit(1);
}
bool read_trial(const char *name,Trial &trial)
{
    auto *file=std::fopen(name,"r");
    if(!file)return false;
    int n;
    bool valid=std::fscanf(file,"%d%lf%d",&n,&trial.dt,&trial.mode)==3 && n==1;
    for(double &value:trial.words)valid=valid && std::fscanf(file,"%lf",&value)==1;
    std::fclose(file);
    return valid;
}
Field field(int halo,int components)
{
    Field f;
    auto &v=f.view;
    v.rank=components>1?4:3;v.element_bytes=sizeof(double);
    const int physical[3]={9,17,17};
    size_t n=1;
    for(int a=0;a<5;++a) {
        v.lower[a]=a<3?-halo:1;
        v.extent[a]=a<3?physical[a]+2*halo:(a==3?components:1);
        v.stride[a]=n;
        n*=v.extent[a];
    }
    f.host.resize(n);
    check(cudaMalloc(&v.data,n*sizeof(double)));
    return f;
}
double &at_host(Field &f,int i,int j,int k,int c=1)
{
    const auto &v=f.view;
    return f.host[(i-v.lower[0])*v.stride[0]+(j-v.lower[1])*v.stride[1]+
        (k-v.lower[2])*v.stride[2]+(c-v.lower[3])*v.stride[3]];
}
bool read_snapshot(const char *path,Field &q)
{
    auto *file=std::fopen(path,"rb");
    if(!file)return false;
    int header[5]{};
    const bool ok=std::fread(header,sizeof(int),5,file)==5 && header[0]==8 && header[1]==16 &&
        header[2]==16 && header[3]==5 && header[4]==11 &&
        std::fread(q.host.data(),sizeof(double),q.host.size(),file)==q.host.size();
    std::fclose(file);
    return ok;
}
}

int main(int argc,char **argv)
{
    if((argc!=4 && argc!=5) || (std::strcmp(argv[1],"quiet")!=0 && std::strcmp(argv[1],"counted")!=0))return 2;
    const bool counted=std::strcmp(argv[1],"counted")==0;
    const bool snapshot=argc==5;
    Trial input[2]{};
    if(!read_trial(argv[2],input[0]) || !read_trial(argv[3],input[1]) ||
       input[0].dt!=input[1].dt || input[0].mode!=input[1].mode)return 2;
    Field q=field(5,11),rho=field(5,1),vel=field(5,3),t=field(5,1),tv=field(5,1),p=field(5,1),y=field(5,5),
        carry=field(0,11),history=field(0,1);
    for(int k=0;k<17;++k)for(int j=1;j<16;++j)for(int i=1;i<9;++i) {
        const auto *state=input[(i-1)&1].words;
        for(int v=0;v<11;++v)at_host(q,i,j,k,v+1)=state[v];
        for(int v=0;v<6;++v)at_host(carry,i,j,k,v+6)=state[v+11];
    }
    if(snapshot && !read_snapshot(argv[4],q))return 2;
    Field initial{q.view,q.host};
    for(auto *f:{&q,&rho,&vel,&t,&tv,&p,&y,&carry,&history})
        check(cudaMemcpy(f->view.data,f->host.data(),f->host.size()*sizeof(double),cudaMemcpyHostToDevice));
    AstrAir5ChemistryOptions options{};
    options.compensated=1;options.history_enabled=1;options.source_mode=input[0].mode;options.source_only=1;
    options.block_size=block;options.specialized_dispatch=1;options.rtol=1.e-9;
    options.atol_factor=1.e-13;options.ev_atol_factor=1.e-13;options.terminal_projection=1;
    AstrAir5ChemistryReport result{},*device;
    check(cudaMalloc(&device,sizeof(result)));
    cudaStream_t stream;
    check(cudaStreamCreate(&stream));
    begin_kernel<<<1,1,0,stream>>>(device);
    const dim3 grid((box.count+block-1)/block);
    if(counted)half_step_kernel<1><<<grid,block,0,stream>>>(q.view,rho.view,vel.view,t.view,tv.view,p.view,y.view,
        carry.view,history.view,box,input[0].dt,options,true,device);
    else half_step_kernel<0><<<grid,block,0,stream>>>(q.view,rho.view,vel.view,t.view,tv.view,p.view,y.view,
        carry.view,history.view,box,input[0].dt,options,false,device);
    check(cudaGetLastError());check(cudaStreamSynchronize(stream));
    check(cudaMemcpy(&result,device,sizeof(result),cudaMemcpyDeviceToHost));
    for(auto *f:{&q,&rho,&t,&tv,&p,&carry,&history}) {
        check(cudaMemcpy(f->host.data(),f->view.data,f->host.size()*sizeof(double),cudaMemcpyDeviceToHost));
    }
    int changed=0,valid=0;
    for(int k=0;k<17;++k)for(int j=1;j<16;++j)for(int i=1;i<9;++i) {
        bool ok=at_host(q,i,j,k)==at_host(initial,i,j,k) && at_host(q,i,j,k,5)==at_host(initial,i,j,k,5);
        for(auto *f:{&rho,&t,&tv,&p,&history}) {
            const double value=at_host(*f,i,j,k);
            ok=ok && std::isfinite(value) && value>0.;
        }
        for(int c=6;c<=10;++c)ok=ok && at_host(q,i,j,k,c)>=at_host(carry,i,j,k,c);
        valid+=ok;
        changed+=at_host(q,i,j,k,9)>at_host(initial,i,j,k,9);
    }
    for(auto *f:{&q,&rho,&vel,&t,&tv,&p,&y,&carry,&history})check(cudaFree(f->view.data));
    check(cudaFree(device));check(cudaStreamDestroy(stream));
    std::printf("mode=%s status=%d cells=%zu valid=%d oxygen_changed=%d projected=%lld max_acc/rej/rhs/jac=%d/%d/%d/%d\n",
        argv[1],result.status,box.count,valid,changed,static_cast<long long>(result.projected),
        result.max_counts[0],result.max_counts[1],result.max_counts[2],result.max_counts[3]);
    if(result.status!=0) {
        std::fprintf(stderr,"failure i,j,k,status,phase=%d,%d,%d,%d,%d\n",
            result.failure[1],result.failure[2],result.failure[3],result.failure[4],result.failure[5]);
    }
    const bool projected_ok=snapshot?(counted?result.projected>0:result.projected==0)
        :result.projected==(counted?box.count/2:0);
    return result.status!=0 || valid!=int(box.count) || (!snapshot && changed!=int(box.count)) || !projected_ok;
}
