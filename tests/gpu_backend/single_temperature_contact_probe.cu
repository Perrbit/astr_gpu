#define OMPI_SKIP_MPICXX 1
#include <mpi.h>
#include "device_state.h"
#include "device_state_internal.cuh"
#include "halo_transport.h"
#include "single_temperature_mechanism_data.h"
#include "single_temperature_state.h"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

extern "C" int astr_test_single_temperature_soret_limiter(void *handle);

namespace {
using astr::single_temperature::data::num_conserved;
constexpr int halo=3,transverse=4;
int rank=0;

void check(int status,const char *action)
{
    if(status==0)return;
    std::fprintf(stderr,"rank %d: %s, status=%d\n",rank,action,status);
    MPI_Abort(MPI_COMM_WORLD,1);std::exit(1);
}

struct Field {
    AstrDeviceView view{};
    std::vector<double> values;
    int field;
    Field(void *handle,int id):field(id)
    {
        check(astr_device_state_view(handle,field,&view),"view");
        values.resize(view.stride[4]*view.extent[4]);
    }
    double &at(int i,int j,int k,int c)
    {
        return values[(i-view.lower[0])*view.stride[0]+(j-view.lower[1])*view.stride[1]+
            (k-view.lower[2])*view.stride[2]+c*view.stride[3]];
    }
    void download(void *handle)
    {
        check(astr_device_state_download(handle,field,values.data(),values.size()*sizeof(double)),"diagnostic download");
    }
};

void verify_open_faces(void *handle,int im,int low,int high,bool device)
{
    auto &s=*static_cast<astr::State *>(handle);
    check(astr::allocate_field(s.fields[ASTR_DEVICE_INTERFACE_FLUX],s.upper,1,4,num_conserved),
          "allocate test face view");
    Field values(handle,ASTR_DEVICE_INTERFACE_FLUX);
    auto witness=[](int owner,int i,int j,int k,int c) {
        return 1.e9*owner+1.e5*(i+2)+1.e3*k+1.e2*j+c;
    };
    for(int i=-1;i<=im;++i)for(int k=0;k<=transverse;++k)
        for(int j=0;j<=transverse;++j)for(int c=0;c<num_conserved;++c)
            values.at(i,j,k,c)=witness(rank,i,j,k,c);
    check(astr_device_state_upload(handle,values.field,values.values.data(),values.values.size()*sizeof(double)),
          "upload face witnesses");
    check(astr_single_temperature_exchange_faces(handle,0),"open face exchange");
    values.download(handle);
    for(int i=-1;i<=im;++i)for(int k=0;k<=transverse;++k)
        for(int j=0;j<=transverse;++j)for(int c=0;c<num_conserved;++c) {
            const auto got=values.at(i,j,k,c);
            const double expected=i==-1&&low!=MPI_PROC_NULL?witness(low,im-1,j,k,c):
                i==im&&high!=MPI_PROC_NULL?witness(high,0,j,k,c):witness(rank,i,j,k,c);
            check(got!=expected,"physical face preservation or imported MPI face ownership");
        }
    double metrics[6];check(astr_device_transport_metrics(handle,metrics,0),"open face traffic");
    const auto bytes=(int(low!=MPI_PROC_NULL)+int(high!=MPI_PROC_NULL))*sizeof(double)*num_conserved*
        (transverse+1)*(transverse+1);
    check(metrics[4]!=bytes||metrics[5]!=(device?0.:2.*bytes),"traffic at open ends");
    std::printf("SINGLE_TEMPERATURE_OPEN_FACES rank=%d left=%d right=%d bytes=%zu\n",rank,low,high,bytes);
}
}

int main(int argc,char **argv)
{
    check(MPI_Init(&argc,&argv),"MPI init");
    check(MPI_Comm_rank(MPI_COMM_WORLD,&rank),"MPI rank");
    int np=0;check(MPI_Comm_size(MPI_COMM_WORLD,&np),"MPI size");
    check(argc!=5,"usage: contact input output pinned|device euler|transport|open-faces|open-transport|open-strang");
    const bool open_faces=std::strcmp(argv[4],"open-faces")==0;
    const bool open_transport=std::strcmp(argv[4],"open-transport")==0;
    const bool open_strang=std::strcmp(argv[4],"open-strang")==0;
    const bool open_run=open_transport||open_strang;
    const bool limiter=std::strcmp(argv[4],"soret-limit")==0;
    const bool soret=limiter||std::strcmp(argv[4],"soret-transport")==0||std::strcmp(argv[4],"soret-flux")==0;
    const bool nodal=limiter||std::strcmp(argv[4],"soret-flux")==0||std::strcmp(argv[4],"diffusion-flux")==0;
    const bool diffusive=std::strcmp(argv[4],"transport")==0||soret;
    const int width=num_conserved+2+(nodal?num_conserved:0);
    const bool device=std::strcmp(argv[3],"device")==0;
    FILE *input=std::fopen(argv[1],"rb");check(!input,"open contact input");
    int sizes[2];
    double scalars[4];
    check(std::fread(sizes,sizeof(int),2,input)!=2,"read dimensions");
    check(std::fread(scalars,sizeof(double),4,input)!=4,"read time and inverse spacings");
    const int nx=sizes[0],steps=sizes[1];
    check(nx<np*halo||nx%np||steps<1,"test grid");
    constexpr int ns=astr::single_temperature::data::num_species;
    double target[3+ns],atol[ns];
    if(open_run) {
        check(std::fread(target,sizeof(double),3+ns,input)!=3+ns,"read open boundary targets");
        for(auto &v:atol)v=1.e-17;
    }
    std::vector<double> initial(size_t(nx+open_run)*num_conserved);
    check(std::fread(initial.data(),sizeof(double),initial.size(),input)!=initial.size(),"read initial field");
    check(std::fclose(input),"close contact input");
    int topology[]={np,1,1},periodic[]={!(open_faces||open_run),1,1},lo[3],hi[3],local_rank=0,devices=0;
    MPI_Comm cart,local;
    check(MPI_Cart_create(MPI_COMM_WORLD,3,topology,periodic,0,&cart),"MPI Cartesian create");
    for(int d=0;d<3;++d)check(MPI_Cart_shift(cart,d,1,&lo[d],&hi[d]),"MPI neighbours");
    check(MPI_Comm_split_type(cart,MPI_COMM_TYPE_SHARED,rank,MPI_INFO_NULL,&local),"MPI local comm");
    check(MPI_Comm_rank(local,&local_rank),"MPI local rank");
    check(astr_device_count(&devices),"visible devices");
    check(local_rank>=devices,"one accelerator per rank");
    void *handle=nullptr;
    const int im=nx/np;
    check(astr_single_temperature_create(local_rank,im,transverse,transverse,halo,1,&handle),"create contact state");
    if(soret)check(astr_single_temperature_enable_soret(handle),"enable Soret transport");
    check(astr_device_transport_prepare(handle,MPI_Comm_c2f(cart),lo,hi,topology,num_conserved,
        device?ASTR_HALO_DEVICE:ASTR_HALO_PINNED,1,periodic),"prepare contact halos");
    if(open_faces) {
        verify_open_faces(handle,im,lo[0],hi[0],device);
        check(astr_device_state_destroy(&handle),"destroy contact state");
        check(MPI_Comm_free(&local),"free local comm");
        check(MPI_Comm_free(&cart),"free Cartesian comm");
        return MPI_Finalize();
    }
    Field q(handle,ASTR_DEVICE_Q),pressure(handle,ASTR_DEVICE_PRESSURE),temperature(handle,ASTR_DEVICE_TEMPERATURE);
    for(int k=0;k<=transverse;++k)for(int j=0;j<=transverse;++j)
        for(int i=nodal?-halo:0;i<=(nodal?im+halo:im);++i)
        for(int c=0;c<num_conserved;++c) {
            const int ig=rank*im+i;
            q.at(i,j,k,c)=initial[(open_run?ig:(ig+nx)%nx)*num_conserved+c];
        }
    check(astr_device_state_upload(handle,ASTR_DEVICE_Q,q.values.data(),q.values.size()*sizeof(double)),"upload initial contact");
    const int ends[]={lo[0]==MPI_PROC_NULL,hi[0]==MPI_PROC_NULL};
    if(nodal) {
        const int lo[]={-halo,0,0},hi[]={im+halo,transverse,transverse};
        int status=0;
        check(astr_single_temperature_refresh(handle,lo,hi),"recover nodal diffusion input");
        for(int axis=1;axis<3;++axis) {
            check(astr_device_exchange_axis(handle,ASTR_DEVICE_Q,axis,0),"populate transverse halos");
            const int first[]={0,axis==1?-halo:0,axis==2?-halo:0};
            const int last[]={im,transverse+(axis==1?halo:0),transverse+(axis==2?halo:0)};
            check(astr_single_temperature_refresh(handle,first,last),"recover transverse diffusion input");
        }
        check(astr_single_temperature_transport_properties(handle),"recover nodal transport properties");
        check(astr_single_temperature_diffusive_nodes(handle,scalars+1,0),"compute nodal diffusion");
        check(astr_single_temperature_check(handle,&status),"inspect nodal diffusion status");
        check(status,"valid nodal diffusion");
        if(limiter)check(astr_test_single_temperature_soret_limiter(handle),"test the coupled face limiter");
    }
    for(int step=0;step<steps&&!nodal;++step) {
        int status=0;
        if(open_strang)
            check(astr_single_temperature_strang_open_step(handle,scalars+1,scalars[0],
                .5*scalars[0],1.e-6,atol,120000,ends,target,&status,0.),"advance open Strang API");
        else if(open_transport)
            check(astr_single_temperature_rk_transport_open(handle,scalars+1,scalars[0],ends,target,&status),
                "advance open transport API");
        else {
            const auto advance=diffusive?astr_single_temperature_rk_transport:astr_single_temperature_rk_convection;
            check(advance(handle,scalars+1,scalars[0],&status),"advance contact API");
        }
        if(status)std::fprintf(stderr,"failed contact step %d\n",step+1);
        check(status,"advance contact physics");
    }
    double metrics[6];check(astr_device_transport_metrics(handle,metrics,0),"communication metrics");
    if(np>1&&!nodal)check(!(metrics[4]>0.)||metrics[5]!=(device?0.:2.*metrics[4]),"unexpected application-level staging");
    q.download(handle);pressure.download(handle);temperature.download(handle);
    const int nlocal=im+(open_run&&rank==np-1);
    std::vector<double> row(nlocal*width),result;
    if(rank==0)result.resize((nx+open_run)*width);
    for(int i=0;i<nlocal;++i) {
        for(int c=0;c<num_conserved;++c) row[i*width+c]=q.at(i,0,0,c);
        row[i*width+num_conserved]=pressure.at(i,0,0,0);
        row[i*width+num_conserved+1]=temperature.at(i,0,0,0);
    }
    if(nodal) {
        Field flux(handle,ASTR_DEVICE_SINGLE_TEMPERATURE_DIFFUSIVE_FLUX);
        flux.download(handle);
        for(int i=0;i<nlocal;++i)for(int c=0;c<num_conserved;++c)
            row[i*width+num_conserved+2+c]=flux.at(i,0,0,c);
    }
    if(open_run) {
        std::vector<int> counts(np,im*width),displs(np);
        counts.back()+=width;
        for(int r=0;r<np;++r)displs[r]=r*im*width;
        check(MPI_Gatherv(row.data(),nlocal*width,MPI_DOUBLE,result.data(),counts.data(),displs.data(),MPI_DOUBLE,0,cart),
              "collect open line including endpoints");
    } else {
        check(MPI_Gather(row.data(),im*width,MPI_DOUBLE,result.data(),im*width,MPI_DOUBLE,0,cart),"collect final contact line");
    }
    if(rank==0) {
        FILE *out=std::fopen(argv[2],"wb");check(!out,"open contact result");
        check(std::fwrite(result.data(),sizeof(double),result.size(),out)!=result.size(),"write contact result");
        check(std::fclose(out),"close contact result");
    }
    check(astr_device_state_destroy(&handle),"destroy contact state");
    check(MPI_Comm_free(&local),"free local comm");check(MPI_Comm_free(&cart),"free Cartesian comm");
    return MPI_Finalize();
}
