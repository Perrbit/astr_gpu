#define OMPI_SKIP_MPICXX 1
#include <mpi.h>
#include "device_state.h"
#include "halo_transport.h"
#include "single_temperature_mechanism_data.h"
#include "single_temperature_state.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

namespace {
using namespace astr::single_temperature::data;
constexpr int nx=12,ny=8,nz=6,halo=3;
constexpr double duration=1.e-9;
int rank=0;

void require(bool condition,const char *label)
{
    if(condition)return;
    std::fprintf(stderr,"rank %d: %s\n",rank,label);MPI_Abort(MPI_COMM_WORLD,1);std::exit(1);
}
void check(int status)
{
    if(status==0)return;
    std::fprintf(stderr,"rank %d: operation failed: %d\n",rank,status);MPI_Abort(MPI_COMM_WORLD,1);std::exit(1);
}

struct Field {
    AstrDeviceView view{};
    std::vector<double> values;
    int id;
    Field(void *handle,int field):id(field) {
        check(astr_device_state_view(handle,id,&view));values.resize(view.stride[4]*view.extent[4],-777.);
    }
    double &at(int i,int j,int k,int c) {
        return values[(i-view.lower[0])*view.stride[0]+(j-view.lower[1])*view.stride[1]+
                      (k-view.lower[2])*view.stride[2]+c*view.stride[3]];
    }
    void upload(void *h)const {check(astr_device_state_upload(h,id,values.data(),values.size()*sizeof(double)));}
    void download(void *h) {check(astr_device_state_download(h,id,values.data(),values.size()*sizeof(double)));}
};

void check_mp_shock(const char *path)
{
    FILE *input=std::fopen(path,"r");require(input!=nullptr,"cannot open the frozen shock input");
    double states[2][num_conserved],pressure[2];
    for(int side=0;side<2;++side) {
        for(double &v:states[side])require(std::fscanf(input,"%lf",&v)==1,"incomplete shock state");
        require(std::fscanf(input,"%lf",&pressure[side])==1,"missing shock pressure");
    }
    std::fclose(input);
    void *handle=nullptr;
    constexpr int mx=16,my=5,mz=5,depth=4,front=8;
    check(astr_single_temperature_create(0,mx,my,mz,depth,1,&handle));
    Field q(handle,ASTR_DEVICE_Q);
    for(int k=0;k<=mz;++k)for(int j=0;j<=my;++j)for(int i=-depth;i<=mx+depth;++i)
        for(int c=0;c<num_conserved;++c)
            q.at(i,j,k,c)=j==1?(1.+.01*i)*states[0][c]:states[i>=front][c];
    q.upload(handle);
    const int first[]={-depth,0,0},last[]={mx+depth,my,mz};
    check(astr_single_temperature_refresh(handle,first,last));
    int status=0;check(astr_single_temperature_check(handle,&status));check(status);
    check(astr_single_temperature_convective_faces(handle,0,7));
    Field face(handle,ASTR_DEVICE_INTERFACE_FLUX);face.download(handle);
    double error=0.,linear_error=0.,closure=0.,trace=0.;
    for(int i=0;i<mx;++i) {
        double mass=0.;
        for(int c=0;c<num_conserved;++c) {
            const double result=face.at(i,2,2,c);
            require(std::isfinite(result),"nonfinite MP7 flux");
            if(c>=5)mass+=result;
            if(c>=7)trace=std::max(trace,std::fabs(result));
            const double u0=states[0][1]/states[0][0];
            const double linear=(1.+.01*(i+.5))*(states[0][c]*u0+(c==1?pressure[0]:c==4?pressure[0]*u0:0.));
            linear_error=std::max(linear_error,std::fabs(face.at(i,1,2,c)-linear)/std::max(1.,std::fabs(linear)));
            if(i!=0&&i!=mx-1)continue;
            const int side=i==0?0:1;
            const double u=states[side][1]/states[side][0];
            const double exact=states[side][c]*u+(c==1?pressure[side]:c==4?pressure[side]*u:0.);
            error=std::max(error,std::fabs(result-exact)/std::max(1.,std::fabs(exact)));
        }
        closure=std::max(closure,std::fabs(mass-face.at(i,2,2,0))/std::max(1.,std::fabs(mass)));
    }
    require(error<=2.e-12&&linear_error<=2.e-12&&closure<=2.e-12&&trace==0.,
        "MP7 constant/linear flux or frozen species closure");
    require(face.at(front-1,2,2,0)!=face.at(0,2,2,0),"MP7 probe did not exercise a nonuniform flux");
    std::printf("SINGLE_TEMPERATURE_MP7 frozen-front constant_flux=%.6e linear_flux=%.6e species_closure=%.6e zero_species=%.6e\n",
        error,linear_error,closure,trace);

    const int ends[]={1,1,1,1};
    double inlet[(my+1)*num_conserved],top[(mx+1)*num_conserved];
    for(int c=0;c<num_conserved;++c) {
        for(int j=0;j<=my;++j)inlet[j+(my+1)*c]=states[0][c];
        for(int i=0;i<=mx;++i)top[i+(mx+1)*c]=states[i>=front][c];
    }
    check(astr_single_temperature_swbli_prepare(handle,ends,inlet,top));
    check(astr_single_temperature_swbli_boundaries(handle,ends,3000.));
    check(astr_single_temperature_check(handle,&status));check(status);
    const int all_first[]={-depth,-depth,0},all_last[]={mx+depth,my+depth,mz};
    check(astr_single_temperature_refresh(handle,all_first,all_last));
    check(astr_single_temperature_check(handle,&status));check(status);
    Field t(handle,ASTR_DEVICE_TEMPERATURE),p(handle,ASTR_DEVICE_PRESSURE);
    t.download(handle);p.download(handle);q.download(handle);
    for(int c=0;c<num_conserved;++c) {
        require(q.at(0,my,2,c)==inlet[my+(my+1)*c],"inlet must own the top-left corner");
        require(q.at(mx,my,2,c)==top[mx+(mx+1)*c],"top must own the top-right corner");
        require(q.at(front-1,my+depth,2,c)==top[front-1+(mx+1)*c],"incorrect upstream top halo");
        require(q.at(front,my+depth,2,c)==top[front+(mx+1)*c],"incorrect downstream top halo");
        require(std::fabs(q.at(mx+depth,2,2,c)-states[1][c])<=1.e-14*std::fabs(states[1][c]),"incorrect outlet halo");
    }
    double wall_t_error=0.,wall_p_error=0.;
    for(int i=1;i<=mx;++i) {
        require(q.at(i,0,2,1)==0.&&q.at(i,0,2,2)==0.&&q.at(i,0,2,3)==0.,"wall no-slip failed");
        wall_t_error=std::max(wall_t_error,std::fabs(t.at(i,0,2,0)-3000.));
        const double extrap=(4.*p.at(i,1,2,0)-p.at(i,2,2,0))/3.;
        wall_p_error=std::max(wall_p_error,std::fabs(p.at(i,0,2,0)-extrap)/extrap);
        for(int c=5;c<num_conserved;++c)
            require(std::fabs(q.at(i,0,2,c)/q.at(i,0,2,0)-q.at(i,1,2,c)/q.at(i,1,2,0))<=1.e-15,
                "wall composition must match first interior node");
    }
    require(wall_t_error<=1.e-8&&wall_p_error<=2.e-12,"wall reconstruction outside thermodynamic budget");
    std::printf("SINGLE_TEMPERATURE_SWBLI wall_T_error=%.6e wall_pressure_scaled=%.6e corner_owners=matched\n",
        wall_t_error,wall_p_error);

    const int peers[]={MPI_PROC_NULL,MPI_PROC_NULL,0},sizes[]={1,1,1},periodic[]={0,0,1};
    check(astr_device_transport_prepare(handle,MPI_Comm_c2f(MPI_COMM_WORLD),peers,peers,sizes,num_conserved,
        ASTR_HALO_PINNED,0,periodic));
    const double inverse[]={2100.,28000.,20000.};
    check(astr_single_temperature_swbli_refresh(handle,ends,3000.,&status));check(status);
    const double before=q.at(front-1,2,2,4);
    double atol[num_species];for(double &value:atol)value=1.e-17;
    for(int step=0;step<4;++step) {
        check(astr_single_temperature_swbli_step(handle,inverse,2.5e-10,1.e-6,atol,1000,0.,ends,3000.,.05,&status));
        check(status);
    }
    q.download(handle);
    require(q.at(front-1,2,2,4)!=before,"SWBLI Strang/RK did not update the interior");
    check(astr_single_temperature_transport_properties(handle));
    check(astr_single_temperature_swbli_diffusive_nodes(handle,inverse,1,ends));
    check(astr_single_temperature_check(handle,&status));check(status);
    Field diffusive(handle,ASTR_DEVICE_SINGLE_TEMPERATURE_DIFFUSIVE_FLUX);diffusive.download(handle);
    for(int i=0;i<=mx;++i)for(int c=4;c<num_conserved;++c)
        require(diffusive.at(i,0,2,c)==0.,"noncatalytic wall species flux or carried enthalpy is not zero");
    std::printf("SINGLE_TEMPERATURE_SWBLI steps=4 center_energy_change=%.6e wall_species_flux=0\n",
        q.at(front-1,2,2,4)-before);
    check(astr_device_state_destroy(&handle));
}
}

int main(int argc,char **argv)
{
    check(MPI_Init(&argc,&argv));
    int ranks=0;check(MPI_Comm_rank(MPI_COMM_WORLD,&rank));check(MPI_Comm_size(MPI_COMM_WORLD,&ranks));
    if(argc==3&&std::strcmp(argv[1],"--mp-shock")==0) {
        require(ranks==1,"MP7 component probe requires one rank");
        check_mp_shock(argv[2]);
        return MPI_Finalize();
    }
    require(argc==6,"expected reference file, pinned/device mode, axis and two snapshot paths");
    const int mode=std::strcmp(argv[2],"device")==0?ASTR_HALO_DEVICE:ASTR_HALO_PINNED;
    const int axis=std::atoi(argv[3]);require(axis>=0&&axis<3,"invalid decomposition axis");
    FILE *fp=std::fopen(argv[1],"rb");require(fp!=nullptr,"unable to open the reference");
    int states=0;require(std::fread(&states,sizeof(int),1,fp)==1&&states>0,"invalid reference count");
    const int sound_column=num_conserved+4+num_species,transport=sound_column+2,di=transport+3,
        mw=di+num_species,enthalpy=mw+num_species,mole=enthalpy+num_species,atoms=mole+num_species,
        width=atoms+num_species*num_elements;
    std::vector<double> table(size_t(states)*width);
    require(std::fread(table.data(),sizeof(double),table.size(),fp)==table.size(),"truncated reference");
    require(std::fclose(fp)==0,"unable to close reference");

    int sizes[3]={1,1,1};sizes[axis]=ranks;
    const int im=nx/sizes[0],jm=ny/sizes[1],km=nz/sizes[2];
    const int periodic[3]={1,1,1};MPI_Comm cart,local;
    int coords[3],lo[3],hi[3],local_rank=0,devices=0;
    check(MPI_Cart_create(MPI_COMM_WORLD,3,sizes,periodic,0,&cart));check(MPI_Cart_coords(cart,rank,3,coords));
    for(int d=0;d<3;++d)check(MPI_Cart_shift(cart,d,1,&lo[d],&hi[d]));
    check(MPI_Comm_split_type(MPI_COMM_WORLD,MPI_COMM_TYPE_SHARED,rank,MPI_INFO_NULL,&local));
    check(MPI_Comm_rank(local,&local_rank));check(astr_device_count(&devices));
    require(local_rank<devices,"one GPU per local MPI rank is required");
    void *handle=nullptr;
    check(astr_single_temperature_create(local_rank,im,jm,km,halo,1,&handle));
    check(astr_device_transport_prepare(handle,MPI_Comm_c2f(cart),lo,hi,sizes,num_conserved,mode,1,periodic));

    Field q(handle,ASTR_DEVICE_Q),rho(handle,ASTR_DEVICE_RHO),vel(handle,ASTR_DEVICE_VELOCITY),
          t(handle,ASTR_DEVICE_TEMPERATURE),p(handle,ASTR_DEVICE_PRESSURE),y(handle,ASTR_DEVICE_SPECIES);
    Field rhs(handle,ASTR_DEVICE_RHS),save(handle,ASTR_DEVICE_SAVE),a(handle,ASTR_DEVICE_SOUND_SPEED);
    require(q.view.extent[3]==num_conserved&&rhs.view.extent[3]==num_conserved&&save.view.extent[3]==num_conserved&&
        y.view.extent[3]==num_species,"incorrect generated state width");
    const int cells[]={im,jm,km},global_cells[]={nx,ny,nz};
    const auto ref=[&](int i,int j,int k) {
        int x[]={i,j,k};
        for(int d=0;d<3;++d) {
            const int n=cells[d]*sizes[d];
            x[d]=((coords[d]*cells[d]+x[d])%n+n)%n;
        }
        return table.data()+width*((x[0]+(x[0]>=nx/2)+x[1]+2*x[2])%states);
    };
    for(int k=0;k<=km;++k)for(int j=0;j<=jm;++j)for(int i=0;i<=im;++i)
        for(int c=0;c<num_conserved;++c) q.at(i,j,k,c)=ref(i,j,k)[c];
    for(Field *field:{&q,&rho,&vel,&t,&p,&y,&a})field->upload(handle);
    const int first[]={-halo,-halo,-halo},last[]={im+halo,jm+halo,km+halo};
    const auto update_halos_and_cache=[&]() {
        for(int d=0;d<3;++d)check(astr_device_exchange_axis(handle,ASTR_DEVICE_Q,d,0));
        check(astr_single_temperature_refresh(handle,first,last));
        int state=0;check(astr_single_temperature_check(handle,&state));check(state);
    };
    update_halos_and_cache();q.download(handle);t.download(handle);p.download(handle);a.download(handle);
    const auto compare=[&](bool after) {
        double max_x=0.,max_t=0.,max_p=0.,max_a=0.,changed=0.;
        for(int k=first[2];k<=last[2];++k)for(int j=first[1];j<=last[1];++j)
        for(int i=first[0];i<=last[0];++i) {
            if((i<0||i>im)+(j<0||j>jm)+(k<0||k>km)>1) {
                require(t.at(i,j,k,0)==-777.,"corner primitive written unexpectedly");continue;
            }
            const double *r=ref(i,j,k);
            for(int c=0;c<(after?5:num_conserved);++c)require(q.at(i,j,k,c)==r[c],"authoritative field mismatch");
            max_t=std::max(max_t,std::fabs(t.at(i,j,k,0)-r[num_conserved+(after?2:0)]));
            max_p=std::max(max_p,std::fabs(p.at(i,j,k,0)-r[num_conserved+(after?3:1)]));
            max_a=std::max(max_a,std::fabs(a.at(i,j,k,0)-r[sound_column+after]));
            if(!after)continue;
            for(int s=0;s<num_species;++s) {
                const double z=q.at(i,j,k,5+s),fraction=z/r[0];
                require(z>=0.&&std::fabs(fraction-y.at(i,j,k,s))<=2.e-16,"unexpected primitive composition");
                max_x=std::max(max_x,std::fabs(fraction-r[num_conserved+4+s]));
                changed=std::max(changed,std::fabs(z-r[5+s]));
            }
        }
        require(max_t<=2.e-6&&max_p<=1.e-3&&max_x<=5.e-10&&max_a<=2.e-6,"field outside Cantera reference budget");
        if(after)require(changed>0.,"chemistry did not change the state");
        const double local_values[]={max_t,max_p,max_x,max_a,changed};double global[5];
        check(MPI_Allreduce(local_values,global,5,MPI_DOUBLE,MPI_MAX,cart));
        if(rank==0)std::printf("SINGLE_TEMPERATURE_STATE ranks=%d axis=%d mode=%d q=%d after=%d T=%.6e p=%.6e Y=%.6e a=%.6e change=%.6e\n",
            ranks,axis,mode,num_conserved,after,global[0],global[1],global[2],global[3],global[4]);
    };
    compare(false);
    const double inverse[]={.5,1.,2.};
    double rates[3],cantera_rates[3]{};
    check(astr_single_temperature_cfl_rates(handle,inverse,rates));
    for(int k=0;k<=km;++k)for(int j=0;j<=jm;++j)for(int i=0;i<=im;++i) {
        const double *r=ref(i,j,k);
        for(int d=0;d<3;++d)cantera_rates[d]=std::max(cantera_rates[d],(std::fabs(r[1+d]/r[0])+r[sound_column])*inverse[d]);
    }
    double cfl_error=0.;
    for(int d=0;d<3;++d)cfl_error=std::max(cfl_error,std::fabs(rates[d]-cantera_rates[d]));
    require(cfl_error<=4.e-6,"incorrect directional acoustic CFL rates");
    double flux_error=0.,closure_error=0.;
    for(int d=0;d<3;++d)for(int high=0;high<2;++high) {
        check(astr_single_temperature_convective_faces(handle,d,high));
        check(astr_single_temperature_exchange_faces(handle,d));
        Field face(handle,ASTR_DEVICE_INTERFACE_FLUX);face.download(handle);
        const auto plane=[&](int position) {
            std::vector<double> result;
            int x[3]{};x[d]=position;
            for(x[(d+2)%3]=0;x[(d+2)%3]<=cells[(d+2)%3];++x[(d+2)%3])
            for(x[(d+1)%3]=0;x[(d+1)%3]<=cells[(d+1)%3];++x[(d+1)%3])
            for(int c=0;c<num_conserved;++c)result.push_back(face.at(x[0],x[1],x[2],c));
            return result;
        };
        for(int side=0;side<2;++side) {
            const auto owner=plane(side?0:cells[d]-1),imported=plane(side?cells[d]:-1);
            std::vector<double> peer(owner.size());
            check(MPI_Sendrecv(owner.data(),owner.size(),MPI_DOUBLE,side?lo[d]:hi[d],side,
                peer.data(),peer.size(),MPI_DOUBLE,side?hi[d]:lo[d],side,cart,MPI_STATUS_IGNORE));
            require(std::memcmp(imported.data(),peer.data(),peer.size()*sizeof(double))==0,
                "imported face is not bitwise identical to its owner");
        }
        for(int k=(d==2?-1:0);k<=km;++k)
        for(int j=(d==1?-1:0);j<=jm;++j)
        for(int i=(d==0?-1:0);i<=im;++i) {
            int x[]={i,j,k};const int left=x[d];
            const auto flux=[&](int delta,int c) {
                x[d]=left+delta;const double *state=ref(x[0],x[1],x[2]);
                const double speed=state[1+d]/state[0],pressure=state[num_conserved+1];
                if(c==1+d)return state[c]*speed+pressure;
                if(c==4)return (state[c]+pressure)*speed;
                return state[c]*speed;
            };
            const double *l=ref(i,j,k);++x[d];const double *r=ref(x[0],x[1],x[2]);
            const double alpha=std::max(std::fabs(l[1+d]/l[0])+l[sound_column],std::fabs(r[1+d]/r[0])+r[sound_column]);
            double zflux=0.,scale=0.;
            for(int c=0;c<num_conserved;++c) {
                const double expected=high?
                    (flux(-2,c)+flux(3,c))/60.-(2./15.)*(flux(-1,c)+flux(2,c))+(37./60.)*(flux(0,c)+flux(1,c)):
                    .5*(flux(0,c)+flux(1,c)-alpha*(r[c]-l[c]));
                const double actual=face.at(i,j,k,c);
                require(std::isfinite(actual),"nonfinite face flux");
                const double error=std::fabs(actual-expected)/std::max(1.,std::fabs(expected));
                if(error>2.e-10&&error>flux_error)
                    std::fprintf(stderr,"rank %d: face axis=%d high=%d xyz=%d,%d,%d component=%d expected=%.17g actual=%.17g\n",
                        rank,d,high,i,j,k,c,expected,actual);
                flux_error=std::max(flux_error,error);
                if(c>=5) {zflux+=actual;scale+=std::fabs(actual);}
            }
            closure_error=std::max(closure_error,std::fabs(zflux-face.at(i,j,k,0))/std::max(1.,scale));
        }
    }
    require(flux_error<=2.e-10&&closure_error<=2.e-13,"incorrect Euler face flux or species closure");
    const double local_errors[]={cfl_error,flux_error,closure_error};double errors[3];
    check(MPI_Allreduce(local_errors,errors,3,MPI_DOUBLE,MPI_MAX,cart));
    if(rank==0)std::printf("SINGLE_TEMPERATURE_CONVECTION cfl_rates=%.6e flux_scaled=%.6e mass_closure_scaled=%.6e\n",
        errors[0],errors[1],errors[2]);
    check(astr_single_temperature_transport_properties(handle));
    int status=0;check(astr_single_temperature_check(handle,&status));check(status);
    double diffusion_error=0.;
    for(int axis=0;axis<3;++axis) {
        check(astr_single_temperature_diffusive_nodes(handle,inverse,axis));
        check(astr_single_temperature_check(handle,&status));check(status);
        Field flux(handle,ASTR_DEVICE_SINGLE_TEMPERATURE_DIFFUSIVE_FLUX);flux.download(handle);
        for(int k=0;k<=km;++k)for(int j=0;j<=jm;++j)for(int i=0;i<=im;++i) {
            const int x[]={i,j,k};
            const auto center=ref(i,j,k);
            const auto gradient=[&](int direction,const auto &value) {
                int l[]={i,j,k},r[]={i,j,k};
                const double w[]={.75,-.15,1./60.};
                double sum=0.;
                for(int n=1;n<=3;++n) {
                    l[direction]=x[direction]-n;r[direction]=x[direction]+n;
                    sum+=w[n-1]*(value(ref(r[0],r[1],r[2]))-value(ref(l[0],l[1],l[2])));
                }
                return inverse[direction]*sum;
            };
            const auto grad_u=[&](int direction,int component) {
                return gradient(direction,[&](const double *state){return state[component+1]/state[0];});
            };
            double divergence=0.;
            for(int d=0;d<3;++d)divergence+=grad_u(d,d);
            double exact[num_conserved]{};
            exact[3]=-center[transport+1]*gradient(axis,[&](const double *s){return s[num_conserved];});
            for(int d=0;d<3;++d) {
                exact[d]=-center[transport]*(grad_u(axis,d)+grad_u(d,axis)-(d==axis?(2./3.)*divergence:0.));
                exact[3]+=exact[d]*center[d+1]/center[0];
            }
            double uncorrected=0.;
            for(int s=0;s<num_species;++s) {
                exact[5+s]=-center[di+s]*center[mw+s]*center[transport+2]*
                    gradient(axis,[&](const double *p){return p[mole+s];});
                uncorrected+=exact[5+s];
            }
            for(int s=0;s<num_species;++s) {
                exact[5+s]-=center[5+s]/center[0]*uncorrected;
                exact[4]+=exact[5+s]*center[enthalpy+s];
            }
            for(int c=0;c<num_conserved;++c) {
                const double actual=flux.at(i,j,k,c);
                require(std::isfinite(actual),"nonfinite nodal diffusion flux");
                diffusion_error=std::max(diffusion_error,std::fabs(actual-exact[c])/std::max(1.,std::fabs(exact[c])));
            }
        }
    }
    double max_diffusion_error=0.;
    check(MPI_Allreduce(&diffusion_error,&max_diffusion_error,1,MPI_DOUBLE,MPI_MAX,cart));
    require(max_diffusion_error<=2.e-10,"nodal diffusion outside Cantera flux budget");
    if(rank==0)std::printf("SINGLE_TEMPERATURE_DIFFUSION nodal_flux_scaled=%.6e\n",max_diffusion_error);
    const int origin[]={0,0,0},end[]={im,jm,km};double atol[num_species];
    for(double &v:atol)v=1.e-13;
    check(astr_single_temperature_advance(handle,origin,end,duration,duration,1.e-6,atol,1000,0.));
    check(astr_single_temperature_check(handle,&status));check(status);
    update_halos_and_cache();q.download(handle);t.download(handle);p.download(handle);y.download(handle);a.download(handle);
    compare(true);
    if(ranks>1) {
        double metrics[6];check(astr_device_transport_metrics(handle,metrics,0));
        const size_t sent=(4*size_t(halo)+4)*(cells[(axis+1)%3]+1)*(cells[(axis+2)%3]+1)*num_conserved*sizeof(double);
        require(metrics[4]==sent&&metrics[5]==(mode==ASTR_HALO_PINNED?2*sent:0),"incorrect halo byte accounting");
        if(rank==0)std::printf("SINGLE_TEMPERATURE_HALO sent_per_rank=%zu host_staged_per_rank=%.0f\n",sent,metrics[5]);
    }

    // A single fuel-containing plane to the right of x=nx/2. At the
    // first stage the unlimited six-point flux gives negative fuel there.
    const auto trace_state=[&](int i) {
        const int gx=((coords[0]*im+i)%nx+nx)%nx;
        return table.data()+width*(gx==nx/2+1?0:states-1);
    };
    constexpr double dt=1.e-4;
    const double *reactants=table.data(),*inert=table.data()+width*(states-1);
    int fuel=5;
    while(fuel<num_conserved&&!(reactants[fuel]>0.&&inert[fuel]==0.))++fuel;
    require(fuel<num_conserved,"expected an exactly absent reactant in the frozen fixture");
    const double unlimited=-dt*inverse[0]*(3./4.)*reactants[fuel]*reactants[1]/reactants[0];
    require(unlimited<0.,"fixture does not exercise the species limiter at the shared x endpoint");
    const auto set_trace=[&]() {
        for(int k=0;k<=km;++k)for(int j=0;j<=jm;++j)for(int i=0;i<=im;++i)
            for(int c=0;c<num_conserved;++c)q.at(i,j,k,c)=trace_state(i)[c];
        q.upload(handle);
    };
    set_trace();
    const double fine[]={1500.,3000.,6000.},small_dt=dt/3000.;
    check(astr_single_temperature_rk_transport(handle,fine,1000.*small_dt,&status));
    require(status!=0,"inadmissible low-order stage did not notify all ranks");
    q.download(handle);
    for(int k=0;k<=km;++k)for(int j=0;j<=jm;++j)for(int i=0;i<=im;++i)
        for(int c=0;c<num_conserved;++c)
            require(q.at(i,j,k,c)==trace_state(i)[c],"invalid first stage committed a candidate");
    check(astr_single_temperature_rk_convection(handle,fine,small_dt,&status));check(status);
    q.download(handle);const auto convection_only=q.values;
    set_trace();
    check(astr_single_temperature_rk_transport(handle,fine,small_dt,&status));check(status);
    q.download(handle);t.download(handle);
    std::vector<double> grid(size_t(nx)*ny*nz*num_conserved),result(grid.size());
    double totals[3*num_conserved]{},global_totals[3*num_conserved]{};
    double max_change=0.,diffusive_change=0.,moments[2]{};
    for(int k=0;k<km;++k)for(int j=0;j<jm;++j)for(int i=0;i<im;++i) {
        const int gx=coords[0]*im+i,gy=coords[1]*jm+j,gz=coords[2]*km+k;
        const auto offset=num_conserved*(gx+global_cells[0]*(gy+global_cells[1]*gz));
        const double *ini=trace_state(i);
        double sum=0.;
        for(int c=0;c<num_conserved;++c) {
            const double actual=q.at(i,j,k,c);
            if(c>=5) {require(actual>=0.,"negative transported species");sum+=actual;}
            require(std::isfinite(actual),"nonfinite transported state");
            grid[offset+c]=actual;
            totals[c]+=ini[c];totals[num_conserved+c]+=actual;totals[2*num_conserved+c]+=std::fabs(ini[c]);
        }
        const double density=q.at(i,j,k,0);
        require(density>0.&&t.at(i,j,k,0)>0.&&std::fabs(sum-density)<=128.*2.220446049250313e-16*density,
            "transported state outside the density, temperature or closure budget");
        max_change=std::max(max_change,std::fabs(grid[offset+fuel]-ini[fuel]));
        const auto qindex=(i-q.view.lower[0])*q.view.stride[0]+(j-q.view.lower[1])*q.view.stride[1]+
            (k-q.view.lower[2])*q.view.stride[2]+fuel*q.view.stride[3];
        diffusive_change=std::max(diffusive_change,std::fabs(grid[offset+fuel]-convection_only[qindex]));
        moments[0]+=convection_only[qindex]*convection_only[qindex]/convection_only[qindex-fuel*q.view.stride[3]];
        moments[1]+=grid[offset+fuel]*grid[offset+fuel]/density;
    }
    check(MPI_Reduce(grid.data(),result.data(),grid.size(),MPI_DOUBLE,MPI_SUM,0,cart));
    check(MPI_Allreduce(totals,global_totals,3*num_conserved,MPI_DOUBLE,MPI_SUM,cart));
    double conservation=0.,change=0.,diffusive=0.;
    check(MPI_Allreduce(&max_change,&change,1,MPI_DOUBLE,MPI_MAX,cart));
    check(MPI_Allreduce(&diffusive_change,&diffusive,1,MPI_DOUBLE,MPI_MAX,cart));
    double global_moments[2];check(MPI_Allreduce(moments,global_moments,2,MPI_DOUBLE,MPI_SUM,cart));
    for(int c=0;c<num_conserved;++c)
        conservation=std::max(conservation,std::fabs(global_totals[c]-global_totals[num_conserved+c])/
            std::max(1.,global_totals[2*num_conserved+c]));
    const double mean_contribution=global_totals[fuel]*global_totals[fuel]/global_totals[0];
    for(double &moment:global_moments)moment-=mean_contribution;
    require(change>0.&&diffusive>0.&&conservation<=2.e-13,"periodic RK transport did not advance conservatively");
    require(global_moments[1]<global_moments[0],"species variance did not decrease relative to convection alone");
    const auto write=[&](const char *path) {
        FILE *snapshot=std::fopen(path,"wb");require(snapshot!=nullptr,"unable to create snapshot");
        require(std::fwrite(result.data(),sizeof(double),result.size(),snapshot)==result.size(),"failed RK snapshot");
        require(std::fclose(snapshot)==0,"unable to close RK snapshot");
    };
    if(rank==0) {
        write(argv[4]);
        std::printf("SINGLE_TEMPERATURE_RK_TRANSPORT unlimited_species=%.6e conservation_scaled=%.6e change=%.6e diffusion_change=%.6e variance_ratio=%.10e\n",
            unlimited,conservation,change,diffusive,global_moments[1]/global_moments[0]);
    }
    const auto initialize=[&]() {
        for(int k=0;k<=km;++k)for(int j=0;j<=jm;++j)for(int i=0;i<=im;++i)
            for(int c=0;c<num_conserved;++c)q.at(i,j,k,c)=ref(i,j,k)[c];
        q.upload(handle);
    };
    initialize();
    double metrics[6];check(astr_device_transport_metrics(handle,metrics,1));
    check(astr_single_temperature_strang_step(handle,inverse,2.*duration,duration,1.e-6,atol,1000,&status,0.));check(status);
    check(astr_device_transport_metrics(handle,metrics,0));
    if(ranks>1)require(metrics[4]>0.&&metrics[5]==(mode==ASTR_HALO_PINNED?2.*metrics[4]:0.),
        "unexpected application staging in the Strang step");
    q.download(handle);const auto coupled=q.values;
    initialize();
    check(astr_single_temperature_refresh(handle,origin,end));check(astr_single_temperature_check(handle,&status));check(status);
    check(astr_single_temperature_advance(handle,origin,end,duration,duration,1.e-6,atol,1000,0.));
    check(astr_single_temperature_check(handle,&status));check(status);
    q.download(handle);
    constexpr int invariant_count=5+num_elements;
    double half_change=0.,full_change=0.,conservation_local[2*invariant_count]{};
    for(int k=0;k<km;++k)for(int j=0;j<jm;++j)for(int i=0;i<im;++i)
        for(int c=5;c<num_conserved;++c)half_change=std::max(half_change,std::fabs(q.at(i,j,k,c)-ref(i,j,k)[c]));
    check(astr_single_temperature_rk_transport(handle,inverse,2.*duration,&status));check(status);
    check(astr_single_temperature_advance(handle,origin,end,duration,duration,1.e-6,atol,1000,0.));
    check(astr_single_temperature_check(handle,&status));check(status);
    q.download(handle);
    for(int k=0;k<km;++k)for(int j=0;j<jm;++j)for(int i=0;i<im;++i) {
        const int gx=coords[0]*im+i,gy=coords[1]*jm+j,gz=coords[2]*km+k;
        const auto off=num_conserved*(gx+nx*(gy+ny*gz));
        const auto before=ref(i,j,k);
        for(int c=0;c<num_conserved;++c) {
            const auto qindex=(i-q.view.lower[0])*q.view.stride[0]+(j-q.view.lower[1])*q.view.stride[1]+
                (k-q.view.lower[2])*q.view.stride[2]+c*q.view.stride[3];
            const double actual=q.at(i,j,k,c);
            require(actual==coupled[qindex],"Strang step differs from explicit phase sequence");
            grid[off+c]=actual;
            full_change=std::max(full_change,std::fabs(actual-before[c]));
            if(c<5) {
                conservation_local[c]+=actual-before[c];
                conservation_local[invariant_count+c]+=std::fabs(before[c]);
            } else {
                for(int e=0;e<num_elements;++e) {
                    const double w=before[atoms+e*num_species+c-5];
                    conservation_local[5+e]+=w*(actual-before[c]);
                    conservation_local[invariant_count+5+e]+=w*before[c];
                }
            }
        }
    }
    double local_change[]={half_change,full_change},changes[2];
    check(MPI_Allreduce(local_change,changes,2,MPI_DOUBLE,MPI_MAX,cart));
    require(changes[0]>0.&&changes[1]>0.,"Strang comparison did not exercise both phases");
    double invariants[2*invariant_count];
    check(MPI_Allreduce(conservation_local,invariants,2*invariant_count,MPI_DOUBLE,MPI_SUM,cart));
    double strang_conservation=0.;
    for(int c=0;c<invariant_count;++c)
        strang_conservation=std::max(strang_conservation,std::fabs(invariants[c])/std::max(1.,invariants[invariant_count+c]));
    require(strang_conservation<=2.e-13,"Strang full-step mass, momentum, energy or elemental budget failed");
    check(MPI_Reduce(grid.data(),result.data(),grid.size(),MPI_DOUBLE,MPI_SUM,0,cart));
    if(rank==0) {
        write(argv[5]);
        std::printf("SINGLE_TEMPERATURE_STRANG exact_phases=1 first_half_change=%.6e full_change=%.6e conservation_scaled=%.6e sent=%.0f staged=%.0f\n",
            changes[0],changes[1],strang_conservation,metrics[4],metrics[5]);
    }
    check(astr_device_state_destroy(&handle));check(MPI_Comm_free(&cart));check(MPI_Comm_free(&local));
    return MPI_Finalize();
}
