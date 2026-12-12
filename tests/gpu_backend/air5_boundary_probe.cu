#include "device_state.h"
#include "chemistry_properties.h"
#include "chemistry_coupling.h"
#include "chemistry_boundary.h"
#include "chemistry_transport.h"
#include "chemistry_boundary_math.cuh"
#include "chemistry_ros2_math.cuh"
#include "sponge_operator.h"
#include "halo_transport.h"
#include <cuda_runtime.h>
#include <mpi.h>
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

void check(int status) {if(status){std::fprintf(stderr,"device operation %d\n",status);std::exit(1);}}
__global__ void evaluate(const double *x,double *out,int *status,int n)
{
    const int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=n)return;x+=32*i;out+=11*i;
    switch(static_cast<int>(x[31])) {
    case 0:status[i]=astr::air5::boundary::pressure_outlet(x,x[22],x[23]!=0,out);break;
    case 1:status[i]=astr::air5::boundary::isothermal_wall(x,x+11,x[22],x[23]!=0,out);break;
    case 2:status[i]=astr::air5::boundary::hbl_outflow(x,x+11,x[23]!=0,out);break;
    case 3:status[i]=astr::air5::boundary::similarity_farfield(x,x[24],x[22],out);break;
    }
}
size_t size(AstrDeviceView v) {return v.stride[4]*v.extent[4];}
__host__ __device__ size_t offset(AstrDeviceView v,int i,int j,int k,int c)
{return (i-v.lower[0])*v.stride[0]+(j-v.lower[1])*v.stride[1]+(k-v.lower[2])*v.stride[2]+c*v.stride[3];}

void wall_velocity()
{
    constexpr int im=8,jm=7,km=6,halo=5;
    constexpr double interior[11]={.05,10.,0.,0.,6.e4,.03835,.01165,0.,0.,0.,1000.};
    void *handle=nullptr;
    check(astr_device_state_create(0,im,jm,km,halo,1,&handle));
    check(astr_device_air5_prepare(handle));
    AstrDeviceView q;check(astr_device_state_view(handle,ASTR_DEVICE_Q,&q));
    std::vector<double> initial(size(q),-777.),baseline(size(q)),actual(size(q)),speeds((im+1)*(km+1));
    for(int k=0;k<=km;++k)for(int i=0;i<=im;++i) {
        speeds[i+(im+1)*k]=60.*(i%3-1);
        for(int j=1;j<=2;++j)for(int c=0;c<11;++c)initial[offset(q,i,j,k,c)]=interior[c];
    }
    check(astr_device_state_upload(handle,ASTR_DEVICE_Q,initial.data(),initial.size()*8));
    check(astr_device_air5_wall_lower_y(handle,1800.,1));
    int status=0;check(astr_device_air5_check(handle,&status));check(status);
    check(astr_device_state_download(handle,ASTR_DEVICE_Q,baseline.data(),baseline.size()*8));
    check(astr_device_air5_wall_velocity_upload(handle,speeds.data(),speeds.size()));
    check(astr_device_air5_wall_lower_y(handle,1800.,1));
    check(astr_device_air5_check(handle,&status));check(status);
    check(astr_device_state_download(handle,ASTR_DEVICE_Q,actual.data(),actual.size()*8));
    for(int k=-halo;k<=km+halo;++k)for(int j=-halo;j<=jm+halo;++j)for(int i=-halo;i<=im+halo;++i) {
        const bool wall=i>=0&&i<=im&&k>=0&&k<=km&&j<=0;
        const double speed=wall?speeds[i+(im+1)*k]:0.;
        const double rho=baseline[offset(q,i,j,k,0)];
        for(int c=0;c<11;++c) {
            const auto idx=offset(q,i,j,k,c);
            double expected=baseline[idx];
            if(wall&&c==2)expected=rho*speed;
            if(wall&&c==4)expected+=.5*rho*speed*speed;
            if(wall&&c==4&&speed!=0.) {
                if(std::fabs(actual[idx]-expected)>1.e-13*std::fabs(expected))std::exit(17);
            } else if(actual[idx]!=expected)std::exit(18);
        }
    }
    for(int c=0;c<11;++c)initial[offset(q,4,2,0,c)]=5.*interior[c];
    check(astr_device_state_upload(handle,ASTR_DEVICE_Q,initial.data(),initial.size()*8));
    check(astr_device_air5_wall_lower_y(handle,1800.,1));
    check(astr_device_air5_check(handle,&status));check(status);
    check(astr_device_state_download(handle,ASTR_DEVICE_Q,baseline.data(),baseline.size()*8));
    for(int c=0;c<11;++c) {
        const auto idx=offset(q,4,0,0,c);
        if(std::fabs(baseline[idx]-actual[idx])>1.e-13*std::max(1.,std::fabs(actual[idx])))std::exit(60);
    }
    check(astr_device_state_destroy(&handle));
    std::puts("AIR5_WALL_VELOCITY_PASS suction/blowing/zero, kinetic energy, unchanged species and vibrational energy, face ghosts");
}

void open_faces()
{
    constexpr int im=8,jm=7,km=6,halo=5;
    void *handle=nullptr;
    check(astr_device_state_create(0,im,jm,km,halo,1,&handle));
    check(astr_device_air5_prepare(handle));
    AstrDeviceView q;
    check(astr_device_state_view(handle,ASTR_DEVICE_Q,&q));
    constexpr double formation_n2=-309864.,formation_o2=-271410.;
    constexpr double specific_total_without_kinetic=1.e6+2.e4+.75*formation_n2+.25*formation_o2;
    std::vector<double> initial(size(q),-777.),first(size(q)),second(size(q));
    for(int k=0;k<=km;++k)for(int j=0;j<=jm;++j)for(int i=0;i<=im;++i) {
        const double rho=.05*(1.+j/64.),speed=k==0?200.:1800.;
        const double cell[11]={rho,rho*speed,0.,0.,rho*(specific_total_without_kinetic+.5*speed*speed),
            rho*.75,rho*.25,0.,0.,0.,rho*2.e4};
        for(int c=0;c<11;++c)initial[offset(q,i,j,k,c)]=cell[c];
    }
    auto run=[&](double pressure,std::vector<double> &actual) {
        check(astr_device_state_upload(handle,ASTR_DEVICE_Q,initial.data(),initial.size()*8));
        check(astr_device_air5_hbl_open_face(handle,0,1,1,pressure,1));
        int status;check(astr_device_air5_check(handle,&status));check(status);
        check(astr_device_air5_hbl_open_face(handle,1,1,0,0.,1));
        check(astr_device_air5_check(handle,&status));check(status);
        const int low[3]={1,1,0},high[3]={1,1,0};
        check(astr_device_air5_hbl_open_edges(handle,low,high));
        check(astr_device_state_download(handle,ASTR_DEVICE_Q,actual.data(),actual.size()*8));
    };
    run(20100.,first);run(20900.,second);
    auto get=[&](const auto &data,int i,int j,int k,int c) {return data[offset(q,i,j,k,c)];};
    auto pressure_at=[&](const auto &data) {
        const double m=get(data,im,2,0,1),r=get(data,im,2,0,0);
        return .4*(get(data,im,2,0,4)-.5*m*m/r-get(data,im,2,0,10)-
            formation_n2*get(data,im,2,0,5)-formation_o2*get(data,im,2,0,6));
    };
    if(std::fabs(pressure_at(first)-20100.)>1.e-8 || std::fabs(pressure_at(second)-20900.)>1.e-8)std::exit(19);
    for(int c=0;c<11;++c) {
        if(get(first,im,2,1,c)!=get(second,im,2,1,c))std::exit(20);
        const double ref=(4.*get(initial,3,jm-1,1,c)-get(initial,3,jm-2,1,c))/3.;
        if(std::fabs(get(first,3,jm,1,c)-ref)>1.e-12*fmax(1.,fabs(ref)))std::exit(21);
        for(int l=1;l<=halo;++l)for(int j:{0,jm}) {
            if(get(first,im+l,j,1,c)!=get(first,im,j,1,c))std::exit(22);
            if(get(first,0,j+(j==0?-l:l),1,c)!=get(initial,0,j,1,c))std::exit(23);
        }
        for(int l=1;l<=halo;++l)
            if(get(first,3,jm+l,1,c)!=get(first,3,jm,1,c))std::exit(24);
    }
    // C17 outlet columns at j=33, k=11 after the first step's second chemistry half-step.
    constexpr double frozen[2][11]={
        {2.16346342803337699e-02,1.26676933134973979e+02,1.22194892534884976e-02,-6.62218264794435387e-19,
         3.76342244635669689e+05,1.65937644930160035e-02,5.04086978731776818e-03,3.26341423957091792e-29,
         3.26949233795377851e-23,2.62230496953840224e-30,3.33043750071555053e+02},
        {2.16354967959561488e-02,1.26682093069669349e+02,1.22188471546990293e-02,6.75188790608955949e-19,
         3.76357620138041035e+05,1.65944260424983649e-02,5.04107075345778220e-03,3.23409102417729290e-29,
         3.22224362927873936e-23,4.75789700184504434e-28,3.33002139883232928e+02}};
    for(int preserve=0;preserve<=1;++preserve) {
        for(int k:{0,1})for(int n=0;n<2;++n)for(int c=0;c<11;++c)
            initial[offset(q,im-1-n,3,k,c)]=k==1&&n==0&&c==9?0.:frozen[n][c];
        check(astr_device_state_upload(handle,ASTR_DEVICE_Q,initial.data(),initial.size()*8));
        check(astr_device_air5_hbl_open_face(handle,0,1,1,20100.,preserve));
        int status;check(astr_device_air5_check(handle,&status));check(status);
        check(astr_device_state_download(handle,ASTR_DEVICE_Q,first.data(),first.size()*8));
        const long double y0=static_cast<long double>(frozen[0][9])/frozen[0][0],
            y1=static_cast<long double>(frozen[1][9])/frozen[1][0];
        const long double theta=3.L*y0/(y1-y0);
        for(int k:{0,1}) {
            const double rho=get(first,im,3,k,0),no=get(first,im,3,k,9)/rho;
            if(no<0. || no>1.e-42 || (k==1 && no!=0.))std::exit(27);
            double sum=0.;
            for(int c=5;c<10;++c) {
                const long double a=static_cast<long double>(frozen[0][c])/frozen[0][0],
                    b=static_cast<long double>(frozen[1][c])/frozen[1][0];
                const double y=get(first,im,3,k,c)/rho;
                sum+=y;
                if(y<0. || (c!=9 && std::fabs(y-(a+(k==0?theta:0.L)*(a-b)/3.L))>2.e-14L*a))
                    std::exit(28);
            }
            if(std::fabs(sum-1.)>2.e-14)std::exit(29);
            for(int c=0;c<11;++c)
                if(get(first,im+halo,3,k,c)!=get(first,im,3,k,c))std::exit(30);
        }
        // Apply the same legal pair on a top face as a manufactured bc50 test,
        // not as a claim that this gradient was observed at C17's top.
        for(int k:{0,1})for(int n=0;n<2;++n)for(int c=0;c<11;++c)
            initial[offset(q,3,jm-1-n,k,c)]=k==1&&n==0&&c==9?0.:frozen[n][c];
        check(astr_device_state_upload(handle,ASTR_DEVICE_Q,initial.data(),initial.size()*8));
        check(astr_device_air5_hbl_open_face(handle,1,1,0,0.,preserve));
        check(astr_device_air5_check(handle,&status));
        if(status!=0)std::fprintf(stderr,"bc50 trace extrapolation from legal states: status=%d\n",status);
        check(status);
        check(astr_device_state_download(handle,ASTR_DEVICE_Q,first.data(),first.size()*8));
        for(int k:{0,1}) {
            const double rho=get(first,3,jm,k,0),no=get(first,3,jm,k,9)/rho;
            if(no<0. || no>1.e-42 || (k==1 && no!=0.))std::exit(31);
            if(rho!=(4.*frozen[0][0]-frozen[1][0])/3.)std::exit(32);
            double sum=0.;
            for(int c=5;c<10;++c) {
                const long double a=static_cast<long double>(frozen[0][c])/frozen[0][0],
                    b=static_cast<long double>(frozen[1][c])/frozen[1][0];
                const double y=get(first,3,jm,k,c)/rho;
                sum+=y;
                if(y<0. || (c!=9 && std::fabs(y-(a+(k==0?theta:0.L)*(a-b)/3.L))>2.e-14L*a))
                    std::exit(33);
            }
            if(std::fabs(sum-1.)>2.e-14)std::exit(34);
            for(int c=0;c<11;++c)
                if(get(first,3,jm+halo,k,c)!=get(first,3,jm,k,c))std::exit(35);
        }
        initial[offset(q,3,jm-1,0,9)]=-frozen[0][9];
        check(astr_device_state_upload(handle,ASTR_DEVICE_Q,initial.data(),initial.size()*8));
        check(astr_device_air5_hbl_open_face(handle,1,1,0,0.,preserve));
        check(astr_device_air5_check(handle,&status));
        if(status!=astr::air5::invalid_composition)std::exit(36);
        initial[offset(q,3,jm-1,0,9)]=frozen[0][9];
    }
    // C17 step 67, RK3: the full prescribed-pressure correction crosses sonic.
    constexpr double near_sonic[2][11]={
        {4.34408747975945173e-03,5.37606503747995479e+00,1.02529990312957953e-01,-2.82706882392967986e-08,
         1.64664998708810890e+04,3.33191415975660687e-03,1.01216151197697788e-03,2.83029623407842113e-12,
         1.18016229282630535e-08,3.57264338146833584e-12,2.58930897392972793e+03},
        {4.32748207571527922e-03,5.37878993789344939e+00,9.89868595494790837e-02,-6.42345728788851465e-08,
         1.64636141787647575e+04,3.31917781902635106e-03,1.00829244695045108e-03,2.82583346017981116e-12,
         1.18033477410471503e-08,3.56490119194097818e-12,2.59291309812150894e+03}};
    for(int k=0;k<=km;++k)for(int j=1;j<jm;++j)for(int n=0;n<2;++n)for(int c=0;c<11;++c)
        initial[offset(q,im-1-n,j,k,c)]=near_sonic[n][c];
    check(astr_device_state_upload(handle,ASTR_DEVICE_Q,initial.data(),initial.size()*8));
    check(astr_device_air5_hbl_open_face(handle,0,1,1,4656.,0));
    int status;check(astr_device_air5_check(handle,&status));check(status);
    check(astr_device_state_download(handle,ASTR_DEVICE_Q,first.data(),first.size()*8));
    const double density=get(first,im,2,0,0),u=get(first,im,2,0,1)/density;
    // The limiting pressure is about 4745.254 Pa, above the incompatible target.
    if(!(density>4.34898e-3 && density<4.34900e-3 && u>1235.9 && u<1236.0))std::exit(47);
    for(int i=im+1;i<=im+halo;++i)for(int c=0;c<11;++c)
        if(get(first,i,2,0,c)!=get(first,im,2,0,c))std::exit(48);

    double backflow[10]={900.,1000.,.70,.29,0.,.01,0.,1.,-2.,0.};
    check(astr_device_air5_hbl_backflow_prepare(handle,backflow));
    auto inflow=[&](double speed,double target) {
        for(int k=0;k<=km;++k)for(int j=1;j<jm;++j)for(int n=0;n<2;++n) {
            const double rho=.05;
            const double incoming[11]={rho,rho*speed,0.,0.,rho*(specific_total_without_kinetic+.5*speed*speed),
                rho*.75,rho*.25,0.,0.,0.,rho*2.e4};
            for(int c=0;c<11;++c)initial[offset(q,im-1-n,j,k,c)]=incoming[c];
        }
        check(astr_device_state_upload(handle,ASTR_DEVICE_Q,initial.data(),initial.size()*8));
        check(astr_device_air5_hbl_open_face(handle,0,1,1,target,1));
        check(astr_device_air5_check(handle,&status));
        if(status==0)check(astr_device_state_download(handle,ASTR_DEVICE_Q,first.data(),first.size()*8));
        return status;
    };
    check(inflow(-40.,20100.));
    const double inflow_rho=get(first,im,2,0,0),inflow_u=get(first,im,2,0,1)/inflow_rho;
    const double expected_u=-40.-100./(.05*std::sqrt(1.4*20000./.05));
    if(std::fabs(inflow_u-expected_u)>1.e-10 ||
        get(first,im,2,0,2)/inflow_rho!=1. || get(first,im,2,0,3)/inflow_rho!=-2. ||
        std::fabs(get(first,im,2,0,5)/inflow_rho-.70)>1.e-14 ||
        std::fabs(get(first,im,2,0,8)/inflow_rho-.01)>1.e-14)std::exit(49);
    for(int i=im+1;i<=im+halo;++i)for(int c=0;c<11;++c)
        if(get(first,i,2,0,c)!=get(first,im,2,0,c))std::exit(50);
    check(inflow(-40.,16000.));
    constexpr double n2=.70/.028,o2=.29/.032,o=.01/.016;
    const double rt=900.*astr::air5::data::ru*(n2+o2+o);
    const double impedance=.05*std::sqrt(1.4*20000./.05),outgoing=20000.-40.*impedance;
    if(get(first,im,2,0,1)!=0. || std::fabs(get(first,im,2,0,0)*rt-outgoing)>1.e-8)std::exit(51);
    check(inflow(-40.,70000.));
    const double sonic_rho=get(first,im,2,0,0),sonic_velocity=get(first,im,2,0,1)/sonic_rho;
    const double cv=900.*astr::air5::data::ru*(2.5*(n2+o2)+1.5*o);
    if(std::fabs(sonic_velocity+std::sqrt((1.+rt/cv)*rt))>1.e-10 ||
        std::fabs(sonic_rho*rt+impedance*sonic_velocity-outgoing)>1.e-8)std::exit(56);
    if(inflow(-1800.,20100.)!=astr::air5::out_of_domain)std::exit(52);
    backflow[9]=1.4;
    check(astr_device_air5_hbl_backflow_prepare(handle,backflow));
    check(inflow(-1800.,20100.));
    second=first;
    check(inflow(-2100.,20100.));
    const double supersonic_rho=get(first,im,2,0,0),sound=std::sqrt((1.+rt/cv)*rt);
    if(std::fabs(supersonic_rho*rt-20100.)>1.e-8 ||
        std::fabs(get(first,im,2,0,1)/supersonic_rho+1.4*sound)>1.e-10)std::exit(57);
    for(int c=0;c<11;++c) {
        if(get(first,im,2,0,c)!=get(second,im,2,0,c))std::exit(58);
        for(int i=im+1;i<=im+halo;++i)
            if(get(first,i,2,0,c)!=get(first,im,2,0,c))std::exit(59);
    }
    const double outward[11]={.05,90.,0.,0.,.05*(specific_total_without_kinetic+.5*1800.*1800.),
        .05*.75,.05*.25,0.,0.,0.,.05*2.e4};
    for(int c=0;c<11;++c) {
        initial[offset(q,im-1,2,1,c)]=outward[c];
        initial[offset(q,im-2,2,1,c)]=5.*outward[c];
        initial[offset(q,3,jm-1,1,c)]=outward[c];
        initial[offset(q,3,jm-2,1,c)]=5.*outward[c];
    }
    check(astr_device_state_upload(handle,ASTR_DEVICE_Q,initial.data(),initial.size()*8));
    check(astr_device_air5_hbl_open_face(handle,0,1,1,20100.,1));
    check(astr_device_air5_check(handle,&status));check(status);
    check(astr_device_air5_hbl_open_face(handle,1,1,0,0.,1));
    check(astr_device_air5_check(handle,&status));check(status);
    check(astr_device_state_download(handle,ASTR_DEVICE_Q,first.data(),first.size()*8));
    for(int c=0;c<11;++c) {
        const double scale=std::max(1.,std::fabs(outward[c]));
        if(std::fabs(get(first,im,2,1,c)-outward[c])>1.e-13*scale ||
           std::fabs(get(first,3,jm,1,c)-outward[c])>1.e-13*scale)std::exit(61);
    }
    check(astr_device_state_destroy(&handle));
    std::puts("AIR5_OPEN_FACES_PASS outflow, subsonic and supersonic backflow, admissible extrapolation, corners and trace NO");
}

__global__ void extrapolation_check(int *result)
{
    using namespace astr::air5;
    const int row=threadIdx.x;
    if(row>=4)return;
    // C17 step 343, RK2, global node (14,24,198), captured at viscous flux entry.
    double q[11]={5.37048848995877025e-03,3.02745451491678281e+01,-2.30448281616900452e+00,
        1.13921394660854280e-02,8.79187265738557180e+04,4.11915874420969597e-03,1.25132296467022719e-03,
        3.71015730176374984e-12,6.76781905724081567e-09,9.54963202182978863e-12,1.21338449618552613e+03};
    const double expected_t[4]={644.552008286747,240.,9000.,-10.};
    const double expected_tv[4]={1946.11904434974,200.,10000.,500.};
    const double expected_p[4]={997.956611800174,950.,1.2e6,0.};
    const double velocity[3]={21.,-1.,3.},fractions[5]={.76,.23,.002,.004,.004};
    if(row==1 || row==2) {
        double r=0.;for(int s=0;s<5;++s)r+=fractions[s]*gas_constant(s);
        result[row]=primitive_to_conservative(expected_p[row]/(r*expected_t[row]),velocity,
            expected_t[row],fractions,expected_tv[row],q);
        if(result[row]!=ok)return;
    }
    if(row==3)q[4]=0.;
    double rho,t,tv,p,u[3],y[5],mu,ktr,kv,mus[5],binary[25],mix[5],src[6],jac[36],progress[12];
    const int recovered=conservative_to_primitive(q,true,rho,u,t,y,tv,p);
    if(row==3) { result[row]=recovered==out_of_domain?0:53;return; }
    if(recovered!=ok || fabs(t-expected_t[row])>1.e-8 || fabs(tv-expected_tv[row])>1.e-7 ||
        fabs(p-expected_p[row])>1.e-6) { result[row]=54;return; }
    result[row]=transport_properties(t,tv,p,y,mu,ktr,kv,mus,binary,mix);
    if(result[row]==ok)result[row]=instantaneous_source<true>(rho,q+1,q[4],q+5,src,jac,progress,coupled);
    if(result[row]==ok)result[row]=validate_ros2_candidate(rho,q+1,q[4],q+5);
    if(row==0 && result[row]==ok) {
        constexpr double half=1.2e-9;
        double atol[6],final[6],suggested;
        for(int s=0;s<5;++s)atol[s]=1.e-12*rho;
        atol[5]=1.e-12*fmax(q[10],1.);
        Ros2Counts counts;
        result[row]=ros2_advance(rho,q+1,q[4],q+5,half,half,1.e-8,atol,200000,
            final,suggested,counts,coupled,false,nullptr,nullptr,nullptr,nullptr,false,true);
        if(result[row]==ok)result[row]=validate_ros2_candidate(rho,q+1,q[4],final);
        if(result[row]==ok && counts.accepted==0)result[row]=55;
    }
}

__host__ __device__ void c17_cold_state(int row,double q[11])
{
    const double frozen[2][11]={
        {5.28711296301821732e-03,3.06741817802652115e+01,-2.72354692504595031e+00,2.58635782723404262e-03,
         8.95127710862563836e+04,4.05521063829816612e-03,1.23189788787727303e-03,2.76330931875847343e-12,
         4.42779495755764402e-09,6.28451139078900607e-12,8.83141122560525218e+02},
        {5.29081831879680501e-03,3.06963334801335961e+01,-2.71770258489972960e+00,7.20592042870597544e-03,
         8.95926234845450526e+04,4.05805251864198649e-03,1.23276135442042505e-03,2.76580747129102681e-12,
         4.43669421400681930e-09,6.27437139796854423e-12,8.84422602067274056e+02}};
    for(int c=0;c<11;++c)q[c]=frozen[row][c];
}

__global__ void cold_rate_check(int *result)
{
    using namespace astr::air5;
    const int row=threadIdx.x;
    double q[11];c17_cold_state(row==1?1:0,q);
    const double *z=q+5;
    double energy=q[4],source[6],jac[36],progress[12];
    if(row>=2) {
        result[row]=q5_from_state(q[0],q+1,z,q[10],row==2?150.:152.,energy);
        if(result[row]!=ok)return;
    }
    result[row]=instantaneous_source<true>(q[0],q+1,energy,z,source,jac,progress,coupled);
    if(result[row]!=ok)return;
    // At these states the forward contribution of reaction 1 is negligible.
    double collider=0.;
    for(int s=0;s<5;++s)collider+=data::third_body_efficiency[s]*z[s]/data::molar_mass[s];
    const double atomic_n=z[2]/data::molar_mass[2];
    const double reverse=-progress[0]/(collider*atomic_n*atomic_n);
    const double expected[4]={.5757325301029761,1.5569349225856826,3.8574219576724365,5.609794774195308};
    if(!(fabs(reverse/expected[row]-1.)<1.e-8)) {result[row]=62;return;}
    if(row<2) {
        constexpr double half=1.2e-9;
        double atol[6],final[6],suggested;
        double carry[2][6]={
            {-4.03611199366674112e-19,-1.01511604772507556e-20,0.,-2.13257501673827447e-25,
              6.31088724176809444e-29,-3.99680288865056355e-14},
            {-3.68181399369802830e-19,-1.05998232414995178e-19,1.26217744835361889e-29,1.68021061924833746e-25,
              3.40787911055477100e-28,-5.50670620214077644e-14}};
        for(int s=0;s<5;++s)atol[s]=1.e-12*q[0];
        atol[5]=1.e-12*fmax(q[10],1.);
        Ros2Counts counts;
        result[row]=ros2_advance(q[0],q+1,energy,z,half,half,1.e-8,atol,200000,
            final,suggested,counts,coupled,false,carry[row],nullptr,nullptr,nullptr,false,true);
        if(result[row]==ok)result[row]=validate_ros2_candidate(q[0],q+1,energy,final);
        if(result[row]==ok && counts.accepted==0)result[row]=63;
    }
}

__global__ void wall_heat_check(AstrDeviceView state,double *result,int *status)
{
    using namespace astr::air5;
    const int row=threadIdx.x;
    double q[11],frozen[11],rho,u[3],t,tv,y[5],p,t_cold,tv_cold;
    c17_cold_state(row,frozen);
    status[row]=conservative_to_primitive(frozen,false,rho,u,t_cold,y,tv_cold,p);
    if(status[row])return;
    for(int c=0;c<11;++c)q[c]=static_cast<const double *>(state.data)[offset(state,2+row,1,1,c)];
    status[row]=conservative_to_primitive(q,false,rho,u,t,y,tv,p);
    if(status[row])return;
    if(t_cold>=300. || fabs(t-300.)>1.e-9 || tv!=tv_cold) {status[row]=64;return;}
    result[3*row]=t_cold;result[3*row+1]=t;
    result[3*row+2]=q[4]-frozen[4];
    double atol[6],final[6],suggested;
    for(int s=0;s<5;++s)atol[s]=1.e-12*rho;
    atol[5]=1.e-12*fmax(q[10],1.);
    Ros2Counts counts;
    status[row]=ros2_advance(rho,q+1,q[4],q+5,1.2e-9,1.2e-9,1.e-8,atol,200000,
        final,suggested,counts,coupled,false,nullptr,nullptr,nullptr,nullptr,false,true);
    if(status[row]==ok)status[row]=validate_ros2_candidate(rho,q+1,q[4],final);
}

void wall_heat()
{
    constexpr int im=8,jm=7,km=6;
    void *handle=nullptr;
    check(astr_device_state_create(0,im,jm,km,5,1,&handle));
    check(astr_device_air5_prepare(handle));
    check(astr_device_air5_geometry_prepare(handle));
    const AstrAir5ChemistryOptions options{1,0,0,1,1,32,0,1.e-9,1.e-13,0.,1.e-13};
    check(astr_device_air5_chemistry_prepare(handle,&options));
    check(astr_device_air5_wall_heat_prepare(handle));
    AstrDeviceView q,carry,jac;
    check(astr_device_state_view(handle,ASTR_DEVICE_Q,&q));
    check(astr_device_state_view(handle,ASTR_DEVICE_AIR5_CARRY,&carry));
    check(astr_device_state_view(handle,ASTR_DEVICE_JACOBIAN,&jac));
    std::vector<double> before(size(q),-777.),after(size(q)),jvalue(size(jac),.002),
        low(size(carry),1.e-22),after_low(size(carry));
    const int points[6][3]={{2,1,1},{3,1,1},{2,2,1},{3,2,1},{2,0,1},{4,1,1}};
    for(int row=0;row<6;++row) {
        const int *p=points[row];double local[11];c17_cold_state(row==1?1:0,local);
        if(row==2)local[4]+=2000.; // Warm, inside.
        if(row==3)local[4]=0.;    // Invalid energy, inside.
        for(int c=0;c<11;++c)before[offset(q,p[0],p[1],p[2],c)]=local[c];
    }
    check(astr_device_state_upload(handle,ASTR_DEVICE_Q,before.data(),before.size()*8));
    check(astr_device_state_upload(handle,ASTR_DEVICE_JACOBIAN,jvalue.data(),jvalue.size()*8));
    check(astr_device_state_upload(handle,ASTR_DEVICE_AIR5_CARRY,low.data(),low.size()*8));
    const int first[3]={2,1,1},last[3]={3,2,1};
    int nodes=0;double heat=0.;
    check(astr_device_air5_wall_heat_apply(handle,first,last,300.,0,&nodes,&heat));
    check(astr_device_state_download(handle,ASTR_DEVICE_Q,after.data(),after.size()*8));
    check(astr_device_state_download(handle,ASTR_DEVICE_AIR5_CARRY,after_low.data(),after_low.size()*8));
    for(int i=2;i<=3;++i) {
        const size_t energy=offset(q,i,1,1,4),residue=offset(carry,i,1,1,4);
        if(after[energy]<=before[energy])std::exit(65);
        before[energy]=after[energy];low[residue]=after_low[residue];
    }
    if(nodes!=2 || std::memcmp(before.data(),after.data(),before.size()*8) ||
        std::memcmp(low.data(),after_low.data(),low.size()*8))std::exit(66);
    double *dev_values,values[6];int *dev_status,status[2];
    check(cudaMalloc(&dev_values,sizeof(values)));check(cudaMalloc(&dev_status,sizeof(status)));
    wall_heat_check<<<1,2>>>(q,dev_values,dev_status);
    check(cudaDeviceSynchronize());
    check(cudaMemcpy(status,dev_status,sizeof(status),cudaMemcpyDeviceToHost));
    for(int code:status)check(code);
    check(cudaMemcpy(values,dev_values,sizeof(values),cudaMemcpyDeviceToHost));
    check(cudaFree(dev_values));check(cudaFree(dev_status));
    if(fabs(heat-.002*(values[2]+values[5]))>1.e-12)std::exit(67);
    std::printf("AIR5_WALL_HEAT_PASS %.10f -> %.10f K, %.10f -> %.10f K; heat=%.12g J; both ROS2 half-steps passed\n",
        values[0],values[1],values[3],values[4],heat);
    check(astr_device_state_destroy(&handle));
}

void extrapolation()
{
    int *device=nullptr,status[4];
    check(cudaMalloc(&device,sizeof(status)));
    extrapolation_check<<<1,4>>>(device);
    check(cudaDeviceSynchronize());
    check(cudaMemcpy(status,device,sizeof(status),cudaMemcpyDeviceToHost));
    for(int code:status)check(code);
    std::puts("AIR5_EXTRAPOLATION_PASS captured C17 low-pressure transport and ROS2 half-step, cold/hot states and invalid energy");
    cold_rate_check<<<1,4>>>(device);
    check(cudaDeviceSynchronize());
    check(cudaMemcpy(status,device,sizeof(status),cudaMemcpyDeviceToHost));
    check(cudaFree(device));
    for(int row=0;row<4;++row) {
        if(status[row])std::fprintf(stderr,"AIR5 cold rate row=%d status=%d\n",row,status[row]);
        check(status[row]);
    }
    std::puts("AIR5_COLD_RATE_PASS C17 step 369 frozen sources, Jacobians, ROS2 and 150/152 K reverse rates");
}

void fields(const std::vector<double> &input,const std::vector<int> &reference_status,const std::vector<double> &reference)
{
    int covered[2][2]{};
    for(int row=0;row<reference_status.size();++row) {
        const double *x=input.data()+32*row;const int kind=static_cast<int>(x[31]),failed=reference_status[row]!=0;
        if(covered[kind][failed])continue;covered[kind][failed]=1;
        void *handle=nullptr;check(astr_device_state_create(0,8,7,6,5,0,&handle));check(astr_device_air5_prepare(handle));
        const AstrAir5ChemistryOptions options{1,0,0,1,1,32,0,1e-9,1e-13,0.,1.e-13};check(astr_device_air5_chemistry_prepare(handle,&options));
        AstrDeviceView q,carry;check(astr_device_state_view(handle,ASTR_DEVICE_Q,&q));check(astr_device_state_view(handle,ASTR_DEVICE_AIR5_CARRY,&carry));
        std::vector<double> initial(size(q),-777.),low(size(carry),1e-30),actual(size(q)),after_low(size(carry));
        for(int k=0;k<=6;++k)for(int j=0;j<=7;++j)for(int i=0;i<=8;++i)for(int c=0;c<11;++c) {
            if(kind==0 && i==7)initial[offset(q,i,j,k,c)]=x[c];
            if(kind==1 && (j==1 || j==2))initial[offset(q,i,j,k,c)]=x[(j-1)*11+c];
        }
        check(astr_device_state_upload(handle,ASTR_DEVICE_Q,initial.data(),initial.size()*8));
        check(astr_device_state_upload(handle,ASTR_DEVICE_AIR5_CARRY,low.data(),low.size()*8));
        check(kind==0?astr_device_air5_pressure_outlet_upper_x(handle,x[22],x[23]!=0):astr_device_air5_wall_lower_y(handle,x[22],x[23]!=0));
        int status;check(astr_device_air5_check(handle,&status));if(status!=reference_status[row])std::exit(4);
        check(astr_device_state_download(handle,ASTR_DEVICE_Q,actual.data(),actual.size()*8));
        check(astr_device_state_download(handle,ASTR_DEVICE_AIR5_CARRY,after_low.data(),after_low.size()*8));
        if(std::memcmp(low.data(),after_low.data(),low.size()*8))std::exit(5);
        for(int k=-5;k<=11;++k)for(int j=-5;j<=12;++j)for(int i=-5;i<=13;++i)for(int c=0;c<11;++c) {
            const size_t at=offset(q,i,j,k,c);
            const bool target=kind==0?i>=8 && j>=0 && j<=7 && k>=0 && k<=6:j<=0 && i>=0 && i<=8 && k>=0 && k<=6;
            if(!failed && target) {
                const double expected=reference[11*row+c],tolerance=1e-13*fmax(1.,fabs(expected))+5e-12*fabs(expected);
                if(fabs(actual[at]-expected)>tolerance)std::exit(6);
            } else if(std::memcmp(&actual[at],&initial[at],8))std::exit(7);
        }
        check(astr_device_state_destroy(&handle));
    }
    for(int k=0;k<2;++k)for(int f=0;f<2;++f)if(!covered[k][f])std::exit(8);
    std::puts("AIR5_BOUNDARY_FIELDS_PASS wall/outlet successful ghosts and failed words; carry unchanged");
}
void hbl_fields(const std::vector<double> &input,const std::vector<int> &rs,const std::vector<double> &rv)
{
    int calls=0,resets=0;
    for(int preserve=0;preserve<2;++preserve)for(int debug=0;debug<2;++debug) {
        int selected[5]={-1,-1,-1,-1,-1};
        for(int row=0;row<rs.size();++row) {
            const double *x=input.data()+32*row;if(static_cast<int>(x[23])!=preserve)continue;
            if(x[31]==2) {
                double high[11];for(int c=0;c<11;++c)high[c]=(4.*x[c]-x[11+c])/3.;
                if(rs[row]==0 && selected[0]<0 && std::memcmp(high,rv.data()+11*row,88)==0)selected[0]=row;
                if(rs[row]==0 && selected[1]<0 && high[0]<0.)selected[1]=row;
                if(rs[row]!=0 && selected[2]<0)selected[2]=row;
            } else if(x[31]==3) {
                if(rs[row]==0 && x[22]>0. && selected[3]<0)selected[3]=row;
                if(rs[row]!=0 && selected[4]<0)selected[4]=row;
            }
        }
        for(int row:selected)if(row<0)std::exit(10);
        const double *base=input.data()+32*selected[0];
        void *handle=nullptr;check(astr_device_state_create(0,8,7,6,5,debug,&handle));check(astr_device_air5_prepare(handle));
        const AstrAir5ChemistryOptions options{1,0,0,1,1,32,0,1e-9,1e-13,0.,1.e-13};check(astr_device_air5_chemistry_prepare(handle,&options));
        AstrDeviceView q,carry;check(astr_device_state_view(handle,ASTR_DEVICE_Q,&q));check(astr_device_state_view(handle,ASTR_DEVICE_AIR5_CARRY,&carry));
        std::vector<double> initial(size(q),-777.),low(size(carry)),after_low(size(carry)),actual(size(q)),expected(size(q));
        for(size_t a=0;a<low.size();++a)low[a]=1e-30*(a+1);
        for(int k=0;k<=6;++k)for(int j=0;j<=7;++j)for(int i=0;i<=8;++i)for(int c=0;c<11;++c)
            initial[offset(q,i,j,k,c)]=base[c]*(1.+(i+2*j+3*k)/1024.);
        auto upload=[&](const std::vector<double> &before) {
            check(astr_device_state_upload(handle,ASTR_DEVICE_Q,before.data(),before.size()*8));
            check(astr_device_state_upload(handle,ASTR_DEVICE_AIR5_CARRY,low.data(),low.size()*8));
        };
        auto verify=[&](int physics,const std::vector<double> &before,int kind,int row,bool dynamic,bool top) {
            int status;check(astr_device_air5_check(handle,&status));if(status!=physics)std::exit(11);
            check(astr_device_state_download(handle,ASTR_DEVICE_Q,actual.data(),actual.size()*8));
            check(astr_device_state_download(handle,ASTR_DEVICE_AIR5_CARRY,after_low.data(),after_low.size()*8));
            if(std::memcmp(low.data(),after_low.data(),low.size()*8))std::exit(12);
            for(int k=-5;k<=11;++k)for(int j=-5;j<=12;++j)for(int i=-5;i<=13;++i)for(int c=0;c<11;++c) {
                const size_t at=offset(q,i,j,k,c);
                bool numerical=kind==2?i>=8 && j>=0 && j<=7 && k>=0 && k<=6 && !(dynamic && top && j==7):
                    kind==3 && i>=0 && i<=8 && j>=7 && k>=0 && k<=6;
                numerical=numerical && physics==0;
                if(numerical) {
                    double scale=1.;for(int d=0;d<11;++d)scale=fmax(scale,fabs(rv[11*row+d]));
                    const double ref=rv[11*row+c],tolerance=1e-13*scale+5e-12*fabs(ref);
                    if(!std::isfinite(actual[at]) || fabs(actual[at]-ref)>tolerance)std::exit(13);
                } else if(std::memcmp(&actual[at],&expected[at],8))std::exit(14);
            }
            ++calls;
        };
        for(int which=0;which<3;++which)for(int dynamic=0;dynamic<2;++dynamic)for(int top=0;top<2;++top) {
            const int row=selected[which];const double *x=input.data()+32*row;auto before=initial;
            for(int k=0;k<=6;++k)for(int j=0;j<=7;++j)for(int c=0;c<11;++c) {
                before[offset(q,7,j,k,c)]=x[c];before[offset(q,6,j,k,c)]=x[11+c];
            }
            expected=before;
            if(dynamic && top)for(int k=0;k<=6;++k)for(int c=0;c<11;++c)for(int i=9;i<=13;++i)
                expected[offset(q,i,7,k,c)]=before[offset(q,8,7,k,c)];
            upload(before);check(astr_device_air5_hbl_outflow_upper_x(handle,top,dynamic,preserve));
            verify(rs[row],before,2,row,dynamic,top);
        }
        std::vector<double> x_top(9*7);double incident[22];for(int c=0;c<22;++c)incident[c]=base[c%11];
        for(int which=3;which<5;++which) {
            const int row=selected[which];const double *x=input.data()+32*row;
            for(double &v:x_top)v=x[22];
            check(astr_device_air5_top_boundary_prepare(handle,x,incident,x[24],.5,0,x_top.data(),x_top.size()));
            upload(initial);expected=initial;check(astr_device_air5_farfield_upper_y(handle,0,preserve));
            verify(rs[row],initial,3,row,false,true);
        }
        // Constant target selection includes the exact incident location; no shock physics is asserted.
        for(int c=0;c<11;++c) {incident[c]=base[c]*.875;incident[11+c]=base[c]*1.125;}
        const std::vector<double> saved_incident(incident,incident+22);
        for(int k=0;k<=6;++k)for(int i=0;i<=8;++i)x_top[i+9*k]=i*.125;
        check(astr_device_air5_top_boundary_prepare(handle,base,incident,1.,.5,1,x_top.data(),x_top.size()));
        for(double &v:x_top)v=NAN;for(double &v:incident)v=NAN;
        expected=initial;for(int k=0;k<=6;++k)for(int i=0;i<=8;++i)for(int j=7;j<=12;++j)for(int c=0;c<11;++c)
            expected[offset(q,i,j,k,c)]=saved_incident[(i<4?0:11)+c];
        upload(initial);check(astr_device_air5_farfield_upper_y(handle,0,preserve));verify(0,initial,4,0,false,true);
        for(int bad=0;bad<2;++bad) {
            auto before=initial;if(bad)before[offset(q,4,7,3,0)]=-1.;expected=before;
            for(int k=0;k<=6;++k)for(int i=0;i<=8;++i)if(!bad || i!=4 || k!=3)
                for(int j=8;j<=12;++j)for(int c=0;c<11;++c)expected[offset(q,i,j,k,c)]=before[offset(q,i,7,k,c)];
            upload(before);check(astr_device_air5_farfield_upper_y(handle,1,preserve));verify(bad?2:0,before,4,0,true,true);
        }
        for(int mask=0;mask<16;++mask)for(int dynamic=0;dynamic<2;++dynamic) {
            const int lower[3]={mask&1,(mask>>2)&1,1},upper[3]={(mask>>1)&1,(mask>>3)&1,1};
            upload(initial);check(astr_device_air5_hbl_boundary_carry_reset(handle,lower,upper,dynamic));
            check(astr_device_state_download(handle,ASTR_DEVICE_Q,actual.data(),actual.size()*8));
            if(std::memcmp(actual.data(),initial.data(),actual.size()*8))std::exit(15);
            check(astr_device_state_download(handle,ASTR_DEVICE_AIR5_CARRY,after_low.data(),after_low.size()*8));
            for(int k=0;k<=6;++k)for(int j=0;j<=7;++j)for(int i=0;i<=8;++i)for(int c=0;c<11;++c) {
                const size_t at=offset(carry,i,j,k,c);
                const bool fixed=(lower[0] && i==0)||(upper[0] && i==8 && !(dynamic && upper[1] && j==7))||
                    (lower[1] && j==0)||(upper[1] && j==7 && !dynamic);
                const double ref=fixed?0.:low[at];if(std::memcmp(&ref,&after_low[at],8))std::exit(16);
            }
            ++resets;
        }
        check(astr_device_state_destroy(&handle));
    }
    std::printf("AIR5_HBL_FIELDS_PASS calls=%d carry_masks=%d dynamic_top/incident/similarity/outflow; untouched words exact\n",calls,resets);
}
void sponge()
{
    constexpr int n=8,halo=5;
    int rank,np;
    check(MPI_Comm_rank(MPI_COMM_WORLD,&rank));check(MPI_Comm_size(MPI_COMM_WORLD,&np));
    const int origin=n*rank,nx=n*np;
    void *handle=nullptr;
    check(astr_device_state_create(rank,n,n,n,halo,1,&handle));
    check(astr_device_air5_prepare(handle));
    const AstrAir5ChemistryOptions options{1,0,0,1,1,32,0,1e-9,1e-13,0.,1.e-13};
    check(astr_device_air5_chemistry_prepare(handle,&options));
    const int lower[3]={rank==0?MPI_PROC_NULL:rank-1,MPI_PROC_NULL,MPI_PROC_NULL},
        upper[3]={rank==np-1?MPI_PROC_NULL:rank+1,MPI_PROC_NULL,MPI_PROC_NULL},
        ranks[3]={np,1,1},periodic[3]={0,0,1};
    check(astr_device_transport_prepare(handle,MPI_Comm_c2f(MPI_COMM_WORLD),lower,upper,ranks,11,ASTR_HALO_PINNED,0,periodic));
    AstrDeviceView q,carry;
    check(astr_device_state_view(handle,ASTR_DEVICE_Q,&q));
    check(astr_device_state_view(handle,ASTR_DEVICE_AIR5_CARRY,&carry));
    std::vector<double> initial(size(q)),low(size(carry)),actual(initial.size()),actual_low(low.size());
    auto index=[&](int i,int j,int k,int c) {
        return i+static_cast<size_t>(nx+1)*(j+(n+1)*(k+(n+1)*c));
    };
    std::vector<long double> expected(index(nx,n,n,10)+1),work(expected.size());
    for(int k=0;k<=n;++k)for(int j=0;j<=n;++j)for(int i=0;i<=nx;++i)for(int c=0;c<11;++c) {
        const double base[]={.05,10.,0.,0.,6.e4,.03835,.01165,0.,0.,0.,1000.};
        const int z=k%n;
        const double high=c==0?base[c]:base[c]*(1.+(i*i+3*j*j+z*z)/2048.);
        double residual=0.;
        if(i>0&&i<nx&&j>0&&j<n&&c!=0)
            residual=c==9?-1.e-24*(1+i+j+z):high*0x1p-55*(1+(i+j+z)%2);
        expected[index(i,j,k,c)]=static_cast<long double>(high)-residual;
        if(i>=origin && i<=origin+n) {
            initial[offset(q,i-origin,j,k,c)]=high;
            low[offset(carry,i-origin,j,k,c)]=residual;
        }
    }
    const int first[3]={rank==0?1:0,1,0},last[3]={rank==np-1?n-1:n,n-1,n},
        begin[2]={std::max(first[0],4-origin),3},end[2]={last[0],n-1};
    std::vector<astr_numerical_real> sx((end[0]-begin[0]+1)*7*9,.04),sy((last[0]-first[0]+1)*5*9,.03);
    check(astr_device_state_upload(handle,ASTR_DEVICE_Q,initial.data(),initial.size()*8));
    check(astr_device_state_upload(handle,ASTR_DEVICE_AIR5_CARRY,low.data(),low.size()*8));
    check(astr_device_sponge_prepare(handle,first,last,begin,end,sx.data(),sy.data()));
    for(int axis=0;axis<2;++axis) {
        for(int d=0;d<3;++d)check(astr_device_exchange_axis(handle,ASTR_DEVICE_Q,d,0));
        check(astr_device_sponge_apply(handle,axis));
        work=expected;
        const long double sigma=axis==0?sx[0]:sy[0];
        for(int k=0;k<=n;++k)for(int j=1;j<n;++j)for(int i=1;i<nx;++i)for(int c=0;c<11;++c) {
            if(axis==0?i<4:j<3)continue;
            auto value=[&](int a,int b,int d) {return expected[index(a,b,(d+n)%n,c)];};
            work[index(i,j,k,c)]=(1.L-sigma)*value(i,j,k)+sigma/6.L*
                (value(i-1,j,k)+value(i+1,j,k)+value(i,j-1,k)+value(i,j+1,k)+value(i,j,k-1)+value(i,j,k+1));
        }
        expected.swap(work);
    }
    check(astr_device_state_download(handle,ASTR_DEVICE_Q,actual.data(),actual.size()*8));
    check(astr_device_state_download(handle,ASTR_DEVICE_AIR5_CARRY,actual_low.data(),actual_low.size()*8));
    long double maximum=0.;
    for(int k=0;k<=n;++k)for(int j=0;j<=n;++j)for(int i=0;i<=n;++i)for(int c=0;c<11;++c) {
        const auto at=offset(q,i,j,k,c);
        const long double effective=static_cast<long double>(actual[at])-actual_low[offset(carry,i,j,k,c)];
        const long double target=expected[index(i+origin,j,k,c)];
        maximum=fmaxl(maximum,fabsl(effective-target)/fmaxl(1.L,fabsl(target)));
        if(c==9 && fabsl(effective-target)>3.e-38L)std::exit(26);
    }
    std::printf("AIR5_SPONGE rank %d effective scaled error %.3Le\n",rank,maximum);
    if(maximum>3.e-16L)std::exit(25);
    check(astr_device_state_destroy(&handle));
}

int main(int argc,char **argv)
{
    if(argc==2 && std::strcmp(argv[1],"--wall-velocity")==0) {wall_velocity();return 0;}
    if(argc==2 && std::strcmp(argv[1],"--open-faces")==0) {open_faces();return 0;}
    if(argc==2 && std::strcmp(argv[1],"--extrapolation")==0) {extrapolation();return 0;}
    if(argc==2 && std::strcmp(argv[1],"--wall-heat")==0) {wall_heat();return 0;}
    if(argc==2 && std::strcmp(argv[1],"--sponge")==0) {
        MPI_Init(&argc,&argv);sponge();MPI_Finalize();return 0;
    }
    if(argc!=3 && argc!=4)return 2;FILE *f=std::fopen(argv[1],"rb");if(!f)return 2;int n;
    if(std::fread(&n,4,1,f)!=1)return 2;std::vector<double> input(32*n),output(11*n);std::vector<int> status(n);
    if(std::fread(input.data(),8,input.size(),f)!=input.size())return 2;std::fclose(f);
    double *x,*out;int *s;check(cudaMalloc(&x,input.size()*8));check(cudaMalloc(&out,output.size()*8));check(cudaMalloc(&s,n*4));
    check(cudaMemcpy(x,input.data(),input.size()*8,cudaMemcpyHostToDevice));evaluate<<<(n+31)/32,32>>>(x,out,s,n);
    check(cudaGetLastError());check(cudaDeviceSynchronize());check(cudaMemcpy(output.data(),out,output.size()*8,cudaMemcpyDeviceToHost));
    check(cudaMemcpy(status.data(),s,n*4,cudaMemcpyDeviceToHost));check(cudaFree(x));check(cudaFree(out));check(cudaFree(s));
    f=std::fopen(argv[2],"wb");if(!f)return 2;
    bool written=std::fwrite(&n,4,1,f)==1 && std::fwrite(status.data(),4,n,f)==static_cast<size_t>(n) && std::fwrite(output.data(),8,output.size(),f)==output.size();
    if(std::fclose(f)!=0 || !written)return 2;
    if(argc==4) {
        f=std::fopen(argv[3],"rb");if(!f)return 2;int nr;if(std::fread(&nr,4,1,f)!=1 || nr!=n)return 2;
        std::vector<int> rs(n);std::vector<double> rv(11*n);
        if(std::fread(rs.data(),4,n,f)!=n || std::fread(rv.data(),8,rv.size(),f)!=rv.size())return 2;std::fclose(f);
        if(input[31]>=2)hbl_fields(input,rs,rv);else fields(input,rs,rv);
    }
    return 0;
}
