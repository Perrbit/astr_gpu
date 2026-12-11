#include <cuda_runtime.h>
#include "chemistry_ros2_math.cuh"
#include "chemistry_terminal_projection.cuh"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

__global__ void transaction_cases(const double *input,int *records)
{
    const int id=threadIdx.x;
    if(id>24) return;
    using namespace astr::air5;
    if(id==24) {
        double high=1.,carry=0.;const double quarter_ulp=DBL_EPSILON*.25;
        compensated_add(high,carry,quarter_ulp);
        bool add=high==1. && carry==-quarter_ulp;
        for(int i=0;i<3;++i) compensated_add(high,carry,quarter_ulp);
        records[192]=add && high==1.+DBL_EPSILON && carry==0.;
        const double tiny=__longlong_as_double(1LL);
        high=1.;carry=0.;compensated_add(high,carry,tiny);
        records[193]=high==1. && __double_as_longlong(carry)==__double_as_longlong(-tiny);
        high=1.;carry=0.;compensated_rk(high,carry,1.,0.,.75,.25,tiny);
        records[194]=high==1. && __double_as_longlong(carry)==__double_as_longlong(-tiny);
        return;
    }
    const int test=id%12;const bool source_only=id/12!=0;
    double state[6],seed[6],carry[6],atol[6],final_state[6];
    for(int v=0;v<6;++v) {
        state[v]=input[5+v];seed[v]=.125*DBL_EPSILON*state[v];
        atol[v]=1.e-13*(v<5?input[0]:fmax(fabs(state[5]),1.));
    }
    seed[1]=-seed[1];seed[2]=-0.;
    const double nan=__longlong_as_double(0x7ff8000000000025LL);
    if(test==6) seed[2]=nan;
    if(test==7) state[2]=nan;
    for(int v=0;v<6;++v) carry[v]=seed[v];
    double duration=2.e-8,first=duration,history=duration,threshold=0,suggested;
    int attempts=200000,mode=coupled;
    if(test==0) { mode=frozen;history=duration*.125; }
    if(test==1) duration=-1.;
    if(test==2) attempts=0;
    if(test==3) attempts=1;
    if(test==4) { attempts=1;history=1.e-15; }
    if(test==5) threshold=1.e250;
    if(test==8) history=nan;
    if(test==9) mode=4;
    if(test==10) atol[0]=0;
    if(test==11) duration=nan;
    const double old_history=history;
    Ros2Counts counts;bool skipped;
    const int status=ros2_advance(input[0],input+1,input[4],state,duration,first,1.e-9,atol,attempts,
        final_state,suggested,counts,mode,source_only,carry,&history,&threshold,&skipped);
    bool exact=true;
    for(int v=0;v<6;++v) exact=exact && __double_as_longlong(final_state[v])==__double_as_longlong(state[v])
        && __double_as_longlong(carry[v])==__double_as_longlong(seed[v]);
    exact=exact && (test==0?history==duration:__double_as_longlong(history)==__double_as_longlong(old_history));
    const int expected[12]={ok,invalid_timestep,step_limit,step_limit,step_limit,ok,nonfinite,
        nonfinite,invalid_timestep,invalid_source_mode,invalid_tolerance,invalid_timestep};
    bool correct=status==expected[test] && exact;
    if(test==3) correct=correct && counts.rejected>0;
    if(test==4) correct=correct && counts.accepted>0;
    if(test==5) correct=correct && skipped && counts.rhs==1 && counts.jacobian==0;
    if(test==0) correct=correct && counts.accepted==0 && counts.rejected==0 && counts.rhs==0 && counts.jacobian==0;
    int *row=records+8*id;
    row[0]=status;row[1]=expected[test];row[2]=correct;row[3]=counts.accepted;
    row[4]=counts.rejected;row[5]=counts.rhs;row[6]=counts.jacobian;row[7]=skipped;
}

__global__ void advance_batch(int n,const double *input,double *output,int *counts,double duration,
    int mode,double rtol,double species_atol_factor,double ev_atol_factor,int segments,bool history_enabled,
    bool source_only,double threshold,double local_chemical,double local_vt)
{
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=n) return;
    using namespace astr::air5;
    const double *x=input+18*i;double *out=output+17*i;int *total=counts+5*i;
    double state[6],carry[6],history=x[17],suggested=0;
    for(int v=0;v<6;++v) { state[v]=x[5+v];carry[v]=x[11+v]; }
    for(int v=0;v<5;++v) total[v]=0;
    int skipped_calls=0,vt_calls=0,reactivations=0;
    ActivityBranch previous=activity_full;
    const double interval=duration/double(segments);
    for(int segment=0;segment<segments;++segment) {
        double atol[6],candidate[6];
        for(int s=0;s<5;++s) atol[s]=species_atol_factor*x[0];
        atol[5]=ev_atol_factor*fmax(fabs(state[5]),1.);
        Ros2Counts local;
        ActivityBranch branch=activity_full;
        if(local_chemical>0.) {
            total[0]=local_activity_branch(x[0],x+1,x[4],state,interval,local_chemical,local_vt,branch);
            if(total[0]!=ok) break;
        }
        bool skipped=branch==activity_skip;
        if(skipped) {
            suggested=interval;
            for(int v=0;v<6;++v) candidate[v]=state[v];
        } else {
            const bool vt=branch==activity_vibration;
            total[0]=ros2_advance(x[0],x+1,x[4],state,interval,interval,rtol,atol,200000,
                candidate,suggested,local,vt?vt_only:mode,source_only,carry,
                history_enabled&&!vt?&history:nullptr,&threshold,&skipped,vt);
        }
        if(local_chemical>0.) ++local.rhs;
        total[1]+=local.accepted;total[2]+=local.rejected;total[3]+=local.rhs;total[4]+=local.jacobian;
        for(int v=0;v<6;++v) state[v]=candidate[v];
        if(skipped) ++skipped_calls;
        if(branch==activity_vibration) ++vt_calls;
        if(previous!=activity_full && branch==activity_full) ++reactivations;
        previous=branch;
        if(total[0]!=0) break;
    }
    for(int v=0;v<6;++v) { out[v]=state[v];out[6+v]=carry[v]; }
    out[12]=suggested;out[13]=double(skipped_calls);
    out[14]=double(vt_calls);out[15]=history;out[16]=double(reactivations);
}
static void check(cudaError_t status)
{
    if(status!=cudaSuccess) { std::fprintf(stderr,"%s\n",cudaGetErrorString(status));std::exit(1); }
}
static double number(const char *text)
{
    char *end;const double value=std::strtod(text,&end);
    if(end==text || *end!='\0') { std::fprintf(stderr,"invalid real argument: %s\n",text);std::exit(2); }
    return value;
}
// Replay one coupled half-step from q, carry and previous chemistry step.
// The first fixed trial reports its failure before the adaptive controller
// handles it; the second call reports the actual outcome with projection.
__global__ void replay_half_kernel(int n,const double *inputs,double duration,double *outputs)
{
    using namespace astr::air5;
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=n)return;
    const double *q=inputs+23*i,*saved_carry=q+11;
    double *record=outputs+22*i,carry[6],candidate[6],error[6],atol[6],next,history=q[22];
    for(int c=0;c<6;++c) {
        carry[c]=saved_carry[5+c];
        atol[c]=1.e-13*(c<5?q[0]:fmax(fabs(q[10]),1.));
    }
    const double first=history>0.?fmin(history,duration):duration;
    bool retryable;
    int rhs,jacobian;
    Ros2TerminalTrial terminal;
    record[0]=validate_ros2_candidate(q[0],q+1,q[4],q+5);
    record[1]=ros2_fixed_step(q[0],q+1,q[4],q+5,first,candidate,error,retryable,rhs,jacobian,
                             coupled,false,carry,false,&terminal);
    record[2]=rhs;record[3]=terminal.formed;
    record[4]=first;
    for(int c=0;c<6;++c)carry[c]=saved_carry[5+c];
    Ros2Counts counts;
    record[5]=ros2_advance(q[0],q+1,q[4],q+5,duration,duration,1.e-9,atol,200000,record+9,next,
                          counts,coupled,false,carry,&history,nullptr,nullptr,false,true,saved_carry);
    record[6]=counts.accepted;record[7]=counts.rejected;record[8]=counts.projected;
    for(int c=0;c<6;++c)record[15+c]=carry[c];
    record[21]=history;
}
static int replay_half(const char *input_path,const char *output_path,double duration)
{
    FILE *file=std::fopen(input_path,"rb");
    if(!file)return 2;
    int n;
    if(std::fread(&n,sizeof(n),1,file)!=1 || n<=0) { std::fclose(file);return 2; }
    std::vector<double> inputs(size_t(n)*23),outputs(size_t(n)*22);
    const bool complete=std::fread(inputs.data(),sizeof(double),inputs.size(),file)==inputs.size();
    std::fclose(file);
    if(!complete)return 2;
    double *in,*out;
    check(cudaMalloc(&in,inputs.size()*sizeof(double)));
    check(cudaMalloc(&out,outputs.size()*sizeof(double)));
    check(cudaMemcpy(in,inputs.data(),inputs.size()*sizeof(double),cudaMemcpyHostToDevice));
    replay_half_kernel<<<(n+127)/128,128>>>(n,in,duration,out);
    check(cudaGetLastError());
    check(cudaMemcpy(outputs.data(),out,outputs.size()*sizeof(double),cudaMemcpyDeviceToHost));
    check(cudaFree(in));check(cudaFree(out));
    file=std::fopen(output_path,"wb");
    if(!file)return 2;
    const bool written=std::fwrite(outputs.data(),sizeof(double),outputs.size(),file)==outputs.size();
    return std::fclose(file)==0 && written?0:2;
}
struct TrialInput { double words[17];double dt;int mode;bool source_only,project; };
struct TrialRecord {
    astr::air5::Ros2TerminalTrial terminal;
    int status,rhs,jacobian,advance_status;
    astr::air5::Ros2Counts counts;
    double final[6],carry[6];
};
__global__ void capture_trial(TrialInput input,TrialRecord *record)
{
    double candidate[6],estimate[6],carry[6];
    for(int v=0;v<6;++v)carry[v]=input.words[11+v];
    bool retryable;
    record->status=astr::air5::ros2_fixed_step(input.words[0],input.words+1,input.words[4],input.words+5,
        input.dt,candidate,estimate,retryable,record->rhs,record->jacobian,input.mode,input.source_only,carry,
        false,&record->terminal);
    if(input.project) {
        double atol[6],suggested;
        for(int v=0;v<6;++v) {
            atol[v]=1.e-13*(v<5?input.words[0]:fmax(fabs(input.words[10]),1.));
            record->carry[v]=input.words[11+v];
        }
        record->advance_status=astr::air5::ros2_advance(input.words[0],input.words+1,input.words[4],input.words+5,
            input.dt,input.dt,1.e-9,atol,1,record->final,suggested,record->counts,input.mode,input.source_only,
            record->carry,nullptr,nullptr,nullptr,false,true);
    }
}
static int read_trial(const char *input_path,TrialInput &input)
{
    int n;
    FILE *file=std::fopen(input_path,"r");
    if(!file)return 2;
    bool valid=std::fscanf(file,"%d%lf%d",&n,&input.dt,&input.mode)==3 && n==1;
    for(double &word:input.words)valid=valid && std::fscanf(file,"%lf",&word)==1;
    std::fclose(file);
    return valid?0:2;
}
static int trace_trial(const char *input_path,bool project)
{
    TrialInput input{};
    if(read_trial(input_path,input)!=0)return 2;
    const char *source=std::getenv("ASTR_AIR5_SOURCE_EVALUATION");
    input.source_only=source&&std::strcmp(source,"source-only")==0;
    input.project=project;
    TrialRecord *device,record;
    check(cudaMalloc(&device,sizeof(record)));
    capture_trial<<<1,1>>>(input,device);
    check(cudaGetLastError());check(cudaDeviceSynchronize());
    check(cudaMemcpy(&record,device,sizeof(record),cudaMemcpyDeviceToHost));
    check(cudaFree(device));
    std::printf("status=%d terminal=%d rhs=%d jacobian=%d dt=%.17e\n",record.status,record.terminal.formed,
        record.rhs,record.jacobian,input.dt);
    if(record.terminal.formed)for(int v=0;v<6;++v)
        std::printf("%d %.17e %.17e %.17e\n",v,record.terminal.high[v],record.terminal.carry[v],
            record.terminal.estimate[v]);
    if(project) {
        std::printf("projected_status=%d accepted=%d rejected=%d projected=%d faces=%d max_scaled=%.17e\n",
            record.advance_status,record.counts.accepted,record.counts.rejected,record.counts.projected,
            record.counts.projection_faces,record.counts.max_projection);
        for(int v=0;v<6;++v)std::printf("%d %.17e %.17e\n",v,record.final[v],record.carry[v]);
    }
    return 0;
}
struct TerminalGateRecord {bool accepted,unchanged;int faces;double error;};
__global__ void terminal_gates(TrialInput input,TerminalGateRecord *output)
{
    using namespace astr::air5;
    const int test=threadIdx.x;
    auto &result=output[test];
    const double *state=input.words+5,*carry=input.words+11;
    constexpr double delta=1.e-10,rtol=1.e-9;
    const double atol[6]={1.e-8,1.e-8,2.*delta/sqrt(6.),1.e-8,1.e-8,1.e-8};
    Ros2TerminalTrial raw{};
    double high[6],low[6];
    for(int v=0;v<6;++v) { high[v]=raw.high[v]=state[v];low[v]=raw.carry[v]=carry[v]; }
    raw.high[0]+=delta;
    raw.high[2]-=delta;
    if(test==1) raw.estimate[2]=.75*sqrt(6.)*(atol[2]+rtol*delta);
    if(test==2) { raw.high[5]=0.;raw.carry[5]=0.; }
    result.faces=0;
    double component;
    result.accepted=repair_ros2_terminal(input.words[0],input.words+1,input.words[4],state,carry,
        raw,rtol,atol,nullptr,high,low,result.error,component,result.faces);
    result.unchanged=true;
    for(int v=0;v<6;++v)
        result.unchanged=result.unchanged && __double_as_longlong(high[v])==__double_as_longlong(state[v])
            && __double_as_longlong(low[v])==__double_as_longlong(carry[v]);
}
static int check_terminal_gates(const char *input_path)
{
    TrialInput input{};
    if(read_trial(input_path,input)!=0)return 2;
    TerminalGateRecord *device,records[3];
    check(cudaMalloc(&device,sizeof(records)));
    terminal_gates<<<1,3>>>(input,device);
    check(cudaGetLastError());check(cudaDeviceSynchronize());
    check(cudaMemcpy(records,device,sizeof(records),cudaMemcpyDeviceToHost));
    check(cudaFree(device));
    for(int i=0;i<3;++i)
        std::printf("%d %d %d %d %.17e\n",i,records[i].accepted,records[i].unchanged,
            records[i].faces,records[i].error);
    return 0;
}
struct ProjectionInput {double rho,reference[5],reference_carry[5],raw[5],raw_carry[5],weight[5];};
struct ProjectionRecord {int ok;astr::air5::SpeciesProjection result;};
__global__ void probe_projection(const ProjectionInput *input,ProjectionRecord *record,int n)
{
    const int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=n)return;
    const auto &x=input[i];
    record[i]={};
    record[i].ok=astr::air5::project_terminal_species(x.rho,x.reference,x.reference_carry,
        x.raw,x.raw_carry,x.weight,record[i].result);
}
static int project_species(const char *input_path)
{
    FILE *file=std::fopen(input_path,"r");int n;
    if(!file||std::fscanf(file,"%d",&n)!=1||n<=0)return 2;
    std::vector<ProjectionInput> input(n);
    for(auto &x:input) {
        if(std::fscanf(file,"%lf",&x.rho)!=1)return 2;
        for(double *row:{x.reference,x.reference_carry,x.raw,x.raw_carry,x.weight})
            for(int s=0;s<5;++s)if(std::fscanf(file,"%lf",row+s)!=1)return 2;
    }
    std::fclose(file);
    ProjectionInput *dx;ProjectionRecord *dy;std::vector<ProjectionRecord> output(n);
    check(cudaMalloc(&dx,n*sizeof(*dx)));check(cudaMalloc(&dy,n*sizeof(*dy)));
    check(cudaMemcpy(dx,input.data(),n*sizeof(*dx),cudaMemcpyHostToDevice));
    probe_projection<<<(n+31)/32,32>>>(dx,dy,n);
    check(cudaGetLastError());check(cudaDeviceSynchronize());
    check(cudaMemcpy(output.data(),dy,n*sizeof(*dy),cudaMemcpyDeviceToHost));
    check(cudaFree(dx));check(cudaFree(dy));
    for(const auto &x:output) {
        std::printf("%d %d %.17e",x.ok,x.result.faces,x.result.scaled_rms);
        for(double v:x.result.high)std::printf(" %.17e",v);
        for(double v:x.result.carry)std::printf(" %.17e",v);
        std::putchar('\n');
    }
    return 0;
}
static int contracts(const char *input_path,const char *output_path)
{
    FILE *f=std::fopen(input_path,"r");if(!f) return 2;
    int n,mode;double duration;
    if(std::fscanf(f,"%d%lf%d",&n,&duration,&mode)!=3 || n!=1) return 2;
    std::vector<double> x(18,0.);
    for(int i=0;i<17;++i) if(std::fscanf(f,"%lf",&x[i])!=1) return 2;
    std::fclose(f);
    double *xd;int *rd;std::vector<int> results(24*8+3);
    check(cudaMalloc(&xd,18*sizeof(double)));check(cudaMalloc(&rd,results.size()*sizeof(int)));
    check(cudaMemcpy(xd,x.data(),18*sizeof(double),cudaMemcpyHostToDevice));
    transaction_cases<<<1,32>>>(xd,rd);
    check(cudaGetLastError());check(cudaDeviceSynchronize());
    check(cudaMemcpy(results.data(),rd,results.size()*sizeof(int),cudaMemcpyDeviceToHost));
    check(cudaFree(xd));check(cudaFree(rd));
    f=std::fopen(output_path,"w");if(!f) return 2;
    std::fprintf(f,"# case source_only actual expected transaction_exact_and_path_exercised accepted rejected rhs jac skipped\n");
    bool passed=true;
    for(int i=0;i<24;++i) {
        std::fprintf(f,"%d %d",i%12,i/12);
        for(int j=0;j<8;++j) std::fprintf(f," %d",results[8*i+j]);
        std::fprintf(f,"\n");passed=passed && results[8*i+2]!=0;
    }
    std::fprintf(f,"# AIR5_IEEE compensated_add=%d fp64_subnormal_carry=%d compensated_rk=%d\n",results[192],results[193],results[194]);
    passed=passed && results[192] && results[193] && results[194];
    return std::fclose(f)==0 && passed?0:1;
}
int main(int argc,char **argv)
{
    if(argc==5 && std::strcmp(argv[1],"replay-half")==0) return replay_half(argv[2],argv[3],number(argv[4]));
    if(argc==3 && std::strcmp(argv[1],"trace-trial")==0) return trace_trial(argv[2],false);
    if(argc==3 && std::strcmp(argv[1],"project-trial")==0) return trace_trial(argv[2],true);
    if(argc==3 && std::strcmp(argv[1],"project-species")==0) return project_species(argv[2]);
    if(argc==3 && std::strcmp(argv[1],"terminal-gates")==0) return check_terminal_gates(argv[2]);
    if(argc==4 && std::strcmp(argv[1],"contracts")==0) return contracts(argv[2],argv[3]);
    const bool local=argc==12 && std::strcmp(argv[1],"local-activity")==0;
    if(!local && (argc<8 || argc>10 || std::strcmp(argv[1],"batch")!=0)) return 2;
    const int block=argc>=9?std::atoi(argv[8]):32;
    if(block!=32 && block!=128) return 2;
    const int segments=std::atoi(argv[6]);
    const bool history_enabled=std::strcmp(argv[7],"reset")!=0;
    const int width=std::strcmp(argv[7],"history-from-input")==0?18:17;
    const double rtol=number(argv[4]),species_atol_factor=number(argv[5]);
    const double ev_atol_factor=argc>=10?number(argv[9]):species_atol_factor;
    const double local_chemical=local?number(argv[10]):0.,local_vt=local?number(argv[11]):0.;
    if(!std::isfinite(local_chemical)||!std::isfinite(local_vt)||local_chemical<0.||local_vt<0.) return 2;
    double duration;
    int n,mode;
    FILE *f=std::fopen(argv[2],"r");if(!f) return 2;
    if(std::fscanf(f,"%d%lf%d",&n,&duration,&mode)!=3 || n<=0 || segments<=0) return 2;
    if(local && (mode!=astr::air5::coupled || (local_chemical==0. && local_vt>0.))) return 2;
    std::vector<double> input(18*n,0.),output(17*n);std::vector<int> counts(5*n);
    for(int i=0;i<n;++i) for(int v=0;v<width;++v) if(std::fscanf(f,"%lf",&input[18*i+v])!=1) return 2;
    std::fclose(f);
    const char *evaluation=std::getenv("ASTR_AIR5_SOURCE_EVALUATION");
    if(evaluation && std::strcmp(evaluation,"joint")!=0 && std::strcmp(evaluation,"source-only")!=0) return 2;
    const bool source_only=evaluation && std::strcmp(evaluation,"source-only")==0;
    const char *eta=std::getenv("ASTR_AIR5_LOW_ACTIVITY");
    const double threshold=eta && std::strcmp(eta,"off")!=0?number(eta):0.;
    if(local && threshold!=0.) return 2;
    double *xd,*od;int *cd;
    check(cudaMalloc(&xd,input.size()*sizeof(double)));check(cudaMalloc(&od,output.size()*sizeof(double)));
    check(cudaMalloc(&cd,counts.size()*sizeof(int)));
    check(cudaMemcpy(xd,input.data(),input.size()*sizeof(double),cudaMemcpyHostToDevice));
    advance_batch<<<(n+block-1)/block,block>>>(n,xd,od,cd,duration,mode,rtol,species_atol_factor,ev_atol_factor,
        segments,history_enabled,source_only,threshold,local_chemical,local_vt);
    check(cudaGetLastError());check(cudaDeviceSynchronize());
    check(cudaMemcpy(output.data(),od,output.size()*sizeof(double),cudaMemcpyDeviceToHost));
    check(cudaMemcpy(counts.data(),cd,counts.size()*sizeof(int),cudaMemcpyDeviceToHost));
    check(cudaFree(xd));check(cudaFree(od));check(cudaFree(cd));
    f=std::fopen(argv[3],"w");if(!f) return 2;
    bool failed=false;
    for(int i=0;i<n;++i) {
        std::fprintf(f,"%d",i+1);
        for(int v=0;v<5;++v) std::fprintf(f," %d",counts[5*i+v]);
        for(int v=0;v<(local?17:13);++v) std::fprintf(f," %.17e",output[17*i+v]);
        std::fprintf(f,"\n# AIR5_ACTIVITY index=%d skipped_calls=%d total_calls=%d\n",i+1,int(output[17*i+13]),segments);
        failed=failed || counts[5*i]!=0;
    }
    const int closed=std::fclose(f);
    return failed || closed!=0?1:0;
}
