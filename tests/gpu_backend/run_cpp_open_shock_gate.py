"""Bounded ordinary-main x-NSCBC path against the repaired CUDA Fortran solver."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess

import h5py
import numpy as np

from run_cpp_tgv_gate import ROOT,compare,namelist,logged_steps,convert_case,snapshot
from run_cpp_multi_tgv_gate import layouts,raw_field
from run_cpp_insitu_gate import compare_hdf
from run_cpp_native_tgv import field as native_field


def open_face_reference(q, transverse, side, backflow):
    """Cartesian Euler projection of the frozen stage state, not the device matrix."""
    gamma,mach,length=1.4,.6,10.
    dx=length/64
    jacobian=dx/transverse**2
    def primitive(state):
        density=state[...,0]
        velocity=state[...,1:4]/density[...,None]
        pressure=(gamma-1.)*(state[...,4]-.5*density*np.sum(velocity**2,axis=-1))
        return density,velocity,pressure
    def flux(state):
        _,v,p=primitive(state)
        f=state*v[...,0,None]
        f[...,1]+=p
        f[...,4]+=p*v[...,0]
        return f
    index=0 if side=='inlet' else -1
    rho,v,p=primitive(q[index])
    c=np.sqrt(gamma*p/rho)
    u=v[...,0]
    normal_mach=u/c
    lo,hi=(0.,1.) if side=='inlet' or backflow is None else (
        (-1.,0.) if backflow=='subsonic' else (-np.inf,-1.))
    if not np.all((normal_mach>lo) & (normal_mach<hi)):
        raise AssertionError(f'{side} fixture has wrong normal Mach range: {normal_mach.min()}, {normal_mach.max()}')
    enthalpy=(q[index,...,4]+p)/rho
    def acoustic(d, sign):
        dp=(gamma-1.)*(d[...,4]-np.sum(v*d[...,1:4],axis=-1)+.5*np.sum(v*v,axis=-1)*d[...,0])
        mass=.5*(dp/c**2+sign*(d[...,1]-u*d[...,0])/c)
        right=np.stack((np.ones_like(u),u+sign*c,v[...,1],v[...,2],enthalpy+sign*u*c),axis=-1)
        return mass[...,None]*right
    pinf=1./(gamma*mach**2)
    if side=='inlet':
        target=np.array([1.,1.,0.,0.,pinf/(gamma-1.)+.5])
        delta=q[0]-target
        incoming=(c*(.25/length))[...,None]*(delta-acoustic(delta,-1))
        outgoing=acoustic((flux(q[1])-flux(q[0]))/dx,-1)
    else:
        pressure_target=1.01*pinf
        pressure_rate=(3.75/length)*c*np.maximum(0.,1.-normal_mach**2)
        pressure_mode=np.zeros_like(q[-1]);pressure_mode[...,4]=2.*(p-pressure_target)/(gamma-1.)
        incoming=pressure_rate[...,None]*acoustic(pressure_mode,-1)
        derivative=(1.5*flux(q[-1])-2.*flux(q[-2])+.5*flux(q[-3]))/dx
        if backflow:
            target=np.array([1.01,1.01,0.,0.,pressure_target/(gamma-1.)+.5*1.01])
            delta=q[-1]-target
            positive_mode=acoustic(delta,1)
            incoming+=(.25/length)*(-u)[...,None]*(delta-positive_mode)
            if backflow=='supersonic':
                incoming+=(.25/length)*(-u-c)[...,None]*positive_mode
                outgoing=np.zeros_like(incoming)
            else:
                outgoing=acoustic(derivative,1)
        else:
            outgoing=derivative-acoustic(derivative,-1)
    return -jacobian*(incoming+outgoing),jacobian*np.max(abs(incoming)),jacobian*np.max(abs(outgoing))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('binary','output','mpiexec'):parser.add_argument('--'+name,type=Path,required=True)
    parser.add_argument('--reference-results',type=Path);parser.add_argument('--freeze-only',action='store_true')
    parser.add_argument('--ranks',type=int,choices=[1,2],default=1)
    parser.add_argument('--axis',choices=list('xyz'),default='x')
    parser.add_argument('--transport',choices=['pinned','device'],default='pinned')
    parser.add_argument('--sync',choices=['explicit','dependency'],default='explicit')
    parser.add_argument('--memcheck',action='store_true')
    parser.add_argument('--checkpoint',action='store_true')
    parser.add_argument('--sponge-width',type=int,default=0)
    parser.add_argument('--transverse',type=int,default=8)
    parser.add_argument('--precision',choices=('fp64','fp32'),default='fp64')
    parser.add_argument('--weno-nscbc',action='store_true',help='compare WENO7/Z x-NSCBC on a common first-stage state')
    parser.add_argument('--subsonic-faces',action='store_true',help='use a smooth subsonic field and analytic inlet/outlet RHS')
    parser.add_argument('--outlet-backflow',choices=('subsonic','supersonic'),help='replace x+ velocity to exercise the existing reverse-flow closure')
    args=parser.parse_args();out=args.output.resolve();out.mkdir(parents=True,exist_ok=False)
    if args.weno_nscbc and (args.freeze_only or args.checkpoint or args.precision!='fp64'):
        parser.error('WENO x-NSCBC gate requires native C++ FP64 without checkpoints')
    if args.subsonic_faces and (not args.weno_nscbc or args.sponge_width):
        parser.error('--subsonic-faces requires --weno-nscbc without a sponge')
    if args.outlet_backflow and not args.subsonic_faces:parser.error('--outlet-backflow requires --subsonic-faces')
    dtype=np.float32 if args.precision=='fp32' else np.float64
    def compare_data(a,b):
        return compare(a.astype(np.float64),b.astype(np.float64),limit=None if args.precision=='fp32' else 2e-10)
    def qbody(path):
        if args.precision=='fp32':return native_field(path)[2]
        header,values=raw_field(path);h=header[3]
        return values[tuple(slice(h,h+n+1) for n in header[:3])+(slice(None),)]
    topology=[1,1,1];topology['xyz'.index(args.axis)]=args.ranks
    env=os.environ|dict(OMPI_MCA_pml='ob1',OMPI_MCA_btl='self,vader,tcp',OMPI_MCA_osc='pt2pt',
        OMPI_MCA_coll='^cuda,hcoll,ucc',OMPI_MCA_opal_cuda_support='0',
        ASTR_GPU_HALO_TRANSPORT=args.transport,ASTR_GPU_SYNC_MODE=args.sync,ASTR_GPU_MP_POSITIVITY='off',
        ASTR_FORCE_MPI_TOPOLOGY=','.join(map(str,topology)),
        ASTR_VALIDATION_RHS_PREFIX='outdat/rhs',ASTR_VALIDATION_RHS_STEP='0',ASTR_VALIDATION_RHS_STEP_END='4')
    if args.transport=='device':env.update(OMPI_MCA_pml='ucx',OMPI_MCA_opal_cuda_support='1')
    def run(name,observe=True,steps=4,restore=None,writing=False,reconstruction=3):
        case=out/name;(case/'datin').mkdir(parents=True);(case/'outdat/new').mkdir(parents=True)
        groups=convert_case((ROOT/'examples/Shuosher/datin/input.shuosher').read_text())
        groups['case_options'].update(flowtype='openshock',use_gpu=True)
        groups['mesh'].update(ia=64,ja=args.transverse,ka=args.transverse,lihomo=False,ljhomo=True,lkhomo=True,lreadgrid=False)
        groups['physics'].update(diffterm=False)
        groups['numerics'].update(conschm='543e',difschm='643e',recon_schem=reconstruction,lchardecomp=False,lfilter=False,
            convection_form='standard',viscous_form='standard',filter_scheme='explicit10')
        pressure_target=10.333333333333333
        if args.weno_nscbc:pressure_target*=1.01
        if args.subsonic_faces:
            pressure_target=1.01
            groups['physics']['mach']=.6
            groups['initialization']['ninit']=3
            phase=6.*np.pi*np.arange(65)/64.
            shape=(args.transverse+1,args.transverse+1,65)
            fields=dict(ro=1.03+.04*np.sin(phase+.3),t=1.01+.07*np.cos(phase+.5),
                u1=1.02+.06*np.sin(phase+.7),u2=.03*np.cos(phase+.2),u3=-.01+.02*np.sin(phase))
            if args.outlet_backflow:
                desired=-.5 if args.outlet_backflow=='subsonic' else -2.4
                fields['u1']+=(desired-fields['u1'][-1])*(np.arange(65)/64.)**8
            with h5py.File(case/'datin/flowini3d.h5','x') as stream:
                for field,values in fields.items():stream[field]=np.broadcast_to(values,shape)
        groups['boundary'].update(bctype=[12,22,1,1,1,1],pout=pressure_target)
        groups['precision_options']=dict(gpu_precision_mode='fp64')
        groups['sponge'].update(spg_i0=0,spg_im=args.sponge_width,spg_j0=0,spg_jm=0,spg_k0=0,spg_km=0,spg_def='layer')
        (case/'datin/input.case').write_text(namelist(groups))
        (case/'datin/input.run').write_text(namelist(dict(run_control=dict(max_steps=steps),
            timestep=dict(mode='fixed',fixed_dt=1e-5),logging=dict(list_steps=1),repair=dict(crashfix=False),
            statistics=dict(enabled=False))))
        (case/'datin/input.output').write_text(namelist(dict(output=dict(directory='outdat/new',
            host_budget_bytes=-1,device_budget_bytes=-1,device_reserve_bytes=0,exact_restart=True,
            restore_directory=str(restore or ''),checkpoint_statistics=False),
            checkpoint=dict(enabled=writing,mode='steps',interval_steps=2,keep=2,initial_frame=False),
            volume=dict(enabled=False),slices=dict(enabled=False))))
        execution=dict(env)
        if not observe:
            execution={k:v for k,v in execution.items() if not k.startswith('ASTR_VALIDATION_RHS_')}
            execution['ASTR_VALIDATION_RHS_PREFIX']='outdat/terminal'
            execution['ASTR_VALIDATION_RHS_STEP']='4'
        with (case/'run.log').open('w') as log:
            command=[str(args.mpiexec.resolve()),'--bind-to','none','-n',str(args.ranks)]
            if args.memcheck and name=='cpp':
                command+=['/opt/nvidia/hpc_sdk/Linux_x86_64/26.1/compilers/bin/compute-sanitizer','--tool','memcheck',
                    '--error-exitcode','99','--leak-check','full','--log-file',str(case/'memcheck.%p.log')]
            subprocess.run(command+[str(args.binary.resolve()),'run'],
                cwd=case,env=execution,stdout=log,stderr=subprocess.STDOUT,stdin=subprocess.DEVNULL,check=True)
        return case
    if args.weno_nscbc:
        mp7=run('mp7')
        reference=layouts(mp7)
        def phase(case,label,rank):
            return case/f'outdat/rhs.{label}.step00000000.rk01.rank{rank:08d}.bin'
        def rhs(path):
            with path.open('rb') as f:
                header=np.fromfile(f,np.int32,4);values=np.fromfile(f,dtype)
            return values.reshape(tuple(header[:3]+1)+(int(header[3]),),order='F')
        report=dict(topology=topology,transport=args.transport,subsonic_faces=args.subsonic_faces,
            outlet_backflow=args.outlet_backflow,
            binary_sha256=hashlib.sha256(args.binary.read_bytes()).hexdigest(),reconstructions={})
        for reconstruction in (1,2):
            case=run(f'weno{reconstruction}',reconstruction=reconstruction)
            quiet=run(f'weno{reconstruction}_quiet',False,reconstruction=reconstruction)
            faces={};interior_delta=0.;mpi_error=0.
            single=None if args.reference_results is None else args.reference_results/f'weno{reconstruction}'/'outdat'
            for rank,layout in reference.items():
                prepared=snapshot(phase(case,'pre_rhs',rank))
                if not np.array_equal(prepared,snapshot(phase(mp7,'pre_rhs',rank))):
                    raise AssertionError('first-stage input differs between reconstructions')
                current=rhs(phase(case,'post_source',rank));expected=rhs(phase(mp7,'post_source',rank))
                compare(current,current)
                interior_delta=max(interior_delta,float(np.max(abs(current[1:-1]-expected[1:-1]))))
                owned_faces=[]
                if layout['origin'][0]==0:owned_faces.append(('inlet',0))
                if layout['origin'][0]+layout['upper'][0]==layout['global'][0]:owned_faces.append(('outlet',-1))
                for side,index in owned_faces:
                    before=rhs(phase(case,'full',rank))[index]
                    faces[side]=dict(scaled_error=max(compare(current[index],expected[index])),
                        rhs_max=float(np.max(abs(current[index]))),
                        source_increment_max=float(np.max(abs(current[index]-before))))
                terminal=f'cpp_final.step00000004.rk01.rank{rank:08d}.bin'
                if (case/f'outdat/rhs.{terminal}').read_bytes()!=(quiet/f'outdat/terminal.{terminal}').read_bytes():
                    raise AssertionError('observation changed final q')
                paths=list((case/'outdat').glob(f'rhs.post_update.*.rank{rank:08d}.bin'))
                if len(paths)!=12:raise AssertionError('missing one or more RK states')
                local=tuple(slice(o,o+n+1) for o,n in zip(layout['origin'],layout['upper']))
                for path in paths:
                    q=snapshot(path)
                    rho=q[...,0]
                    internal=q[...,4]-.5*np.sum(q[...,1:4]**2,axis=-1)/rho
                    if not np.isfinite(q).all() or np.min(rho)<=0 or np.min(internal)<=0:
                        raise AssertionError(f'nonphysical stage state: {path}')
                    if args.subsonic_faces and owned_faces:
                        stage=snapshot(path.with_name(path.name.replace('.post_update.','.pre_rhs.')))
                        update=rhs(path.with_name(path.name.replace('.post_update.','.post_source.')))
                        for side,index in owned_faces:
                            analytic,incoming,outgoing=open_face_reference(stage,args.transverse,side,args.outlet_backflow)
                            outgoing_expected=side=='inlet' or args.outlet_backflow!='supersonic'
                            if incoming<=1e-8 or (outgoing_expected and outgoing<=1e-8):
                                raise AssertionError(f'fixture must excite the active {side} contributions')
                            for key,value in dict(analytic_scaled=max(compare(update[index],analytic)),
                                                  incoming_max=incoming,outgoing_max=outgoing).items():
                                faces[side][key]=max(faces[side].get(key,0.),float(value))
                    if single is not None:
                        name=path.name.replace(f'rank{rank:08d}','rank00000000')
                        mpi_error=max(mpi_error,max(compare(q,snapshot(single/name)[local])))
            if faces['outlet']['source_increment_max']<=1e-8 or interior_delta<=1e-8:
                raise AssertionError('test did not exercise outlet relaxation or distinguish interior reconstructions')
            for directory in (case,quiet):logged_steps(directory)
            report['reconstructions'][reconstruction]=dict(faces=faces,interior_delta=interior_delta,
                observation_isolation=True,all_rk_states_admissible=True)
            if single is not None:report['reconstructions'][reconstruction]['mpi_stage_error']=mpi_error
        (out/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2));return
    current=run('old_gpu' if args.freeze_only else 'cpp',writing=args.checkpoint)
    report=dict(topology=topology,transport=args.transport,sync=args.sync,sponge_width=args.sponge_width,
        grid=[64,args.transverse,args.transverse],precision=args.precision,
        binary_sha256=hashlib.sha256(args.binary.read_bytes()).hexdigest(),formal_output_tested=False,exact_restart_tested=False)
    if args.freeze_only:
        for phase in ('post_source','post_update'):
            if len(list((current/'outdat').glob('rhs.'+phase+'.*.bin')))!=12*args.ranks:
                raise AssertionError('missing original matching phase')
        logged_steps(current)
        for path in sorted((current/'outdat').glob('rhs.post_update.*.bin')):
            if not np.isfinite(qbody(path)).all():raise AssertionError('original NSCBC state finiteness')
        (out/'reference.json').write_text(json.dumps(report,indent=2)+'\n')
        shutil.copyfile(__file__,out/'preparation.py')
        for p in out.rglob('*'):p.chmod(0o555 if p.is_dir() else 0o444)
        out.chmod(0o555);print(json.dumps(report,indent=2));return
    if args.reference_results is None:parser.error('--reference-results is required')
    if 'backend=cuda' not in (current/'run.log').read_text():raise AssertionError('native C++ path not selected')
    if args.memcheck:
        logs=list(current.glob('memcheck.*.log'))
        if len(logs)!=args.ranks or any('ERROR SUMMARY: 0 errors' not in p.read_text() for p in logs):
            raise AssertionError('missing clean per-rank main memory result')
    reference=args.reference_results/'old_gpu';report['phases']={}
    for phase in ('post_source','post_update'):
        maximum=np.zeros(5)
        paths=sorted((reference/'outdat').glob('rhs.'+phase+'.*.rank00000000.bin'))
        if len(paths)!=12:raise AssertionError('reference requires four NP=1 steps')
        for p in paths:
            if phase=='post_update':
                whole=qbody(p)
            else:
                with p.open('rb') as f:
                    header=np.fromfile(f,np.int32,4);whole=np.fromfile(f,dtype).reshape(tuple(header[:3]+1)+(5,),order='F')
            for rank,layout in layouts(current).items():
                path=current/'outdat'/p.name.replace('rank00000000',f'rank{rank:08d}')
                if phase=='post_update':
                    values=qbody(path)
                else:
                    with path.open('rb') as f:
                        header=np.fromfile(f,np.int32,4);values=np.fromfile(f,dtype).reshape(tuple(header[:3]+1)+(5,),order='F')
                subset=whole[tuple(slice(o,o+n+1) for o,n in zip(layout['origin'],layout['upper']))+(slice(None),)]
                maximum=np.maximum(maximum,compare_data(values,subset))
                if phase=='post_update':
                    internal=values[...,4]-.5*np.sum(values[...,1:4]**2,axis=-1)/values[...,0]
                    if np.min(values[...,0])<=0 or np.min(internal)<=0:raise AssertionError('nonphysical stage state')
        report['phases'][phase]=maximum.tolist() if args.precision=='fp32' else float(max(maximum))
    report['clock_error']=max(compare(logged_steps(current),logged_steps(reference)))
    scalars=np.loadtxt(current/'flowstate.dat',skiprows=1,ndmin=2)
    reference_scalars=np.loadtxt(reference/'flowstate.dat',skiprows=1,ndmin=2)
    report['scalar_error']=max(compare_data(scalars,reference_scalars))
    quiet=run('observation_off',False,writing=args.checkpoint)
    for rank in layouts(current):
        a=current/f'outdat/rhs.cpp_final.step00000004.rk01.rank{rank:08d}.bin'
        b=quiet/f'outdat/terminal.cpp_final.step00000004.rk01.rank{rank:08d}.bin'
        if a.read_bytes()!=b.read_bytes():raise AssertionError('phase observations changed final q')
    if not np.array_equal(logged_steps(current),logged_steps(quiet)):raise AssertionError('observations changed clock')
    report['observation_isolation']=True
    if args.checkpoint:
        off=run('checkpoint_off')
        for rank in layouts(current):
            name=f'outdat/rhs.cpp_final.step00000004.rk01.rank{rank:08d}.bin'
            if (current/name).read_bytes()!=(off/name).read_bytes():raise AssertionError('checkpoint changed q')
        if not np.array_equal(logged_steps(current),logged_steps(off)):raise AssertionError('checkpoint changed clock')
        prefix=run('prefix',steps=2,writing=True)
        tail=run('tail',restore=prefix/'outdat/new/checkpoints/step000000000002',writing=True)
        final=Path('outdat/new/checkpoints/step000000000004')
        compare_hdf(current/final/'state.h5',tail/final/'state.h5',exact=True)
        if (current/final/'control.bin').read_bytes()!=(tail/final/'control.bin').read_bytes():
            raise AssertionError('restored control differs')
        resumed=np.loadtxt(tail/'flowstate.dat',skiprows=1,ndmin=2)
        if not np.array_equal(resumed,scalars[np.isin(scalars[:,0],resumed[:,0])]):
            raise AssertionError('restored scalar words differ')
        report.update(formal_output_tested=True,exact_restart_tested=True,
            checkpoint_isolation=True,exact_state_control_scalars=True)
    (out/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))


if __name__=='__main__':main()
