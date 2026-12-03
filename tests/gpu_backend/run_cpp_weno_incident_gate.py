"""Viscous bc41 or inviscid bc421 GRCBC against independent CPU stage data."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import h5py
import numpy as np

from run_cpp_tgv_gate import ROOT, compare, logged_steps, namelist, snapshot
from run_cpp_multi_tgv_gate import layouts
from run_cpp_physical_gate import stages
from run_cpp_restart_gate import exact_state
from run_mb67_consumer_batch import assignment

sys.path.insert(0,str(ROOT/'tests/gpu_validation'))
from run_keep_incident_gate import characteristic_closure, setup


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ('binary','mpiexec','output'):parser.add_argument('--'+key,type=Path,required=True)
    scheme=parser.add_mutually_exclusive_group(required=True)
    scheme.add_argument('--weno',type=int,choices=(1,2))
    scheme.add_argument('--keep',action='store_true',help='recheck the existing KEEP boundary contract')
    parser.add_argument('--inviscid',action='store_true',help='bc421 and nonzero spanwise transport')
    parser.add_argument('--wall-normal-shear',action='store_true',help='vary the initial bc421 spanwise velocity across y')
    parser.add_argument('--axis',choices=('single','x','y','z'),default='single')
    parser.add_argument('--checkpoint',action='store_true',help='four steps versus exact two plus two with completed-step output')
    args=parser.parse_args()
    if args.wall_normal_shear and not args.inviscid:parser.error('--wall-normal-shear requires --inviscid')
    root=args.output.resolve()
    topology=[1,1,1]
    if args.axis!='single':topology['xyz'.index(args.axis)]=2
    binary=args.binary.resolve()

    def run(name,gpu,dims,steps=4,restore=None,writing=False):
        case=root/name
        env=setup(case,'gpu' if gpu else 'cpu',.25,restore=restore,form='keep' if args.keep else 'standard',
            original_scheme='543e',viscosity='off' if args.inviscid else 'standard')
        if args.weno:
            inputs=case/'datin/input.case'
            inputs.write_text(assignment(inputs.read_text(),'recon_schem',str(args.weno)))
        if args.inviscid and restore is None:
            with h5py.File(case/'datin/grid.flatplate.h5') as grid, h5py.File(case/'datin/flowini3d.h5','r+') as flow:
                z=grid['z'][...]
                profile=1.+.2*np.exp(-(grid['y'][...]/.1)**2) if args.wall_normal_shear else 1.
                flow['u3'][...]=.03*profile*np.sin(2.*np.pi*z/.125)
        runtime=case/'datin/input.run'
        runtime.write_text(assignment(runtime.read_text(),'max_steps',str(steps)))
        (case/'outdat/new').mkdir(exist_ok=True,parents=True)
        (case/'datin/input.output').write_text(namelist(dict(output=dict(directory='outdat/new',host_budget_bytes=-1,
            device_budget_bytes=-1,device_reserve_bytes=0,exact_restart=True,restore_directory=str(restore or ''),
            checkpoint_statistics=False),
            checkpoint=dict(enabled=writing,mode='steps',interval_steps=2,keep=2,initial_frame=False),
            volume=dict(enabled=writing,mode='steps',interval_steps=2,initial_frame=False),slices=dict(enabled=False))))
        env.update(ASTR_FORCE_MPI_TOPOLOGY=','.join(map(str,dims)),ASTR_VALIDATION_RHS_PREFIX='outdat/rhs',
            ASTR_VALIDATION_RHS_STEP='0',ASTR_VALIDATION_RHS_STEP_END='4' if args.checkpoint else '3')
        if gpu and np.prod(dims)>1:
            env.update(ASTR_GPU_HALO_TRANSPORT='device',OMPI_MCA_pml='ucx',OMPI_MCA_opal_cuda_support='1')
        command=[str(args.mpiexec.absolute()),'--bind-to','none','-n',str(np.prod(dims)),str(binary),'run']
        with (case/'run.log').open('w') as log:
            subprocess.run(command,cwd=case,env=env,stdout=log,stderr=subprocess.STDOUT,stdin=subprocess.DEVNULL,check=True)
        return case

    cpu=run('cpu',False,[1,1,1]);gpu=run('cpp',True,topology,writing=args.checkpoint)
    report=dict(reconstruction='keep' if args.keep else args.weno,inviscid=args.inviscid,wall_normal_shear=args.wall_normal_shear,
        topology=topology,binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),
        stages=stages(gpu,cpu),cpu_characteristic=characteristic_closure(cpu,.25,not args.inviscid,cartesian=True))
    if np.prod(topology)==1:report['cpp_characteristic']=characteristic_closure(gpu,.25,not args.inviscid,cartesian=True)
    if not np.array_equal(logged_steps(cpu),logged_steps(gpu)):raise AssertionError('step clocks differ')
    qmax=0.
    for rank,layout in layouts(gpu).items():
        region=tuple(slice(o,o+n+1) for o,n in zip(layout['origin'],layout['upper']))
        paths=list((gpu/'outdat').glob(f'rhs.post_update.*.rank{rank:08d}.bin'))
        if len(paths)!=12:raise AssertionError('missing complete RK updates')
        for path in paths:
            q=snapshot(path);rho=q[...,0]
            if np.min(rho)<=0 or np.min(q[...,4]-.5*np.sum(q[...,1:4]**2,axis=-1)/rho)<=0:
                raise AssertionError('GRCBC stage is not admissible')
            other=cpu/'outdat'/path.name.replace(f'rank{rank:08d}','rank00000000')
            qmax=max(qmax,max(compare(q,snapshot(other)[region])))
    report['updates_scaled']=qmax
    if args.checkpoint:
        def batch(case,step):return case/f'outdat/new/checkpoints/step{step:012d}'
        prefix=run('prefix',True,topology,steps=2,writing=True)
        source=batch(prefix,2)
        control=(source/'control.bin').read_bytes()
        if b'ASTRCM01' not in control or b'sbli-grcbc-v3' not in control:
            raise AssertionError('missing WENO or GRCBC checkpoint identity')
        tail=run('resume',True,topology,restore=source,writing=True)
        quiet=run('output_off',True,topology)
        for rank in layouts(gpu):
            path=f'outdat/rhs.cpp_final.step00000004.rk01.rank{rank:08d}.bin'
            terminal=(gpu/path).read_bytes()
            if any((case/path).read_bytes()!=terminal for case in (tail,quiet)):
                raise AssertionError('restart or output changed the full terminal q')
        if not np.array_equal(logged_steps(gpu),logged_steps(quiet)) or not np.array_equal(
                logged_steps(gpu)[2:],logged_steps(tail,count=2,first_step=3)):
            raise AssertionError('restart or output changed the clock history')
        left,right=[batch(case,4) for case in (gpu,tail)]
        report['exact_state_datasets']=exact_state(left/'state.h5',right/'state.h5')
        if (left/'control.bin').read_bytes()!=(right/'control.bin').read_bytes():
            raise AssertionError('continued checkpoint control differs')
        volumes=[sorted((case/'outdat/new/fields').glob('segment*/step*/data.h5')) for case in (gpu,tail,quiet)]
        if [len(files) for files in volumes]!=[2,1,0]:raise AssertionError('wrong completed-step volume events')
        report['exact_volume_datasets']=exact_state(volumes[0][-1],volumes[1][-1])
        if any((tail/'datin'/name).exists() for name in ('grid.flatplate.h5','flowini3d.h5','inlet.prof')):
            raise AssertionError('test must restore geometry and inputs from the checkpoint lineage')
        report.update(exact_full_q_control_clock=True,output_isolation=True,restored_frozen_resources=True)
    (root/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))


if __name__=='__main__':main()
