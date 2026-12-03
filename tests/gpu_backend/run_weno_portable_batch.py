"""Prepare or run the small WENO batch; optional steps use a preapproved allocation."""
import argparse
from array import array
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import struct

from run_mb67_consumer_batch import assignment, clocks, command, environment


# Frozen local fixture, decomposition, halo transport, selective Roe, RHS phase.
CASES = {
    'periodic_wenoz': ('tgv-wenoz-np2-device/cpu', (2,1,1), 'device', False, 'conv'),
    'shu_weno7': ('roe-shu-weno-np2/cpu', (2,1,1), 'pinned', True, 'conv'),
    'shu_wenoz': ('roe-shu-wenoz-np2-device/cpu', (2,1,1), 'device', True, 'conv'),
    'ldc_wenoz': ('box-wenoz-ldc/cpu', (1,1,1), 'pinned', False, 'post_source'),
    'curve_52_weno7': ('b3_curve_top_nonreflecting_w1_cpu/cpu_np1', (1,1,2), 'device', False, 'post_source'),
    'joint_22_52_wenoz': ('b3_joint_wenoz_selective_roe_cpu/cpu_np1', (1,2,1), 'device', True, 'post_source'),
}

OUTPUT_OFF = """&output
 directory='outdat/new', host_budget_bytes=-1, device_budget_bytes=-1, device_reserve_bytes=0
/
&checkpoint
 enabled=.false.
/
&volume
 enabled=.false.
/
&slices
 enabled=.false.
/
"""


def fixtures(source, destination):
    destination.mkdir(parents=True,exist_ok=False)
    manifest = {}
    for name,(original,_,_,_,_) in CASES.items():
        datin=destination/name/'datin'
        datin.mkdir(parents=True)
        for path in (source/original/'datin').iterdir():
            if path.name in ('input.case','input.run') or (path.suffix in ('.h5','.prof') and path.name!='grid.h5'):
                shutil.copyfile(path,datin/path.name)
        (datin/'input.output').write_text(OUTPUT_OFF)
        manifest[name]={p.name:sha(p) for p in sorted(datin.iterdir())}
    (destination/'inputs.json').write_text(json.dumps(manifest,indent=2)+'\n')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_field(path, state):
    with path.open('rb') as stream:
        header=struct.unpack('<5i' if state else '<4i',stream.read(20 if state else 16))
        sizes=tuple(n+1 for n in header[:3]);halo=header[3] if state else 0
        values=array('d');values.frombytes(stream.read())
    dx,dy,dz=(n+2*halo for n in sizes)
    count=dx*dy*dz
    if header[-1]!=5 or len(values)!=5*count:raise AssertionError(f'invalid field layout: {path}')
    nx,ny,nz=sizes
    body=[((k+halo)*dy+j+halo)*dx+i+halo for k in range(nz) for j in range(ny) for i in range(nx)]
    return sizes, [[values[c*count+i] for i in body] for c in range(5)]


def compare_fields(actual, expected, state):
    shape,a=read_field(actual,state)
    reference_shape,b=read_field(expected,state)
    if shape!=reference_shape:raise AssertionError(f'CPU/GPU layout differs: {actual}')
    if not all(math.isfinite(v) for field in a+b for v in field):raise AssertionError(f'nonfinite field: {actual}')
    if state:
        for fields in (a,b):
            if any(r<=0 or e<=.5*(u*u+v*v+w*w)/r for r,u,v,w,e in zip(*fields)):
                raise AssertionError(f'nonpositive stage state: {actual}')
    error=max(max(abs(x-y) for x,y in zip(af,bf))/max(1.,max(map(abs,bf))) for af,bf in zip(a,b))
    if error>2e-10:raise AssertionError(f'scaled CPU/GPU difference {error}: {actual}')
    return error


def mask(path):
    with path.open('rb') as stream:
        nodes=math.prod(n+1 for n in struct.unpack('<3i',stream.read(12)))
        stream.seek(8*nodes,1)
        bits=stream.read()
    if len(bits)!=nodes or any(v not in (0,1) for v in bits):raise AssertionError(f'invalid sensor mask: {path}')
    return bits


def exercise(args):
    output=args.output.resolve();output.mkdir(parents=True,exist_ok=False)
    manifest=json.loads((args.inputs/'inputs.json').read_text())
    report=dict(backend=args.backend,binary_sha256=sha(args.binary),inputs=manifest,cases={})
    for name,(_,dims,transport,roe,rhs_phase) in CASES.items():
        ranks=math.prod(dims)
        source=args.inputs/name/'datin'
        if {p.name:sha(p) for p in source.iterdir()}!=manifest[name]:
            raise AssertionError(f'fixture changed: {name}')
        cpu,gpu=(output/name/key for key in ('cpu','gpu'))
        for directory,use_gpu in ((cpu,False),(gpu,True)):
            shutil.copytree(source,directory/'datin')
            (directory/'outdat/new').mkdir(parents=True)
            path=directory/'datin/input.case'
            path.write_text(assignment(path.read_text(),'use_gpu','.true.' if use_gpu else '.false.'))
            env=environment(transport if use_gpu else 'pinned',dims)
            env.update(ASTR_VALIDATION_RHS_STEP='0',ASTR_VALIDATION_RHS_STEP_END='3')
            if use_gpu and args.backend=='cuda' and transport=='device':env['OMPI_MCA_opal_cuda_support']='1'
            if args.slurm_steps:
                if use_gpu and transport=='device':
                    for key in ('UCX_TLS','UCX_PROTO_ENABLE','UCX_MAX_RNDV_RAILS'):env[key]=os.environ[key]
                argv=['srun','--mpi=pmix_v3','--nodes=1',f'--ntasks={ranks}',f'--ntasks-per-node={ranks}',
                      '--cpus-per-task=2','--cpu-bind=cores','--distribution=block:block',
                      f'--gres=dcu:Hygon:{ranks}',args.binary.resolve(),'run']
            else:
                argv=[args.mpiexec.absolute(),'--bind-to','none','-np',ranks,args.binary.resolve(),'run']
            command(argv,directory,env,directory/'run.log')
        log=(gpu/'run.log').read_text()
        bindings=sorted((int(r),b,int(d)) for r,b,d in re.findall(r'ASTR_GPU_CPP rank=(\d+) backend=(\S+) device=(\d+)',log))
        if bindings!=[(r,args.backend,r) for r in range(ranks)] or f'ASTR_GPU_CPP transport={transport};' not in log:
            raise AssertionError(f'unexpected device binding or transport: {bindings}')
        if clocks(cpu)!=clocks(gpu):raise AssertionError(f'CPU/GPU clocks differ: {name}')
        q_error=rhs_error=marked=unmarked=0
        for step in range(4):
            for rk in range(1,4):
                for rank in range(ranks):
                    suffix=f'step{step:08d}.rk{rk:02d}.rank{rank:08d}.bin'
                    q=f'outdat/rhs.post_update.{suffix}'
                    rhs=f'outdat/rhs.{rhs_phase}.{suffix}'
                    q_error=max(q_error,compare_fields(gpu/q,cpu/q,True))
                    rhs_error=max(rhs_error,compare_fields(gpu/rhs,cpu/rhs,False))
                    if roe:
                        flags=f'outdat/rhs.sensor.{suffix}'
                        a,b=mask(gpu/flags),mask(cpu/flags)
                        if a!=b:raise AssertionError(f'sensor masks differ: {gpu/flags}')
                        marked+=a.count(1);unmarked+=a.count(0)
        if roe and min(marked,unmarked)==0:raise AssertionError(f'Roe gate not activated: {name}')
        report['cases'][name]=dict(topology=dims,transport=transport,rhs_phase=rhs_phase,
            rhs_max_scaled=rhs_error,q_max_scaled=q_error,marked=marked,unmarked=unmarked)
        (output/'report.json').write_text(json.dumps(report,indent=2)+'\n')
        print(name,report['cases'][name],flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    commands=parser.add_subparsers(dest='mode',required=True)
    prepare=commands.add_parser('prepare')
    prepare.add_argument('--evidence',type=Path,required=True)
    prepare.add_argument('--output',type=Path,required=True)
    run=commands.add_parser('run')
    for name in ('binary','inputs','output'):run.add_argument('--'+name,type=Path,required=True)
    launcher=run.add_mutually_exclusive_group(required=True)
    launcher.add_argument('--mpiexec',type=Path)
    launcher.add_argument('--slurm-steps',action='store_true')
    run.add_argument('--backend',choices=('cuda','gpufusion'),required=True)
    args=parser.parse_args()
    if args.mode=='prepare':fixtures(args.evidence,args.output)
    else:exercise(args)


if __name__=='__main__':main()
