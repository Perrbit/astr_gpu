"""Exact WENO restart with an existing identity, and completed-step output isolation."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess

import numpy as np

from run_cpp_restart_gate import exact_state
from run_cpp_tgv_gate import ROOT, logged_steps, namelist, prepare_case


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('binary', 'mpiexec', 'output'):
        parser.add_argument('--'+name, type=Path, required=True)
    parser.add_argument('--weno', type=int, choices=(1, 2), required=True)
    parser.add_argument('--ranks', type=int, choices=(1, 2), default=1)
    parser.add_argument('--transport', choices=('pinned', 'device'), default='pinned')
    parser.add_argument('--unfiltered', action='store_true')
    parser.add_argument('--untagged-source', type=Path, help='historical same-topology WENO checkpoint without ASTRCM01')
    args = parser.parse_args()
    root = args.output.resolve()
    template = ROOT/'examples/Taylor_Green_Vortex/datin'
    environment = {k: v for k, v in os.environ.items() if not k.startswith('ASTR_')}
    environment.update(OMPI_MCA_pml='ob1', OMPI_MCA_btl='self,vader,tcp', OMPI_MCA_osc='pt2pt',
        OMPI_MCA_coll='^cuda,hcoll,ucc', OMPI_MCA_opal_cuda_support='0',
        ASTR_FORCE_MPI_TOPOLOGY=f'{args.ranks},1,1', ASTR_GPU_SYNC_MODE='explicit',
        ASTR_GPU_HALO_TRANSPORT=args.transport, ASTR_VALIDATION_RHS_PREFIX='outdat/rhs',
        ASTR_VALIDATION_RHS_STEP='4')
    if args.transport == 'device':
        environment.update(OMPI_MCA_pml='ucx', OMPI_MCA_opal_cuda_support='1')
    binary = args.binary.resolve()
    command = [str(args.mpiexec.absolute()), '--bind-to', 'none', '-n', str(args.ranks), str(binary), 'run']

    def batch(run, step):
        return run/f'outdat/new/checkpoints/step{step:012d}'

    def run(name, steps=4, restore=None, output=True, target=None, failure=None, exact=True, override=False):
        directory = root/name
        scheme,recon=target or ('543e',args.weno)
        prepare_case(directory, template, True, True, False, steps=steps, dt=1e-4,
            numerics=dict(conschm=scheme, difschm='643e', recon_schem=recon,
                lchardecomp=False, lfilter=not args.unfiltered, filter_scheme='explicit10'), physics=dict(diffterm=False))
        (directory/'datin/input.output').write_text(namelist(dict(
            output=dict(directory='outdat/new', exact_restart=exact, restore_directory=str(restore or ''),
                restart_output='override' if override else 'saved',
                checkpoint_statistics=False, host_budget_bytes=-1, device_budget_bytes=-1, device_reserve_bytes=0),
            checkpoint=dict(enabled=output, mode='steps', interval_steps=2, keep=2, initial_frame=False),
            volume=dict(enabled=output, mode='steps', interval_steps=2, initial_frame=False), slices=dict(enabled=False))))
        with (directory/'run.log').open('w') as log:
            result = subprocess.run(command, cwd=directory, env=environment, stdin=subprocess.DEVNULL,
                stdout=log, stderr=subprocess.STDOUT)
        log = (directory/'run.log').read_text()
        if failure:
            if not result.returncode or failure not in log:
                raise AssertionError(f'expected {failure}: {directory}')
        elif result.returncode or log.count('backend=cuda') != args.ranks:
            raise AssertionError(f'C++ WENO run failed: {directory}/run.log')
        return directory

    continuous = run('continuous')
    no_output = run('output_off', output=False)
    prefix = run('prefix', steps=2)
    source = batch(prefix, 2)
    if b'ASTRCM01' not in (source/'control.bin').read_bytes():raise AssertionError('missing WENO operator identity')
    resumed = run('resume', restore=source)
    before, after = batch(continuous, 4), batch(resumed, 4)
    n = exact_state(before/'state.h5', after/'state.h5')
    if (before/'control.bin').read_bytes() != (after/'control.bin').read_bytes():
        raise AssertionError('continued checkpoint control differs')
    for rank in range(args.ranks):
        path = f'outdat/rhs.cpp_final.step00000004.rk01.rank{rank:08d}.bin'
        q = (continuous/path).read_bytes()
        if q != (resumed/path).read_bytes() or q != (no_output/path).read_bytes():
            raise AssertionError(f'continuation or I/O changed full q: rank {rank}')
    volumes = lambda p: sorted((p/'outdat/new/fields').glob('segment*/step*/data.h5'))
    written = volumes(continuous)
    restored = volumes(resumed)
    if len(written) != 2 or len(restored) != 1 or volumes(no_output):
        raise AssertionError('unexpected completed-step volume output count')
    volume_datasets = exact_state(written[-1], restored[0])
    if not np.array_equal(logged_steps(continuous), logged_steps(no_output)) or not np.array_equal(
        logged_steps(continuous)[2:], logged_steps(resumed, count=2, first_step=3)):
        raise AssertionError('output or restart changed step clocks')
    full, quiet, tail = [np.loadtxt(p/'flowstate.dat', skiprows=1, ndmin=2)
                         for p in (continuous, no_output, resumed)]
    if not np.array_equal(full, quiet) or not np.array_equal(full[np.isin(full[:,0], tail[:,0])], tail):
        raise AssertionError('output or restart changed scalar statistics')
    run('reject_different_weno', steps=2, restore=source, target=('543e',3-args.weno),
        failure='compact operator identity mismatch')
    if args.unfiltered:
        run('reject_central', steps=2, restore=source, target=('643e',0),failure='compact operator identity mismatch')
    if args.untagged_source:
        old=args.untagged_source.resolve()
        if b'ASTRCM01' in (old/'control.bin').read_bytes():raise AssertionError('source is already tagged')
        run('reject_untagged', restore=old, output=False, override=True,failure='compact operator identity missing')
        run('migrate_untagged', restore=old, output=False, exact=False,override=True)
    report = dict(weno=args.weno, ranks=args.ranks, transport=args.transport, filter='off' if args.unfiltered else 'explicit10',
        binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(), exact_checkpoint_datasets=n,
        exact_volume_datasets=volume_datasets, exact_terminal_q_clock_statistics=True, different_weno_rejected=True,
        central_rejection_checked=args.unfiltered, untagged_exact_rejected_nonexact_accepted=bool(args.untagged_source))
    (root/'report.json').write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
