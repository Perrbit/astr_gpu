"""Compare periodic Steger-Warming and WENO-family reconstruction in ASTR."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np

from run_cpp_tgv_gate import ROOT, checkpoint, compare, convert_case, logged_steps, namelist, prepare_case, snapshot


def rhs_field(path):
    with path.open('rb') as source:
        im, jm, km, nq = np.fromfile(source, np.int32, 4)
        return np.fromfile(source, np.float64).reshape((im+1, jm+1, km+1, nq), order='F')


def sensor_field(path):
    with path.open('rb') as source:
        nodes = int(np.prod(np.fromfile(source, np.int32, 3)+1))
        raw = np.fromfile(source, np.float64, nodes)
        mask = np.fromfile(source, np.int8, nodes)
        if raw.size != nodes or mask.size != nodes or source.read(1):
            raise AssertionError(f'invalid sensor snapshot layout: {path}')
        return raw, mask


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('binary', 'cpu', 'mpiexec', 'output'):
        parser.add_argument('--'+name, required=True, type=Path)
    parser.add_argument('--legacy', type=Path, help='CUDA Fortran reference for first-order and WENO7')
    parser.add_argument('--case', choices=('sod-first', 'sod-weno', 'tgv-weno', 'sod-wenoz', 'tgv-wenoz',
                                          'shu-weno', 'shu-wenoz', 'box-weno', 'box-wenoz',
                                          'profile-weno', 'profile-wenoz'), required=True)
    parser.add_argument('--ranks', choices=(1, 2), type=int, default=1)
    parser.add_argument('--transport', choices=('pinned', 'device'), default='pinned')
    parser.add_argument('--mixed', action='store_true')
    parser.add_argument('--boundary', choices=('31y','41x','41y','41z','42x','42y','411y','421y',
                                               '50x','50y','50z','60x','60y','60z','ldc','inflow'))
    parser.add_argument('--stretched', action='store_true')
    parser.add_argument('--curved', action='store_true', help='use the existing y-wavy map on the bc41 y box')
    parser.add_argument('--axis', choices=('x','y','z'))
    parser.add_argument('--characteristic', action='store_true')
    args = parser.parse_args()
    sod = args.case.startswith('sod-')
    shu = args.case.startswith('shu-')
    box = args.case.startswith('box-')
    profile = args.case.startswith('profile-')
    if box != bool(args.boundary) or (args.stretched and not box):
        parser.error('--boundary is required for box cases; --stretched is only for box cases')
    if args.curved and (args.boundary != '41y' or args.stretched):
        parser.error('--curved uses the y-wavy bc41 box, separately from --stretched')
    if args.characteristic and not (shu or profile):
        parser.error('Roe validation uses the Shu-Osher or profile fixture')
    if sod and (args.ranks != 1 or args.mixed):
        parser.error('the legacy periodic Sod references use one rank and FP64')
    wenoz = args.case.endswith('-wenoz')
    if (wenoz or shu or box or profile) and args.mixed:
        parser.error('this case has no legacy GPU mixed-workspace reference')
    legacy_reference = not (wenoz or shu or box or profile)
    if legacy_reference and not args.legacy:
        parser.error('--legacy is required for first-order and WENO7')
    recon = -1 if args.case == 'sod-first' else (2 if wenoz else 1)
    steps, dt = (20, .0005) if sod else (4, 1e-6 if profile else (1e-5 if shu or box else .0001))
    grid = (200, 8, 8) if sod else ((64, 8, 8) if shu else 16)
    axis = args.axis or (args.boundary[-1] if box and args.boundary not in ('ldc','inflow') else 'x')
    topology = [1, 1, 1]
    topology['xyz'.index(axis)] = args.ranks
    root = args.output.resolve()
    env = os.environ | dict(OMPI_MCA_pml='ob1', OMPI_MCA_btl='self,vader,tcp',
        OMPI_MCA_osc='pt2pt', OMPI_MCA_coll='^cuda,hcoll,ucc', OMPI_MCA_opal_cuda_support='0',
        ASTR_FORCE_MPI_TOPOLOGY=','.join(map(str,topology)), ASTR_GPU_SYNC_MODE='explicit',
        ASTR_VALIDATION_RHS_PREFIX='outdat/rhs', ASTR_VALIDATION_RHS_STEP='0',
        ASTR_VALIDATION_RHS_STEP_SECONDARY=str(steps-1))
    env.pop('ASTR_VALIDATION_RHS_STEP_END', None)
    report = {'case': args.case, 'ranks': args.ranks, 'reconstruction': recon,
              'boundary': args.boundary, 'topology': topology, 'stretched': args.stretched, 'curved': args.curved,
              'steps': steps, 'fixed_dt': dt, 'mixed_flux': args.mixed, 'characteristic': args.characteristic,
              'binaries': {}, 'comparisons': {}}
    results = {}
    cases = [('cpu', args.cpu, False, 'pinned')]
    if legacy_reference:
        cases.append(('legacy', args.legacy, True, 'pinned'))
    cases.append(('cpp', args.binary, True, args.transport))
    for name, binary, gpu, transport in cases:
        case = root/name
        physics = dict(diffterm=False)
        if sod or shu:
            ref = convert_case((ROOT/'examples/sod/datin/input.sod').read_text())
            physics.update({key: ref['physics'][key] for key in ('reynolds', 'mach', 'ref_tem')})
        if box:
            sys.path.insert(0,str(ROOT/'tests/gpu_validation'))
            from run_keep_simple_boundary_gate import prepare
            prepare(case, args.boundary, 'gpu' if gpu else 'cpu', '543e', '643e', 'off',
                    convection='standard', stretched=args.stretched, steps=steps, checkpoint=False,
                    reconstruction=recon)
            if args.curved:
                import h5py
                from generate_curvilinear_tgv_grid import mapped_grid
                with h5py.File(case/'datin/grid.simple.h5','r+') as geometry:
                    for coordinate, values in zip('xyz', mapped_grid(16,16,16,.15,'y-wavy')[:3]):
                        geometry[coordinate][...] = values.transpose(2,1,0)
        elif profile:
            from prepare_upwind_components import prepare_flat
            prepare_flat(case,gpu)
            (case/'outdat/new').mkdir()
            groups = convert_case((case/'datin/input.flatplate').read_text())
            groups['numerics'].update(conschm='543e',difschm='643e',recon_schem=recon,
                lchardecomp=args.characteristic,convection_form='standard',viscous_form='standard')
            groups['boundary']['bctype'][3] = 51
            (case/'datin/input.case').write_text(namelist(groups))
            (case/'datin/input.run').write_text(namelist(dict(run_control=dict(max_steps=steps),
                timestep=dict(mode='fixed',fixed_dt=dt),logging=dict(list_steps=1),
                repair=dict(crashfix=False),statistics=dict(enabled=False))))
        else:
            prepare_case(case, ROOT/'examples/Taylor_Green_Vortex/datin', gpu, True, False,
                grid=grid, steps=steps, dt=dt, numerics=dict(conschm='543e', difschm='643e',
                    recon_schem=recon, lchardecomp=args.characteristic, lfilter=False), physics=physics,
                case_options=dict(flowtype='sod' if sod else ('shuosher' if shu else 'tgv')),
                mesh=dict(lihomo=False) if shu else None,
                precision_options=(dict(gpu_precision_mode='mixed_workspace') if args.mixed and gpu else None))
        if shu:
            cfg = case/'datin/input.case'
            cfg.write_text(cfg.read_text().replace('  bctype = 1, 1, 1, 1, 1, 1', '  bctype = 50, 50, 1, 1, 1, 1'))
        save_checkpoint = not (sod or shu or box or profile or args.mixed)
        (case/'datin/input.output').write_text(namelist(dict(
            output=dict(directory='outdat/new', exact_restart=True, checkpoint_statistics=False,
                        host_budget_bytes=-1, device_budget_bytes=-1),
            checkpoint=dict(enabled=save_checkpoint, mode='steps', interval_steps=steps, keep=2),
            volume=dict(enabled=False),
            slices=dict(enabled=False))))
        report['binaries'][name] = hashlib.sha256(binary.read_bytes()).hexdigest()
        runtime = env | dict(ASTR_GPU_HALO_TRANSPORT=transport)
        if transport == 'device':
            runtime.update(OMPI_MCA_pml='ucx', OMPI_MCA_opal_cuda_support='1')
        command = [str(args.mpiexec.absolute()), '--bind-to', 'none', '-n', str(args.ranks),
                   str(binary.resolve()), 'run']
        with (case/'run.log').open('w') as log:
            subprocess.run(command, cwd=case, env=runtime, stdin=subprocess.DEVNULL,
                           stdout=log, stderr=subprocess.STDOUT, check=True)
        log = (case/'run.log').read_text()
        if name == 'cpp' and 'ASTR_GPU_CPP rank=0 backend=' not in log:
            raise AssertionError('new device backend did not run')
        if args.mixed and gpu:
            marker = ('ASTR_GPU_CPP mixed_workspace=flux ' if name == 'cpp' else
                      'ASTR_GPU_ACTIVE_MIXED_WORKSPACE=flux_work')
            if marker not in log:
                raise AssertionError(f'{name}: legacy mixed flux storage did not run')
        states = []
        for rank in range(args.ranks):
            for step, rk in ((0, 1), (0, 2), (0, 3), (steps-1, 3)):
                path = case/f'outdat/rhs.post_update.step{step:08d}.rk{rk:02d}.rank{rank:08d}.bin'
                q = snapshot(path)
                rho = q[..., 0]
                if not np.isfinite(q).all() or not (rho > 0).all():
                    raise AssertionError(f'nonfinite state or nonpositive density: {path}')
                if not (q[..., 4] > .5*np.sum(q[..., 1:4]**2, axis=-1)/rho).all():
                    raise AssertionError(f'nonpositive internal energy: {path}')
                states.append(q)
        if save_checkpoint:
            states.append(checkpoint(case/f'outdat/new/checkpoints/step{steps:012d}/state.h5'))
        results[name] = states, logged_steps(case, steps), np.loadtxt(case/'flowstate.dat', skiprows=1, ndmin=2)
    for name in (source for source in results if source != 'cpp'):
        actual, clock, stats = results['cpp']
        expected, clock_ref, stats_ref = results[name]
        row = dict(clock_scaled=max(compare(clock, clock_ref)))
        if args.mixed:
            compare(stats, stats_ref, limit=None)
            row['field_absolute'] = max(float(np.max(abs(a-b))) for a, b in zip(actual, expected))
            row['stats_absolute'] = float(np.max(abs(stats-stats_ref)))
            if row['field_absolute']>2e-6 or row['stats_absolute']>5e-11:
                raise AssertionError(f'{name}: mixed flux exceeds the legacy bounds: {row}')
        else:
            row['field_scaled'] = max(max(compare(a, b)) for a, b in zip(actual, expected))
            row['stats_scaled'] = max(compare(stats, stats_ref))
        if shu or box or profile:
            for label in (('conv','full') if box or profile else ('conv',)):
                rhs_error = 0.
                for rank in range(args.ranks):
                    for rk in (1, 2, 3):
                        path = f'outdat/rhs.{label}.step00000000.rk{rk:02d}.rank{rank:08d}.bin'
                        rhs_error = max(rhs_error, max(compare(rhs_field(root/'cpp'/path), rhs_field(root/name/path))))
                row[f'{label}_scaled'] = rhs_error
        if args.characteristic:
            marked = unmarked = 0
            raw_error = 0.
            for rk in (1, 2, 3):
                for rank in range(args.ranks):
                    path = f'outdat/rhs.sensor.step00000000.rk{rk:02d}.rank{rank:08d}.bin'
                    actual_raw, actual_mask = sensor_field(root/'cpp'/path)
                    expected_raw, expected_mask = sensor_field(root/name/path)
                    np.testing.assert_array_equal(actual_mask, expected_mask)
                    raw_error = max(raw_error, max(compare(actual_raw[:,None], expected_raw[:,None], limit=None)))
                    if rk == 1:
                        marked += int(np.count_nonzero(actual_mask))
                        unmarked += int(np.count_nonzero(actual_mask==0))
            if min(marked, unmarked) == 0:
                raise AssertionError('Roe fixture must exercise both marked and unmarked regions')
            row.update(rk1_marked_nodes=marked, rk1_unmarked_nodes=unmarked,
                       first_step_sensor_scaled=raw_error)
        report['comparisons'][name] = row
    (root/'report.json').write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
