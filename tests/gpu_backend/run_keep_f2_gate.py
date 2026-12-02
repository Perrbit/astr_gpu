"""Short CPU/CUDA C++ preflight for all eight periodic KEEP F2 configurations."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess

import numpy as np

from run_cpp_tgv_gate import ROOT, checkpoint, compare, logged_steps, namelist, prepare_case
from run_keep_f1_wall5_gate import join, parts
from run_keep_f1_y_gate import periodic_axis


CASES = {1: ('standard', 'xyz'), 2: ('keep', 'xyz'), 3: ('keep', 'y'), 5: ('keep', None)}
PHASE = re.compile(r'ASTR_CPP_COMPACT_PHASE_TIMING\s+\d+\s+\d+\s+([123])\s+(filter|derivative)')
STEPS = 2
DT = 1e-5
FINAL = Path('outdat/new/checkpoints/step000000000002/state.h5')


def numerics(scheme, case):
    convection, scope = CASES[case]
    return dict(convection_form=convection, conschm=scheme, viscous_form='standard',
                difschm='643e', rkscheme='rk3', lfilter=scope is not None,
                filter_scheme='compact10', filter_scope=scope or 'xyz', alfa_filter=.49)


def prepare_run(directory, scheme, case, gpu, grid, steps, dt, checkpoint_enabled, volume_interval=0):
    prepare_case(directory, ROOT/'examples/Taylor_Green_Vortex/datin', gpu, True, False,
                 grid=grid, steps=steps, dt=dt, numerics=numerics(scheme, case),
                 physics=dict(reynolds=1600., mach=.1, diffterm=True))
    (directory/'datin/input.run').write_text(namelist(dict(
        run_control=dict(max_steps=steps, reload_steps=1), timestep=dict(mode='fixed', fixed_dt=dt),
        logging=dict(list_steps=1), repair=dict(crashfix=False), statistics=dict(enabled=False))))
    (directory/'datin/input.output').write_text(namelist(dict(
        output=dict(directory='outdat/new', exact_restart=checkpoint_enabled, host_budget_bytes=-1,
                    device_budget_bytes=-1, device_reserve_bytes=0),
        checkpoint=dict(enabled=checkpoint_enabled, mode='steps', interval_steps=volume_interval or steps, keep=2),
        volume=dict(enabled=volume_interval>0, mode='steps', interval_steps=volume_interval,
                    initial_frame=volume_interval>0), slices=dict(enabled=False))))


def launch(directory, binary, mpi, env):
    log_path = directory/'run.log'
    with log_path.open('w') as log:
        result = subprocess.run([str(mpi), '-n', '2', str(binary), 'run'], cwd=directory, env=env,
                                stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(f'{directory.name} exited {result.returncode}; see {log_path}')
    return log_path.read_text()


def filtered_reference(directory, scope):
    errors = []
    for rk in (1, 2, 3):
        before = join(parts(directory, 'pre_filter', rk, 2))
        expected = before
        for axis in ((0, 1, 2) if scope == 'xyz' else (1,)):
            expected = periodic_axis(expected, axis, .49)
        observed = join(parts(directory, 'post_filter', rk, 2))
        errors.append(compare(observed, expected))
    return errors


def run_case(directory, binary, mpi, env, scheme, case, gpu):
    prepare_run(directory, scheme, case, gpu, 16, STEPS, DT, True)
    log = launch(directory, binary, mpi, env)
    clock = logged_steps(directory, count=STEPS)
    np.testing.assert_allclose(clock[:, 3:], DT, rtol=0, atol=1e-16)
    np.testing.assert_allclose(clock[:, 2], np.arange(1, STEPS+1)*DT, rtol=0, atol=1e-16)
    scope = CASES[case][1]
    if gpu:
        if 'ASTR_GPU_CPP rank=0 backend=cuda' not in log:
            raise AssertionError(f'{directory.name}: expected the CUDA C++ runtime')
        phases = {kind: {axis for axis, op in PHASE.findall(log) if op == kind}
                  for kind in ('derivative', 'filter')}
        expected = dict(derivative=set('123') if scheme == '643c' else set(),
                        filter={'xyz': set('123'), 'y': {'2'}, None: set()}[scope])
        if phases != expected:
            raise AssertionError(f'{directory.name}: phases={phases}, expected {expected}')
    q = checkpoint(directory/FINAL)
    if not np.isfinite(q).all() or np.any(q[..., 0] <= 0):
        raise AssertionError(f'{directory.name}: invalid density or nonfinite state')
    pressure = .4*(q[..., 4]-.5*np.sum(q[..., 1:4]**2, axis=-1)/q[..., 0])
    if np.any(pressure <= 0):
        raise AssertionError(f'{directory.name}: nonpositive pressure')
    diagnostic = {}
    if scope:
        diagnostic['periodic_filter_scaled_difference'] = filtered_reference(directory, scope)
    elif list((directory/'outdat').glob('rhs.pre_filter.*')) or list((directory/'outdat').glob('rhs.post_filter.*')):
        raise AssertionError(f'{directory.name}: filter invoked with lfilter disabled')
    diagnostic.update(minimum_density=float(q[..., 0].min()), minimum_pressure=float(pressure.min()))
    return q, diagnostic


def timing_probe(binary, mpi, output, env, report, full_size):
    grid, dt = (256, 2.5e-4) if full_size else (32, 1e-5)
    warmup, timed = 2, 3
    report.update(grid=grid, dt=dt, complete_steps=warmup+timed, warmup_steps=warmup, timed_steps=timed)
    configs = ((scheme, case, gpu) for scheme in ('643e', '643c')
               for case in ((2,) if full_size else CASES) for gpu in ((True,) if full_size else (False, True)))
    env = env | dict(ASTR_GPU_SYNC_MODE='dependency', ASTR_GPU_COMPACT_SYNC='dependency',
                     ASTR_BENCHMARK_WALL_WINDOW=f'{warmup},{timed}')
    for scheme, case, gpu in configs:
        name = f'{scheme}-case{case}-{"gpu" if gpu else "cpu"}'
        directory = output/name
        prepare_run(directory, scheme, case, gpu, grid, warmup+timed, dt, False)
        log = launch(directory, binary, mpi, env)
        if ('ASTR_GPU_CPP rank=0 backend=cuda' in log) != gpu:
            raise AssertionError(f'{name}: unexpected execution backend')
        clock = logged_steps(directory, count=warmup+timed)
        np.testing.assert_allclose(clock[:, 3:], dt, rtol=0, atol=1e-16)
        cfl = [float(line.split()[-1]) for line in log.splitlines()
               if line.startswith('ASTR_CFL directional/local_sum/upper_bound=')]
        if len(cfl) != warmup+timed or not np.isfinite(cfl).all() or max(cfl) >= .5:
            raise AssertionError(f'{name}: incomplete, nonfinite or >=0.5 candidate CFL: {cfl}')
        wall, = [line.split()[1:] for line in log.splitlines() if line.startswith('ASTR_BENCHMARK_WALL_WINDOW ')]
        elapsed, per_step = map(float, wall[2:])
        if [int(v) for v in wall[:2]] != [warmup, timed] or not np.isfinite(elapsed) or elapsed <= 0:
            raise AssertionError(f'{name}: malformed wall window: {wall}')
        np.testing.assert_allclose(per_step, elapsed/timed, rtol=2e-15, atol=0.)
        report['cases'][name] = dict(maximum_c_upper=max(cfl), seconds=elapsed, seconds_per_step=per_step)
        (output/'report.json').write_text(json.dumps(report, indent=2)+'\n')
        print(f'{name}: C_upper={max(cfl):.4f}, {per_step:.4f} s/step', flush=True)


def checkpoint_scalar_reference(q):
    q = q[:-1, :-1, :-1]
    density = q[..., 0]
    velocity = q[..., 1:4]/density[..., None]
    dx = 2*np.pi/len(q)
    gradient = np.stack([
        sum(c*(np.roll(velocity, -m, axis=axis)-np.roll(velocity, m, axis=axis))
            for m, c in enumerate((.75, -.15, 1/60), start=1))/dx
        for axis in range(3)], axis=-1)
    curl2 = sum((gradient[..., j, i]-gradient[..., i, j])**2 for i, j in ((0, 1), (0, 2), (1, 2)))
    speed2 = np.sum(velocity**2, axis=-1)
    gamma, mach, reynolds, sutherland = 1.4, .1, 1600., 110.3/273.15
    temperature = gamma*mach**2*(gamma-1)*(q[..., 4]/density-.5*speed2)
    mu = temperature**1.5*(1+sutherland)/(temperature+sutherland)/reynolds
    strain = .5*(gradient+gradient.swapaxes(-1, -2))
    dissipation = 2*mu*(np.sum(strain**2, axis=(-1, -2))-np.trace(strain, axis1=-1, axis2=-2)**2/3)
    return np.array([.5*np.mean(density*speed2), .5*np.mean(density*curl2), np.mean(dissipation)])


def scalar_probe(binary, mpi, output, env, report):
    prefix = 'ASTR_TGV_COMPLETE_STATS '
    for scheme in ('643e', '643c'):
        for gpu in (False, True):
            key = f'{scheme}-case2-{"gpu" if gpu else "cpu"}'
            states = []
            for interval in (0, 1):
                directory = output/f'{key}-interval{interval}'
                prepare_run(directory, scheme, 2, gpu, 16, STEPS, DT, True)
                log = launch(directory, binary, mpi, env | dict(ASTR_TGV_COMPLETE_STATS_INTERVAL=str(interval)))
                rows = [line.split()[1:] for line in log.splitlines() if line.startswith(prefix)]
                assert [int(row[0]) for row in rows] == (list(range(STEPS+1)) if interval else [])
                states.append(checkpoint(directory/FINAL))
            np.testing.assert_array_equal(states[0].view(np.uint64), states[1].view(np.uint64))
            samples = np.asarray(rows, dtype=np.float64)
            np.testing.assert_allclose(samples[:, 1], np.arange(STEPS+1)*DT, rtol=0., atol=1e-16)
            np.testing.assert_allclose(samples[0, 2], .125, rtol=0., atol=2e-14)
            reference = checkpoint_scalar_reference(states[1])
            np.testing.assert_allclose(samples[-1, 2:], reference, rtol=0., atol=2e-13)
            report['cases'][key] = dict(samples=samples.tolist(), checkpoint_reference=reference.tolist(),
                                        absolute_error=np.abs(samples[-1, 2:]-reference).tolist(),
                                        same_terminal_state=True)
            print(f'{key}: complete scalar max error {max(report["cases"][key]["absolute_error"]):.3e}', flush=True)
    for scheme in ('643e', '643c'):
        cpu, gpu = (report['cases'][f'{scheme}-case2-{backend}']['samples'] for backend in ('cpu', 'gpu'))
        np.testing.assert_allclose(cpu, gpu, rtol=0., atol=2e-13)
    (output/'report.json').write_text(json.dumps(report, indent=2)+'\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary', type=Path, required=True)
    parser.add_argument('--mpiexec', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    probes = parser.add_mutually_exclusive_group()
    probes.add_argument('--size-probe', action='store_true', help='time five steps of the two 256^3 GPU Case 2 runs')
    probes.add_argument('--timing-probe', action='store_true', help='check matched 32^3 CPU/GPU wall windows')
    probes.add_argument('--scalar-probe', action='store_true', help='check complete-step scalar phase and isolation')
    args = parser.parse_args()
    binary, mpi, output = (p.resolve() for p in (args.binary, args.mpiexec, args.output))
    output.mkdir(parents=True, exist_ok=False)
    env = os.environ | dict(ASTR_FORCE_MPI_TOPOLOGY='1,2,1',
                            ASTR_GPU_COMPACT_TRANSPORT='pinned', ASTR_GPU_COMPACT_SYNC='explicit',
                            ASTR_GPU_HALO_TRANSPORT='pinned', ASTR_GPU_SYNC_MODE='explicit',
                            OMPI_MCA_pml='ob1', OMPI_MCA_btl='self,vader,tcp', OMPI_MCA_osc='pt2pt',
                            OMPI_MCA_coll='^cuda,hcoll,ucc', OMPI_MCA_opal_cuda_support='0')
    with binary.open('rb') as executable:
        digest = hashlib.file_digest(executable, 'sha256').hexdigest()
    report = dict(binary=str(binary), sha256=digest,
                  grid=16, topology='1,2,1', dt=DT, complete_steps=STEPS, cases={})
    if args.size_probe or args.timing_probe:
        timing_probe(binary, mpi, output, env, report, args.size_probe)
        return
    if args.scalar_probe:
        scalar_probe(binary, mpi, output, env, report)
        return
    env.update(ASTR_VALIDATION_RHS_PREFIX='outdat/rhs', ASTR_VALIDATION_RHS_STEP='0',
               ASTR_GPU_COMPACT_PHASE_TIMING='1')
    for scheme in ('643e', '643c'):
        for case in CASES:
            name = f'{scheme}-case{case}'
            cpu, host = run_case(output/f'{name}-cpu', binary, mpi, env, scheme, case, False)
            gpu, device = run_case(output/f'{name}-gpu', binary, mpi, env, scheme, case, True)
            difference = compare(gpu, cpu)
            report['cases'][name] = dict(cpu=host, gpu=device, terminal_scaled_difference=difference)
            (output/'report.json').write_text(json.dumps(report, indent=2)+'\n')
            print(f'{name}: terminal max scaled difference {max(difference):.3e}', flush=True)


if __name__ == '__main__':
    main()
