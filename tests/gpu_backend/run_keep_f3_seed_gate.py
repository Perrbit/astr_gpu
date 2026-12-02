"""Verify a common native channel seed's state and feedback driver before RK."""

import argparse
import hashlib
from io import StringIO
import json
import os
from pathlib import Path
import shutil
import struct
import sys

import h5py
import numpy as np

from run_cpp_tgv_gate import ROOT, checkpoint, compare, logged_steps
from run_keep_f0_gate import prepare_wall
from run_keep_f2_gate import launch

sys.path.insert(0, str(ROOT/'scripts/gpu_validation'))
from analyze_keep_f3_wall_history import COLUMNS, checkpoint_wall_moments, read_wall_log, reduce_wall


DT = 1e-5
CHECKPOINTS = Path('outdat/new/checkpoints')
CONTROL = struct.Struct('<8s8qq3dqiq16sqdiqd384s6d')
CASES = ((1, 'standard', 'compact10', 'xyz'), (2, 'keep', 'compact10', 'xyz'),
         (3, 'keep', 'compact10', 'y'), (4, 'keep', 'compact10', 'y-wall5'), (5, 'keep', 'off', 'xyz'))


def driver(path):
    data = CONTROL.unpack_from(path.read_bytes())
    if data[0] != b'ASTROC07':
        raise ValueError(f'{path}: expected current FP64 control checkpoint')
    return np.array(data[-6:])


def state_identity(path):
    with h5py.File(path) as f:
        return np.array(f['identity'][8:11])


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ('binary', 'mpiexec', 'output'):
        cli.add_argument('--'+key, type=Path, required=True)
    args = cli.parse_args()
    binary, mpi, root = (p.resolve() for p in (args.binary, args.mpiexec, args.output))
    root.mkdir(parents=True, exist_ok=False)
    env = os.environ | dict(ASTR_FORCE_MPI_TOPOLOGY='1,2,1', ASTR_GPU_HALO_TRANSPORT='pinned',
                            ASTR_GPU_COMPACT_TRANSPORT='pinned', ASTR_GPU_SYNC_MODE='explicit',
                            ASTR_GPU_COMPACT_SYNC='explicit', OMPI_MCA_pml='ob1',
                            OMPI_MCA_btl='self,vader,tcp', OMPI_MCA_osc='pt2pt',
                            OMPI_MCA_coll='^cuda,hcoll,ucc', OMPI_MCA_opal_cuda_support='0')
    source = root/'short-feedback-seed'
    prepare_wall(source, '41y', 'cpu', '643e', '643e', 'compact10', convection='standard', stretched=True,
                 mach=.8, steps=2, exact_restart=False, force_fixed=None)
    launch(source, binary, mpi, env)
    seed = source/CHECKPOINTS/'step000000000002'
    seed_grid = seed.parent.parent/'resources/grid.h5'
    if seed_grid.read_bytes() != (source/'datin/grid.simple.h5').read_bytes():
        raise AssertionError('Seed did not freeze exactly the input grid')
    q = checkpoint(seed/'state.h5')
    frozen = driver(seed/'control.bin')
    if not np.isfinite(frozen).all() or frozen[0]==0 or frozen[3]<=0:
        raise AssertionError(f'Seed feedback driver was not exercised: {frozen}')
    with binary.open('rb') as f:
        digest = hashlib.file_digest(f, 'sha256').hexdigest()
    report = dict(sha256=digest, topology='1,2,1', seed_time=2*DT, seed_driver=frozen.tolist(), cases={})
    with h5py.File(seed_grid) as grid:
        y = grid['y'][0,:,0]
    expected_seed = checkpoint_wall_moments(q, y, 1.4, .8, 3000., .72, 110.3/273.15)
    for scheme, (number, form, filtering, scope) in ((s, c) for s in ('643e', '643c') for c in CASES):
        pair = {}
        for backend in ('cpu', 'gpu'):
            key = f'{scheme}-case{number}-{backend}'
            target = root/key
            prepare_wall(target, '41y', backend, scheme, '643e', filtering, convection=form, stretched=True,
                         mach=.8, steps=5, exact_restart=False, restore=seed, force_fixed=None, filter_scope=scope)
            if form=='standard':
                shutil.copy2(seed_grid, target/'datin/grid.simple.h5')
            log = launch(target, binary, mpi, env | dict(ASTR_CHECKPOINT_TEST_RESTORE_PROBE='1',
                                                        ASTR_CHANNEL_COMPLETE_STATS_INTERVAL='1'))
            if ('ASTR_GPU_CPP rank=0 backend=cuda' in log) != (backend=='gpu'):
                raise AssertionError(f'{key}: unexpected execution backend')
            state = target/'outdat/restore_probe.h5'
            np.testing.assert_array_equal(checkpoint(state).view(np.uint64), q.view(np.uint64))
            np.testing.assert_array_equal(state_identity(state), state_identity(seed/'state.h5'))
            initial_driver = driver(target/'outdat/restore_control_probe.bin')
            np.testing.assert_array_equal(initial_driver.view(np.uint64), frozen.view(np.uint64))
            clock = logged_steps(target, count=3, first_step=3)
            expected_clock = np.column_stack((np.arange(2,5)*DT, np.arange(3,6)*DT, [DT]*3, [DT]*3))
            np.testing.assert_allclose(clock[:,1:], expected_clock, rtol=0., atol=1e-16)
            samples = read_wall_log(StringIO(log))
            np.testing.assert_array_equal(samples['step'], np.repeat(np.arange(2,6),2))
            np.testing.assert_array_equal(samples['side'], np.tile([0,1],4))
            np.testing.assert_allclose(samples['time'], np.repeat(np.arange(2,6)*DT,2), rtol=0., atol=1e-16)
            raw = np.column_stack([samples[field] for field in COLUMNS[3:]])
            np.testing.assert_allclose(raw[:2], expected_seed, atol=2e-13, rtol=0.)
            wall_windows = [reduce_wall(samples[samples['side']==side],3,5,1,1.,1.)[1] for side in (0,1)]
            np.testing.assert_allclose([w['duration'] for w in wall_windows], 2*DT, rtol=0., atol=1e-16)
            pair[backend] = (raw, checkpoint(target/CHECKPOINTS/'step000000000004/state.h5'))
            report['cases'][key] = dict(seed_state_and_driver_bitwise=True, last_time=float(clock[-1,2]),
                                        seed_wall_max_abs=float(np.max(abs(raw[:2]-expected_seed))),
                                        wall_windows=wall_windows)
        cpu, gpu = pair['cpu'], pair['gpu']
        np.testing.assert_allclose(cpu[0], gpu[0], atol=2e-10, rtol=0.)
        report['cases'][f'{scheme}-case{number}'] = dict(wall_series_max_abs=float(np.max(abs(cpu[0]-gpu[0]))),
                                                       step4_q_scaled_difference=compare(gpu[1],cpu[1]))
        (root/'report.json').write_text(json.dumps(report, indent=2)+'\n')
        print(f'{scheme}-case{number}: common seed and feedback, wall samples 2–5, new window 3–5', flush=True)


if __name__ == '__main__':
    main()
