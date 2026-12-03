"""Verify tiled KEEP exact restore and migration from the pre-tile GPU build."""

import argparse
import json
import os
from pathlib import Path
import subprocess

import h5py
import numpy as np

from run_cpp_tgv_gate import checkpoint, logged_steps, namelist
from run_keep_f0_gate import prepare_wall
from run_keep_f2_gate import prepare_run
from run_keep_statistics_migration_probe import mean_metadata


def saved(case, step):
    return case/f'outdat/new/checkpoints/step{step:012d}'


def exact_files(a, b, statistics=False):
    files = ['state.h5'] + (['statistics.h5'] if statistics else [])
    for name in files:
        with h5py.File(a/name) as left, h5py.File(b/name) as right:
            assert set(left) == set(right)
            for key in left:
                assert left[key].shape == right[key].shape and left[key].dtype == right[key].dtype
                assert left[key][...].tobytes() == right[key][...].tobytes(), (name, key)
    for name in ('control.bin', 'archives.bin', 'insitu_control.bin'):
        assert (a/name).read_bytes() == (b/name).read_bytes(), name


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('binary', 'old-binary', 'mpiexec', 'output'):
        parser.add_argument('--'+name, type=Path, required=True)
    opts = parser.parse_args()
    binary, old, mpi, output = (
        p.resolve() for p in (opts.binary, opts.old_binary, opts.mpiexec, opts.output)
    )
    output.mkdir(parents=True, exist_ok=False)
    env = os.environ | {
        'OMPI_MCA_pml': 'ob1', 'OMPI_MCA_btl': 'self,vader,tcp',
        'OMPI_MCA_coll': '^cuda,hcoll,ucc', 'OMPI_MCA_opal_cuda_support': '0',
        'ASTR_GPU_COMPACT_TRANSPORT': 'pinned', 'ASTR_GPU_COMPACT_SYNC': 'explicit',
        'ASTR_GPU_HALO_TRANSPORT': 'pinned', 'ASTR_GPU_SYNC_MODE': 'explicit',
    }

    def run(name, executable=binary, kind='tgv', case_id=5, steps=4, restore=None, exact=True,
            statistics=False, reject=False, probe=False):
        case = output/name
        if kind == 'channel':
            prepare_wall(case, '41y', 'gpu', '643c', '643e', 'compact10', restore=restore,
                         exact_restart=exact, stretched=True, steps=steps, mach=.8, filter_scope='y')
        else:
            prepare_run(case, '643c', case_id, True, 16, steps, 1e-5, True)
        (case/'datin/input.output').write_text(namelist(dict(
            output=dict(directory='outdat/new', exact_restart=exact,
                        restore_directory=str(restore or ''), checkpoint_statistics=statistics,
                        host_budget_bytes=-1, device_budget_bytes=-1, device_reserve_bytes=0),
            checkpoint=dict(enabled=True, mode='steps', interval_steps=2, keep=2),
            volume=dict(enabled=False), slices=dict(enabled=False),
        )))
        options = env | {'ASTR_FORCE_MPI_TOPOLOGY': '1,2,1' if kind == 'channel' else '2,1,1'}
        if statistics:
            (case/'datin/input.insitu').write_text(namelist(dict(
                insitu_run=dict(enabled=True, statistics=True, render=False, statistics_window=[0., 1.],
                                output_directory='outdat', host_budget_bytes=1099511627776,
                                device_budget_bytes=1099511627776, device_reserve_bytes=0),
            )))
            options['ASTR_INSITU_CONFIG'] = 'datin/input.insitu'
        if probe:
            options['ASTR_CHECKPOINT_TEST_RESTORE_PROBE'] = '1'
        with (case/'run.log').open('w') as log:
            result = subprocess.run([str(mpi), '-n', '2', str(executable), 'run'],
                                    cwd=case, env=options, stdout=log, stderr=subprocess.STDOUT)
        log = (case/'run.log').read_text(errors='replace')
        if reject:
            assert result.returncode and 'compact operator identity mismatch' in log
            assert 'ASTR_TIMESTEP complete_step=' not in log
        else:
            result.check_returncode()
            logged_steps(case, steps if restore is None else steps-2, 1 if restore is None else 3)
        return case

    report = {}
    for kind in ('tgv', 'channel'):
        whole = run(f'{kind}-continuous', kind=kind)
        split = run(f'{kind}-resumed', kind=kind, restore=saved(whole, 2))
        exact_files(saved(whole, 4), saved(split, 4))
        report[f'{kind}_same_version_exact'] = True
        print(kind, 'continuous and 2+2 exactly matched', flush=True)

    standard = run('unchanged-source', executable=old, case_id=1)
    unchanged = run('unchanged-resumed', case_id=1, restore=saved(standard, 2))
    exact_files(saved(standard, 4), saved(unchanged, 4))
    report['unchanged_exact_migration'] = True

    before = run('old-statistics', executable=old, steps=2, statistics=True)
    seed = saved(before, 2)
    old_window = mean_metadata(seed/'statistics.h5', 'insitu')
    assert old_window['duration'] > 0
    run('changed-exact-rejection', restore=seed, statistics=True, reject=True)
    migrated = run('changed-nonexact', restore=seed, exact=False, statistics=True, probe=True)
    np.testing.assert_array_equal(checkpoint(seed/'state.h5'), checkpoint(migrated/'outdat/restore_probe.h5'))
    new_window = mean_metadata(saved(migrated, 4)/'statistics.h5', 'insitu')
    assert new_window['first_step'] == old_window['last_step'] == 2
    assert new_window['first_time'] == old_window['last_time']
    np.testing.assert_allclose(new_window['duration'], new_window['last_time']-old_window['last_time'],
                               rtol=0, atol=2e-16)
    assert 'ASTR_KEEP_RESTART statistics_new_segment_step=2 ' in (migrated/'run.log').read_text(errors='replace')
    report['changed_exact_rejected'] = True
    report['changed_nonexact_new_statistics'] = dict(before=old_window, after=new_window)
    with (output/'report.json').open('x') as f:
        json.dump(report, f, indent=2)
        f.write('\n')
    print('unchanged exact and changed nonexact migration contracts passed', flush=True)


if __name__ == '__main__':
    main()
