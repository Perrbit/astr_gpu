"""Check line-major KEEP tiles against the frozen GPU output before tiling."""

import argparse
import json
import os
from pathlib import Path
import re
import shutil
import subprocess

import numpy as np

from check_compact_keep_axis_rhs import check
from run_cpp_tgv_gate import checkpoint, compare
from run_keep_w1_mpi_gate import assemble


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('binary', 'mpiexec', 'reference', 'output'):
        parser.add_argument('--'+name, type=Path, required=True)
    args = parser.parse_args()
    binary, mpi, reference, root = (
        value.resolve() for value in (args.binary, args.mpiexec, args.reference, args.output)
    )
    root.mkdir(parents=True, exist_ok=False)
    env = os.environ | {
        'OMPI_MCA_pml': 'ob1', 'OMPI_MCA_btl': 'self,vader,tcp',
        'OMPI_MCA_coll': '^cuda,hcoll,ucc', 'OMPI_MCA_opal_cuda_support': '0',
        'ASTR_GPU_COMPACT_TRANSPORT': 'pinned', 'ASTR_GPU_COMPACT_SYNC': 'explicit',
        'ASTR_GPU_HALO_TRANSPORT': 'pinned', 'ASTR_GPU_SYNC_MODE': 'explicit',
        'ASTR_VALIDATION_RHS_PREFIX': 'outdat/rhs', 'ASTR_VALIDATION_RHS_STEP': '0',
    }
    final = 'outdat/new/checkpoints/step000000000002/state.h5'
    report = {}
    for kind, topology, periodic, capacity in (
        ('tgv', '2,1,1', (True, True, True), 65535),
        ('channel', '1,2,1', (True, False, True), 65535),
        ('tgv', '2,1,1', (True, True, True), 31),
    ):
        source = reference/f'{kind}-gpu'
        name = f'{kind}-{capacity}'
        case = root/name
        shutil.copytree(source/'datin', case/'datin', ignore=shutil.ignore_patterns('parallel.info'))
        (case/'outdat/new').mkdir(parents=True)
        with (case/'run.log').open('w') as log:
            subprocess.run([str(mpi), '-n', '2', str(binary), 'run'], cwd=case, check=True,
                           stdout=log, stderr=subprocess.STDOUT, env=env | {
                               'ASTR_FORCE_MPI_TOPOLOGY': topology,
                               'ASTR_GPU_COMPACT_BATCH_RHS': str(capacity),
                           })
        log = (case/'run.log').read_text(errors='replace')
        columns = re.search(r'^ASTR_CPP_KEEP_LINE_TILES columns=\s*(\d+)\s+(\d+)\s+(\d+)', log, re.M)
        if columns is None:
            raise AssertionError(f'{name}: line-major device path not used')
        dims = np.loadtxt(case/'datin/parallel.info', dtype=int, skiprows=3, ndmin=2)[0, 4:7]+1
        lines = np.prod(dims)//dims
        effective = np.minimum(5*lines, capacity)
        expected = np.where(effective >= 37, effective//37*37, effective)
        np.testing.assert_array_equal(list(map(int, columns.groups())), expected)
        distributed = np.argmax(list(map(int, topology.split(','))))
        if not 0 < int(lines[distributed]*37) % expected[distributed] < expected[distributed]:
            raise AssertionError(f'{name}: expected a partial final MPI tile')
        for label in ('pre_rhs', 'pre_rhs_primitives'):
            np.testing.assert_array_equal(assemble(case, label, 1), assemble(source, label, 1))
        directional = check(case, periodic, 1)
        previous = np.zeros_like(assemble(case, 'keep_through1', 1))
        reference_previous = np.zeros_like(previous)
        paired = {}
        for axis in range(1, 4):
            field = assemble(case, f'keep_through{axis}', 1)
            reference_field = assemble(source, f'keep_through{axis}', 1)
            paired[axis] = compare(field-previous, reference_field-reference_previous)
            previous, reference_previous = field, reference_field
        report[name] = dict(columns=expected.tolist(), directional_oracle=directional,
                            same_state_paired_directional=paired,
                            terminal=compare(checkpoint(case/final), checkpoint(source/final)))
        print(name, 'max paired directional scaled difference:', max(map(max, paired.values())), flush=True)
    with (root/'report.json').open('x') as f:
        json.dump(report, f, indent=2)
        f.write('\n')


if __name__ == '__main__':
    main()
