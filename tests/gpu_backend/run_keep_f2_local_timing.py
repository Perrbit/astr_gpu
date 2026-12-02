"""Run matched 256^3 KEEP F2 windows on the local 32-core / two-GPU host."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import statistics
import subprocess

import numpy as np

from run_cpp_tgv_gate import logged_steps
from prepare_keep_f2_campaign import CASES


BENCHMARKS = {f'{s}-case{c}' for s in ('643e', '643c') for c in CASES}
LAYOUTS = {'cpu': (32, '4,4,2', 'ppr:16:socket:PE=1'), 'gpu': (2, '1,2,1', 'ppr:2:node:PE=1')}
WINDOW = re.compile(r'^ASTR_BENCHMARK_WALL_WINDOW 5 10\s+(\S+)\s+(\S+)', re.M)


def digest(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def timing_case(source, directory, inputs, binary, mpi, env, backend, dt):
    ranks, topology, mapping = LAYOUTS[backend]
    shutil.copytree(source, directory)
    assert {file: digest(directory/'datin'/file) for file in inputs} == inputs
    cmd = [str(mpi), '-np', str(ranks), '--map-by', mapping, '--bind-to', 'core',
           '--report-bindings', str(binary), 'run']
    env = env | dict(ASTR_FORCE_MPI_TOPOLOGY=topology, CUDA_VISIBLE_DEVICES='0,1' if backend == 'gpu' else '')
    with (directory/'run.log').open('w') as stream:
        subprocess.run(cmd, cwd=directory, env=env, stdout=stream, stderr=subprocess.STDOUT,
                       stdin=subprocess.DEVNULL, check=True)
    log = (directory/'run.log').read_text()
    binding = re.findall(r'MCW rank (\d+) bound to socket (\d+)\[core (\d+)\[', log)
    assert len(binding) == ranks and len({(s, c) for _, s, c in binding}) == ranks
    if backend == 'cpu':
        assert {s: sum(binding_socket == s for _, binding_socket, _ in binding) for s in ('0', '1')} == {'0': 16, '1': 16}
    device_map = sorted(re.findall(r'^ASTR_GPU_CPP rank=(\d+) backend=cuda device=(\d+) sync=dependency', log, re.M))
    assert device_map == ([('0', '0'), ('1', '1')] if backend == 'gpu' else [])
    assert 'ASTR_GPU_BENCHMARK_NO_FIELD_IO enabled' in log and 'The job is done!' in log
    assert not (directory/'datin/grid.h5').exists() and not list((directory/'outdat').rglob('*.h5'))
    steps = logged_steps(directory, count=15)
    np.testing.assert_allclose(steps[:, 3:], dt, rtol=0, atol=1e-16)
    np.testing.assert_allclose(steps[:, 2], np.arange(1, 16)*dt, rtol=0, atol=1e-16)
    (elapsed, per_step), = WINDOW.findall(log)
    elapsed, per_step = float(elapsed), float(per_step)
    assert np.isfinite(per_step) and per_step > 0
    np.testing.assert_allclose(per_step, elapsed/10, rtol=2e-15, atol=0)
    return dict(command=cmd, topology=topology, binding=binding, device_map=device_map,
                frozen_input_sha256=inputs, timed_seconds=elapsed, seconds_per_step=per_step)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ('binary', 'mpiexec', 'campaign', 'output'):
        parser.add_argument('--'+key, type=Path, required=True)
    parser.add_argument('--case', choices=sorted(BENCHMARKS), nargs='+', required=True)
    args = parser.parse_args()
    binary, mpi, campaign, output = (p.resolve() for p in (args.binary, args.mpiexec, args.campaign, args.output))
    manifest = json.loads((campaign/'campaign.json').read_text())
    options = dict(ASTR_GPU_BENCHMARK_NO_FIELD_IO='1', ASTR_GPU_HALO_TRANSPORT='pinned',
                   ASTR_GPU_COMPACT_TRANSPORT='pinned', ASTR_GPU_SYNC_MODE='dependency',
                   ASTR_GPU_COMPACT_SYNC='dependency', ASTR_TGV_COMPLETE_STATS_INTERVAL='0',
                   ASTR_BENCHMARK_WALL_WINDOW='5,10', OMP_NUM_THREADS='1',
                   OMPI_MCA_pml='ob1', OMPI_MCA_btl='self,vader,tcp', OMPI_MCA_osc='pt2pt',
                   OMPI_MCA_coll='^cuda,hcoll,ucc', OMPI_MCA_opal_cuda_support='0')
    env = {k: v for k, v in os.environ.items() if not k.startswith(('ASTR_', 'OMPI_MCA_'))} | options
    output.mkdir(parents=True, exist_ok=False)
    report = dict(binary=str(binary), sha256=digest(binary), dt=manifest['fixed_dt'], warmup=5, timed=10,
                  cpu=subprocess.check_output(['lscpu'], text=True),
                  gpu=subprocess.check_output(['nvidia-smi', '--query-gpu=index,name,pci.bus_id',
                                               '--format=csv,noheader'], text=True),
                  environment=options, cases={})
    for case in args.case:
        source = {b: campaign/'timing'/f'{case}-{b}' for b in LAYOUTS}
        inputs = {b: next(row['input_sha256'] for row in manifest['cases']
                          if row['path'] == f'timing/{case}-{b}') for b in LAYOUTS}
        cpu_case = (source['cpu']/'datin/input.case').read_text()
        assert cpu_case.replace('use_gpu = .false.', 'use_gpu = .true.') == (source['gpu']/'datin/input.case').read_text()
        assert all(inputs['cpu'][f] == inputs['gpu'][f] for f in ('input.run', 'input.output'))
        runs = {b: [] for b in LAYOUTS}
        report['cases'][case] = stats = dict(runs=runs)
        for r, order in enumerate((('cpu', 'gpu'), ('gpu', 'cpu'), ('cpu', 'gpu')), 1):
            for b in order:
                directory = output/case/f'{b}-r{r}'
                print('start', case, directory.name, flush=True)
                result = timing_case(source[b], directory, inputs[b], binary, mpi, env, b, manifest['fixed_dt'])
                runs[b].append(result)
                (output/'report.json').write_text(json.dumps(report, indent=2)+'\n')
                print(case, directory.name, f'{result["seconds_per_step"]:.6f} s/step', flush=True)
        windows = {b: [r['seconds_per_step'] for r in rows] for b, rows in runs.items()}
        means = {b: statistics.mean(t) for b, t in windows.items()}
        stats.update(mean_seconds_per_step=means, stddev_seconds_per_step={b: statistics.stdev(t) for b,t in windows.items()},
                     speedup=means['cpu']/means['gpu'])
        (output/'report.json').write_text(json.dumps(report, indent=2)+'\n')
        print(case, means, 'speedup', stats['speedup'], flush=True)


if __name__ == '__main__':
    main()
