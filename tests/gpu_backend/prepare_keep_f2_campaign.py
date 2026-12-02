"""Prepare review-only F2 science and timing inputs. Does not launch ASTR."""

import argparse
import hashlib
import json
from pathlib import Path

from run_cpp_tgv_gate import ROOT, namelist, prepare_case
from run_keep_f2_gate import CASES, numerics


GRID = 256
DT = 2.5e-4
LONG_STEPS = 80000
SCALAR_INTERVAL = 40
VOLUME_INTERVAL = 16000
CHECKPOINT_INTERVAL = 8000
WARMUP = 5
TIMED = 10
REPEATS = 3


def prepare(directory, scheme, case, gpu, science):
    steps = LONG_STEPS if science else WARMUP+TIMED
    prepare_case(directory, ROOT/'examples/Taylor_Green_Vortex/datin', gpu, True, False,
                 grid=GRID, steps=steps, dt=DT, numerics=numerics(scheme,case),
                 physics=dict(reynolds=1600., mach=.1, diffterm=True),
                 case_options=dict(ltimrpt=False))
    datin = directory/'datin'
    (datin/'input.run').write_text(namelist(dict(
        run_control=dict(max_steps=steps),
        timestep=dict(mode='fixed',fixed_dt=DT),
        logging=dict(list_steps=SCALAR_INTERVAL if science else 0),
        repair=dict(crashfix=False), statistics=dict(enabled=False))))
    (datin/'input.output').write_text(namelist(dict(
        output=dict(directory='outdat/new', exact_restart=science, host_budget_bytes=-1,
                    device_budget_bytes=-1, device_reserve_bytes=0),
        checkpoint=dict(enabled=science, mode='steps', interval_steps=CHECKPOINT_INTERVAL if science else 0, keep=2),
        volume=dict(enabled=science, mode='steps', interval_steps=VOLUME_INTERVAL if science else 0,
                    initial_frame=science),
        slices=dict(enabled=False))))
    return {p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(datin.iterdir())}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    root = args.output.resolve()
    root.mkdir(parents=True,exist_ok=False)
    report = dict(status='review-only, not executed', intervals_xyz=[GRID]*3, reynolds=1600, mach=.1,
                  fixed_dt=DT, topology_candidate=[4,1,1], transport_not_frozen=True,
                  science=dict(complete_steps=LONG_STEPS,target_time=LONG_STEPS*DT,
                               scalar_interval_steps=SCALAR_INTERVAL, checkpoint_interval_steps=CHECKPOINT_INTERVAL,
                               checkpoints_kept=2, volume_steps=list(range(0,LONG_STEPS+1,VOLUME_INTERVAL))),
                  timing=dict(warmup_steps=WARMUP,timed_steps=TIMED,repeats=REPEATS), cases=[])
    for scheme in ('643e','643c'):
        for case in CASES:
            for science,gpu in ((True,True),(False,False),(False,True)):
                mode = 'science' if science else 'timing'
                backend = 'gpu' if gpu else 'cpu'
                name = f'{mode}/{scheme}-case{case}-{backend}'
                instrument = dict(ASTR_TGV_COMPLETE_STATS_INTERVAL=str(SCALAR_INTERVAL if science else 0))
                instrument['ASTR_BENCHMARK_WALL_WINDOW'] = '' if science else f'{WARMUP},{TIMED}'
                hashes = prepare(root/name,scheme,case,gpu,science)
                report['cases'].append(dict(path=name,format=scheme,case=case,backend=backend,
                                             purpose=mode,environment=instrument,input_sha256=hashes))
    (root/'campaign.json').write_text(json.dumps(report,indent=2)+'\n')


if __name__=='__main__':
    main()
