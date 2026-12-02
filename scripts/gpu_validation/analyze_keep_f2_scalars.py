"""Analyze complete-step TGV scalar histories without extrapolating the DLR reference."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


MARKER = 'ASTR_TGV_COMPLETE_STATS '
REFERENCE = Path(__file__).resolve().parents[2]/'documents/reference_data/tgv/spectral_Re1600_512.gdiag'


def history(path, interval, final_step, fixed_dt):
    with path.open() as stream:
        rows = [line.split()[1:] for line in stream if line.startswith(MARKER)]
    steps = np.array([int(row[0]) for row in rows], dtype=np.int64)
    np.testing.assert_array_equal(steps, np.arange(0, final_step+1, interval))
    t, kinetic, enstrophy, viscous = np.asarray([row[1:] for row in rows], dtype=float).T
    if not np.isfinite((t, kinetic, enstrophy, viscous)).all() or np.any(np.diff(t)<=0):
        raise ValueError(f'{path}: nonfinite data or nonmonotone time')
    np.testing.assert_allclose(t, steps*fixed_dt, rtol=0.,
                               atol=4*np.finfo(float).eps*final_step**2*fixed_dt)
    decay = -np.gradient(kinetic, t, edge_order=2)
    return steps, t, kinetic, enstrophy, viscous, decay


def peak(time, data):
    index = int(np.argmax(data))
    return dict(time=float(time[index]), value=float(data[index]))


def compare_to_dlr(time, values, reference):
    mask = (reference[:, 0]>=time[0]) & (reference[:, 0]<=time[-1])
    matched = reference[mask]
    comparison = np.stack([np.interp(matched[:, 0], time, v) for v in values], axis=-1)
    return np.column_stack((matched, comparison, comparison-matched[:, 1:]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--interval', type=int, required=True)
    parser.add_argument('--final-step', type=int, required=True)
    parser.add_argument('--fixed-dt', type=float, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('logs', type=Path, nargs='+')
    args = parser.parse_args()
    if (args.interval<=0 or args.final_step<2*args.interval or args.final_step%args.interval or
            not np.isfinite(args.fixed_dt) or args.fixed_dt<=0):
        parser.error('need at least three fixed-step samples including step 0 and the final step')
    reference = np.loadtxt(REFERENCE)
    report = dict(phase='initial state and completed RK steps',
                  kinetic='density-weighted volume average divided by rho0*U0^2',
                  enstrophy='density-weighted volume average of half vorticity squared divided by rho0*(U0/L0)^2',
                  decay='-dK/dt, second-order centered interior and one-sided endpoints',
                  reference=str(REFERENCE), reference_sha256=hashlib.sha256(REFERENCE.read_bytes()).hexdigest(),
                  cases=[])
    args.output.mkdir(parents=True, exist_ok=False)
    for index, path in enumerate(args.logs, start=1):
        steps, t, kinetic, enstrophy, viscous, decay = history(path, args.interval, args.final_step, args.fixed_dt)
        matched = compare_to_dlr(t, (kinetic, decay, enstrophy), reference)
        if len(matched)==0:
            raise ValueError(f'{path}: no overlap with DLR times')
        key = f'{index:02d}'
        np.savetxt(args.output/f'{key}_history.csv', np.column_stack((steps,t,kinetic,enstrophy,viscous,decay)),
                   fmt=['%d']+['%.16e']*5, delimiter=',', comments='',
                   header='complete_step,time,K,enstrophy,viscous_dissipation,minus_dK_dt')
        np.savetxt(args.output/f'{key}_dlr.csv', matched, delimiter=',', comments='',
                   header='time,DLR_K,DLR_minus_dK_dt,DLR_enstrophy,ASTR_K,ASTR_minus_dK_dt,ASTR_enstrophy,'
                          'delta_K,delta_minus_dK_dt,delta_enstrophy')
        report['cases'].append(dict(log=str(path.resolve()), key=key, samples=len(t),
                                    enstrophy_peak=peak(t,enstrophy), decay_peak=peak(t,decay),
                                    viscous_peak=peak(t,viscous),
                                    dlr_range=[float(matched[0,0]),float(matched[-1,0])],
                                    dlr_max_absolute_difference=np.max(abs(matched[:,-3:]),axis=0).tolist()))
    (args.output/'report.json').write_text(json.dumps(report,indent=2)+'\n')


if __name__=='__main__':
    main()
