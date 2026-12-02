"""Reduce completed-step channel wall moments on a common statistical window."""

import argparse
import json
from pathlib import Path

import numpy as np


# Each input row is an x-z mean at one physical side and completed step.
COLUMNS = ('step', 'time', 'side', 'tau_wall', 'heat_into_wall', 'rho_wall', 'mu_wall',
           'v_first', 'v2_first', 'rho_first', 'rho_v_first', 'rho_v2_first', 'distance_1', 'distance_5')
METRICS = ('Cf', 'heat_into_wall', 'reynolds_vv', 'favre_vv', 'yplus_1', 'yplus_5',
           'u_tau', 'tau22_over_tau_wall')
DTYPE = [(n, 'i8' if n in ('step', 'side') else 'f8') for n in COLUMNS]


def read_wall_log(stream):
    marker = 'ASTR_CHANNEL_COMPLETE_STATS '
    return np.loadtxt((line[len(marker):] for line in stream if line.startswith(marker)), dtype=DTYPE, ndmin=1)


def checkpoint_wall_moments(q, y, gamma, mach, reynolds, prandtl, sutherland_ratio):
    """Independent wall-moment check on a nodal x-z periodic tensor grid.

    Uses a physical-coordinate quadratic through the wall and two inner nodes.
    This diagnostic is not the solver's wall-traction controller.
    """
    if q.shape[1]!=len(y) or len(y)<11 or not np.all(np.diff(y)>0):
        raise ValueError('expected increasing tensor y with five interior nodes per wall')
    result = []
    for side in (0,1):
        s = slice(None) if side==0 else slice(None,None,-1)
        d = np.abs(y[s][:6]-y[s][0])
        qwall = q[:-1,s,:-1,:][:,:3]
        rho = qwall[...,0]
        if not np.isfinite(qwall).all() or np.any(rho<=0):
            raise ValueError('invalid near-wall conservative state')
        velocity = qwall[...,1:4]/rho[...,None]
        temperature = gamma*(gamma-1)*mach**2*(qwall[...,4]/rho-.5*np.sum(velocity**2,axis=-1))
        if not np.isfinite(temperature).all() or np.any(temperature<=0):
            raise ValueError('nonfinite or nonpositive near-wall temperature')
        tw = temperature[:,0]
        mu = tw**1.5*(1+sutherland_ratio)/(tw+sutherland_ratio)/reynolds
        d1,d2 = d[1:3]
        weight = np.array([-(d1+d2)/(d1*d2), d2/(d1*(d2-d1)), -d1/(d2*(d2-d1))])
        tau = mu*np.einsum('j,ijk->ik',weight,velocity[...,0])
        heat = mu/(prandtl*(gamma-1)*mach**2)*np.einsum('j,ijk->ik',weight,temperature)
        v1 = velocity[:,1,:,1]
        r1 = rho[:,1]
        result.append([float(np.mean(v)) for v in
                       (tau,heat,rho[:,0],mu,v1,v1**2,r1,r1*v1,r1*v1**2)]+[float(d[1]),float(d[5])])
    return np.array(result)


def metrics(averages, rho_bulk, speed_bulk, cp_tw=None):
    tau, heat, rho_w, mu_w, v, v2, rho, rho_v, rho_v2, d1, d5 = averages
    if min(rho_w, mu_w, rho) <= 0 or not 0 < d1 < d5:
        raise ValueError('invalid mean density, viscosity, or wall distances')
    # Do not manufacture a wall scale by taking abs(tau) when net traction reverses.
    u_tau = np.sqrt(tau/rho_w) if tau > 0 else np.nan
    yscale = rho_w*u_tau/mu_w
    favre = rho_v2/rho-(rho_v/rho)**2
    result = [2*tau/(rho_bulk*speed_bulk**2), heat, v2-v**2, favre, d1*yscale, d5*yscale,
              u_tau, rho*favre/tau if tau > 0 else np.nan]
    if cp_tw is not None:
        result.append(-heat/(rho_w*cp_tw*u_tau))
    return np.array(result)


def reduce_wall(rows, first, last, block_steps, rho_bulk, speed_bulk, cp_tw=None):
    selected = np.sort(rows[(rows['step'] >= first) & (rows['step'] <= last)], order='step')
    steps = selected['step']
    if len(steps)<2 or steps[0]!=first or steps[-1]!=last:
        raise ValueError('missing common window endpoints')
    stride = int(steps[1]-steps[0])
    if stride<=0 or block_steps%stride or not np.array_equal(steps, np.arange(first, last+1, stride)):
        raise ValueError('expected unique regular-step samples spanning every block boundary')
    t = selected['time']
    values = np.column_stack([selected[name] for name in COLUMNS[3:]])
    if not np.isfinite(values).all() or not np.isfinite(t).all() or np.any(np.diff(t)<=0):
        raise ValueError('nonfinite state moments or nonmonotone time')
    duration_step = (t[-1]-t[0])/(len(t)-1)
    if np.max(abs(np.diff(t)-duration_step)) > 16*np.finfo(float).eps*max(abs(t)):
        raise ValueError('F3 sampling requires a fixed physical interval')

    width = block_steps//stride
    block_count = (last-first)//block_steps
    boundaries = t[::width]
    duration = np.diff(boundaries)
    dt = np.diff(t)[:, None]
    segment_integrals = (.5*dt*(values[:-1]+values[1:])).reshape(block_count, width, -1).sum(axis=1)
    block_values = np.array([metrics(integral/length, rho_bulk, speed_bulk, cp_tw)
                             for integral, length in zip(segment_integrals, duration)])
    total = segment_integrals.sum(axis=0)
    covered = t[-1]-t[0]
    mean = total/covered
    estimate = metrics(mean, rho_bulk, speed_bulk, cp_tw)
    leaveout = np.array([metrics((total-integral)/(covered-length), rho_bulk, speed_bulk, cp_tw)
                         for integral, length in zip(segment_integrals, duration)])
    jackknife = np.sqrt((block_count-1)/block_count*np.sum((leaveout-leaveout.mean(axis=0))**2, axis=0))
    return t, dict(samples=len(t), start_time=float(t[0]), end_time=float(t[-1]), duration=float(covered),
                   mean_raw_moments=dict(zip(COLUMNS[3:],mean.tolist())),
                   estimate=metric_dict(estimate), block_jackknife_standard_error=metric_dict(jackknife),
                   blocks=[dict(start_time=float(boundaries[i]), end_time=float(boundaries[i+1]),
                                **metric_dict(row)) for i, row in enumerate(block_values)])


def metric_dict(values):
    return {name: float(value) if np.isfinite(value) else None for name,value in zip(METRICS+('Bq',),values)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('history', type=Path)
    parser.add_argument('--input-kind', choices=('csv', 'log'), default='csv')
    parser.add_argument('--first-step', type=int, required=True)
    parser.add_argument('--last-step', type=int, required=True)
    parser.add_argument('--block-steps', type=int, required=True)
    parser.add_argument('--rho-bulk', type=float, required=True)
    parser.add_argument('--speed-bulk', type=float, required=True)
    parser.add_argument('--cp-tw', type=float, help='c_p T_wall in the output velocity-squared units; enables Bq')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    length = args.last_step-args.first_step
    if args.block_steps<=0 or length<2*args.block_steps or length%args.block_steps:
        parser.error('window must contain at least two complete equal-step blocks')
    if not np.isfinite([args.rho_bulk, args.speed_bulk]).all() or min(args.rho_bulk, args.speed_bulk)<=0:
        parser.error('provide positive frozen bulk normalization')
    if args.cp_tw is not None and (not np.isfinite(args.cp_tw) or args.cp_tw<=0):
        parser.error('c_p T_wall must be positive and finite')
    path = args.history.resolve()
    with path.open() as stream:
        if args.input_kind == 'log':
            rows = read_wall_log(stream)
        else:
            if tuple(stream.readline().strip().split(',')) != COLUMNS:
                raise ValueError(f'{path}: expected wall-moment column schema')
            rows = np.loadtxt(stream, delimiter=',', dtype=DTYPE, ndmin=1)
    if set(rows['side']) != {0,1}:
        raise ValueError('expected separate lower (0) and upper (1) walls')
    report = dict(source=str(path), first_step=args.first_step, last_step=args.last_step,
                  block_steps=args.block_steps, rho_bulk=args.rho_bulk, speed_bulk=args.speed_bulk, cp_tw=args.cp_tw,
                  method='trapezoidal space-time raw moments; delete-one-block jackknife; check block sensitivity',
                  heat_sign='positive into wall; source units retained',
                  yplus='mean wall density/viscosity and positive mean inward shear; null if nonpositive shear',
                  tau22='mean first-node density times Favre variance, divided by mean wall shear',
                  Bq='negative of mean into-wall heat divided by mean wall density * c_p T_wall * u_tau')
    times, walls = [], []
    for side in (0,1):
        t, wall = reduce_wall(rows[rows['side']==side], args.first_step, args.last_step, args.block_steps,
                              args.rho_bulk, args.speed_bulk, args.cp_tw)
        times.append(t)
        walls.append(wall)
    np.testing.assert_array_equal(*times)
    report['walls'] = dict(lower=walls[0], upper=walls[1])
    with args.output.open('x') as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write('\n')


if __name__ == '__main__':
    main()
