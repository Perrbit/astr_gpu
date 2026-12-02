"""Compare kinetic-energy spectra of same-step nondimensional KEEP F2 fields."""

import argparse
import json
from pathlib import Path

import h5py
import numpy as np
from scipy import fft

from analyze_native_precision_tgv_spectra import (
    check_periodic_axes, read_periodic_checkpoint, shell_sum, spectral_grid, word_real,
)


def read_volume(segment, step):
    frame = segment/f'step{step:012d}'
    source = frame/'data.h5'
    if not (frame/'COMPLETE').is_file():
        raise ValueError(f'{frame}: volume frame was not published')
    with h5py.File(source) as f:
        meta = f['metadata'][:]
        if (f.attrs['phase'] != b'completed_step' or f.attrs['units'] != b'dimensionless' or
                meta[0] != 1 or meta[1] != step or meta[5] != 0 or
                f['density'].dtype.itemsize != 8):
            raise ValueError(f'{source}: expected nondimensional FP64 completed-step volume')
        selection = np.s_[:-1, :-1, :-1]
        density = f['density'][selection].transpose(2, 1, 0).copy()
        velocity = np.stack([f[f'velocity_{axis}'][selection].transpose(2, 1, 0) for axis in 'xyz'])
        time = word_real(meta[2], 8)
        dt = word_real(meta[3 if step else 4], 8)
    geometry = segment.parent/'resources/data.h5'
    with h5py.File(geometry) as f:
        x = f['coordinates']
        check_periodic_axes((x[0,0,:,0], x[0,:,0,1], x[:,0,0,2]), density.shape, geometry)
    if not np.isfinite(density).all() or np.any(density<=0) or not np.isfinite(velocity).all():
        raise ValueError(f'{source}: invalid density or velocity')
    return density, velocity, dict(source=str(source), geometry=str(geometry), source_bytes=source.stat().st_size,
                                   step=step, precision_bytes=8, native_time=time, native_dt=dt,
                                   shape_xyz=list(density.shape))


def kinetic_spectra(density, velocity, workers):
    n = density.shape[0]
    bins, weights, _ = spectral_grid(density.shape)
    power = np.zeros(bins.shape)
    sqrt_density = np.sqrt(density)
    for component in velocity:
        amplitude = fft.rfftn(sqrt_density*component, norm='forward', workers=workers)
        power += .5*np.abs(amplitude)**2
    shell = shell_sum(power, bins, weights)
    power *= weights
    mode = np.arange(n)
    folded = np.minimum(mode, n-mode)
    directional = np.array([
        np.bincount(folded, weights=power.sum(axis=(1, 2))),
        np.bincount(folded, weights=power.sum(axis=(0, 2))),
        power.sum(axis=(0, 1)),
    ])
    physical = .5*sum(np.mean(density*component**2) for component in velocity)
    errors = np.abs(np.append(directional.sum(axis=1), shell.sum())-physical)
    if max(errors) > 1e-12*max(1., physical):
        raise ValueError(f'Parseval errors for x/y/z/shell: {errors}')
    return directional, shell, float(physical), errors.tolist()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--step', required=True, type=int)
    parser.add_argument('--fixed-dt', required=True, type=float)
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--workers', type=int, default=4)
    parser.add_argument('--input-kind', choices=('checkpoint', 'volume'), default='checkpoint')
    parser.add_argument('roots', type=Path, nargs='+', help='output roots for checkpoints or fields/segment paths for volume')
    args = parser.parse_args()
    if args.step < 0 or (args.step == 0 and args.input_kind == 'checkpoint') or not np.isfinite(args.fixed_dt) or args.fixed_dt <= 0:
        parser.error('specify a positive step (initial step 0 only for volume) and positive fixed step size')

    # Allow FP64 accumulation of the clock, not interpolation between steps.
    eps = np.finfo(np.float64).eps
    nominal = args.step*args.fixed_dt
    clock_atol = 4*eps*args.step*nominal
    report = dict(step=args.step, nominal_time=nominal, input_kind=args.input_kind,
                  phase='initial state or complete RK step, no field interpolation',
                  normalization='positive |k_axis| and unit-width radial shell sums of '
                                '0.5*sum(|FFT_forward(sqrt(rho)*u_i)|^2), including k=0',
                  cases=[])
    reference_shape = None
    args.output.mkdir(parents=True, exist_ok=False)
    read = read_volume if args.input_kind == 'volume' else read_periodic_checkpoint
    for index, root in enumerate(args.roots, start=1):
        density, velocity, identity = read(root.resolve(), args.step)
        if (identity['precision_bytes'] != 8 or identity['native_dt'] != args.fixed_dt or
                not np.isclose(identity['native_time'], nominal, rtol=0., atol=clock_atol)):
            raise ValueError(f'Expected FP64 fixed-step complete state at t={nominal}: {identity}')
        shape = identity['shape_xyz']
        if reference_shape is None:
            reference_shape = shape
        if shape != reference_shape:
            raise ValueError(f'{root}: expected common grid {reference_shape}, found {shape}')
        directional, shell, energy, errors = kinetic_spectra(density, velocity, args.workers)
        key = f'{index:02d}_step{args.step:012d}'
        np.savetxt(args.output/f'{key}_1d.csv',
                   np.column_stack((np.arange(directional.shape[1]), directional.T)),
                   delimiter=',', header='abs_k,E_x,E_y,E_z', comments='')
        np.savetxt(args.output/f'{key}_shell.csv', np.column_stack((np.arange(len(shell)), shell)),
                   delimiter=',', header='k,E_shell', comments='')
        report['cases'].append(dict(identity, key=key, kinetic_energy=energy,
                                    parseval_absolute_errors_xyz_shell=errors))
    (args.output/'report.json').write_text(json.dumps(report, indent=2)+'\n')


if __name__ == '__main__':
    main()
