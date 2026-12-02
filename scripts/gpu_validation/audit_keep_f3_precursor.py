"""Inspect an ASTR structured grid and ninit=3 primitive field without modifying either."""

import argparse
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np


FIELDS = ('ro', 'u1', 'u2', 'u3', 't')


def sha256(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def audit(grid_path, field_path, intervals):
    nx, ny, nz = intervals
    shape = (nz+1, ny+1, nx+1)
    with h5py.File(grid_path, 'r') as grid, h5py.File(field_path, 'r') as field:
        for f, keys in ((grid, 'xyz'), (field, FIELDS)):
            for key in keys:
                if f[key].shape != shape:
                    raise ValueError(f'{f.filename}:{key} has shape {f[key].shape}; expected z,y,x={shape}')
        x, y, z = grid['x'][0, 0, :], grid['y'][0, :, 0], grid['z'][:, 0, 0]
        for axis in (x, y, z):
            if not np.isfinite(axis).all() or np.any(np.diff(axis) <= 0):
                raise ValueError('Grid axes must be finite and strictly increasing')

        bounds = {key: [np.inf, -np.inf] for key in FIELDS}
        seam_x = dict.fromkeys(FIELDS, 0.0)
        density_sum, momentum_sum = np.zeros(ny+1), np.zeros(ny+1)
        wall_speed = np.zeros((2, 3))
        wall_temperature = [[np.inf, -np.inf], [np.inf, -np.inf]]
        for start in range(0, nz+1, 8):
            block = slice(start, min(start+8, nz+1))
            for key, expected in zip('xyz', (x[None, None, :], y[None, :, None], z[block, None, None])):
                if not np.all(grid[key][block] == expected):
                    raise ValueError(f'{key} is not separable on this tensor grid')
            values = {key: np.asarray(field[key][block], dtype=np.float64) for key in FIELDS}
            for key, data in values.items():
                if not np.isfinite(data).all() or (key in ('ro', 't') and np.any(data <= 0)):
                    raise ValueError(f'{key} is invalid in z nodes [{start},{block.stop})')
                bounds[key][0] = min(bounds[key][0], float(data.min()))
                bounds[key][1] = max(bounds[key][1], float(data.max()))
                seam_x[key] = max(seam_x[key], float(np.max(np.abs(data[:, :, 0]-data[:, :, -1]))))
            for side, j in enumerate((0, -1)):
                for c, key in enumerate(FIELDS[1:4]):
                    wall_speed[side, c] = max(wall_speed[side, c], np.max(np.abs(values[key][:, j, :])))
                temp = values['t'][:, j, :]
                wall_temperature[side][0] = min(wall_temperature[side][0], float(temp.min()))
                wall_temperature[side][1] = max(wall_temperature[side][1], float(temp.max()))

            # Match massfluxchan's unique x-z node ownership, retaining the upper periodic endpoints.
            owned_z = slice(1 if start == 0 else 0, None)
            rho = values['ro'][owned_z, :, 1:]
            density_sum += rho.sum(axis=(0, 2))
            momentum_sum += (rho*values['u1'][owned_z, :, 1:]).sum(axis=(0, 2))
        seam_z = {key: float(np.max(np.abs(np.asarray(field[key][0], np.float64)-
                                          np.asarray(field[key][-1], np.float64)))) for key in FIELDS}
        dtypes = {key: str(field[key].dtype) for key in FIELDS}
    rho_int, massflux = (float(np.trapezoid(total/(nx*nz), y)) for total in (density_sum, momentum_sum))
    height = float(y[-1]-y[0])
    return dict(field=str(field_path), field_sha256=sha256(field_path),
                grid=str(grid_path), grid_sha256=sha256(grid_path),
                intervals_xyz=intervals, field_dtypes=dtypes, field_ranges=bounds,
                extents_xyz=[[float(a[0]), float(a[-1])] for a in (x, y, z)],
                spacing_ranges_xyz=[[float(np.diff(a).min()), float(np.diff(a).max())] for a in (x, y, z)],
                periodic_max_abs=dict(x=seam_x, z=seam_z),
                wall_velocity_max_abs_xyz=wall_speed.tolist(), wall_temperature_ranges=wall_temperature,
                height=height, rho_b=rho_int/height, u_b=massflux/rho_int, massflux=massflux,
                phase_status='not verified: requires same-step provenance and drive state')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('grid', 'field', 'output'):
        parser.add_argument('--'+name, type=Path, required=True)
    parser.add_argument('--intervals', nargs=3, type=int, required=True, metavar=('NX', 'NY', 'NZ'))
    args = parser.parse_args()
    report = audit(args.grid.resolve(), args.field.resolve(), args.intervals)
    with args.output.open('x') as out:
        json.dump(report, out, indent=2)
        out.write('\n')


if __name__ == '__main__':
    main()
