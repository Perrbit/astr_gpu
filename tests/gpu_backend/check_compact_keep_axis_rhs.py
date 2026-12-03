"""Check per-axis compact KEEP against two-point fluxes on the saved GPU state."""

import argparse
import json
from pathlib import Path

import h5py
import numpy as np

from run_cpp_tgv_gate import compare
from run_keep_w1_mpi_gate import assemble


def derivative_matrix(n, periodic):
    left = np.eye(n)
    right = np.zeros((n, n))
    for row in range(n):
        if not periodic and row in (0, n-1):
            side = 1 if row == 0 else -1
            left[row, row+side] = 2
            right[row, row+side] = 2*side
            right[row, row+2*side] = .5*side
            right[row, row] = -2.5*side
        elif not periodic and row in (1, n-2):
            left[row, row-1] = left[row, row+1] = .25
            right[row, row-1], right[row, row+1] = -.75, .75
        else:
            left[row, (row-1) % n] = left[row, (row+1) % n] = 1/3
            for offset, coefficient in ((1, 7/9), (2, 1/36)):
                right[row, (row-offset) % n] = -coefficient
                right[row, (row+offset) % n] = coefficient
    return np.linalg.solve(left, right)


def flux_divergence(primitive, area, axis, periodic):
    rho, velocity, pressure, metric = (
        np.moveaxis(field, axis, 0)
        for field in (primitive[..., 0], primitive[..., 1:4], primitive[..., 4], area)
    )
    v_l, v_r = velocity[:, None], velocity[None, :]
    p_l, p_r = pressure[:, None], pressure[None, :]
    v = (v_l+v_r)/2
    g = (metric[:, None]+metric[None, :])/2
    mass = (rho[:, None]+rho[None, :])/2*np.sum(v*g, axis=-1)
    momentum = mass[..., None]*v+((p_l+p_r)/2)[..., None]*g
    internal = pressure/(rho*.4)
    energy = mass*((internal[:, None]+internal[None, :])/2+np.sum(v_l*v_r, axis=-1)/2)
    energy += np.sum((v_l*p_r[..., None]+v_r*p_l[..., None])*g, axis=-1)/2
    flux = np.concatenate((mass[..., None], momentum, energy[..., None]), axis=-1)
    matrix = derivative_matrix(len(rho), periodic)
    return np.moveaxis(-2*np.einsum('ij,ij...c->i...c', matrix, flux), 0, axis)


def check(case, periodic, stage):
    unique = tuple(slice(None, -1 if flag else None) for flag in periodic)
    active = tuple(slice(None) if flag else slice(1, -1) for flag in periodic)
    primitive = assemble(case, 'pre_rhs_primitives', stage)[unique]
    with h5py.File(case/'outdat/new/resources/geometry.h5') as grid:
        jacob = grid['q0004'][...].transpose(2, 1, 0)[unique]
        areas = [
            jacob[..., None]*np.stack([
                grid[f'q{5+axis+3*component:04}'][...].transpose(2, 1, 0)[unique]
                for component in range(3)
            ], axis=-1)
            for axis in range(3)
        ]
    through_previous = np.zeros((*jacob.shape, 5))
    evidence = {}
    for axis, name in enumerate('xyz'):
        through = assemble(case, f'keep_through{axis+1}', stage)[unique]
        expected = flux_divergence(primitive, areas[axis], axis, periodic[axis])
        evidence[name] = compare((through-through_previous)[active], expected[active])
        through_previous = through
    return evidence


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', type=Path)
    parser.add_argument('--periodic', choices=('xyz', 'xz'), required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    periodic = tuple(axis in args.periodic for axis in 'xyz')
    report = {rk: check(args.case, periodic, rk) for rk in (1, 2, 3)}
    with args.output.open('x') as f:
        json.dump(report, f, indent=2)
        f.write('\n')
    print('maximum directional scaled difference:', max(max(d) for r in report.values() for d in r.values()))


if __name__ == '__main__':
    main()
