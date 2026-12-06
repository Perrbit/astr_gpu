#!/usr/bin/env python3
"""Pressure equilibrium and grid refinement for frozen periodic mixture contacts."""

import argparse
import json
from pathlib import Path
import subprocess

import numpy as np

from run_single_temperature_thermochemistry import load_phase


LENGTH, DURATION, PRESSURE, VELOCITY = .02, 4.e-6, 101325., 70.


def profile(gas, x, variant, trace_fraction=.001):
    states = np.empty((len(x), 5 + gas.n_species))
    gas.TPX = 900., PRESSURE, "H2:2,O2:1,N2:3.76"
    left = (1.-trace_fraction) * gas.Y + trace_fraction / gas.n_species
    gas.TPX = 900., PRESSURE, "H2O:2,N2:3.76"
    right = (1.-trace_fraction) * gas.Y + trace_fraction / gas.n_species
    if variant.endswith("jump"):
        blend = (x % LENGTH >= LENGTH / 2).astype(float)
    else:
        blend = .5 + .4 * np.sin(2. * np.pi * x / LENGTH)
    if variant.startswith("isothermal"):
        t = np.full_like(x, 900.)
    else:
        t = 650. + (550. if variant == "jump" else 280.) * blend
    for i, w in enumerate(blend):
        gas.TPY = t[i], PRESSURE, left * (1. - w) + right * w
        rho = gas.density
        states[i] = np.r_[rho, rho * VELOCITY, 0., 0., rho * (gas.int_energy_mass + .5 * VELOCITY**2), rho * gas.Y]
    return states


def mixing_envelope(gas, endpoints):
    pressures = []
    for blend in np.linspace(0., 1., 201):
        q = endpoints[0] * (1. - blend) + endpoints[1] * blend
        rho, energy = q[0], q[4] / q[0] - .5 * VELOCITY**2
        gas.UVY = energy, 1. / rho, q[5:] / rho
        pressures.append(gas.P / PRESSURE - 1.)
    return [float(min(pressures)), float(max(pressures))]


def isothermal_energy_defect(gas, field):
    n = 5 + gas.n_species
    gas.TP = 900., PRESSURE
    species_energy = gas.partial_molar_int_energies / gas.molecular_weights
    rho = field[:, 0]
    energy = field[:, 4] / rho - .5 * np.sum((field[:, 1:4] / rho[:, None])**2, axis=1)
    composition = field[:, 5:n] / rho[:, None]
    frozen_temperature_energy = composition @ species_energy
    reference_pressure = np.empty_like(rho)
    for i in range(len(rho)):
        lo, hi = gas.min_temp, gas.max_temp
        for _ in range(52):
            midpoint = .5 * (lo + hi)
            gas.TDY = midpoint, rho[i], composition[i]
            if gas.int_energy_mass < energy[i]:
                lo = midpoint
            else:
                hi = midpoint
        gas.TDY = .5 * (lo + hi), rho[i], composition[i]
        reference_pressure[i] = gas.P
    normalized = np.abs(reference_pressure - field[:, n]) / PRESSURE
    assert np.max(normalized) <= 2.e-10, "Cantera pressure inversion disagrees with the GPU"
    return dict(energy_defect_at_900K_J_kg=float(np.max(np.abs(energy - frozen_temperature_energy))),
                pressure_inversion_relative_linf=float(np.max(normalized)))


def errors(q, exact, initial, mass_weights, diffuse):
    n = initial.shape[1]
    rho, species, temperature = q[:, 0], q[:, 5:n], q[:, n + 1]
    assert np.isfinite(q).all() and np.all(rho > 0.) and np.all(temperature > 0.) and np.all(species >= 0.)
    np.testing.assert_allclose(rho, species.sum(axis=1), atol=0., rtol=128 * np.finfo(float).eps)
    total = np.sum(q[:, :n].astype(np.longdouble) - initial, axis=0)
    initial_norm = np.sum(np.abs(initial), axis=0)
    assert float(np.max(np.abs(total) / np.maximum(1., initial_norm))) <= 2.e-12
    y = species / rho[:, None]
    y_exact = exact[:, 5:] / exact[:, [0]]
    dp = (q[:, n] - PRESSURE) / PRESSURE
    variance = float(np.mean(np.sum((y - y.mean(axis=0))**2, axis=1)))
    return dict(scaled_conservation=float(np.max(np.abs(total) / np.maximum(1., initial_norm))),
                pressure_relative_linf=float(np.max(np.abs(dp))), pressure_relative_l2=float(np.sqrt(np.mean(dp**2))),
                axial_velocity_linf=float(np.max(np.abs(q[:, 1] / rho - VELOCITY))),
                comparison="variation_with_diffusion" if diffuse else "error_against_translation",
                y_l1=float(np.mean(np.abs(y - y_exact))),
                elemental_mass_abs=float(np.max(np.abs(mass_weights @ total[5:]))),
                composition_variance=variance)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("candidate", "mechanism", "manifest", "mpiexec", "output"):
        parser.add_argument(f"--{arg}", type=Path, required=True)
    parser.add_argument("--transport", choices=("pinned", "device"), default="pinned")
    args = parser.parse_args()
    data = json.loads(args.manifest.read_text())
    gas = load_phase(args.mechanism, data["data"]["phase"])
    mass_weights = np.array([[gas.n_atoms(s, e) * gas.atomic_weight(e) / gas.molecular_weights[s]
                              for s in range(gas.n_species)] for e in range(gas.n_elements)])
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    reports = []
    matrix = [(variant, 48, ranks, False)
              for variant in ("isothermal_zero_jump", "isothermal_jump") for ranks in (1, 2)]
    matrix += [(variant, nx, 1, False) for variant in ("isothermal", "thermal", "jump") for nx in (24, 48, 96)]
    matrix += [(variant, 48, 2, False) for variant in ("isothermal", "thermal", "jump")]
    matrix += [("thermal", 48, ranks, True) for ranks in (1, 2)]
    reference = {}
    for variant, nx, ranks, diffuse in matrix:
        name = f"{variant}_{nx}_np{ranks}_{'diffusive' if diffuse else 'euler'}"
        case = out / name
        case.mkdir()
        x = np.arange(nx) * LENGTH / nx
        trace = 0. if variant == "isothermal_zero_jump" else .001
        initial = profile(gas, x, variant, trace_fraction=trace)
        with (case / "input.bin").open("wb") as f:
            np.array([nx, nx], dtype="<i4").tofile(f)
            np.array([DURATION / nx, nx / LENGTH, 200., 200.], dtype="<f8").tofile(f)
            initial.astype("<f8").tofile(f)
        exe = [args.mpiexec.resolve(), "--bind-to", "none", "-n", str(ranks), args.candidate.resolve(),
               case / "input.bin", case / "final.bin", args.transport, "transport" if diffuse else "euler"]
        with (case / "run.log").open("w") as log:
            subprocess.run(exe, stdout=log, stderr=subprocess.STDOUT, check=True)
        field = np.fromfile(case / "final.bin", dtype="<f8").reshape(nx, initial.shape[1] + 2)
        if nx == 48:
            if ranks == 1:
                reference[variant, diffuse] = field
            else:
                np.testing.assert_array_equal(field, reference[variant, diffuse])
        exact = profile(gas, x - VELOCITY * DURATION, variant, trace_fraction=trace)
        report = dict(case=name, **errors(field, exact, initial, mass_weights, diffuse))
        if variant.endswith("jump"):
            report["convex_mixing_relative_pressure_range"] = mixing_envelope(gas, initial[[0, nx//2], :])
        if variant.startswith("isothermal"):
            report.update(isothermal_energy_defect(gas, field))
            report["temperature_error_K"] = float(np.max(np.abs(field[:, -1] - 900.)))
        if variant == "isothermal_zero_jump":
            absent = np.all(initial[:, 5:] == 0., axis=0)
            assert np.any(absent)
            assert np.all(field[:, 5:5+gas.n_species][:, absent] == 0.)
        print(json.dumps(report), flush=True)
        reports.append(report)
        (out / "report.json").write_text(json.dumps(reports, indent=2) + "\n")
        if not diffuse and variant.startswith("isothermal"):
            assert report["pressure_relative_linf"] <= 2.e-12, report
            assert report["axial_velocity_linf"] <= 2.e-9, report
            assert report["temperature_error_K"] <= 2.e-9, report


if __name__ == "__main__":
    main()
