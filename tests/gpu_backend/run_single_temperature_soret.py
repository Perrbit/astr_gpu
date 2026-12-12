#!/usr/bin/env python3
"""Compare production Soret fluxes and frozen-chemistry SSP-RK transport to Cantera."""

import argparse
import json
from pathlib import Path
import re
import subprocess

import numpy as np

from run_single_temperature_thermochemistry import load_phase


def derivative(field, dx):
    return sum(weight * (np.roll(field, -offset, axis=0) - np.roll(field, offset, axis=0))
               for offset, weight in enumerate((.75, -.15, 1./60.), 1)) / dx


def scaled_error(actual, expected):
    return float(np.max(abs(actual - expected)) / np.max(abs(expected)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("mechanism", "manifest", "mpiexec", "candidate", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    args = parser.parse_args()
    manifest = json.loads(args.manifest.read_text())["data"]
    gas = load_phase(args.mechanism, manifest["phase"])
    assert "soret_pairs" in manifest and gas.species_names == manifest["species"]
    nx, dx = 48, .002/48
    ns, nq = gas.n_species, gas.n_species+5
    args.output.mkdir(parents=True, exist_ok=False)
    out = args.output.resolve()

    def states(sign, composition="H:0.002,H2:0.028,H2O:0.04,O2:0.2,N2:0.73"):
        t = 900. + sign*120.*np.sin(2.*np.pi*np.arange(nx)/nx)
        grad_log_t = derivative(t, dx)/t
        initial, j, h = [], [], []
        for tt, gradient in zip(t, grad_log_t):
            gas.TPY = tt, 101325., composition
            rho = gas.density
            initial.append(np.r_[rho, 0., 0., 0., rho*gas.int_energy_mass, rho*gas.Y])
            j.append(-gas.thermal_diff_coeffs*gradient)
            h.append(gas.partial_molar_enthalpies / gas.molecular_weights)
        return np.array(initial), np.array(j), np.array(h)

    def run(name, initial, mode, dt=1.e-9, ranks=1):
        case = out / name
        case.mkdir()
        with (case / "input.bin").open("wb") as f:
            np.array([nx, 1], dtype="<i4").tofile(f)
            np.array([dt, 1./dx, 1./dx, 1./dx], dtype="<f8").tofile(f)
            initial.astype("<f8").tofile(f)
        with (case / "run.log").open("w") as f:
            subprocess.run([args.mpiexec.resolve(), "--bind-to", "none", "-n", str(ranks),
                            args.candidate.resolve(), case / "input.bin", case / "output.bin", "device", mode],
                           stdout=f, stderr=subprocess.STDOUT, check=True)
        return np.fromfile(case / "output.bin", dtype="<f8").reshape(nx, -1)

    nodal = []
    for sign in (1, -1):
        initial, ref, h = states(sign)
        on = run(f"flux_on_{sign}", initial, "soret-flux")[:, nq+2:]
        off = run(f"flux_off_{sign}", initial, "diffusion-flux")[:, nq+2:]
        j = on[:, 5:] - off[:, 5:]
        carried = on[:, 4] - off[:, 4]
        meaningful = abs(ref) > 1.e-6*np.max(abs(ref))
        np.testing.assert_array_equal(np.sign(j[meaningful]), np.sign(ref[meaningful]))
        result = dict(gradient_sign=sign, flux_scaled=scaled_error(j, ref),
                      enthalpy_scaled=scaled_error(carried, (ref*h).sum(axis=1)),
                      closure_scaled=float(np.max(abs(j.sum(axis=1)))/np.max(abs(ref))))
        assert max(result[k] for k in ("flux_scaled", "enthalpy_scaled", "closure_scaled")) <= 5.e-10, result
        nodal.append((j, result))
    h_species = [gas.species_index(s) for s in ("H2", "H")]
    reversed_error = scaled_error(nodal[1][0][0, h_species], -nodal[0][0][0, h_species])
    assert reversed_error <= 5.e-10

    initial, _, _ = states(1, np.arange(1, ns+1, dtype=float))
    run("active_limiter", initial, "soret-limit")
    log = (out/"active_limiter/run.log").read_text()
    rejected, limited, valid, weight, species, enthalpy, closure = map(float,
        re.search(r"ASTR_TEST_SORET_LIMIT \S+ ([^\n]+)", log)[1].split())
    limiter = dict(weight=weight, scaled_species_defect=species, scaled_enthalpy_defect=enthalpy,
                   scaled_mass_closure=closure)
    assert rejected == limited == valid == 1. and 0. < weight < 1., limiter
    assert max(species, enthalpy, closure) <= 128*np.finfo(float).eps, limiter

    initial, ref, h = states(1)
    slopes = []
    for level, dt in enumerate((2.e-9, 1.e-9)):
        off = run(f"rk_off_{level}", initial, "transport", dt)[:, :nq]
        on = run(f"rk_on_{level}", initial, "soret-transport", dt)[:, :nq]
        slopes.append((on-off)/dt)
        for q in (on, off):
            assert np.isfinite(q).all() and np.min(q[:, 5:]) >= 0.
            np.testing.assert_allclose(q[:, 5:].sum(axis=1), q[:, 0], rtol=128*np.finfo(float).eps)
            np.testing.assert_allclose(q.sum(axis=0), initial.sum(axis=0), rtol=1.e-12, atol=1.e-10)
    rhs = 2.*slopes[1]-slopes[0]
    species_rhs = -derivative(ref, dx)
    energy_rhs = -derivative((ref*h).sum(axis=1), dx)
    rhs_error = scaled_error(rhs[:, 5:], species_rhs)
    energy_error = scaled_error(rhs[:, 4], energy_rhs)
    assert rhs_error <= 2.e-5 and energy_error <= 2.e-5, (rhs_error, energy_error)
    for i in h_species:
        relevant = abs(species_rhs[:, i]) > .02*np.max(abs(species_rhs[:, i]))
        np.testing.assert_array_equal(np.sign(rhs[relevant, 5+i]), np.sign(species_rhs[relevant, i]))
    two = run("rk_soret_device_np2", initial, "soret-transport", 1.e-9, ranks=2)
    np.testing.assert_array_equal(two, np.fromfile(out/"rk_on_1/output.bin", dtype="<f8").reshape(nx, -1))

    report = dict(nodal=[r for _, r in nodal], reversal_H2_H_scaled=reversed_error, active_limiter=limiter,
                  rhs_species_scaled=rhs_error, rhs_energy_scaled=energy_error, device_np1_np2_equal=True)
    (out / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
