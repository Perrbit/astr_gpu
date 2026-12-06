#!/usr/bin/env python3
"""Verify the resident single-temperature state, chemistry and periodic halos."""

import argparse
import json
from pathlib import Path
import subprocess

import cantera as ct
import numpy as np

from run_single_temperature_thermochemistry import load_phase


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("candidate", "mechanism", "manifest", "mpiexec", "output"):
        parser.add_argument(f"--{key}", type=Path, required=True)
    parser.add_argument("--mode", choices=("pinned", "device"), default="pinned")
    args = parser.parse_args()
    manifest = json.loads(args.manifest.read_text())
    gas = load_phase(args.mechanism, manifest["data"]["phase"])
    rows = []
    states = ((900., 101325., 20., "H2:2,O2:1,N2:3.76"),
              (1350., 101325., 25., "H2:2,O2:1,N2:3.76"),
              (1650., 2.e5, -2., "H2:2,O2:1,N2:3.76"),
              (950., 1.2e5, -11., "H2:1,O2:2,N2:3.76"),
              (1200., 1.4e5, 8., "H2:3,O2:1,N2:3.76"),
              (900., 101325., 20., "N2:1"))
    for t, pressure, u, composition in states:
        gas.TPX = t, pressure, composition
        velocity = np.array([u, -3., 13.])
        rho = gas.density
        q = np.r_[rho, rho * velocity, rho * (gas.int_energy_mass + .5 * (velocity @ velocity)), rho * gas.Y]
        reference = ct.IdealGasReactor(gas, clone=True)
        net = ct.ReactorNet([reference])
        net.rtol, net.atol = 1.e-12, 1.e-19
        net.advance(1.e-9)
        elements = np.array([[gas.n_atoms(s, e) * gas.atomic_weight(e) / gas.molecular_weights[s]
                              for s in range(gas.n_species)] for e in range(gas.n_elements)])
        rows.append(np.r_[q, t, pressure, reference.T, reference.phase.P, reference.phase.Y,
                          gas.sound_speed, reference.phase.sound_speed, gas.viscosity, gas.thermal_conductivity,
                          gas.density / gas.mean_molecular_weight, gas.mix_diff_coeffs, gas.molecular_weights,
                          gas.partial_molar_enthalpies / gas.molecular_weights, gas.X, elements.ravel()])

    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    path = out / "reference.bin"
    with path.open("wb") as stream:
        np.array([len(rows)], dtype="<i4").tofile(stream)
        np.asarray(rows, dtype="<f8").tofile(stream)
    reference = None
    for ranks, axis in ((1, 0), (2, 0), (2, 1), (2, 2)):
        snapshot = out / f"rk_np{ranks}_axis{axis}.bin"
        strang = out / f"strang_np{ranks}_axis{axis}.bin"
        cmd = [args.mpiexec.resolve(), "--bind-to", "none", "-np", str(ranks),
               args.candidate.resolve(), path, args.mode, str(axis), snapshot, strang]
        result = subprocess.run(cmd, check=False, capture_output=True, text=True)
        (out / f"np{ranks}_axis{axis}.log").write_text(result.stdout + result.stderr)
        print(result.stdout, end="")
        result.check_returncode()
        field = np.r_[np.fromfile(snapshot, dtype="<f8"), np.fromfile(strang, dtype="<f8")]
        if reference is None:
            reference = field
        else:
            np.testing.assert_array_equal(field, reference)


if __name__ == "__main__":
    main()
