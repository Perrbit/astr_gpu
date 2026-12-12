#!/usr/bin/env python3
"""Check reduced and full device ROS-2 against Cantera's constant-volume reactor."""

import argparse
import json
from pathlib import Path
import subprocess

import cantera as ct
import numpy as np

from run_single_temperature_thermochemistry import load_phase


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("candidate", "mechanism", "manifest", "output"):
        parser.add_argument(f"--{flag}", type=Path, required=True)
    parser.add_argument("--rtol", type=float, default=3.e-9)
    parser.add_argument("--atol", type=float, default=1.e-16, help="absolute mass-fraction tolerance")
    args = parser.parse_args()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    model = json.loads(args.manifest.read_text())["data"]
    gas = load_phase(args.mechanism, model["phase"])
    ns = gas.n_species
    inactive = np.setdiff1d(np.arange(ns), model["active_species"])
    conserved = np.array([[gas.n_atoms(s, e)/gas.molecular_weights[s] for s in range(ns)]
                          for e in range(gas.n_elements)])
    air5 = gas.name == "air5"
    air6 = "nasa9" in model and "AR" in gas.species_names
    if air5:
        cases = [
            (4200., 101325., (1.e-8, 1.e-6, 2.e-5), "N2:.767,O2:.233"),
            (2400., 2.e5, (1.e-8, 1.e-6, 2.e-5), "N2:.73,O2:.19,O:.07,NO:.01"),
        ]
    elif air6:
        composition = "N2:.7552,O2:.2314,AR:.0134"
        gas.TDY = 6000., .89785, composition
        cases = [(6000., gas.P, (1.e-8, 1.e-6, 2.e-5), composition)]
    else:
        premix = "H2:2,O2:1,N2:3.76"
        cases = [(900., 101325., (1.e-6, 2.e-5), premix),
                 (1350., 101325., (1.e-9, 5.e-6, 2.e-5, 5.e-5, 3.e-4), premix),
                 (2100., 2.e5, (1.e-6, 5.e-6, 5.e-5), premix)]
    inputs, references, states = [], [], []
    for t, p, endpoints, composition in cases:
        if air5 or air6:
            gas.TPY = t, p, composition
        else:
            gas.TPX = t, p, composition
        rho, e, z = gas.density, gas.int_energy_mass, gas.density * gas.Y
        reactor = ct.IdealGasReactor(gas, clone=True)
        net = ct.ReactorNet([reactor])
        net.rtol, net.atol = 1.e-12, 1.e-19
        for duration in endpoints:
            # Keep the sign-reversal witness on the captured integration scales.
            rtol, atol = (1.e-6, 1.e-13) if duration == 1.e-9 else (args.rtol, args.atol)
            inputs.append(np.r_[rho, 0., 0., 0., rho * e, t, z, duration, duration, rtol,
                                np.full(ns, atol * rho)])
            net.advance(duration)
            references.append(np.r_[reactor.T, reactor.phase.Y])
            states.append((t, p, duration))
    x = np.asarray(inputs, dtype="<f8")
    inp, result = out / "reactors.bin", out / "candidate.bin"
    with inp.open("wb") as stream:
        np.array([len(x)], dtype="<i4").tofile(stream)
        x.tofile(stream)
    subprocess.run([args.candidate.resolve(), inp, result, "advance"], check=True)
    with result.open("rb") as stream:
        status = np.fromfile(stream, "<i4", count=2 * len(x)).reshape(-1, 2)
        y = np.fromfile(stream, "<f8").reshape(-1, 2, 16 + ns)
    assert np.all(status == 0), [(states[i], tuple(row), y[i, :, 2:16].tolist())
                                for i, row in enumerate(status) if np.any(row)]
    temperature, z_new = y[:, :, 0], y[:, :, 16:]
    rho, z_initial = x[:, 0], x[:, 6:6 + ns]
    fractions = z_new / rho[:, None, None]
    reference = np.asarray(references)
    np.testing.assert_array_equal(z_new[:, 0, inactive], z_initial[:, inactive])
    np.testing.assert_array_equal(z_new[:, 1, inactive], z_initial[:, inactive])
    assert np.isfinite(y).all() and np.min(z_new) >= 0.
    mass = np.max(abs(z_new.sum(axis=2) / rho[:, None] - 1.))
    elements = np.max(abs((fractions - z_initial[:, None, :] / rho[:, None, None]) @ conserved.T))
    energy = 0.
    for i, (t, ys) in enumerate(zip(temperature, fractions)):
        for tt, comp in zip(t, ys):
            gas.TDY = tt, rho[i], comp
            original = x[i, 4] / rho[i]
            energy = max(energy, abs(gas.int_energy_mass - original) / max(abs(original), 1.))
    report = dict(
        states=states, rtol=args.rtol, atol_as_mass_fraction=args.atol,
        one_ns_witness_tolerances=[1.e-6, 1.e-13],
        accepted=y[:, :, 2].astype(int).tolist(), rejected=y[:, :, 3].astype(int).tolist(),
        state_rejected=y[:, :, 6].astype(int).tolist(),
        projected=y[:, :, 14].astype(int).tolist(), max_projection_error=float(np.max(y[:, :, 15])),
        temperature_vs_cantera_max_k=float(np.max(abs(temperature - reference[:, 0, None]))),
        mass_fraction_vs_cantera_max=float(np.max(abs(fractions - reference[:, None, 1:]))),
        full_vs_reduced_temperature_max_k=float(np.max(abs(temperature[:, 0] - temperature[:, 1]))),
        full_vs_reduced_mass_fraction_max=float(np.max(abs(fractions[:, 0] - fractions[:, 1]))),
        mass_closure_relative=float(mass), element_molar_error=float(elements), energy_relative=float(energy),
    )
    (out / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))
    assert report["temperature_vs_cantera_max_k"] <= .005, report
    assert report["mass_fraction_vs_cantera_max"] <= 5.e-6, report
    assert report["full_vs_reduced_temperature_max_k"] <= 2.e-6, report
    assert report["full_vs_reduced_mass_fraction_max"] <= 1.e-9, report
    assert mass <= 128. * np.finfo(float).eps and elements <= 1.e-13 and energy <= 2.e-12, report
    if air5:
        oxygen = gas.species_index("O")
        assert fractions[2, 0, oxygen] > z_initial[2, oxygen] / rho[2], "no oxygen dissociation"
        assert fractions[-1, 0, oxygen] < z_initial[-1, oxygen] / rho[-1], "no oxygen recombination"
    elif air6:
        oxygen = gas.species_index("O")
        assert fractions[-1, 0, oxygen] > z_initial[-1, oxygen] / rho[-1], "no oxygen dissociation"
    else:
        assert np.any(y[:, :, 3] > 0.), "the test did not exercise local rejection"
    if model["phase"] == "gas_mix":
        idx = states.index((1350., 101325., 1.e-9))
        assert np.all(y[idx, :, 2] == 1.) and np.all(y[idx, :, 3] == 0.)
        assert np.all(y[idx, :, 11] == 2.) and np.all(y[idx, :, 14] == 1.)


if __name__ == "__main__":
    main()
