#!/usr/bin/env python3
"""Compare the fixed-mechanism device thermochemistry against Cantera."""

import argparse
import json
from pathlib import Path
import subprocess
import sys

import cantera as ct
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from generate_single_temperature_mechanism import load_phase


def samples(gas):
    ns = gas.n_species
    if isinstance(gas.species(0).thermo, ct.Nasa9PolyMultiTempRegion):
        air = np.zeros(ns)
        air[[gas.species_index(s) for s in ("O2", "N2")]] = [.233, .767]
        interior = np.full(ns, 1. / ns)
        return [(650., 5.e4, air, False), (3300., 2.e5, interior, True),
                (4500., 1.e5, air, True), (8000., 9.e4, interior, True)] + [
            (join + offset, 1.e5, interior, False)
            for join in temperature_joins(gas) for offset in (-.1, .1)
            if gas.min_temp < join + offset < gas.max_temp
        ]
    h2, o2, n2 = (gas.species_index(s) for s in ("H2", "O2", "N2"))
    premix = np.zeros(ns)
    premix[[h2, o2, n2]] = [.028, .226, .746]
    interior = np.arange(1, ns + 1, dtype=float)
    interior /= interior.sum()
    trace = premix.copy()
    trace[gas.species_index("H")] = 1.e-12
    trace[n2] -= 1.e-12
    pure = np.eye(ns)
    return [
        (650., 5.e4, interior, True), (999.9, 1.e5, interior, True),
        (1000.1, 1.e5, interior, True), (1750., 2.e5, interior, True),
        (2600., 9.e4, interior, True), (950., 1.e5, premix, True),
        (1400., 1.3e5, trace, False),
        (900., 101325., pure[h2], False), (900., 101325., pure[n2], False),
    ]


def temperature_joins(gas):
    joins = set()
    for species in gas.species():
        thermo = species.thermo
        if isinstance(thermo, ct.Nasa9PolyMultiTempRegion):
            joins.update(thermo.input_data["temperature-ranges"][1:-1])
        else:
            joins.add(thermo.coeffs[0])
    return sorted(joins)


def troe_samples(gas):
    t = 1500.
    p = ct.one_atm
    y = np.full(gas.n_species, 1. / gas.n_species)
    gas.TPY = t, p, y
    for i, reaction in enumerate(gas.reactions()):
        rate = reaction.rate
        if isinstance(rate, ct.TroeRate):
            reduced = rate.low_rate(t) * gas.third_body_concentrations[i] / rate.high_rate(t)
            # These pressures test the rate law, not CFD or transport applicability.
            yield from ((t, p * pr / reduced, y, True) for pr in (.01, 1., 100.))
            gas.TPY = t, p, y


def directional_reference(gas, rho, u_int, t, z, direction, donor, receiver):
    joins = temperature_joins(gas)
    low = max([gas.min_temp] + [join for join in joins if join < t])
    high = min([gas.max_temp] + [join for join in joins if join > t])
    gas.TDY = t, rho, z / rho
    energy = gas.partial_molar_int_energies / gas.molecular_weights
    slope = -np.dot(energy, direction) / (rho * gas.cv_mass)

    def source(offset):
        gas.TDY = t, rho, (z + offset * direction) / rho
        # Solve against Cantera's independent energy evaluator on this smooth branch.
        a, b = np.nextafter(low, high), np.nextafter(high, low)
        gas.TD = a, rho
        assert gas.int_energy_mass <= u_int
        gas.TD = b, rho
        assert gas.int_energy_mass >= u_int
        for _ in range(54):
            gas.TD = (a + b) / 2., rho
            if gas.int_energy_mass < u_int:
                a = gas.T
            else:
                b = gas.T
        return gas.net_production_rates * gas.molecular_weights

    central = z[receiver] > 0.
    step = min((2.e-5 if central else 2.e-6) * rho, .1 * z[donor])
    if slope != 0.:
        step = min(step, .25 * min(t - low, high - t) / abs(slope))
    if central:
        step = min(step, .25 * z[receiver])
        diff = lambda h: (source(h) - source(-h)) / (2. * h)
    else:
        base = source(0.)
        diff = lambda h: (4. * (source(h) - base) - (source(2. * h) - base)) / (2. * h)
    fine, coarse = diff(step * .5), diff(step)
    return (4. * fine - coarse) / 3.


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("mechanism", "manifest", "output"):
        parser.add_argument(f"--{flag}", type=Path, required=True)
    candidate = parser.add_mutually_exclusive_group(required=True)
    candidate.add_argument("--candidate", type=Path, help="run a local device probe")
    candidate.add_argument("--probe-output", type=Path, help="compare output from a separately executed device probe")
    parser.add_argument("--probe-input", type=Path, help="exact input file consumed by the separate probe")
    args = parser.parse_args()
    if bool(args.probe_output) != bool(args.probe_input):
        parser.error("--probe-input and --probe-output must be supplied together")
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    manifest = json.loads(args.manifest.read_text())
    data = manifest["data"]
    gas = load_phase(args.mechanism, data["phase"])
    active = np.array(data["active_species"], dtype=int)
    inactive = np.setdiff1d(np.arange(gas.n_species), active)
    ns, na = gas.n_species, len(active)
    velocity = np.array([120., -7., 3.])
    kinetic = .5 * np.dot(velocity, velocity)
    nasa9 = "nasa9" in data
    troe = any("troe" in reaction for reaction in data["reactions"])
    jacobian_offset = 5 + 3 * ns
    rates_offset = jacobian_offset + na * na
    inputs, expected, directions, source_limits, reverse_rates, forward_rates = [], [], [], [], [], []
    for t, p, y, compare_j in samples(gas) + (list(troe_samples(gas)) if troe else []):
        gas.TPY = t, p, y
        rho = gas.density
        z = rho * gas.Y
        u_int = gas.int_energy_mass
        inputs.append(np.r_[rho, rho * velocity, rho * (u_int + kinetic), 1.02 * t, z])
        expected.append(np.r_[t, p, gas.cp_mass, gas.viscosity, gas.thermal_conductivity,
                              gas.partial_molar_enthalpies / gas.molecular_weights, gas.mix_diff_coeffs,
                              gas.net_production_rates * gas.molecular_weights])
        turnover = (gas.creation_rates + gas.destruction_rates) * gas.molecular_weights
        source_limits.append(np.maximum(turnover, 1.))
        if nasa9 or troe:
            reverse_rates.append(gas.reverse_rate_constants)
        if troe:
            forward_rates.append(gas.forward_rate_constants)
        if compare_j:
            donor = active[np.argmax(z[active])]
            for receiver in active:
                if receiver == donor:
                    continue
                v = np.zeros(ns)
                v[receiver], v[donor] = 1., -1.
                ref = directional_reference(gas, rho, u_int, t, z, v, donor, receiver)
                directions.append((len(inputs) - 1, v[active], ref[active], z[receiver] == 0.))

    x = np.asarray(inputs, dtype="<f8")
    # Invalid composition must be diagnosed by the same energy-inversion entry point.
    invalid = x[:1].copy()
    invalid[0, 6] = -x[0, 6]
    x = np.r_[x, invalid]
    inp, result = out / "cases.bin", out / "candidate.bin"
    with inp.open("wb") as stream:
        np.array([len(x)], dtype="<i4").tofile(stream)
        x.tofile(stream)
    if args.probe_output:
        if inp.read_bytes() != args.probe_input.read_bytes():
            raise ValueError("probe inputs do not match the locally reconstructed Cantera reference states")
        result = args.probe_output.resolve()
    else:
        subprocess.run([args.candidate.resolve(), inp, result], check=True)
    with result.open("rb") as stream:
        status = np.fromfile(stream, "<i4", count=len(x))
        y = np.fromfile(stream, "<f8").reshape(len(x), rates_offset + gas.n_reactions * (2 if troe else int(nasa9)))
    np.testing.assert_array_equal(status[:-1], 0)
    assert status[-1] == 3, status
    assert np.isfinite(y[:-1]).all(), "nonfinite property, source or Jacobian in an admissible state"
    actual, reference = y[:-1, :5 + 3 * ns], np.asarray(expected)
    primitive_error = float(np.max(np.abs(actual[:, :5 + 2 * ns] - reference[:, :5 + 2 * ns]) /
                                   np.maximum(np.abs(reference[:, :5 + 2 * ns]), 1.e-6)))
    source = actual[:, 5 + 2 * ns:]
    source_error = float(np.max(np.abs(source - reference[:, 5 + 2 * ns:]) / source_limits))
    np.testing.assert_array_equal(source[:, inactive], 0.)
    mass_residual = float(np.max(np.abs(source.sum(axis=1)) / np.maximum(np.abs(source).sum(axis=1), 1.)))
    jvp_errors = {"interior": 0., "one_sided": 0.}
    for i, vector, ref, one_sided in directions:
        jac = y[i, jacobian_offset:rates_offset].reshape((na, na), order="F")
        ratio = float(np.max(np.abs(jac @ vector - ref)) / max(np.max(np.abs(ref)), 1.))
        category = "one_sided" if one_sided else "interior"
        jvp_errors[category] = max(jvp_errors[category], ratio)
    report = dict(species=gas.species_names, active=active.tolist(), states=len(inputs), directions=len(directions),
                  property_scaled=primitive_error, source_scaled_by_turnover=source_error,
                  source_mass_relative=mass_residual, jacobian_direction_scaled=jvp_errors,
                  invalid_composition_status=int(status[-1]))
    if nasa9 or troe:
        kr = np.asarray(reverse_rates)
        split = rates_offset + gas.n_reactions
        report["reverse_rate_scaled"] = float(np.max(np.abs(y[:-1, rates_offset:split] - kr) / np.maximum(np.abs(kr), 1.)))
        if troe:
            kf = np.asarray(forward_rates)
            report["forward_rate_scaled"] = float(np.max(np.abs(y[:-1, split:] - kf) / np.maximum(np.abs(kf), 1.)))
    if args.probe_output:
        report.update(probe_input=str(args.probe_input.resolve()), probe_output=str(result))
    (out / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))
    assert primitive_error <= 5.e-10, report
    assert source_error <= 5.e-10 and mass_residual <= 5.e-14, report
    if nasa9 or troe:
        assert report["reverse_rate_scaled"] <= 5.e-10, report
    if troe:
        assert report["forward_rate_scaled"] <= 5.e-10, report
    assert max(jvp_errors.values()) <= 3.e-7, report


if __name__ == "__main__":
    main()
