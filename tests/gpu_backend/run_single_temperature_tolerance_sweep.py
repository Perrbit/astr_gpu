#!/usr/bin/env python3
"""C1 single-temperature tolerance sweep on the frozen ST1 reactor inputs."""

import argparse
import json
from pathlib import Path
import subprocess

import cantera as ct
import numpy as np

from run_single_temperature_thermochemistry import load_phase


def read_inputs(path, ns):
    with path.open("rb") as stream:
        count = np.fromfile(stream, "<i4", count=1).item()
        rows = np.fromfile(stream, "<f8").reshape(count, 9 + 2*ns)
    return rows


def make_references(gas, initial, ns):
    values = []
    for row in initial:
        rho, total, temp = row[0], row[4], row[5]
        gas.TDY = temp, rho, row[6:6+ns] / rho
        gas.UV = total / rho - .5 * np.dot(row[1:4], row[1:4]) / rho**2, 1. / rho
        reactor = ct.IdealGasReactor(gas, clone=True)
        net = ct.ReactorNet([reactor])
        net.rtol, net.atol = 1.e-12, 1.e-19
        endpoints = []
        for time in (row[6+ns] / 4., row[6+ns]):
            net.advance(time)
            endpoints.append(np.r_[reactor.T, reactor.phase.Y])
        values.append(endpoints)
    return np.asarray(values)


def settings():
    yield "baseline", 1.e-6, 1.e-17
    for k in range(1, 11):
        factor = 10.**(.5*k)
        yield f"rtol_{k:02d}", 1.e-6 * factor, 1.e-17
        yield f"atol_{k:02d}", 1.e-6, 1.e-17 * factor


def advance(probe, directory, segment, rows, ns, threshold):
    inputs = directory / f"half{segment}.in"
    output = directory / f"half{segment}.out"
    with inputs.open("xb") as stream:
        np.array([len(rows)], dtype="<i4").tofile(stream)
        rows.astype("<f8").tofile(stream)
    with output.with_suffix(".log").open("x") as log:
        subprocess.run([probe, inputs, output, "activity", str(threshold)], stdout=log, stderr=subprocess.STDOUT, check=True)
    with output.open("rb") as stream:
        status = np.fromfile(stream, "<i4", count=2*len(rows)).reshape(-1, 2)
        data = np.fromfile(stream, "<f8").reshape(len(rows), 2, 18+ns)
    return status[:, 0], data[:, 0]


def run(args):
    manifest = json.loads(args.manifest.read_text())["data"]
    gas = load_phase(args.mechanism, manifest["phase"])
    ns = gas.n_species
    input_rows = read_inputs(args.inputs, ns)
    if args.activity:
        cold = input_rows[0].copy()
        gas.TDY = 300., cold[0], cold[6:6+ns] / cold[0]
        cold[4] = cold[0]*gas.int_energy_mass + .5*np.dot(cold[1:4], cold[1:4])/cold[0]
        cold[5] = gas.T
        cold[6+ns] = 4.e-9
        input_rows = np.vstack([input_rows, cold])
    reference = make_references(gas, input_rows, ns)
    elements = np.asarray(manifest["species_atoms"]).T / gas.molecular_weights
    args.output.mkdir(parents=True, exist_ok=False)
    runs = {}
    candidates = [(name, rtol, atol, 0.) for name, rtol, atol in settings()]
    if args.activity:
        candidates = [("off", 1.e-6, 1.e-17, 0.)] + [
            (f"activity_{k:02d}", 1.e-6, 1.e-17, 10.**(-4 + .5*k)) for k in range(11)]
    for name, rtol, atol, threshold in candidates:
        directory = args.output / name
        directory.mkdir()
        rows = input_rows.copy()
        rows[:, 6+ns] /= 4.
        rows[:, 7+ns] = rows[:, 6+ns]
        rows[:, 8+ns] = rtol
        rows[:, 9+ns:] = atol * rows[:, [0]]
        active = np.arange(len(rows))
        records = []
        for segment in range(1, 5):
            if not active.size:
                break
            statuses, results = advance(args.probe.resolve(), directory, segment, rows[active], ns, threshold)
            continuation = []
            for i, code, out in zip(active, statuses, results):
                record = dict(case=int(i), half_step=segment, status=int(code),
                              accepted=int(out[2]), rejected=int(out[3]), rhs=int(out[4]),
                              first_stage_jacobian=int(out[5]), projected=int(out[14]), skipped=bool(out[16]),
                              max_weighted_projection=out[15], max_projection_mass_fraction=out[17])
                valid = code == 0 and np.isfinite(out).all() and np.min(out[18:]) >= 0.
                if valid:
                    # A completed half-step factors once per accepted or rejected attempt.
                    record["lu_attempts"] = record["accepted"] + record["rejected"]
                    if record["skipped"]:
                        np.testing.assert_array_equal(out[18:].view(np.uint64),
                            rows[i, 6:6+ns].view(np.uint64))
                        assert out[2] == out[3] == out[5] == 0 and out[4] == 1, record
                    y = out[18:] / rows[i, 0]
                    y0 = input_rows[i, 6:6+ns] / rows[i, 0]
                    gas.TDY = out[0], rows[i, 0], y
                    rho, total = rows[i, 0], rows[i, 4]
                    expected_energy = total / rho - .5 * np.dot(rows[i, 1:4], rows[i, 1:4]) / rho**2
                    mass = abs(np.sum(y) - 1.)
                    atoms = float(np.max(abs(elements @ (y - y0))))
                    energy = abs(gas.int_energy_mass - expected_energy) / max(abs(expected_energy), 1.)
                    valid = (mass <= 128. * np.finfo(float).eps and atoms <= 1.e-13 and energy <= 2.e-12
                             and gas.min_temp <= out[0] <= gas.max_temp)
                    record.update(mass_closure=float(mass), element_molar_drift=atoms, energy_relative=energy,
                                  temperature_K=out[0], mass_fractions=y.tolist())
                    if segment in (1, 4):
                        error = abs(np.r_[out[0], y] - reference[i, (segment-1)//3])
                        record.update(temperature_error_K=error[0], mass_fraction_errors=error[1:].tolist())
                    rows[i, 5], rows[i, 6:6+ns] = out[0], out[18:]
                record["physical_pass"] = bool(valid)
                records.append(record)
                if valid:
                    continuation.append(i)
            active = np.asarray(continuation, dtype=int)
        runs[name] = dict(rtol=rtol, mass_fraction_atol=atol, activity_threshold=threshold, records=records,
                          all_physical=len(active) == len(rows))
    report = dict(inputs=str(args.inputs.resolve()), mechanism=gas.name, species=gas.species_names,
                  endpoint_reference=reference.tolist(), runs=runs)
    (args.output / "summary.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(f"{len(runs)} settings; {sum(run['all_physical'] for run in runs.values())} clear all physical checks")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("mechanism", "manifest", "inputs", "probe", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--activity", action="store_true", help="C2 skip scan at baseline tolerance")
    run(parser.parse_args())


if __name__ == "__main__":
    main()
