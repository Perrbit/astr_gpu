#!/usr/bin/env python3
"""Offline verification of the proposed advective species-energy correction."""

import argparse
import json
from pathlib import Path
import subprocess

import cantera as ct
import numpy as np

from run_single_temperature_contact import DURATION, LENGTH, PRESSURE, VELOCITY, profile
from run_single_temperature_thermochemistry import load_phase


EPS = np.finfo(float).eps
CELLS = 48


def primitives(gas, q):
    density = q[:, 0]
    composition = q[:, 5:] / density[:, None]
    velocity = q[:, 1:4] / density[:, None]
    internal = q[:, 4] / density - .5 * np.sum(velocity**2, axis=1)
    lo = np.full(len(q), gas.min_temp)
    hi = np.full(len(q), gas.max_temp)
    state = ct.SolutionArray(gas, len(q))
    state.TDY = lo, density, composition
    assert np.all(state.int_energy_mass <= internal), "replay state below the temperature domain"
    state.TDY = hi, density, composition
    assert np.all(state.int_energy_mass >= internal), "replay state above the temperature domain"
    for _ in range(52):
        mid = .5 * (lo + hi)
        state.TDY = mid, density, composition
        low = state.int_energy_mass < internal
        lo, hi = np.where(low, mid, lo), np.where(low, hi, mid)
    temperature = .5 * (lo + hi)
    state.TDY = temperature, density, composition
    return temperature, state.P, velocity[:, 0], state.sound_speed


def admissible(q, cold_energy):
    density = q[0]
    z = q[5:]
    if density <= 0. or np.min(z) < 0. or abs(sum(z) - density) > 128. * EPS * density:
        return False
    internal = q[4] - .5 * (q[1:4] @ q[1:4]) / density
    return bool(internal >= cold_energy @ z)


def limit_mass(delta, left, right):
    cap = np.nextafter(min(left[0], sum(left[5:])), 0.)
    floor = -np.nextafter(min(right[0], sum(right[5:])), 0.)
    mass = min(cap, max(floor, delta[0]))
    if mass != delta[0]:
        delta[1:] *= mass / delta[0]
        delta[0] = mass


def mass_projection(raw, mass, left, right):
    """Replay the current limiter's bounded face budget on a single line."""
    bounded = np.clip(raw, -right[5:], left[5:])
    for _ in range(len(bounded) + 1):
        residual = mass - sum(bounded)
        candidate = np.clip(bounded + residual, -right[5:], left[5:])
        errors = np.abs(residual - (candidate - bounded))
        best = np.argmin(errors)
        if errors[best] >= abs(residual):
            break
        bounded[best] = candidate[best]
    return bounded


def molar_extreme(order, lo, hi, mass):
    result = lo.copy()
    balance = mass - sum(result)
    for s in order:
        change = min(max(balance, 0.), hi[s] - lo[s])
        result[s] += change
        balance -= change
    return result


def limit_molar_budget(delta, left, right, mole_per_mass):
    """Keep mass and the original molar moment feasible in the species box."""
    lo, hi = -right[5:], left[5:]
    order = np.argsort(mole_per_mass)

    def extrema(weight):
        return (molar_extreme(order, lo, hi, weight*delta[0]),
                molar_extreme(order[::-1], lo, hi, weight*delta[0]))

    def feasible(weight, bounds):
        low, high = (mole_per_mass @ vector for vector in bounds)
        # Check the rounded vector that the projection will receive.
        return low <= mole_per_mass @ (weight*delta[5:]) <= high

    bounds = extrema(1.)
    if feasible(1., bounds):
        return bounds, False
    low, high = 0., 1.
    feasible_bounds = extrema(low)
    for _ in range(52):
        weight = .5*(low+high)
        current = extrema(weight)
        if feasible(weight, current):
            low, feasible_bounds = weight, current
        else:
            high = weight
    delta *= low
    return feasible_bounds, True


def restore_molar(projected, desired, bounds, mole_per_mass):
    actual = mole_per_mass @ projected
    if actual != desired:
        endpoint = bounds[int(desired > actual)]
        moment = mole_per_mass @ endpoint
        if moment != actual:
            blend = min(1., max(0., (desired-actual)/(moment-actual)))
            return (1.-blend)*projected+blend*endpoint
    return projected


def bounded_mass_shift(shifted, mass, lo, hi):
    """Project onto the box and one sum constraint by a common scalar shift."""
    knots = np.unique(np.r_[shifted-hi, shifted-lo])
    cut = np.clip(shifted[None, :] - knots[:, None], lo, hi)
    sums = cut.sum(axis=1)
    i = np.searchsorted(-sums, -mass)
    if i == 0:
        return cut[0]
    if i == len(knots):
        return cut[-1]
    fraction = (sums[i-1]-mass)/(sums[i-1]-sums[i])
    shift = knots[i-1] + fraction*(knots[i]-knots[i-1])
    return np.clip(shifted-shift, lo, hi)


def nearest_molar(raw, mass, left, right, bounds, mole_per_mass):
    """Euclidean projection with a box and two linear flux constraints."""
    lo, hi = -right[5:], left[5:]
    target = mole_per_mass @ raw
    limits = [mole_per_mass @ v for v in bounds]
    scale = max(left[0], right[0])
    assert limits[0] <= target <= limits[1]
    tolerance = 2.*EPS*scale
    # The mass projection decreases its molar moment with the second dual
    # multiplier. Beyond this interval it fills the box in weight order.
    gap = np.min(np.diff(np.unique(mole_per_mass)))
    span = (max(raw-lo) - min(raw-hi))/gap
    lower, upper = -span, span
    multiplier = 0.
    for _ in range(64):
        shifted = raw - multiplier*mole_per_mass
        point = bounded_mass_shift(shifted, mass, lo, hi)
        residual = mole_per_mass @ point - target
        if abs(residual) <= tolerance:
            return point
        if residual > 0.:
            lower = multiplier
        else:
            upper = multiplier
        free_weights = mole_per_mass[(lo < point) & (point < hi)]
        slope = np.sum((free_weights - free_weights.mean())**2) if len(free_weights) else 0.
        newton = multiplier + residual/slope if slope > 0. else multiplier
        multiplier = newton if lower < newton < upper else .5*(lower + upper)
    assert abs(residual) <= 32.*EPS*scale, "nearest feasible molar projection did not converge"
    return point


def stage(gas, q, origin, a, b, dt_dx, cold_energy, rule):
    temp, pressure, velocity, sound = primitives(gas, q)
    flux = q * velocity[:, None]
    flux[:, 1] += pressure
    flux[:, 4] = (q[:, 4] + pressure) * velocity
    wave = np.abs(velocity) + sound
    low = .5 * (flux + np.roll(flux, -1, axis=0)
                - np.maximum(wave, np.roll(wave, -1))[:, None] * (np.roll(q, -1, axis=0) - q))
    high = ((np.roll(flux, 2, axis=0) + np.roll(flux, -3, axis=0))/60.
            - (2./15.)*(np.roll(flux, 1, axis=0) + np.roll(flux, -2, axis=0))
            + (37./60.)*(flux + np.roll(flux, -1, axis=0)))
    base = a*origin + b*q + b*dt_dx*(np.roll(low, 1, axis=0) - low)
    assert all(admissible(row, cold_energy) for row in base), "low-order state in replay is invalid"
    corr = 6. * b * dt_dx * (high - low)
    changed, reduced, molar_reduced, max_energy, molar_defect = 0, 0, 0, 0., 0.
    cost_nearest, cost_blend, cost_faces = 0., 0., 0
    mole_per_mass = min(gas.molecular_weights) / gas.molecular_weights
    for i, delta in enumerate(corr):
        j = (i+1) % len(q)
        left, right = base[i], base[j]
        limit_mass(delta, left, right)
        raw = delta[5:].copy()
        limited = mass_projection(raw, delta[0], left, right)
        roundoff = 128.*EPS*max(left[0], right[0])
        active = np.max(np.abs(limited-raw)) > roundoff
        coupled = rule in ("mass_molar_energy", "mass_molar_nearest") and active
        if coupled:
            bounds, clipped = limit_molar_budget(delta, left, right, mole_per_mass)
            molar_reduced += clipped
            raw = delta[5:].copy()
            limited = mass_projection(raw, delta[0], left, right)
            blend = restore_molar(limited, mole_per_mass @ raw, bounds, mole_per_mass)
            limited = blend
            if rule == "mass_molar_nearest":
                limited = nearest_molar(raw, delta[0], left, right, bounds, mole_per_mass)
                sq_nearest = float(np.sum((limited-raw)**2))
                sq_blend = float(np.sum((blend-raw)**2))
                assert sq_nearest <= sq_blend + 128.*EPS*max(left[0], right[0])**2, "projection objective exceeded"
                cost_nearest += sq_nearest
                cost_blend += sq_blend
                cost_faces += 1
        delta[5:] = limited
        difference = limited - raw
        molar_defect = max(molar_defect, abs(mole_per_mass @ difference))
        changed += np.max(np.abs(difference)) > roundoff
        if (rule == "energy" or coupled) and np.any(difference != 0.):
            gas.TP = .5*(temp[i] + temp[j]), PRESSURE
            extra = (gas.partial_molar_int_energies / gas.molecular_weights) @ difference
            delta[4] += extra
            max_energy = max(max_energy, abs(extra))

        def valid(weight):
            return admissible(left-weight*delta, cold_energy) and admissible(right+weight*delta, cold_energy)

        if not valid(1.):
            lo, hi = 0., 1.
            for _ in range(52):
                weight = .5*(lo+hi)
                if valid(weight):
                    lo = weight
                else:
                    hi = weight
            delta *= lo
            reduced += 1
    # Four transverse impulses are zero in this one-dimensional reduction.
    next_state = ((base + np.roll(corr, 1, axis=0)) + (base - corr) + 4.*base)/6.
    assert all(admissible(row, cold_energy) for row in next_state), "limited replay update is invalid"
    return next_state, (int(changed), reduced, molar_reduced, max_energy, molar_defect,
                        cost_nearest, cost_blend, cost_faces)


def replay(gas, initial, rule):
    gas.TP = gas.min_temp, PRESSURE
    cold_energy = gas.partial_molar_int_energies / gas.molecular_weights
    q = initial.copy()
    trace = []
    for i in range(CELLS):
        origin = q.copy()
        for rk, (a, b) in enumerate(((0., 1.), (.75, .25), (1./3., 2./3.))):
            q, stats = stage(gas, q, origin, a, b, DURATION/LENGTH, cold_energy, rule)
            trace.append(stats)
            if i == 0 and rk == 0:
                first_stage = q.copy()
        if i == 0:
            first_step = q.copy()
    check = np.sum(q.astype(np.longdouble) - initial, axis=0)
    error = float(np.max(np.abs(check)/np.maximum(1., np.sum(np.abs(initial), axis=0))))
    assert error < 2.e-12, "periodic replay lost conservation"
    return first_stage, first_step, q, trace, error


def measured(gas, q, isothermal):
    temperature, pressure, velocity, _ = primitives(gas, q)
    result = dict(pressure_relative_linf=float(np.max(np.abs(pressure/PRESSURE-1.))),
                  velocity_error_m_s=float(np.max(np.abs(velocity-VELOCITY))))
    if isothermal:
        result["temperature_error_K"] = float(np.max(np.abs(temperature-900.)))
    return result


def first_gpu_step(args, case, q):
    input_path, output_path = case / "gpu_input.bin", case / "gpu_final.bin"
    with input_path.open("xb") as fp:
        np.array([CELLS, 1], dtype="<i4").tofile(fp)
        np.array([DURATION/CELLS, CELLS/LENGTH, 200., 200.], dtype="<f8").tofile(fp)
        q.astype("<f8").tofile(fp)
    run = [args.mpiexec.resolve(), "--bind-to", "none", "-n", "1", args.gpu_probe.resolve(),
           input_path, output_path, "pinned", "euler"]
    with (case / "gpu.log").open("w") as log:
        subprocess.run(run, stdout=log, stderr=subprocess.STDOUT, check=True)
    return np.fromfile(output_path, dtype="<f8").reshape(CELLS, q.shape[1]+2)[:, :-2]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("mechanism", "manifest", "output", "gpu-probe", "mpiexec"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    args = parser.parse_args()
    manifest = json.loads(args.manifest.read_text())
    gas = load_phase(args.mechanism, manifest["data"]["phase"])
    args.output.mkdir(parents=True, exist_ok=False)
    report = dict(scope="offline replay only; ASTR production GPU is used only as an unchanged control",
                  mechanism=manifest["mechanism_digest"], cells=CELLS, time_seconds=DURATION,
                  unmatched_gpu_controls=[], cases={})
    x = np.arange(CELLS)*LENGTH/CELLS
    for variant in ("isothermal_jump", "isothermal_zero_jump", "thermal", "jump"):
        case = args.output / variant
        case.mkdir()
        trace_fraction = 0. if variant == "isothermal_zero_jump" else .001
        isothermal = variant.startswith("isothermal")
        q = profile(gas, x, variant, trace_fraction=trace_fraction)
        exact = profile(gas, x-VELOCITY*DURATION, variant, trace_fraction=trace_fraction)
        gpu = first_gpu_step(args, case, q)
        record = {}
        for key in ("baseline", "energy", "mass_molar_energy", "mass_molar_nearest"):
            first_stage, first_step, final, trace, conservation = replay(gas, q, key)
            raw = dict(first_stage=measured(gas, first_stage, isothermal),
                       first_step=measured(gas, first_step, isothermal),
                       final=measured(gas, final, isothermal), conservation_scaled=conservation,
                       species_average_abs_error=float(np.mean(np.abs(final[:, 5:]/final[:, [0]]-exact[:, 5:]/exact[:, [0]]))),
                       projected_faces_first_stage=trace[0][0], projected_faces_total=sum(row[0] for row in trace),
                       scaled_faces_total=sum(row[1] for row in trace),
                       molar_mass_scaled_faces=sum(row[2] for row in trace),
                       max_energy_impulse_J_m3=max(row[3] for row in trace),
                       max_normalized_molar_defect=max(row[4] for row in trace))
            if key == "mass_molar_nearest" and sum(row[7] for row in trace):
                raw["same_face_projection_cost_ratio"] = sum(row[5] for row in trace)/sum(row[6] for row in trace)
            if key == "baseline":
                errors = np.max(np.abs(first_step-gpu)/np.maximum(1., np.abs(gpu)), axis=0)
                raw["first_step_gpu_scaled_difference"] = float(np.max(errors))
                raw["first_step_gpu_scaled_fluid_difference"] = float(np.max(errors[:5]))
                raw["first_step_gpu_scaled_species_difference"] = float(np.max(errors[5:]))
                if raw["first_step_gpu_scaled_difference"] >= 2.e-10:
                    report["unmatched_gpu_controls"].append(variant)
            record[key] = raw
        report["cases"][variant] = record
        print(json.dumps(dict(case=variant, **record), allow_nan=False), flush=True)
        (args.output/"report.json").write_text(json.dumps(report, indent=2)+"\n")
        if isothermal:
            for key in ("mass_molar_energy", "mass_molar_nearest"):
                candidate = record[key]
                assert candidate["projected_faces_total"] > 0
                assert candidate["final"]["pressure_relative_linf"] < 2.e-12, record
                assert candidate["final"]["velocity_error_m_s"] < 2.e-9, record
                assert candidate["final"]["temperature_error_K"] < 2.e-9, record
        if variant == "thermal":
            for key in ("mass_molar_energy", "mass_molar_nearest"):
                assert record[key] == {k: v for k, v in record["baseline"].items()
                                       if not k.startswith("first_step_gpu_scaled")}, record
    assert not report["unmatched_gpu_controls"], f"unmatched GPU controls: {report['unmatched_gpu_controls']}"


if __name__ == "__main__":
    main()
