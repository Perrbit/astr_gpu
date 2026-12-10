#!/usr/bin/env python3
"""C1 AIR5 single-factor sweep with independent references and physical gates."""

import argparse
from collections import defaultdict
import json
import os
from pathlib import Path
import subprocess

import numpy as np

from check_air5_actual_error import Air5RadauReference, ROOT, compare_case


def settings():
    base = dict(rtol=1.e-9, species_atol=1.e-13, vibration_atol=1.e-13)
    yield "baseline", base
    for axis, value in base.items():
        for k in range(1, 11):
            yield f"{axis}_{k:02d}", base | {axis: value * 10.**(.5*k)}
    yield "legacy_loose", dict(rtol=1.e-8, species_atol=1.e-12, vibration_atol=1.e-12)


def radau_endpoints(model, case, duration):
    scale = np.asarray(case["reference_atol_scale_used"])
    return [model.integrate_radau(
        case["rho"], np.asarray(case["momentum"]), case["q5"], np.asarray(case["initial"]), duration,
        rtol=level["rtol"], atol=scale * level["absolute_scale_factor"],
    ).y[:, -1].tolist() for level in case["levels"]]


def activity_cases(model, reference):
    cold = next(case for case in reference["cases"] if case["name"] == "cold-air")
    hot = next(case for case in reference["cases"] if case["name"] == "hot-dissociated")

    def make(name, case, t, tv, species=None):
        z = np.asarray(case["initial"][:5] if species is None else species)
        ev = model.ev_from_tv(z, tv)
        q5 = model.q5_from_state(case["rho"], np.asarray(case["momentum"]), z, ev, t)
        carry = np.where(z > 0., -0.25 * np.spacing(z), 0.)
        result = case | dict(name=name, initial=np.r_[z, ev].tolist(), q5=q5,
                             carry=np.r_[carry, 0.].tolist(),
                             reference_atol_scale_used=[case["rho"]]*5+[max(abs(ev), 1.)])
        return result | dict(endpoints=radau_endpoints(model, result, result["duration"]))

    # N2/N equilibrium balances dissociation and recombination without making either rate small.
    t = 5600.
    z10000 = 10000. / t
    a = model.reactions[0]["equilibrium"]["ln_kc_coefficients"]
    kc = np.exp(a[0]/z10000 + a[1] + a[2]*np.log(z10000) + a[3]*z10000 + a[4]*z10000**2)
    trace = 1.e-12 * hot["rho"]
    nitrogen_density = hot["rho"] - 3.*trace
    atomic_budget = nitrogen_density / model.molar_mass[2]
    atom = 2.*atomic_budget / (1. + np.sqrt(1. + 8.*atomic_budget/kc))
    nitrogen = atom * model.molar_mass[2]
    equilibrium = [nitrogen_density-nitrogen, trace, nitrogen, trace, trace]
    cold_species = np.asarray(cold["initial"][:5]).copy()
    cold_species[2:] = 1.e-12 * cold["rho"]
    cold_species[0] -= float(np.sum(cold_species[2:]))
    # The cold gas is far from vibrational equilibrium but chemically weak.
    # Retain the hot dissociated mixture at lower temperatures for recombination.
    return [make("cold-vt-nonequilibrium", cold, 1300., 600., cold_species),
            make("cooled-dissociated", hot, 2000., 1600.),
            make("nitrogen-near-cancellation", hot, t, t, equilibrium)]


def prepare_inputs(model, reference, output, screen):
    samples = defaultdict(list)
    extra = activity_cases(model, reference) if screen else []
    for case in reference["cases"] + extra:
        if case["mode"] != "coupled":
            continue
        short_duration = case["duration"] / 4
        short = case | dict(duration=short_duration, endpoints=radau_endpoints(model, case, short_duration))
        samples[("half_step", short["duration"], 1)].append(short)
        samples[("trajectory", case["duration"], 4)].append(case)
    if not samples:
        raise ValueError("no coupled AIR5 reference states")
    batches = []
    for index, ((window, duration, segments), cases) in enumerate(samples.items()):
        path = output / f"batch{index:02d}.in"
        rows = [np.r_[case["rho"], case["momentum"], case["q5"], case["initial"], case["carry"],
                      [.125 * duration / segments] if screen else []]
                for case in cases]
        with path.open("x") as stream:
            stream.write(f"{len(cases)} {duration:.17e} 0\n")
            np.savetxt(stream, rows, fmt="%.17e")
        batches.append((window, segments, cases, path))
    return batches


def compare(model, case, row):
    code = int(row[1])
    work = dict(zip(("accepted", "rejected", "rhs", "first_stage_jacobian"),
                    map(int, row[2:6])))
    result = dict(case=case["name"], status=code, work=work, high=row[6:12].tolist(),
                  carry=row[12:18].tolist())
    if code:
        return result | {"physical_pass": False, "failure": "ROS-2 returned a nonzero status"}
    work["lu_attempts"] = work["accepted"] + work["rejected"]
    try:
        case_result = compare_case(model, case, row[6:12], row[12:18])
    except ValueError as exc:
        return result | {"physical_pass": False, "failure": str(exc)}
    if not case_result["within_g1_reference_margin"]:
        raise ValueError(f"{case['name']}: independent reference failed its original convergence check")
    for comparison in case_result["comparisons"].values():
        del comparison["within_g1_error"]
    return result | dict(
        physical_pass=all(c["within_g1_invariants"] for c in case_result["comparisons"].values()),
        components=case_result["components"], comparisons=case_result["comparisons"],
    )


def run(args):
    reference = json.loads(args.reference.read_text())
    model = Air5RadauReference(ROOT / "chemMech/air5_kimjo12.json")
    args.output.mkdir(parents=True, exist_ok=False)
    batches = prepare_inputs(model, reference, args.output, args.activity)
    env = dict(os.environ, ASTR_AIR5_SOURCE_EVALUATION="joint", ASTR_AIR5_LOW_ACTIVITY="off")
    runs = {}
    def evaluate(name, values, chemistry=0., vibration=0.):
        directory = args.output / name
        directory.mkdir()
        records = []
        for window, segments, cases, inputs in batches:
            result = directory / inputs.with_suffix(".out").name
            args_list = [str(args.probe.resolve()), "local-activity" if args.activity else "batch",
                         str(inputs), str(result),
                         f"{values['rtol']:.17e}", f"{values['species_atol']:.17e}",
                         str(segments), "history-from-input" if args.activity else "history",
                         "32", f"{values['vibration_atol']:.17e}"]
            if args.activity:
                args_list.extend((f"{chemistry:.17e}", f"{vibration:.17e}"))
            with result.with_suffix(".log").open("x") as log:
                process = subprocess.run(args_list, env=env, stdout=log, stderr=subprocess.STDOUT)
            if not result.is_file():
                raise RuntimeError(f"probe exited {process.returncode} without results; see {result.with_suffix('.log')}")
            rows = np.loadtxt(result, ndmin=2)
            if rows.shape != (len(cases), 23 if args.activity else 19) or not np.array_equal(
                rows[:, 0], np.arange(1, len(cases)+1)
            ):
                raise ValueError(f"invalid probe result layout: {result}")
            for case, row in zip(cases, rows):
                record = dict(window=window, **compare(model, case, row))
                if args.activity and record["status"] == 0:
                    skipped, vt, history, reactivated = row[19:23]
                    full = segments - int(skipped + vt)
                    record.update(full=full, vt=int(vt), skipped=int(skipped), reactivated=int(reactivated))
                    if full == 0:
                        np.testing.assert_array_equal(row[6:11].view(np.uint64),
                            np.asarray(case["initial"][:5]).view(np.uint64))
                        np.testing.assert_array_equal(row[12:17].view(np.uint64),
                            np.asarray(case["carry"][:5]).view(np.uint64))
                        assert history == .125 * case["duration"] / segments, record
                    if skipped == segments:
                        np.testing.assert_array_equal(row[6:18].view(np.uint64),
                            np.asarray(case["initial"] + case["carry"]).view(np.uint64))
                records.append(record)
        runs[name] = dict(tolerances=values, chemistry_threshold=chemistry, vibration_threshold=vibration,
                          all_physical=all(r["physical_pass"] for r in records), records=records)

    anchor = None
    if args.activity:
        base = next(settings())[1]
        thresholds = [10.**(-4 + .5*k) for k in range(11)]
        evaluate("off", base)
        for k, eta in enumerate(thresholds):
            evaluate(f"chemistry_{k:02d}", base, chemistry=eta)
        viable = [run for run in runs.values() if run["all_physical"] and any(r.get("vt", 0) for r in run["records"])]
        if viable:
            choice = min(viable, key=lambda r: (
                sum(row["work"]["first_stage_jacobian"] for row in r["records"]), r["chemistry_threshold"]))
            anchor = choice["chemistry_threshold"]
            for k, eta in enumerate(thresholds):
                evaluate(f"vibration_{k:02d}", base, chemistry=anchor, vibration=eta)
    else:
        for name, values in settings():
            evaluate(name, values)
    report = dict(reference=str(args.reference.resolve()), executable=str(args.probe.resolve()),
                  vibration_anchor=anchor, runs=runs)
    (args.output / "summary.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(f"{len(runs)} settings; {sum(run['all_physical'] for run in runs.values())} clear all physical checks")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("reference", "probe", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--activity", action="store_true", help="C2 coupled/VT/skip scan at baseline tolerance")
    run(parser.parse_args())


if __name__ == "__main__":
    main()
