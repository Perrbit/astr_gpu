#!/usr/bin/env python3
"""Run the fixed-mechanism backend through the normal ASTR entry and HDF5."""

import argparse
import json
import os
from pathlib import Path
import re
from shutil import copyfile
import subprocess

import h5py
import numpy as np

CELLS = (16, 12, 10)
DT = 2.e-9


def initial_file(path, gas, digest, cells=CELLS):
    nx, ny, nz = cells
    nasa9 = gas.species(0).thermo.input_data["model"] == "NASA9"
    air = "N2:.7552,O2:.2314,AR:.0134" if nasa9 and "AR" in gas.species_names else "N2:.767,O2:.233"
    phase = [2. * np.pi * (np.arange(n + 1) % n) / n for n in cells]
    q = np.empty((5 + gas.n_species, nz + 1, ny + 1, nx + 1))
    for k, z in enumerate(phase[2]):
        for j, y in enumerate(phase[1]):
            for i, x in enumerate(phase[0]):
                pressure = 101325. * (1. + .01 * np.cos(y))
                if nasa9:
                    gas.TPY = (4200. + 30. * np.sin(x), pressure,
                               f"{air},O:{.001 * (1. + .5 * np.cos(z))}")
                else:
                    gas.TPX = (1325. + 30. * np.sin(x), pressure, f"H2:{2. + .1 * np.cos(z)},O2:1,N2:3.76")
                u = np.array([6. + np.sin(y), .5 * np.sin(z), .5 * np.sin(x)])
                rho = gas.density
                q[:, k, j, i] = np.r_[rho, rho * u, rho * (gas.int_energy_mass + .5 * (u @ u)), rho * gas.Y]
    with h5py.File(path, "x") as f:
        f["q"] = q
        f["mechanism_digest_ascii"] = np.frombuffer(digest.encode("ascii"), dtype=np.uint8).astype(np.int32)


def copy_initial(source, target, cells, manifest):
    expected_shape = (5+len(manifest["data"]["species"]),*(n+1 for n in reversed(cells)))
    with h5py.File(source, "r") as f:
        if f["q"].shape != expected_shape or f["q"].dtype != np.dtype("<f8"):
            raise ValueError(f"initial field must have FP64 q shape {expected_shape}")
        digest = f["mechanism_digest_ascii"][...]
        if not np.array_equal(digest, list(manifest["mechanism_digest"].encode("ascii"))):
            raise ValueError("initial field does not match the mechanism digest")
    copyfile(source, target)


def configure(path, steps, restore, automatic, write_fields, volume=True, cells=CELLS, list_steps=1, ode=None,
              local_activity=None, soret=False):
    datin = path / "datin"
    datin.mkdir(parents=True)
    (path / "outdat" / "production").mkdir(parents=True)
    nx, ny, nz = cells
    chemistry = []
    if ode is not None:
        chemistry.append(f"ode_rtol={ode[0]:.17e}, ode_atol_y={ode[1]:.17e}")
    if local_activity is not None:
        chemistry.append(f"local_activity_threshold={local_activity:.17e}")
    if soret:
        chemistry.append("single_temperature_soret=.true.")
    chemistry = "\n".join(["&chemistry", *chemistry, "/", ""]) if chemistry else ""
    (datin / "input.case").write_text(f"""&case_options
 flowtype='reacting-box', use_gpu=.true., iomode='h'
/
&mesh
 ia={nx}, ja={ny}, ka={nz}, lihomo=.true., ljhomo=.true., lkhomo=.true.
/
&physics
 nondimen=.false., lcomb=.true., diffterm=.true.,
 ref_tem=1325., ref_vel=6., ref_len=.01, ref_den=.27
/
&numerics
 conschm='643e', difschm='643e', rkscheme='rk3', lfilter=.false.
/
&boundary
 bctype=1,1,1,1,1,1
/
&initialization
 ninit=3, lrestart=.false.
/
{chemistry}""", encoding="ascii")
    timestep = ("mode='auto', cfl_target=.5, initial_dt=1.e-9, max_dt=2.e-9, growth_factor=1.1" if automatic
                else f"mode='fixed', fixed_dt={DT}")
    (datin / "input.run").write_text(f"""&run_control
 max_steps={steps}
/
&timestep
 {timestep}
/
&logging
 list_steps={list_steps}
/
&statistics
 enabled=.false.
/
""", encoding="ascii")
    enabled = ".true." if write_fields else ".false."
    archive = ".true." if write_fields and volume else ".false."
    changes = f"restore_directory='{restore}', restart_output='override'," if restore else ""
    (datin / "input.output").write_text(f"""&output
 directory='outdat/production', exact_restart=.false., {changes}
 host_budget_bytes=-1, device_budget_bytes=-1,
/
&checkpoint
 enabled={enabled}, mode='steps', interval_steps=2, keep=2
/
&volume
 enabled={archive}, mode='steps', interval_steps=2
/
""", encoding="ascii")
    return datin


def checkpoint(case, step):
    return case / "outdat" / "production" / "checkpoints" / f"step{step:012d}"


def state(case, step, ncomponents):
    with h5py.File(checkpoint(case, step) / "state.h5") as f:
        q = np.stack([f[f"q{i:04d}"][...] for i in range(1, ncomponents + 1)])
        assert int(f["identity"][12]) == 13 and int(f["identity"][8]) == step
        assert np.isfinite(q).all() and (q[0] > 0.).all() and (q[5:] >= 0.).all()
        np.testing.assert_allclose(q[5:].sum(axis=0), q[0], rtol=128 * np.finfo(float).eps, atol=0.)
    return q


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("astr", "manifest", "mpiexec", "output"):
        parser.add_argument(f"--{key}", type=Path, required=True)
    initial = parser.add_mutually_exclusive_group(required=True)
    initial.add_argument("--mechanism", type=Path, help="generate the initial field offline with Cantera")
    initial.add_argument("--initial", type=Path, help="reuse a frozen periodic flowini3d.h5 without Cantera")
    parser.add_argument("--ranks", type=int, choices=(1, 2), default=1)
    parser.add_argument("--transport", choices=("pinned", "device"), default="pinned")
    parser.add_argument("--checkpoint-only", action="store_true")
    parser.add_argument("--ode", nargs=2, type=float, metavar=("RTOL", "ATOL_Y"))
    parser.add_argument("--local-activity", type=float)
    parser.add_argument("--soret", action="store_true")
    args = parser.parse_args()
    manifest = json.loads(args.manifest.read_text())
    species = manifest["data"]["species"]
    if args.mechanism:
        from run_single_temperature_thermochemistry import load_phase
        gas = load_phase(args.mechanism, manifest["data"]["phase"])
        assert gas.species_names == species
    root = args.output.resolve()
    root.mkdir(parents=True, exist_ok=False)
    if args.initial:
        initial = root / "flowini3d.h5"
        copy_initial(args.initial, initial, CELLS, manifest)
    env = os.environ | {"ASTR_FORCE_MPI_TOPOLOGY": f"{args.ranks},1,1", "ASTR_GPU_HALO_TRANSPORT": args.transport}
    command = [str(args.mpiexec.resolve()), "--bind-to", "none", "-n", str(args.ranks), str(args.astr.resolve()), "run"]
    if args.local_activity is not None:
        command.insert(1, "--tag-output")

    def run(name, steps, restore=None, automatic=False, different_ode=False, different_activity=False):
        case = root / name
        ode = (args.ode[0], 2.*args.ode[1]) if different_ode else args.ode
        threshold = 0. if different_activity else args.local_activity
        datin = configure(case, steps, restore, automatic, not automatic, volume=not args.checkpoint_only, ode=ode,
                          local_activity=threshold, soret=args.soret)
        if restore is None and args.initial:
            (datin / "flowini3d.h5").hardlink_to(initial)
        elif restore is None:
            initial_file(datin / "flowini3d.h5", gas, manifest["mechanism_digest"])
        with (case / "run.log").open("w") as log:
            done = subprocess.run(command, cwd=case, env=env, stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT)
        log = (case / "run.log").read_text()
        if different_ode:
            assert done.returncode != 0 and "fixed single-temperature ODE tolerances do not match" in log, log[-6000:]
            return
        if different_activity:
            assert done.returncode != 0 and "fixed single-temperature local activity threshold does not match" in log, log[-6000:]
            return
        assert done.returncode == 0, log[-6000:]
        assert f"mechanism={manifest['mechanism_digest']}" in log and "ASTR_SINGLE_TEMPERATURE_CFL" in log
        if args.soret:
            assert "ASTR_SINGLE_TEMPERATURE SORET=on" in log
        if ode:
            observed = re.search(r"ASTR_SINGLE_TEMPERATURE_ODE rtol/atol_y=([^\n]+)", log).group(1)
            np.testing.assert_array_equal(np.array(observed.split(), dtype=float), ode)
        records = re.findall(r"ASTR_TIMESTEP complete_step=(\d+) .*?dt_used=\s*(\S+).*?dt_next=\s*(\S+)", log)
        expected = list(range(3 if restore else 1, steps + 1))
        assert [int(row[0]) for row in records] == expected, records
        if automatic:
            np.testing.assert_allclose([float(row[1]) for row in records], [1.e-9, 1.1e-9], rtol=1.e-14, atol=0.)
        else:
            assert all(float(row[1]) == DT for row in records)
        return case

    continuous = run("continuous", 4)
    restarted = run("restart", 4, restore=checkpoint(continuous, 2))
    if args.ode:
        run("reject_changed_ode", 4, restore=checkpoint(continuous, 2), different_ode=True)
    if args.local_activity:
        run("reject_changed_activity", 4, restore=checkpoint(continuous, 2), different_activity=True)
    q = state(continuous, 4, 5 + len(species))
    assert np.any(q != state(continuous, 2, 5 + len(species)))
    np.testing.assert_array_equal(q, state(restarted, 4, 5 + len(species)))
    if not args.checkpoint_only:
        fields = list((continuous / "outdat" / "production" / "fields").rglob("step000000000004/data.h5"))
        assert len(fields) == 1
        with h5py.File(fields[0]) as f:
            for field in ("density", "temperature", "pressure", *(f"mass_fraction_{s}" for s in species)):
                assert field in f and np.isfinite(f[field][...]).all(), field
            np.testing.assert_array_equal(f["density"][...], q[0])
            for s, name in enumerate(species):
                np.testing.assert_array_equal(f[f"mass_fraction_{name}"][...], q[5+s]/q[0])
    run("automatic", 2, automatic=True)
    archive_result = "" if args.checkpoint_only else ", HDF5 fields"
    print(f"{len(species)} species, NP={args.ranks}: normal ASTR fixed/automatic clocks{archive_result} and 2+2 restore")


if __name__ == "__main__":
    main()
