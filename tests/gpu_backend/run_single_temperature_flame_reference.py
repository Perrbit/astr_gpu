#!/usr/bin/env python3
"""Generate offline, grid-refined Cantera references for a candidate planar flame."""

import argparse
import json
from pathlib import Path

import cantera as ct
import numpy as np

from run_single_temperature_thermochemistry import load_phase


def report(flame):
    t, x, u, rho, y = flame.T, flame.grid, flame.velocity, flame.density, flame.Y
    assert np.all(np.isfinite(t)) and np.all(np.diff(x) > 0.) and np.all(rho > 0.)
    assert np.all(np.isfinite(y)) and np.all(y.sum(axis=0) > 0.)
    t_mid = .5 * (t[0] + t[-1])
    i = np.flatnonzero((t[:-1] < t_mid) & (t[1:] >= t_mid))[0]
    centre = x[i] + (x[i+1] - x[i]) * (t_mid - t[i]) / (t[i+1] - t[i])
    mdot = rho * u
    return dict(points=len(x), actual_width_m=float(x[-1] - x[0]), speed_m_s=float(u[0]),
                thermal_thickness_m=float((t[-1] - t[0]) / np.max(np.gradient(t, x))),
                min_spacing_m=float(np.min(np.diff(x))), max_temperature_K=float(np.max(t)),
                burned_temperature_K=float(t[-1]), mass_flux_kg_m2_s=float(mdot[0]),
                relative_mass_flux_spread=float(np.ptp(mdot) / mdot[0]),
                thermal_midpoint_m=float(centre), signed_min_mass_fraction=float(np.min(y)),
                mass_fraction_closure=float(np.max(abs(y.sum(axis=0)-1.))))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("mechanism", "manifest", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    for name in ("phi", "temperature", "pressure"):
        parser.add_argument(f"--{name}", type=float, required=True)
    parser.add_argument("--width", type=float, nargs="+", required=True)
    parser.add_argument("--soret", action="store_true", help="include mixture-averaged thermal diffusion")
    parser.add_argument("--tight-steady", action="store_true", help="finish with a fixed-grid solve at tighter tolerances")
    args = parser.parse_args()
    manifest = json.loads(args.manifest.read_text())
    definition = manifest["data"]
    gas = load_phase(args.mechanism, definition["phase"])
    assert gas.species_names == definition["species"]
    args.output.mkdir(parents=True, exist_ok=False)
    results = dict(cantera=ct.__version__, mechanism_digest=manifest["mechanism_digest"], phase=definition["phase"],
                   phi=args.phi, unburned_temperature_K=args.temperature, pressure_Pa=args.pressure,
                   fuel="H2", oxidizer="O2:1,N2:3.76", transport="mixture-averaged", gradient_basis="mole",
                   soret=args.soret, tight_steady=args.tight_steady, species=gas.species_names, grids=[])
    for case, width in enumerate(args.width):
        gas.TP = args.temperature, args.pressure
        gas.set_equivalence_ratio(args.phi, "H2:1", "O2:1,N2:3.76")
        flame = ct.FreeFlame(gas, width=width)
        flame.transport_model = "mixture-averaged"
        flame.flux_gradient_basis = "molar"
        flame.soret_enabled = args.soret
        slopes = (.08, .04, .02, .01, None) if args.tight_steady else (.08, .04, .02, .01)
        for level, slope in enumerate(slopes):
            if slope is None:
                flame.flame.set_steady_tolerances(default=(1.e-12, 1.e-13), Y=(1.e-12, 1.e-17))
                flame.solve(loglevel=0, refine_grid=False)
            else:
                flame.set_refine_criteria(ratio=3., slope=slope, curve=2.*slope)
                flame.solve(loglevel=0, auto=level == 0)
            diagnostics = dict(requested_width_m=width, slope=slope, **report(flame))
            results["grids"].append(diagnostics)
            profile = args.output / f"width{case}_refinement{level}.csv"
            np.savetxt(profile, np.column_stack((flame.grid, flame.T, flame.velocity, flame.density, flame.Y.T)),
                       delimiter=",", header="x_m,T_K,u_m_s,rho_kg_m3," + ",".join(gas.species_names), comments="")
            print(json.dumps(diagnostics), flush=True)
            (args.output / "report.json").write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    main()
