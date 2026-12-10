#!/usr/bin/env python3
"""Independent steady, inviscid relaxation from a prescribed neutral-air state."""

import argparse
import json
from pathlib import Path

import cantera as ct
import numpy as np
from scipy.integrate import solve_ivp

from run_single_temperature_thermochemistry import load_phase


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mechanism", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    gas = load_phase(args.mechanism, "air5")
    gas.TPY = 4800., 101325., "N2:.767,O2:.233"
    velocity0 = 850.
    y0 = gas.Y
    initial = np.r_[gas.T, y0]
    gas_constants = ct.gas_constant / gas.molecular_weights
    mass_flux = gas.density * velocity0
    momentum_flux = gas.P + mass_flux * velocity0
    total_enthalpy = gas.enthalpy_mass + .5 * velocity0**2
    momentum_per_mass = momentum_flux / mass_flux

    def recover(t, y):
        r = gas_constants @ y
        # Choose the subsonic root continuous with the prescribed post-shock state.
        separation = np.sqrt(momentum_per_mass**2 - 4. * r * t)
        velocity = 2. * r * t / (momentum_per_mass + separation)
        gas.set_unnormalized_mass_fractions(y)
        gas.TD = t, mass_flux / velocity
        return velocity, r, separation

    def rhs(_, state):
        t, y = state[0], state[1:]
        velocity, r, separation = recover(t, y)
        dy = gas.net_production_rates * gas.molecular_weights / mass_flux
        h = gas.partial_molar_enthalpies / gas.molecular_weights
        # Differentiate h + u^2/2 = const and u^2 - (P_flux/m_flux) u + R T = 0.
        dtemp = -(h @ dy + velocity * t * (gas_constants @ dy) / separation) / (
            gas.cp_mass + velocity * r / separation)
        return np.r_[dtemp, dy]

    x = np.r_[0., np.geomspace(1.e-7, .2, 96)]
    solution = solve_ivp(rhs, (x[0], x[-1]), initial, t_eval=x,
                         method="BDF", rtol=1.e-10, atol=np.r_[1.e-7, np.full(gas.n_species, 1.e-15)])
    if not solution.success:
        raise RuntimeError(solution.message)

    elements = [[gas.n_atoms(s, e) / gas.molecular_weights[s] for s in range(gas.n_species)]
                for e in gas.element_names]
    elements = np.asarray(elements)
    rows = []
    for distance, z in zip(x, solution.y.T):
        t, y = z[0], z[1:]
        velocity, _, _ = recover(t, y)
        rows.append(np.r_[distance, t, gas.P, gas.density, velocity, y,
                          (gas.P + gas.density * velocity**2) / momentum_flux - 1.,
                          (gas.enthalpy_mass + .5 * velocity**2) / total_enthalpy - 1.,
                          (elements @ y) / (elements @ y0) - 1.])
    rows = np.asarray(rows)
    oxygen = gas.species_index("O")
    assert np.isfinite(rows).all() and np.min(solution.y[1:]) >= 0.
    assert solution.y[1 + oxygen, -1] > y0[oxygen] and solution.y[0, -1] < initial[0]
    invariants = np.max(abs(rows[:, -4:]), axis=0)
    assert np.max(invariants) <= 1.e-8, invariants
    args.output.mkdir(parents=True, exist_ok=False)
    columns = ["distance_m", "temperature_K", "pressure_Pa", "density_kg_m3", "velocity_m_s",
               *[f"Y_{s}" for s in gas.species_names], "momentum_flux_rel", "total_enthalpy_rel",
               *[f"element_{e}_rel" for e in gas.element_names]]
    np.savetxt(args.output / "profile.csv", rows, delimiter=",", header=",".join(columns), comments="")
    report = dict(initial=dict(zip(columns, rows[0].tolist())),
                  final=dict(zip(columns, rows[-1].tolist())),
                  max_conservation_relative=dict(zip(columns[-4:], invariants.tolist())))
    (args.output / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
