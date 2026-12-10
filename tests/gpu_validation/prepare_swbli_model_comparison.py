#!/usr/bin/env python3
"""Prepare the three frozen incident jumps, not three interchangeable q files."""

import argparse
import json
from pathlib import Path

import cantera as ct
import h5py
import numpy as np
from scipy.optimize import brentq

from air5_radau_reference import Air5RadauReference
from generate_air5_oblique_shock_states import normal_flux
from prepare_air5_mach4_case import ROOT, seed_profile


def conserved(rho, velocity, energy, fractions=()):
    return np.r_[rho, rho * velocity, rho * (energy + .5 * (velocity @ velocity)),
                 rho * np.asarray(fractions)]


def comparison_jumps():
    rows, air5 = seed_profile()
    p, t = float(rows[-1, 5]), float(rows[-1, 6])
    velocity = np.array([air5["edge_velocity"], 0., 0.])
    normal = np.asarray(air5["normal"])
    vn = float(velocity @ normal)
    # Match the ideal solver's equation of state. The common upstream speed
    # defines Mach 4 with the frozen AIR5 translational sound speed.
    gamma, gas_constant = 1.4, 287.1
    mn2 = vn**2 / (gamma * gas_constant * t)
    density_ratio = (gamma + 1.) * mn2 / ((gamma - 1.) * mn2 + 2.)
    pressure_ratio = 1. + 2. * gamma / (gamma + 1.) * (mn2 - 1.)
    t2 = t * pressure_ratio / density_ratio
    perfect = dict(pressure_Pa=[p, p * pressure_ratio], temperature_K=[t, t2],
                   R_J_kg_K=float(gas_constant), gamma=gamma,
                   q=[conserved(p / (gas_constant * t), velocity, gas_constant * t / (gamma - 1.)),
                      conserved(p * pressure_ratio / (gas_constant * t2),
                                velocity + (vn / density_ratio - vn) * normal,
                                gas_constant * t2 / (gamma - 1.))])

    gas = ct.Solution(str(ROOT / "chemMech/air5_park_single_temperature.yaml"), "air5")
    gas.TPY = t, p, {"N2": .767, "O2": .233}
    rho = gas.density
    q1 = conserved(rho, velocity, gas.int_energy_mass, gas.Y)
    h0 = gas.enthalpy_mass + .5 * vn**2
    normal_momentum = p + rho * vn**2

    # r = u_n,2/u_n,1. Mass/momentum give rho2 and p2; solving total
    # enthalpy for r gives the compressive root without freezing cp(T).
    def trial(r):
        density = rho / r
        p2 = normal_momentum - rho * vn**2 * r
        gas.TD = p2 / (density * (ct.gas_constant / gas.mean_molecular_weight)), density
        return gas.enthalpy_mass + .5 * (vn * r)**2 - h0

    ratio = brentq(trial, .25, .99, xtol=1.e-15)
    trial(ratio)
    q2 = conserved(gas.density, velocity + (vn * ratio - vn) * normal, gas.int_energy_mass, gas.Y)
    single = dict(pressure_Pa=[p, gas.P], temperature_K=[t, gas.T],
                  species=gas.species_names, q=[q1, q2])
    double = dict(pressure_Pa=air5["pressure"], temperature_K=air5["temperature"],
                  vibration_temperature_K=[air5["tv"]] * 2,
                  q=[air5["upstream_q"], air5["downstream_q"]])
    cases = dict(perfect=perfect, single=single, double=double)
    for state in cases.values():
        before, after = [normal_flux(np.asarray(q), pressure, normal)
                         for q, pressure in zip(state["q"], state["pressure_Pa"])]
        residual = max(abs(after - before) / np.maximum(1., np.maximum(abs(before), abs(after))))
        if residual > 2.e-12:
            raise ValueError(f"incident jump normal conservative flux residual {residual:.3g}")
        state["scaled_normal_flux_residual"] = residual
        state["q"] = np.asarray(state["q"]).tolist()
    geometry = dict(normal=normal.tolist(), angle_deg=air5["shock_angle_deg"],
                    x_top_m=air5["top_x"], x_wall_m=air5["geometric_wall_intersection_x"],
                    domain_m=air5["domain"], velocity_m_s=air5["edge_velocity"],
                    wall_temperature_K=air5["wall_temperature"])
    return geometry, cases


def prepare_single_case(path, manifest_path, cells, steps, ode_rtol=None, list_steps=0):
    geometry, cases = comparison_jumps()
    state = cases["single"]
    manifest = json.loads(manifest_path.read_text())
    if list(manifest["data"]["species"]) != state["species"]:
        raise ValueError("boundary fixture gas and build species differ")
    x, y, z = [np.linspace(0., length, dim + 1) for length, dim in zip(geometry["domain_m"], cells)]
    rows, _ = seed_profile()
    weight = np.interp(y, rows[:, 0], rows[:, 2]) / geometry["velocity_m_s"]
    weight[-1] = 1.
    wall_t = geometry["wall_temperature_K"]
    gas = ct.Solution(str(ROOT / "chemMech/air5_park_single_temperature.yaml"), "air5")
    profile = []
    for q_edge, p_edge, t_edge in zip(state["q"], state["pressure_Pa"], state["temperature_K"]):
        q_edge = np.asarray(q_edge)
        u_edge, composition = q_edge[1:4] / q_edge[0], q_edge[5:] / q_edge[0]
        line = []
        for w in weight:
            gas.TPY = wall_t + (t_edge - wall_t) * w, p_edge, composition
            line.append(conserved(gas.density, u_edge * w, gas.int_energy_mass, gas.Y))
        profile.append(np.asarray(line).T)
    nx, ny, nz = cells
    normal = geometry["normal"]
    behind = (normal[0] * (x[None, :] - geometry["x_top_m"]) + normal[1] * (y[:, None] - y[-1])) >= 0.
    xy_state = np.where(behind[None, :, :], profile[1][:, :, None], profile[0][:, :, None])
    q = np.broadcast_to(xy_state[:, None, :, :], (len(profile[0]), nz + 1, ny + 1, nx + 1))
    datin = path / "datin"
    datin.mkdir(parents=True, exist_ok=False)
    with h5py.File(datin / "flowini3d.h5", "x") as f:
        f["q"] = q
        f["swbli_inlet_q"] = xy_state[:, :, 0]
        f["swbli_top_q"] = xy_state[:, -1, :]
        f["mechanism_digest_ascii"] = np.frombuffer(manifest["mechanism_digest"].encode("ascii"), dtype=np.uint8).astype(np.int32)
    with h5py.File(datin / "grid.h5", "x") as f:
        zz, yy, xx = np.meshgrid(z, y, x, indexing="ij")
        for name, field in zip("xyz", (xx, yy, zz)):
            f[name] = field
    chemistry = "" if ode_rtol is None else f"&chemistry\n ode_rtol={ode_rtol:.17e}\n/\n"
    (datin / "input.case").write_text(f"""&case_options
 flowtype='singleswbli', use_gpu=.true., iomode='h'
/
&mesh
 ia={nx}, ja={ny}, ka={nz}, lihomo=.false., ljhomo=.false., lkhomo=.true.,
 lreadgrid=.true., gridfile='datin/grid.h5'
/
&physics
 nondimen=.false., lcomb=.true., diffterm=.true.,
 ref_tem=1500., ref_vel={geometry['velocity_m_s']:.17e}, ref_len={x[-1]/80.:.17e}, ref_den={state['q'][0][0]:.17e}
/
&numerics
 conschm='643e', difschm='643e', rkscheme='rk3', lfilter=.false., recon_schem=3, shkcrt=.05
/
&boundary
 bctype=11,50,41,51,1,1, twall=0,0,{wall_t:.17e},0,0,0, turbinf='free'
/
&initialization
 ninit=3, lrestart=.false.
/
{chemistry}""", encoding="ascii")
    (datin / "input.run").write_text(f"""&run_control
 max_steps={steps}
/
&timestep
 mode='fixed', fixed_dt=2.5e-10
/
&logging
 list_steps={list_steps}
/
&statistics
 enabled=.false.
/
""", encoding="ascii")
    (datin / "input.output").write_text("""&output
 directory='outdat/production', exact_restart=.false., host_budget_bytes=-1, device_budget_bytes=-1
/
&checkpoint
 enabled=.false.
/
&volume
 enabled=.false.
/
""", encoding="ascii")


def prepare_other_case(path, model, cells, steps, list_steps=0, savings=False):
    geometry, jumps = comparison_jumps()
    jump = jumps[model]
    axes = [np.linspace(0., length, n + 1) for length, n in zip(geometry["domain_m"], cells)]
    x, y, z = axes
    rows, air5 = seed_profile()
    u_ref = geometry["velocity_m_s"]
    w = np.interp(y, rows[:, 0], rows[:, 2]) / u_ref
    w[-1] = 1.
    tw = geometry["wall_temperature_K"]
    temp = [tw + (te - tw) * w for te in jump["temperature_K"]]
    edge = np.asarray(jump["q"])
    velocity = [w[:, None] * (q[1:4] / q[0]) for q in edge]
    behind = (geometry["normal"][0] * (x[None, :] - geometry["x_top_m"])
              + geometry["normal"][1] * (y[:, None] - y[-1])) >= 0.
    datin = path / "datin"
    datin.mkdir(parents=True, exist_ok=False)
    nx, ny, nz = cells
    if model == "perfect":
        gas = jump["R_J_kg_K"]
        t_ref = jump["temperature_K"][0]
        rho_ref = edge[0, 0]
        length = x[-1]
        mu = 1.716e-5 * (t_ref / 273.15)**1.5 * (273.15 + 110.4) / (t_ref + 110.4)
        reynolds, mach = rho_ref * u_ref * length / mu, u_ref / np.sqrt(jump["gamma"] * gas * t_ref)
        density = [p / (gas*t) for p, t in zip(jump["pressure_Pa"], temp)]
        profile = [np.c_[r/rho_ref, u/u_ref, t/t_ref] for r, u, t in zip(density, velocity, temp)]
        xy = np.where(behind[:, :, None], profile[1][:, None, :], profile[0][:, None, :])
        with h5py.File(datin / "flowini3d.h5", "x") as f:
            for c, name in enumerate(("ro", "u1", "u2", "u3", "t")):
                f[name] = np.broadcast_to(xy[None, :, :, c], (nz+1, ny+1, nx+1))
        with (datin / "inlet.prof").open("x") as out:
            out.write("# density=provided pressure=provided\n#\n0 0 0 0\n# rho u v T p\n")
            np.savetxt(out, np.c_[profile[0][:, [0, 1, 2, 4]], np.full_like(y, 1./(jump["gamma"]*mach**2))])
        coords = [a / length for a in axes]
        name, ninit, turb = "swbli_prescribed", 3, "prof"
        phys = f"nondimen=.true., ref_tem={t_ref:.17e}, reynolds={reynolds:.17e}, mach={mach:.17e}"
        boundary = f", xrhjump={geometry['x_top_m']/length:.17e}, angshk={geometry['angle_deg']}"
        wall, dt = tw/t_ref, 2.5e-10*u_ref/length
        chemistry = ""
    else:
        gas = Air5RadauReference(ROOT / "chemMech/air5_kimjo12.json")
        fractions = edge[0, 5:10] / edge[0, 0]
        rgas = gas.gas_constant @ fractions
        profile = []
        tv = tw + (jump["vibration_temperature_K"][0]-tw)*w
        for p, t, u in zip(jump["pressure_Pa"], temp, velocity):
            rho = p / (rgas*t)
            profile.append(np.array([np.r_[r, r*ui, gas.q5_from_state(r, r*ui, r*fractions, ev, ti),
                                           r*fractions, ev]
                                     for r, ti, ui, em in zip(rho, t, u, tv)
                                     for ev in [gas.ev_from_tv(r*fractions, em)]]))
        xy = np.where(behind[:, :, None], profile[1][:, None, :], profile[0][:, None, :])
        x_origin = air5["x_origin"]
        with (datin / "air5_hbl_profile.dat").open("x") as out:
            out.write(f"# x_origin={x_origin:.17e}\n")
            np.savetxt(out, np.c_[y, profile[0][:, 0], velocity[0], np.full_like(y, jump["pressure_Pa"][0]),
                                temp[0], tv, np.broadcast_to(fractions, (ny+1, 5))])
        with (datin / "air5_hbl_initial_field.dat").open("x") as out:
            out.write(f"# ASTR_AIR5_HBL_INITIAL_FIELD_V1\n# x_origin={x_origin:.17e}\n{nx+1} {ny+1}\n")
            for i, xi in enumerate(x):
                np.savetxt(out, np.c_[np.full_like(y, xi), y, xy[:, i, :]])
        (datin / "air5_hbl_domain.dat").write_text("air5_hbl_domain_v1\n" +
            " ".join(f"{a[-1]:.17e}" for a in axes) + "\n", encoding="ascii")
        with (datin / "air5_incident_shock.dat").open("x") as out:
            out.write("air5_incident_shock_v1\n")
            np.savetxt(out, [np.r_[geometry["x_top_m"], y[-1], geometry["normal"]]])
            np.savetxt(out, edge)
        coords = axes
        name, ninit, turb = "air5sbli", 0, "free"
        phys = (f"nondimen=.false., lcomb=.true., num_species=5, ref_tem=1500., ref_vel={u_ref:.17e}, "
                f"ref_len={air5['ref_len']:.17e}, ref_den={edge[0,0]:.17e}")
        boundary, wall, dt = "", tw, 2.5e-10
        chemistry = """&chemistry
 top_mode='prescribed', source_mode='coupled', source_evaluation='source-only', compensation='on',
 step_history='off', convection_limiter='symmetric_species', diffusion_limiter='layered',
""" + (" ode_rtol=3.1622776601683795e-9, local_activity_threshold=3.1622776601683795, local_vt_threshold=1.e-4,\n"
       if savings else "") + "/\n"
    with h5py.File(datin / "grid.h5", "x") as f:
        zz, yy, xx = np.meshgrid(*coords[::-1], indexing="ij")
        for axis, field in zip("xyz", (xx, yy, zz)):
            f[axis] = field
    (datin / "input.case").write_text(f"""&case_options
 flowtype='{name}', use_gpu=.true., iomode='h'
/
&mesh
 ia={nx}, ja={ny}, ka={nz}, lihomo=.false., ljhomo=.false., lkhomo=.true.,
 lreadgrid=.true., gridfile='datin/grid.h5'
/
&physics
 {phys}, diffterm=.true.
/
&numerics
 conschm='643e', difschm='643e', rkscheme='rk3', lfilter=.false., recon_schem=3, shkcrt=.05
/
&boundary
 bctype=11,50,41,51,1,1, twall=0,0,{wall:.17e},0,0,0, turbinf='{turb}'{boundary}
/
&initialization
 ninit={ninit}, lrestart=.false.
/
{chemistry}""", encoding="ascii")
    (datin / "input.run").write_text(f"""&run_control
 max_steps={steps}
/
&timestep
 mode='fixed', fixed_dt={dt:.17e}
/
&logging
 list_steps={list_steps}
/
&statistics
 enabled=.false.
/
""", encoding="ascii")
    (datin / "input.output").write_text("""&output
 directory='outdat/production', exact_restart=.false., host_budget_bytes=-1, device_budget_bytes=-1
/
&checkpoint
 enabled=.false.
/
&volume
 enabled=.false.
/
""", encoding="ascii")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--single-case", type=Path)
    parser.add_argument("--perfect-case", type=Path)
    parser.add_argument("--double-case", type=Path)
    parser.add_argument("--double-savings", action="store_true")
    parser.add_argument("--manifest", type=Path)
    parser.add_argument("--cells", type=int, nargs=3, default=(64, 128, 16))
    parser.add_argument("--steps", type=int, default=13)
    parser.add_argument("--ode-rtol", type=float)
    parser.add_argument("--list-steps", type=int, default=0)
    args = parser.parse_args()
    geometry, jumps = comparison_jumps()
    report = dict(geometry=geometry, jumps=jumps, timing=dict(warmup=3, complete_steps=10, rounds=2),
                  scope="Incident boundary data only; no CFD progression or timing")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("x") as out:
        json.dump(report, out, indent=2, allow_nan=False)
        out.write("\n")
    if args.single_case:
        if not args.manifest:
            parser.error("--single-case requires the generated NASA9 --manifest")
        prepare_single_case(args.single_case, args.manifest, args.cells, args.steps, args.ode_rtol, args.list_steps)
    if args.perfect_case:
        prepare_other_case(args.perfect_case, "perfect", args.cells, args.steps, args.list_steps)
    if args.double_case:
        prepare_other_case(args.double_case, "double", args.cells, args.steps, args.list_steps, args.double_savings)


if __name__ == "__main__":
    main()
