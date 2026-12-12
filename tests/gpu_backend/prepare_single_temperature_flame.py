#!/usr/bin/env python3
"""Prepare planar premixed hydrogen flame initial HDF5 inputs offline."""

import argparse
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np

from analyze_single_temperature_flame import crossing
from run_single_temperature_thermochemistry import load_phase


PRESSURE = 101325.
INLET_TEMPERATURE = 300.
X_INLET = -.008
TRANSVERSE = 5


def remove_negative_traces(gas, y):
    """Use H2 and O2 as the H and O donors for this premixed reference only."""
    species = gas.species_names
    atom = np.array([[gas.n_atoms(s,e)*gas.atomic_weight(e)/gas.molecular_weights[s]
                      for s in range(len(species))] for e in gas.element_names])
    hydrogen, oxygen = [gas.element_index(s) for s in ("H","O")]
    h2,o2 = [gas.species_index(s) for s in ("H2","O2")]
    deficit = np.maximum(-y,0.)
    elements = deficit @ atom.T
    if any(np.any(elements[:,e] != 0.) for e in range(gas.n_elements) if e not in (hydrogen,oxygen)):
        raise ValueError("negative species contains elements other than H or O")
    result = y+deficit
    result[:,h2] -= elements[:,hydrogen]
    result[:,o2] -= elements[:,oxygen]
    tolerance = 128.*np.finfo(float).eps
    if np.any(result < 0.) or np.max(abs(result.sum(axis=1)-1.)) > tolerance:
        raise ValueError("reference composition cannot be imported as a nonnegative mixture")
    difference = np.max(abs((result-y) @ atom.T))
    if difference > 2.*np.finfo(float).eps:
        raise ValueError("initial reference correction did not preserve elemental proportions")
    return result,dict(max_element_change=float(difference),max_correction=float(np.max(abs(result-y))),
                       negative_nodes=int(np.sum(np.any(y<0.,axis=1))),min_reference_Y=float(np.min(y)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("reference","mechanism","manifest","output"):
        parser.add_argument(f"--{name}",type=Path,required=True)
    parser.add_argument("--nx",type=int,required=True)
    parser.add_argument("--outlet-mm",type=float,choices=(32.,64.),required=True)
    parser.add_argument("--transverse-spacing",type=float,required=True,help="uniform y and z spacing in m")
    args = parser.parse_args()
    if args.nx < 5 or args.transverse_spacing <= 0.:
        parser.error("invalid grid size")
    manifest = json.loads(args.manifest.read_text())
    gas = load_phase(args.mechanism,manifest["data"]["phase"])
    ref = np.genfromtxt(args.reference,names=True,delimiter=",")
    names = gas.species_names
    if list(ref.dtype.names[4:]) != names or names != manifest["data"]["species"]:
        raise ValueError("reference species do not match the generated mechanism")
    x,t,u = ref["x_m"],ref["T_K"],ref["u_m_s"]
    middle = crossing(x,t,.5*(t[0]+t[-1]))
    xr = x-middle
    xx = np.linspace(X_INLET,args.outlet_mm*1.e-3,args.nx+1)
    if not xr[0] <= xx[0] < xx[-1] <= xr[-1]:
        raise ValueError("ASTR grid extends beyond the reference")
    temperature = np.interp(xx,xr,t)
    shift = -.25*u[0]
    speed = np.interp(xx,xr,u)+shift
    raw_y = np.column_stack([np.interp(xx,xr,ref[s]) for s in names])
    tolerance = 128.*np.finfo(float).eps
    if np.max(abs(raw_y.sum(axis=1)-1.)) > tolerance:
        raise ValueError("reference mass fractions are not closed; regenerate the reference")
    gas.TPX = INLET_TEMPERATURE,PRESSURE,"H2:2,O2:1,N2:3.76"
    inlet_mass_flux = gas.density*(u[0]+shift)
    inlet_Y = gas.Y.tolist()
    # An inert species absent at the inlet has no source or diffusive flux at Y=0.
    absent = [i for i,y in enumerate(inlet_Y) if y == 0. and i not in manifest["data"]["active_species"]]
    inert_noise = float(np.max(abs(raw_y[:,absent]),initial=0.))
    if inert_noise > tolerance:
        raise ValueError("reference contains nonzero inert species absent from the specified inlet")
    raw_y[:,absent] = 0.
    composition,adjustment = remove_negative_traces(gas,raw_y)
    q = np.zeros((5+len(names),len(xx)))
    for i,(yy,tt,v) in enumerate(zip(composition,temperature,speed)):
        gas.set_unnormalized_mass_fractions(yy)
        gas.TP = tt,PRESSURE
        density = gas.density
        q[:,i] = np.r_[density,density*v,0.,0.,density*(gas.int_energy_mass+.5*v*v),density*yy]

    transverse = args.transverse_spacing*np.arange(TRANSVERSE+1)
    shape = (len(transverse),len(transverse),len(xx))
    args.output.mkdir(parents=True,exist_ok=False)
    with h5py.File(args.output/"grid.h5","x") as f:
        f["x"] = np.broadcast_to(xx[None,None,:],shape)
        f["y"] = np.broadcast_to(transverse[None,:,None],shape)
        f["z"] = np.broadcast_to(transverse[:,None,None],shape)
    digest = manifest["mechanism_digest"]
    with h5py.File(args.output/"flowini3d.h5","x") as f:
        f["q"] = np.broadcast_to(q[:,None,None,:],(len(q),*shape))
        f["mechanism_digest_ascii"] = np.frombuffer(digest.encode("ascii"),dtype="u1").astype("i4")
    result = dict(reference=str(args.reference),reference_sha256=hashlib.sha256(args.reference.read_bytes()).hexdigest(),
                  mechanism_digest=digest,species=names,reference_speed_m_s=float(u[0]),
                  galilean_velocity_shift_m_s=float(shift),nx=args.nx,x_bounds_m=[float(xx[0]),float(xx[-1])],
                  dy_dz_m=args.transverse_spacing,transverse_intervals=TRANSVERSE,
                  inlet_temperature_K=INLET_TEMPERATURE,inlet_mass_fractions=inlet_Y,
                  inlet_mass_flux_kg_m2_s=float(inlet_mass_flux),outlet_pressure_Pa=PRESSURE,
                  max_mass_closure=float(np.max(abs(q[5:].sum(axis=0)/q[0]-1.))),
                  inlet_absent_inerts=[names[i] for i in absent],max_abs_inert_correction=inert_noise,**adjustment)
    (args.output/"reference_and_targets.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2))


if __name__ == "__main__":
    main()
