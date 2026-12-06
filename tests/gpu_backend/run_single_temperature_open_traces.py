#!/usr/bin/env python3
"""Compare the single-temperature GPU open-face states with Cantera."""

import argparse
import json
from pathlib import Path
import subprocess

import h5py
import numpy as np

from run_single_temperature_thermochemistry import load_phase


def conserved(gas, temperature, pressure, y, velocity):
    gas.TPY = temperature, pressure, y
    density = gas.density
    return np.r_[density, density*velocity,
                 density*(gas.int_energy_mass+.5*(velocity @ velocity)), density*gas.Y]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("candidate", "mechanism", "initial", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    args = parser.parse_args()
    target = json.loads((args.initial/"reference_and_targets.json").read_text())
    gas = load_phase(args.mechanism, "gas_mix")
    assert gas.species_names == target["species"]
    with h5py.File(args.initial/"flowini3d.h5") as f:
        interior = f["q"][:,0,0,-1]
    y_out,velocity = interior[5:]/interior[0],interior[1:4]/interior[0]
    gas.TDY = 1000.,interior[0],y_out
    gas.UV = interior[4]/interior[0]-.5*(velocity @ velocity),1./interior[0]
    t_out = gas.T
    t_in,mdot,p_out,y_in = (target[k] for k in (
        "inlet_temperature_K","inlet_mass_flux_kg_m2_s","outlet_pressure_Pa","inlet_mass_fractions"))
    references,rows = [],[]
    for p_in,pres_out in ((.98*p_out,p_out),(p_out,.99*p_out),(1.02*p_out,1.01*p_out)):
        rows.append(np.r_[t_in,mdot,pres_out,p_in,t_out,y_in,interior])
        gas.TPY = t_in,p_in,y_in
        expected_in = conserved(gas,t_in,p_in,y_in,np.array([mdot/gas.density,0.,0.]))
        expected_out = conserved(gas,t_out,pres_out,y_out,velocity)
        references.append(np.stack((expected_in,expected_out)))
    invalid = rows[1].copy()
    invalid[1] = -mdot
    invalid[5+gas.n_species+1] *= -1.
    rows.append(invalid)
    args.output.mkdir(parents=True,exist_ok=False)
    inp,dst=args.output/"input.bin",args.output/"trace.bin"
    with inp.open("xb") as f:
        np.array([len(rows)],dtype="<i4").tofile(f)
        np.array(rows,dtype="<f8").tofile(f)
    subprocess.run([args.candidate.resolve(),inp,dst,"boundary-trace"],check=True)
    with dst.open("rb") as f:
        status=np.fromfile(f,dtype="<i4",count=2*len(rows)).reshape(-1,2)
        calculated=np.fromfile(f,dtype="<f8").reshape(len(rows),2,5+gas.n_species)
    assert np.all(status[:3]==0) and np.all(status[3]==9), status
    references=np.array(references)
    scaled=np.abs(calculated[:3]-references)/np.maximum(1.,np.abs(references))
    assert np.max(scaled) <= 2.e-10
    assert np.all(calculated[:3,0,1]==mdot)
    assert np.all(calculated[:3,:,5:]>=0.)
    np.testing.assert_allclose(calculated[:3,:,5:].sum(axis=2),calculated[:3,:,0],atol=0.,
                               rtol=128*np.finfo(float).eps)
    report=dict(max_inlet_scaled=float(np.max(scaled[:,0])),max_outlet_scaled=float(np.max(scaled[:,1])),
                inlet_mass_flux=mdot,valid_rows=len(references),reverse_status=status[3].tolist())
    (args.output/"report.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report))


if __name__ == "__main__":
    main()
