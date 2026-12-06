#!/usr/bin/env python3
"""Exercise the open-x single-temperature GPU stage on a constant and flame profile."""

import argparse
import json
import os
from pathlib import Path
import subprocess

import h5py
import numpy as np

from run_single_temperature_thermochemistry import load_phase


def write_probe(path, state, targets, dt, inverse, steps):
    with path.open("xb") as f:
        np.array([len(state)-1,steps],dtype="<i4").tofile(f)
        np.array([dt,*inverse],dtype="<f8").tofile(f)
        np.array(targets,dtype="<f8").tofile(f)
        np.asarray(state,dtype="<f8").tofile(f)


def run_probe(args, n, backend, form, input_file, output_dir, rows, columns):
    stem=f"np{n}_{backend}"
    path=output_dir/(stem+".bin")
    mpi=os.environ | {"OMPI_MCA_pml":"ucx" if backend=="device" else "ob1",
        "OMPI_MCA_btl":"self,vader,tcp","OMPI_MCA_osc":"pt2pt","OMPI_MCA_coll":"^cuda,hcoll,ucc",
        "OMPI_MCA_opal_cuda_support":"1" if backend=="device" else "0"}
    with (output_dir/(stem+".log")).open("w") as log:
        subprocess.run([args.mpiexec.resolve(),"--bind-to","none","-n",str(n),
                        args.candidate.resolve(),input_file,path,backend,form],
                       env=mpi,stdout=log,stderr=subprocess.STDOUT,check=True)
    result=np.fromfile(path,dtype="<f8").reshape(rows,columns)
    assert np.isfinite(result).all() and (result[:,0]>0.).all() and (result[:,-2:]>0.).all()
    assert (result[:,5:-2]>=0.).all()
    np.testing.assert_allclose(result[:,5:-2].sum(axis=1),result[:,0],atol=0.,
                               rtol=128*np.finfo(float).eps)
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("candidate","mpiexec","mechanism","initial","output"):
        parser.add_argument(f"--{name}",type=Path,required=True)
    args=parser.parse_args()
    summary=json.loads((args.initial/"reference_and_targets.json").read_text())
    gas=load_phase(args.mechanism,"gas_mix")
    assert gas.species_names==summary["species"]
    with h5py.File(args.initial/"flowini3d.h5") as f:
        flame=f["q"][:,0,0,:].T
    with h5py.File(args.initial/"grid.h5") as f:
        spacing=[f["x"][0,0,1]-f["x"][0,0,0],f["y"][0,1,0]-f["y"][0,0,0],f["z"][1,0,0]-f["z"][0,0,0]]
    inlet_t,inlet_mdot,outlet_p,inlet_y=(summary[k] for k in (
        "inlet_temperature_K","inlet_mass_flux_kg_m2_s","outlet_pressure_Pa","inlet_mass_fractions"))
    gas.TPY=inlet_t,outlet_p,inlet_y
    rho=gas.density
    u=inlet_mdot/rho
    constant_point=np.r_[rho,inlet_mdot,0.,0.,rho*(gas.int_energy_mass+.5*u*u),rho*gas.Y]
    constant=np.repeat(constant_point[None,:],49,axis=0)
    # Low acoustic CFL for the first integration check; no long-time acceptance claimed.
    tests=[("constant",constant,"open-transport"),("flame_transport",flame,"open-transport"),
           ("flame_strang",flame,"open-strang")]
    args.output.mkdir(parents=True,exist_ok=False)
    records={}
    for name,initial,form in tests:
        out=args.output/name
        out.mkdir()
        input_file=out/"input.bin"
        write_probe(input_file,initial,[inlet_t,inlet_mdot,outlet_p,*inlet_y],
                    2.e-9,1./np.asarray(spacing),4)
        owner=run_probe(args,1,"pinned",form,input_file,out,len(initial),initial.shape[1]+2)
        duplicate=run_probe(args,2,"device",form,input_file,out,len(initial),initial.shape[1]+2)
        np.testing.assert_array_equal(duplicate,owner)
        drift=float(np.max(abs(owner[:,:-2]-initial)/np.maximum(1.,abs(initial))))
        if name=="constant":
            assert drift <= 2.e-12
            np.testing.assert_allclose(owner[:,-2:],np.broadcast_to([outlet_p,inlet_t],owner[:,-2:].shape),
                                       atol=0.,rtol=2.e-12)
        else:
            assert drift > 1.e-14
        records[name]=dict(steps=4,nodes=len(initial),scaled_change=drift,one_two_ranks_bitwise=True,
                           min_species=float(owner[:,5:-2].min()),temperature_min_K=float(owner[:,-1].min()),
                           temperature_max_K=float(owner[:,-1].max()))
        print(json.dumps({name:records[name]}),flush=True)
    (args.output/"report.json").write_text(json.dumps(records,indent=2)+"\n")


if __name__=="__main__":
    main()
