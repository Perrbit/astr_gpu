#!/usr/bin/env python3
"""Validate the complete-step open flame path, output, and continuation identity."""

import argparse
import json
from pathlib import Path
import re
import subprocess
import sys

import h5py
import numpy as np

from run_single_temperature_astr import checkpoint, state
from run_single_temperature_performance import benchmark_environment

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"scripts"/"input"))
from convert_legacy_input import namelist


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("astr","mpiexec","initial","output"):
        parser.add_argument(f"--{name}",type=Path,required=True)
    parser.add_argument("--soret", action="store_true")
    args=parser.parse_args()
    source=args.initial.resolve()
    target=json.loads((source/"reference_and_targets.json").read_text())
    nx=target["nx"]
    transverse=target["transverse_intervals"]
    args.output.mkdir(parents=True,exist_ok=False)
    with h5py.File(source/"flowini3d.h5") as f:
        rho=float(f["q"][0,0,0,0])
    pressure=target["outlet_pressure_Pa"]
    mdot=target["inlet_mass_flux_kg_m2_s"]

    def run(label,np_rank,restore=None,change_target=False,automatic=False,change_soret=False):
        case=args.output.resolve()/label
        datin=case/"datin"
        datin.mkdir(parents=True)
        (case/"outdat"/"production").mkdir(parents=True)
        if restore is None:
            for filename in ("grid.h5","flowini3d.h5"):
                (datin/filename).hardlink_to(source/filename)
        (datin/"input.case").write_text(namelist(dict(
            case_options=dict(flowtype="premixed",use_gpu=True,iomode="h"),
            mesh=dict(ia=nx,ja=transverse,ka=transverse,lreadgrid=True,gridfile="datin/grid.h5",
                      lihomo=False,ljhomo=True,lkhomo=True),
            physics=dict(nondimen=False,lcomb=True,diffterm=True,ref_tem=target["inlet_temperature_K"],
                         ref_vel=mdot/rho,ref_len=target["x_bounds_m"][1]-target["x_bounds_m"][0],ref_den=rho),
            numerics=dict(conschm="643e",difschm="643e",rkscheme="rk3",lfilter=False),
            chemistry=dict(single_temperature_soret=args.soret != change_soret),
            boundary=dict(bctype=[11,21,1,1,1,1]),
            premixed_boundary=dict(inlet_temperature=target["inlet_temperature_K"],inlet_mass_flux=mdot,
                                   outlet_pressure=1.01*pressure if change_target else pressure,
                                   inlet_mass_fractions=target["inlet_mass_fractions"]),
            initialization=dict(ninit=3,lrestart=False))))
        timestep=(dict(mode="auto",cfl_target=.5,initial_dt=1.e-9,max_dt=2.e-9,growth_factor=1.1)
                  if automatic else dict(mode="fixed",fixed_dt=2.e-9))
        (datin/"input.run").write_text(namelist(dict(run_control=dict(max_steps=4),timestep=timestep,
                                                   logging=dict(list_steps=1),statistics=dict(enabled=False))))
        options=dict(directory="outdat/production",exact_restart=False,host_budget_bytes=-1,device_budget_bytes=-1)
        if restore:
            options.update(restore_directory=str(restore),restart_output="override")
        (datin/"input.output").write_text(namelist(dict(
            output=options,checkpoint=dict(enabled=True,mode="steps",interval_steps=2,keep=2),
            volume=dict(enabled=True,mode="steps",interval_steps=2))))
        env=benchmark_environment(np_rank,"device" if np_rank==2 else "pinned",1,3,"x")
        env.pop("ASTR_BENCHMARK_WALL_WINDOW")
        with (case/"run.log").open("w") as log:
            result=subprocess.run([args.mpiexec.resolve(),"--bind-to","none","-n",str(np_rank),args.astr.resolve(),"run"],
                                  cwd=case,env=env,stdin=subprocess.DEVNULL,stdout=log,stderr=subprocess.STDOUT)
        log=(case/"run.log").read_text()
        if change_target:
            assert result.returncode and "grid or boundary targets do not match" in log,log[-6000:]
            return case,[]
        if change_soret:
            assert result.returncode and "single-temperature Soret setting does not match" in log,log[-6000:]
            return case,[]
        assert result.returncode==0,log[-6000:]
        cfl=[float(x) for x in re.findall(r"ASTR_SINGLE_TEMPERATURE_CFL step=\s*\d+\s+C_upper=\s*(\S+)",log)]
        assert len(cfl)==(2 if restore else 4) and max(cfl)<=.5
        if automatic:
            dts=[float(x) for x in re.findall(r"ASTR_TIMESTEP complete_step=\d+ .*?dt_used=\s*(\S+)",log)]
            np.testing.assert_allclose(dts,[1.e-9,1.1e-9,1.21e-9,1.331e-9],rtol=1.e-14,atol=0.)
        return case,cfl

    one,cfl_one=run("one",1)
    two,cfl_two=run("two",2)
    restored,cfl_restart=run("restored",2,restore=checkpoint(two,2))
    run("wrong_pressure",2,restore=checkpoint(two,2),change_target=True)
    if args.soret:
        run("wrong_soret",2,restore=checkpoint(two,2),change_soret=True)
    _,cfl_auto=run("automatic",2,automatic=True)
    q1,q2,qr=(state(case,4,5+len(target["species"])) for case in (one,two,restored))
    np.testing.assert_array_equal(q1,q2)
    np.testing.assert_array_equal(qr,q2)
    path,=list((two/"outdat"/"production"/"fields").rglob("step000000000004/data.h5"))
    with h5py.File(path) as f:
        assert f.attrs["phase"]==b"completed_step"
        np.testing.assert_array_equal(f["density"][...],q2[0])
        for i,name in enumerate(target["species"]):
            np.testing.assert_array_equal(f[f"mass_fraction_{name}"][...],q2[5+i]/q2[0])
    data=dict(np1_cfl=cfl_one,np2_cfl=cfl_two,restarted_cfl=cfl_restart,automatic_cfl=cfl_auto,
              np1_np2_bitwise=True,restart_bitwise=True,species_output_bitwise=True,
              boundary_target_mismatch_rejected=True,soret=args.soret)
    print(json.dumps(data))
    (args.output/"report.json").write_text(json.dumps(data,indent=2)+"\n")


if __name__=="__main__":
    main()
