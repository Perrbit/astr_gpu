"""Periodic Euler entropy wave: compare WENO spatial RHS and RK solution to exact advection."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess

import h5py
import numpy as np

from run_cpp_tgv_gate import ROOT, compare, convert_case, logged_steps, namelist, snapshot
from run_filtered_top_reference import read_phase


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('binary', 'cpu', 'mpiexec', 'output'):
        parser.add_argument('--'+name, type=Path, required=True)
    args = parser.parse_args()
    root = args.output.resolve()
    steps, dt, speed, mach, gamma = 20, 1e-4, 1., 2., 1.4
    p0 = 1./(gamma*mach**2)
    length = 2.*np.pi
    phase, amplitude, wave_number = .371, .1, 2
    ny = nz = 8
    components = np.array([1., speed, 0., 0., .5*speed**2])
    env = {k: v for k, v in os.environ.items() if not k.startswith('ASTR_')}
    env.update(OMPI_MCA_pml='ob1', OMPI_MCA_btl='self,vader,tcp', OMPI_MCA_osc='pt2pt',
        OMPI_MCA_coll='^cuda,hcoll,ucc', OMPI_MCA_opal_cuda_support='0',
        ASTR_FORCE_MPI_TOPOLOGY='1,1,1', ASTR_GPU_HALO_TRANSPORT='pinned', ASTR_GPU_SYNC_MODE='explicit',
        ASTR_VALIDATION_RHS_PREFIX='outdat/rhs', ASTR_VALIDATION_RHS_STEP='0',
        ASTR_VALIDATION_RHS_STEP_SECONDARY=str(steps-1))

    def exact(x, time):
        rho = 1.+amplitude*np.sin(wave_number*(x-speed*time)+phase)
        q = rho[:, None]*components
        q[:, 4] += p0/(gamma-1.)
        return q

    def run(binary, gpu, recon, nx, x):
        name = 'cpp' if gpu else 'cpu'
        case = root/f'w{recon}_nx{nx}'/name
        (case/'datin').mkdir(parents=True)
        (case/'outdat/new').mkdir(parents=True)
        config = convert_case((ROOT/'examples/Taylor_Green_Vortex/datin/input.tgv').read_text())
        # Use the existing HDF initial-field path on the periodic TGV grid.
        config['initialization']['ninit'] = 3
        config['case_options']['use_gpu'] = gpu
        config['mesh'].update(ia=nx, ja=ny, ka=nz)
        config['physics'].update(diffterm=False, mach=mach)
        config['numerics'].update(conschm='543e', difschm='643e', lfilter=False, recon_schem=recon, lchardecomp=False,
            convection_form='standard', viscous_form='standard', filter_scheme='explicit10')
        (case/'datin/input.case').write_text(namelist(config))
        rho = np.broadcast_to(exact(x, 0.)[:, 0], (nz+1, ny+1, nx+1))
        with h5py.File(case/'datin/flowini3d.h5', 'x') as stream:
            for field, values in dict(ro=rho, t=1./rho, u1=np.full_like(rho, speed),
                                      u2=np.zeros_like(rho), u3=np.zeros_like(rho)).items():
                stream[field] = values
        (case/'datin/input.run').write_text(namelist(dict(run_control=dict(max_steps=steps),
            timestep=dict(mode='fixed', fixed_dt=dt), logging=dict(list_steps=1),
            repair=dict(crashfix=False), statistics=dict(enabled=False))))
        (case/'datin/input.output').write_text(namelist(dict(output=dict(directory='outdat/new',
            host_budget_bytes=-1, device_budget_bytes=-1, device_reserve_bytes=0),
            checkpoint=dict(enabled=False), volume=dict(enabled=False), slices=dict(enabled=False))))
        command = [str(args.mpiexec.absolute()), '--bind-to', 'none', '-n', '1', str(binary.resolve()), 'run']
        with (case/'run.log').open('w') as log:
            subprocess.run(command, cwd=case, env=env, stdin=subprocess.DEVNULL, stdout=log,
                           stderr=subprocess.STDOUT, check=True)
        if gpu and 'backend=cuda' not in (case/'run.log').read_text():
            raise AssertionError(f'C++ path not selected: {case}')
        out = case/'outdat'
        initial = snapshot(out/'rhs.pre_rhs.step00000000.rk01.rank00000000.bin')
        first = read_phase(out/'rhs.conv.step00000000.rk01.rank00000000.bin', 'conv')
        final = snapshot(out/f'rhs.post_update.step{steps-1:08d}.rk03.rank00000000.bin')
        return initial, first, final, logged_steps(case, count=steps)

    report = dict(exact='Euler periodic entropy wave', dt=dt, steps=steps, speed=speed, mach=mach,
        wave_number=wave_number, phase=phase, amplitude=amplitude,
        binaries={name: hashlib.sha256(p.read_bytes()).hexdigest() for name, p in
                  [('cpu',args.cpu),('cpp',args.binary)]}, cases={})
    for recon in (1, 2):
        rows = []
        for nx in (24, 48, 96):
            dx = length/nx
            x = dx*np.arange(nx+1)
            jacobian = dx*(length/ny)*(length/nz)
            analytic_rate = (-speed*amplitude*wave_number*np.cos(wave_number*x+phase))[:, None]*components
            expected0 = exact(x, 0.)[:, None, None, :]
            cpu_q0, cpu_rhs, cpu_q, cpu_clock = run(args.cpu, False, recon, nx, x)
            q0, rhs, q, clock = run(args.binary, True, recon, nx, x)
            time = clock[-1,2]
            error0 = float(np.max(abs(q0-expected0)))
            if error0 > 2e-10 or not np.array_equal(clock,cpu_clock):
                raise AssertionError('initial Euler state or complete-step clocks differ')
            rho = q[...,0]
            momentum = q[...,1:4]
            pressure = (gamma-1.)*(q[...,4]-.5*np.sum(momentum**2,axis=-1)/rho)
            if not np.isfinite(q).all() or rho.min() <= 0 or pressure.min() <= 0:
                raise AssertionError('nonphysical wave state')
            terminal_error = float(np.max(abs(q-exact(x,time)[:,None,None,:])))
            operator_error = float(np.max(abs(rhs/jacobian-analytic_rate[:,None,None,:])))
            row = dict(nx=nx, time=time, initial_error=error0, terminal_linf=terminal_error,
                spatial_rhs_linf=operator_error, initial_scaled=max(compare(q0,cpu_q0)),
                rhs_scaled=max(compare(rhs/jacobian,cpu_rhs/jacobian)), terminal_scaled=max(compare(q,cpu_q)),
                pressure_linf=float(np.max(abs(pressure-p0))),
                conserved_mean_linf=float(np.max(abs(q[:-1,:-1,:-1].mean(axis=(0,1,2))-
                    q0[:-1,:-1,:-1].mean(axis=(0,1,2))))))
            if row['conserved_mean_linf']>2e-10:
                raise AssertionError('periodic entropy wave mean conservation')
            if rows:
                row['rhs_order'] = float(np.log2(rows[-1]['spatial_rhs_linf']/operator_error))
                row['terminal_order'] = float(np.log2(rows[-1]['terminal_linf']/terminal_error))
                if min(row['rhs_order'],row['terminal_order'])<=0:
                    raise AssertionError(f'error did not decrease under refinement: {row}')
            rows.append(row)
            print(recon,json.dumps(row),flush=True)
        report['cases'][recon] = rows
    (root/'report.json').write_text(json.dumps(report,indent=2)+'\n')


if __name__ == '__main__':
    main()
