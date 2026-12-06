#!/usr/bin/env python3
"""Time complete fixed-mechanism steps and run separate CUDA/MPI traces."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import statistics
import subprocess

from run_single_temperature_astr import DT, configure, copy_initial, initial_file


WINDOW = re.compile(r"^ASTR_BENCHMARK_WALL_WINDOW\s+(\d+)\s+(\d+)\s+(\S+)\s+(\S+)", re.MULTILINE)
CLOCK = re.compile(r"ASTR_TIMESTEP complete_step=(\d+) .*?time_end=\s*(\S+) .*?dt_used=\s*(\S+)")
MATRIX = ((1, "pinned", "x"), (2, "pinned", "x"), (2, "device", "x"), (2, "device", "y"))


def benchmark_environment(ranks, transport, warmup, steps, axis):
    env = {k: v for k, v in os.environ.items() if not k.startswith("ASTR_")}
    topology = ",".join(str(ranks if d == axis else 1) for d in "xyz")
    env.update(ASTR_FORCE_MPI_TOPOLOGY=topology, ASTR_GPU_HALO_TRANSPORT=transport,
               ASTR_GPU_SYNC_MODE="explicit", ASTR_BENCHMARK_WALL_WINDOW=f"{warmup},{steps}",
               OMPI_MCA_coll="^cuda,hcoll,ucc", OMPI_MCA_pml="ob1", OMPI_MCA_btl="self,vader,tcp",
               OMPI_MCA_osc="pt2pt", OMPI_MCA_opal_cuda_support="0")
    if transport == "device":
        env.update(OMPI_MCA_pml="ucx", OMPI_MCA_opal_cuda_support="1")
    return env


def run(args, out, initial, cells, ranks, transport, axis, name, profile):
    case = out / name
    total = args.warmup + args.steps
    datin = configure(case, total, None, False, False, cells=cells, list_steps=0)
    (datin / "flowini3d.h5").hardlink_to(initial)
    mpi = [str(args.mpiexec.resolve()), "--bind-to", "none", "-np", str(ranks)]
    profiler = []
    if profile:
        profiler = [str(args.nsys.resolve()), "profile", "--trace=cuda,mpi", "--mpi-impl=openmpi",
                    "--sample=none", "--cpuctxsw=none", "--cuda-memory-usage=true",
                    "--output=trace_rank%q{OMPI_COMM_WORLD_RANK}"]
    command = mpi + profiler + [str(args.astr.resolve()), "run"]
    env = benchmark_environment(ranks, transport, args.warmup, args.steps, axis)
    (case / "command.json").write_text(json.dumps(command, indent=2) + "\n")
    with (case / "run.log").open("w") as log:
        subprocess.run(command, cwd=case, env=env, stdin=subprocess.DEVNULL, stdout=log,
                       stderr=subprocess.STDOUT, check=True)
    log = (case / "run.log").read_text()
    windows = WINDOW.findall(log)
    clocks = CLOCK.findall(log)
    assert f"ASTR_GPU_CPP transport={transport};" in log
    assert len(windows) == 1 and [int(row[0]) for row in clocks] == list(range(1, total + 1))
    warmup, steps, elapsed, per_step = windows[0]
    assert (int(warmup), int(steps)) == (args.warmup, args.steps)
    assert all(float(row[2]) == DT for row in clocks) and float(per_step) > 0.
    assert not list((case / "outdat").rglob("*.h5")), "unexpected formal field or checkpoint output"
    if profile:
        assert len(list(case.glob("trace_rank*.nsys-rep"))) == ranks
    return dict(case=name, ranks=ranks, transport=transport, axis=axis,
                wall_seconds=float(elapsed), step_seconds=float(per_step),
                window_physical_seconds=float(clocks[-1][1]) - float(clocks[args.warmup - 1][1]))


def measure_rounds(args, out, initial, cells, ranks, transport, axis, prefix):
    observations = [run(args, out, initial, cells, ranks, transport, axis, f"{prefix}_round{r+1}", False)
                    for r in range(args.rounds)]
    seconds = [r["step_seconds"] for r in observations]
    return dict(ranks=ranks, transport=transport, axis=axis, mean_seconds=statistics.mean(seconds),
                stdev_seconds=statistics.stdev(seconds) if len(seconds) > 1 else None,
                min_seconds=min(seconds), max_seconds=max(seconds), trials=observations)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("astr", "manifest", "mpiexec", "output"):
        parser.add_argument(f"--{field}", type=Path, required=True)
    parser.add_argument("--mechanism", type=Path, help="generate the initial field when --initial is omitted")
    parser.add_argument("--warmup", type=int, default=5)
    parser.add_argument("--steps", type=int, default=20)
    parser.add_argument("--rounds", type=int, default=3)
    parser.add_argument("--grid", type=int, default=48)
    parser.add_argument("--initial", type=Path, help="reuse a frozen periodic benchmark flowini3d.h5")
    parser.add_argument("--nsys", type=Path, help="also collect separate dual-GPU pinned and device traces")
    args = parser.parse_args()
    if min(args.warmup, args.steps, args.rounds) < 1 or args.grid < 10 or args.grid % 2:
        parser.error("use positive window counts and an even grid size of at least 10")
    if not args.initial and not args.mechanism:
        parser.error("provide --initial or --mechanism")
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    manifest = json.loads(args.manifest.read_text())
    initial = out / "flowini3d.h5"
    cells = (args.grid,) * 3
    if args.initial:
        copy_initial(args.initial, initial, cells, manifest)
    else:
        from run_single_temperature_thermochemistry import load_phase
        gas = load_phase(args.mechanism, manifest["data"]["phase"])
        initial_file(initial, gas, manifest["mechanism_digest"], cells=cells)
    summary = dict(cells=cells, timestep_seconds=DT, warmup_steps=args.warmup, timed_steps=args.steps,
                   mechanism=manifest["mechanism_digest"], numerical_precision="FP64", sync="explicit",
                   initial_sha256=hashlib.sha256(initial.read_bytes()).hexdigest(),
                   astr_sha256=hashlib.sha256(args.astr.read_bytes()).hexdigest(), runs=[], profiles=[])
    for ranks, transport, axis in MATRIX:
        prefix = f"np{ranks}_{transport}" + ("_y" if axis == "y" else "")
        stats = measure_rounds(args, out, initial, cells, ranks, transport, axis, prefix)
        summary["runs"].append(stats)
        (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
        print(json.dumps(stats), flush=True)
    if args.nsys:
        for ranks, transport, axis in MATRIX[1:]:
            prefix = f"np{ranks}_{transport}" + ("_y" if axis == "y" else "")
            summary["profiles"].append(run(args, out, initial, cells, ranks, transport, axis, f"{prefix}_profile", True))
            (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()
