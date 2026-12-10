#!/usr/bin/env python3
"""Count chemistry attempts and limited face evaluations outside formal timing."""

import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess

from run_single_temperature_astr import configure, copy_initial
from run_single_temperature_performance import CLOCK, DT, MATRIX, benchmark_environment


RECORD = re.compile(r"^\[\d+,(\d+)\]<stdout>:ASTR_ST4_(CHEMISTRY|LIMITER) ([\d ]+)$", re.M)


def summarize(log, ranks, warmup, steps):
    chemistry = [[] for _ in range(ranks)]
    limiter = [[] for _ in range(ranks)]
    for rank, kind, values in RECORD.findall(log):
        (chemistry if kind == "CHEMISTRY" else limiter)[int(rank)].append(tuple(map(int, values.split())))
    total = warmup + steps
    clocks = CLOCK.findall(log)
    assert [int(row[0]) for row in clocks] == list(range(1, total + 1)), clocks
    assert all(float(row[2]) == DT for row in clocks)
    result = []
    for rank, (chem, limits) in enumerate(zip(chemistry, limiter)):
        assert len(chem) == 2*total and len(limits) == 9*total, (rank, len(chem), len(limits))
        assert all(n > 0 and a >= n and a+r == j and p <= a for n, a, r, j, p in chem)
        phases = [(stage, axis) for stage in (1, 2, 3) for axis in (1, 2, 3)]
        assert [(stage, axis) for stage, axis, *_ in limits] == phases * total
        assert all(n > 0 and max(cuts) <= n for _, _, n, *cuts in limits)
        window_chem = chem[2*warmup:]
        window_limits = [row[2:] for row in limits[9*warmup:]]
        result.append(dict(rank=rank,
            chemistry=dict(zip(("cell_half_steps", "accepted", "rejected", "lu_factorizations", "projected"),
                               map(sum, zip(*window_chem)))),
            transport=dict(zip(("face_evaluations", "mass_clipped", "convection_reduced",
                                "core_diffusion_reduced", "species_diffusion_reduced"),
                               map(sum, zip(*window_limits))))))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("astr", "mpiexec", "initial", "manifest", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    args = parser.parse_args()
    out = args.output.resolve()
    out.mkdir(parents=True)
    cells, warmup, steps = (48, 48, 48), 5, 20
    initial = out / "flowini3d.h5"
    manifest = json.loads(args.manifest.read_text())
    copy_initial(args.initial, initial, cells, manifest)
    summary = dict(cells=cells, warmup_steps=warmup, diagnostic_steps=steps, dt_seconds=DT,
                   initial_sha256=hashlib.sha256(initial.read_bytes()).hexdigest(),
                   astr_sha256=hashlib.sha256(args.astr.read_bytes()).hexdigest(), runs=[])
    for ranks, transport, axis in MATRIX:
        case = out / f"np{ranks}_{transport}_{axis}"
        datin = configure(case, warmup+steps, None, False, False, cells=cells, list_steps=0)
        (datin / "flowini3d.h5").hardlink_to(initial)
        env = benchmark_environment(ranks, transport, warmup, steps, axis)
        log = case / "run.log"
        command = [str(args.mpiexec.resolve()), "--tag-output", "--bind-to", "none", "-np", str(ranks),
                   str(args.astr.resolve()), "run"]
        with log.open("w") as stream:
            subprocess.run(command, cwd=case, env=env, stdin=subprocess.DEVNULL, stdout=stream,
                           stderr=subprocess.STDOUT, check=True)
        assert not list((case / "outdat").rglob("*.h5"))
        summary["runs"].append(dict(ranks=ranks, transport=transport, axis=axis,
                                    counts=summarize(log.read_text(), ranks, warmup, steps)))
        (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()
