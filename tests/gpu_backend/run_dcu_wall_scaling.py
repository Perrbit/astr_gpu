"""Run the four selected wall-clock cases in one approved DCU allocation."""
import argparse
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

from prepare_dcu_wall_scaling import check_run, read_point
from run_dcu_m4_pair import load, read, write


def execute(mapping, case, helper, binary):
    rank, local, host = load(helper).identity()
    row = read(mapping)[rank]
    if (rank, local, host) != (row["rank"], row["local"], row["host"]):
        raise ValueError(f"rank {rank}: unexpected host or DCU binding")
    if "port" in row:
        os.environ["UCX_NET_DEVICES"] = row["port"]
    print(f'WALL_BIND rank={rank} host={host} local={local} cpus={sorted(os.sched_getaffinity(0))} '
          f'dcu={row["bdf"]} port={row.get("port", "local")}', flush=True)
    os.chdir(case)
    os.execv(binary, [str(binary), "run"])


def run(work, root, nodes, legacy, helper, probe, mpi):
    inputs = work / "inputs"
    campaign = read(inputs / "campaign.json")
    keys = (f"{scaling}_{kind}_{nodes:03d}nodes" for kind in ("explicit", "compact")
            for scaling in ("strong", "weak"))
    selected = {name: campaign[name] for name in keys}
    root.mkdir()
    write(root / "campaign.json", selected)
    launch = [str(mpi), "--mca", "ras", "slurm", "--mca", "plm", "slurm", "--nooversubscribe"]
    ranks = str(4 * nodes)
    with (root / "inventory.log").open("w") as log:
        subprocess.run([*launch, "--map-by", "slot", "--rank-by", "slot", "--bind-to", "none", "-n", ranks,
                        sys.executable, "-B", str(legacy), "inventory", str(root), str(helper), str(probe)],
                       stdout=log, stderr=subprocess.STDOUT, check=True)

    place = load(legacy).place
    hca = load(helper)
    binary = work / "bin/astr_regional"
    for name, cfg in selected.items():
        print(f"WALL_SCALING_CASE {name}", flush=True)
        point = root / name
        point.mkdir()
        place(root, cfg, hca)
        for filename in ("layout.json", "rankfile"):
            shutil.copyfile(root / filename, point / filename)
        shutil.copyfile(work / "astr.sha256", point / "astr.sha256")
        layout = read(point / "layout.json")
        expected_bindings = [(row["rank"], row["local"]) for row in layout]
        env = {k: v for k, v in os.environ.items() if not k.startswith("ASTR_")} | cfg["environment"]
        for i in range(1, cfg["repetitions"] + 1):
            print(f"WALL_SCALING_RUN {name} r{i}", flush=True)
            case = point / f"r{i}"
            shutil.copytree(inputs / "cases" / name, case)
            with (case / "run.log").open("w") as log:
                subprocess.run([*launch, "--rankfile", str(point / "rankfile"), "-n", ranks,
                                sys.executable, "-B", str(Path(__file__).resolve()), "execute",
                                str(point / "layout.json"), str(case), str(helper), str(binary)], env=env,
                               stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT, check=True)
            raw = (case / "run.log").read_text()
            bindings = sorted((int(rank), int(device)) for rank, device in re.findall(
                r"^ASTR_GPU_CPP rank=(\d+) backend=gpufusion device=(\d+)\b", raw, re.M))
            if bindings != expected_bindings:
                raise ValueError(f"{name} r{i}: solver did not use the assigned DCUs")
            write(case / "summary.json", check_run(raw, cfg))
        result = read_point(inputs / "cases" / name, point, cfg)
        write(point / "summary.json", result)
        print(f"WALL_SCALING_RESULT {name} {result['seconds_per_step']:.9f} s/step", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    runner = sub.add_parser("run")
    for name in ("work", "root", "legacy", "helper", "probe", "mpi"):
        runner.add_argument(name, type=Path)
    runner.add_argument("nodes", type=int)
    worker = sub.add_parser("execute")
    for name in ("mapping", "case", "helper", "binary"):
        worker.add_argument(name, type=Path)
    args = vars(parser.parse_args())
    action = args.pop("action")
    (run if action == "run" else execute)(**args)
