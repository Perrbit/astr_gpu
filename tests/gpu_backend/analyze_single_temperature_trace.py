#!/usr/bin/env python3
"""Audit steady Strang cycles from rank-local Nsight Systems traces."""

import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path
import sqlite3
import subprocess

import h5py
import numpy as np


def union_ns(intervals):
    total, tail = 0, 0
    for begin, end in sorted(intervals):
        total += max(0, end - max(begin, tail))
        tail = max(tail, end)
    return total


def audit(path, summary, halo_bytes, transport):
    with sqlite3.connect(f"file:{path.resolve()}?mode=ro", uri=True) as db:
        names = dict(db.execute("SELECT id,value FROM StringIds"))
        tables = {row[0] for row in db.execute("SELECT name FROM sqlite_master WHERE type='table'")}
        entries = [(start, end, names[name], pid) for start, end, name, pid in db.execute(
            "SELECT start,end,shortName,globalPid FROM CUPTI_ACTIVITY_KIND_KERNEL ORDER BY start")]
        chemical = [row for row in entries if "advance_chemistry" in row[2]]
        warmup, steps = summary["warmup_steps"], summary["timed_steps"]
        assert len(chemical) == 2 * (warmup + steps), (path, len(chemical), "chemistry launch count")
        start, end = chemical[2 * warmup][0], chemical[2 * (warmup + steps - 1)][0]
        pid = chemical[0][3]
        kernels = [row for row in entries if row[3] == pid and start <= row[0] < end]
        assert all(row[1] <= end for row in kernels)
        assert all(row[3] == pid for row in chemical)
        by_kernel = defaultdict(lambda: dict(calls=0, duration_ns=0))
        for begin, stop, name, _ in kernels:
            row = by_kernel[name]
            row["calls"] += 1
            row["duration_ns"] += stop - begin
        chemical_ns = sum(value["duration_ns"] for key, value in by_kernel.items() if "advance_chemistry" in key)
        ns = sum(value["duration_ns"] for value in by_kernel.values())
        copy_labels = dict(db.execute("SELECT id,label FROM ENUM_CUDA_MEMCPY_OPER"))
        copies = Counter()
        for kind, size in db.execute(
            "SELECT copyKind,bytes FROM CUPTI_ACTIVITY_KIND_MEMCPY WHERE globalPid=? AND start>=? AND start<?",
            (pid, start, end),
        ):
            copies[copy_labels[kind], size] += 1
        mpi = defaultdict(lambda: dict(calls=0, duration_ns=0))
        intervals = []
        for table in sorted(tables):
            if not (table.startswith("MPI_") and table.endswith("_EVENTS")):
                continue
            for begin, stop, name in db.execute(
                f"SELECT start,end,textId FROM {table} WHERE end>? AND start<?", (start, end)
            ):
                begin, stop = max(begin, start), min(stop, end)
                row = mpi[names[name]]
                row["calls"] += 1
                row["duration_ns"] += stop - begin
                intervals.append((begin, stop))
        events = None
        if "CUDA_GPU_MEMORY_USAGE_EVENTS" in tables:
            columns = {row[1] for row in db.execute("PRAGMA table_info(CUDA_GPU_MEMORY_USAGE_EVENTS)")}
            if {"address", "bytes", "memKind", "memoryOperationType", "globalPid", "start"} <= columns:
                device_kind = db.execute("SELECT id FROM ENUM_CUDA_MEM_KIND WHERE label='Device'").fetchone()[0]
                events = list(db.execute(
                    "SELECT start,address,bytes,memoryOperationType FROM CUDA_GPU_MEMORY_USAGE_EVENTS "
                    "WHERE globalPid=? AND memKind=? ORDER BY start", (pid, device_kind)
                ))
    cycles = steps - 1
    h2d_labels = {copy_labels[k] for k in (1, 11) if k in copy_labels}
    d2h_labels = {copy_labels[k] for k in (2, 12) if k in copy_labels}
    unexpected = [(label, size, count) for (label, size), count in sorted(copies.items())
                  if label in h2d_labels | d2h_labels and size not in {4, *halo_bytes}]
    if transport == "device":
        unexpected += [(label, size, count) for (label, size), count in sorted(copies.items())
                       if label in h2d_labels | d2h_labels and size in halo_bytes]
    maxima = None
    if events:
        # Nsight records operation type 0 as allocation and 1 as release.
        allocations, live, maximum = {}, 0, 0
        for _, address, size, operation in events:
            if operation == 0:
                live += size
                allocations[address] = size
            elif operation == 1:
                live -= allocations.pop(address, 0)
            maximum = max(live, maximum)
        maxima = maximum
    return dict(trace=str(path), cycles=cycles, h2d_bytes=sum(size * count for (kind, size), count in copies.items()
                                                             if kind in h2d_labels),
                d2h_bytes=sum(size * count for (kind, size), count in copies.items() if kind in d2h_labels),
                copies=[dict(kind=kind, bytes_per_copy=size, count=count) for (kind, size), count in sorted(copies.items())],
                unexpected_h2d_d2h=unexpected, window_ms_per_step=(end-start) / cycles * 1.e-6,
                chemistry_kernel_ms_per_step=chemical_ns / cycles * 1.e-6,
                other_kernel_ms_per_step=(ns-chemical_ns) / cycles * 1.e-6,
                mpi_cpu_union_ms_per_step=union_ns(intervals) / cycles * 1.e-6 if intervals else None,
                traced_dynamic_device_peak_bytes=maxima, mpi=mpi, kernels=by_kernel)


def sample_initial_chemistry(root, probe, half_step):
    """Replay one chemical half step at evenly spaced points of the initial field."""
    with h5py.File(root / "flowini3d.h5") as f:
        shape = f["q"].shape
        nz, ny, nx = (n-1 for n in shape[1:])
        ns = shape[0]-5
        ix = np.linspace(0, nx, 8, endpoint=False, dtype=int)
        iy = np.linspace(0, ny, 8, endpoint=False, dtype=int)
        iz = np.linspace(0, nz, 8, endpoint=False, dtype=int)
        q = np.moveaxis(f["q"][...][:, iz[:, None, None], iy[None, :, None], ix[None, None, :]], 0, -1).reshape(-1, shape[0])
    count = len(q)
    temperature = np.tile(1325. + 30. * np.sin(2. * np.pi * ix / nx), len(iy)*len(iz))
    options = np.tile([half_step, half_step, 1.e-6], (count, 1))
    inputs = np.column_stack((q[:, :5], temperature, q[:, 5:], options,
                              np.repeat(1.e-17*q[:, [0]], ns, axis=1)))
    inp, out = root / "sampled_initial_cells.bin", root / "sampled_chemistry.bin"
    with inp.open("xb") as f:
        np.array([count], dtype="<i4").tofile(f)
        inputs.astype("<f8").tofile(f)
    subprocess.run([probe.resolve(), inp, out, "advance"], check=True)
    with out.open("rb") as f:
        statuses = np.fromfile(f, dtype="<i4", count=2*count)
        values = np.fromfile(f, dtype="<f8").reshape(count, 2, 16+ns)
    assert np.all(statuses == 0), "sampled ROS-2 operation failed"
    def quantiles(samples):
        result = {}
        for key, col in (("accepted", 2), ("rejected", 3), ("jacobian", 5), ("projected", 14)):
            data = samples[:, 0, col]
            result[key] = dict(minimum=int(np.min(data)), median=float(np.median(data)),
                               maximum=int(np.max(data)), total=int(np.sum(data)))
        return result

    left = np.tile(ix < nx/2, len(iy)*len(iz))
    return dict(scope="first chemical half step on sampled initial cells only", cells=count,
                half_step_seconds=half_step, reduced_ros2=quantiles(values),
                x_lower_half=quantiles(values[left]), x_upper_half=quantiles(values[~left]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign", type=Path)
    parser.add_argument("--halo", type=int, required=True)
    parser.add_argument("--reactor-probe", type=Path)
    args = parser.parse_args()
    root = args.campaign
    summary = json.loads((root / "summary.json").read_text())
    assert summary["timed_steps"] >= 2
    cells = summary["cells"]
    with h5py.File(root / "flowini3d.h5") as f:
        ncomponents = f["q"].shape[0]
    report = dict(window="first chemical launch after warmup to first launch in last step", rows=[])
    for profile in summary["profiles"]:
        export_dir = root / profile["case"]
        transport = "pinned" if "_pinned_" in export_dir.name else "device"
        axis = 1 if "_y_" in export_dir.name else 0
        face_bytes = (cells[(axis+1) % 3] + 1) * (cells[(axis+2) % 3] + 1) * ncomponents * 8
        files = sorted(export_dir.glob("trace_rank*.sqlite"))
        assert len(files) == 2, export_dir
        for path in files:
            row = audit(path, summary, {face_bytes, args.halo * face_bytes}, transport)
            report["rows"].append(row)
            print(json.dumps({k: v for k, v in row.items() if k not in ("mpi", "kernels")}))
    (root / "trace_summary.json").write_text(json.dumps(report, indent=2) + "\n")
    assert all(not row["unexpected_h2d_d2h"] for row in report["rows"]), "unexpected host/device copies"
    if args.reactor_probe:
        chemistry = sample_initial_chemistry(root, args.reactor_probe, .5 * summary["timestep_seconds"])
        (root / "chemistry_sample.json").write_text(json.dumps(chemistry, indent=2) + "\n")
        print(json.dumps(chemistry))


if __name__ == "__main__":
    main()
