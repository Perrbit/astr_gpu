"""Exercise the aggregated writer and actual checkpoint publication with MPI."""
import json
import os
from pathlib import Path

import pytest

from run_output_archive_validation import frames
from run_output_restart_validation import compare_fields, run_case
from test_output_repartition_runtime import ROOT, arguments, compare_global_state


@pytest.fixture
def cpu_args(tmp_path):
    executable = os.environ.get("ASTR_OUTPUT_RUNTIME_EXE")
    if not executable:
        pytest.skip("set ASTR_OUTPUT_RUNTIME_EXE to the rebuilt CPU solver")
    args = arguments(tmp_path)
    args.executable = Path(executable).resolve()
    args.statistics = False
    args.runtime_timeout_seconds = 60
    return args


def solve(args, name, steps, **kwargs):
    return run_case(args, ROOT, "cpu", 4, name, steps, topology=[2, 2, 1],
                    checkpoint_interval=2, buffer_bytes=1600,
                    **kwargs)[0]


def checkpoint(case, step):
    return case / f"outdat/new/checkpoints/step{step:012d}"


def test_slab_checkpoint_restart_and_combined_output(cpu_args):
    volume = """&volume
 enabled=.true., mode='steps', interval_steps=2
/
&slices
 enabled=.false.
/
"""
    catalog = ROOT / "scripts/output/input.products.tgv.example.jsonl"
    plane = json.loads(catalog.read_text().splitlines()[1])
    plane["fields"] = ["density", "velocity_x"]
    plane["schedule"]["interval"] = 1
    output = dict(archive_groups=volume, product_catalog_records=[plane], product_poll_steps=1)
    continuous = solve(cpu_args, "continuous", 4, insitu_timing=True, **output)
    first = solve(cpu_args, "split-first", 2, **output)
    resumed = solve(cpu_args, "split", 4, restore=checkpoint(first, 2), restore_probe=True, **output)
    compare_fields(checkpoint(first, 2) / "state.h5", resumed / "outdat/restore_probe.h5")
    ref_y = run_case(cpu_args, ROOT, "cpu", 2, "y-reference", 4, topology=[1, 2, 1],
                     checkpoint_interval=2, **output)[0]
    resumed_y = run_case(cpu_args, ROOT, "cpu", 2, "y-restored", 4, topology=[1, 2, 1],
                         restore=checkpoint(first, 2), checkpoint_interval=2, **output)[0]
    assert "ASTR_OUTPUT_REPARTITION" in (resumed_y / "run.log").read_text()
    compare_global_state(checkpoint(ref_y, 4) / "state.h5", checkpoint(resumed_y, 4) / "state.h5")
    for step, run in ((2, first), (4, resumed)):
        compare_fields(checkpoint(continuous, step) / "state.h5", checkpoint(run, step) / "state.h5")
        compare_fields(frames(continuous, "fields")[step] / "data.h5", frames(run, "fields")[step] / "data.h5")
    slice_path = "outdat/new/slice_products/midplane/*/*/step000000000004.h5"
    compare_fields(next(continuous.glob(slice_path)), next(resumed.glob(slice_path)))
    log = (continuous / "run.log").read_text().splitlines()
    assert sum(line.startswith("ASTR_CHECKPOINT_SLAB_TIMING 4 ") for line in log) == 4
    reports = [line.split() for line in log if line.startswith("ASTR_VOLUME_IO_TIMING 4 ")]
    assert len(reports) == 4 and all(line[3] == "T" for line in reports)


def test_single_slab_group_failure_preserves_latest(cpu_args, monkeypatch):
    library = os.environ.get("ASTR_CHECKPOINT_SLAB_FAULT_LIB")
    if not library:
        pytest.skip("build checkpoint_slab_fault and set ASTR_CHECKPOINT_SLAB_FAULT_LIB")
    with monkeypatch.context() as scoped:
        scoped.setenv("LD_PRELOAD", str(Path(library).resolve(strict=True)))
        failed = solve(cpu_args, "fault", 4, checkpoint_keep=1,
                       failure_after_start=True, reject="state slab transfer q0001")
    assert "PIO injected single-group rank 2 H5Dwrite failure" in (failed / "run.log").read_text()
    old = checkpoint(failed, 2)
    assert (old.parent / "LATEST").read_text().strip() == old.name
    assert (old / "COMPLETE").is_file()
    final = checkpoint(failed, 4)
    assert not final.exists()
    assert not (final.with_name(final.name + ".tmp") / "COMPLETE").exists()
    resumed = solve(cpu_args, "after-fault", 4, restore=old)
    assert (checkpoint(resumed, 4) / "COMPLETE").is_file()
