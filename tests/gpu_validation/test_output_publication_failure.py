"""Real 16-cubed TGV failure/recovery with the unchanged production time integrator."""
import hashlib
import json
import os
from pathlib import Path
from types import SimpleNamespace

import pytest

from test_checkpoint_bundle import fault_library
from run_output_restart_validation import archive_schedule_payload, compare_fields, run_case
from run_output_archive_validation import groups
from test_output_archive_segments import fingerprints
from test_output_repartition_runtime import channel_arguments

ROOT = Path(__file__).resolve().parents[2]
EXE = Path(os.environ.get("ASTR_OUTPUT_RUNTIME_EXE", ROOT / "build_gpu_probe/bin/astr")).resolve()
MPIEXEC = Path(os.environ.get("ASTR_OUTPUT_MPIEXEC",
    "/opt/nvidia/hpc_sdk/Linux_x86_64/26.1/comm_libs/hpcx/bin/mpiexec")).resolve()


@pytest.fixture(scope="module", params=["cpu", "gpu"])
def reference(request, tmp_path_factory):
    if not EXE.is_file():
        pytest.fail("build the root CUDA/AIR5 solver for the CPU/GPU runtime gate")
    args = SimpleNamespace(output=tmp_path_factory.mktemp("publication_" + request.param),
        executable=EXE, mpiexec=MPIEXEC, case="tgv", mode="steps", restart_step=5,
        initial_dimension=0, legacy_statistics=False, statistics=False,
        initial_restart=False, filter_workspace="scalar", force="feedback", axis="x",
        no_samples=True, wall_samples=False)
    continuous, _ = run_case(args, ROOT, request.param, 2, "continuous", 12, buffer_bytes=4096)
    seed, _ = run_case(args, ROOT, request.param, 2, "seed", 5, buffer_bytes=4096)
    return args, request.param, continuous, seed


@pytest.mark.parametrize("phase", ["batch_create", "batch_rename", "latest_rename", "retire_marker", "retire_payload"])
def test_runtime_failure_then_exact_recovery(reference, fault_library, phase, tmp_path):
    args, backend, continuous, seed = reference
    args = SimpleNamespace(**vars(args))
    args.output = tmp_path
    label = "cannot create checkpoint candidate" if phase == "batch_create" else "cannot publish/retain checkpoint"
    failed, _ = run_case(args, ROOT, backend, 2, phase, 12, buffer_bytes=4096, checkpoint_keep=1,
        publication_fault=(fault_library, phase, 10, 5), reject=label)
    checkpoints = failed / "outdat/new/checkpoints"
    recovery_step = 10 if phase.startswith("retire_") else 5
    recovery = checkpoints / f"step{recovery_step:012d}"
    log = (failed / "run.log").read_text()
    assert "batch=outdat/new/checkpoints/step000000000010" in log
    assert f"last_complete=outdat/new/checkpoints/step{recovery_step:012d}" in log
    assert "checkpoint context: batch=" in log
    assert (checkpoints / "LATEST").read_text() == recovery.name + "\n"
    assert not (checkpoints / "step000000000012").exists()
    expected = seed / "outdat/new/checkpoints/step000000000005" if recovery_step == 5 else \
        continuous / "outdat/new/checkpoints/step000000000010"
    compare_fields(recovery / "state.h5", expected / "state.h5")
    restored, _ = run_case(args, ROOT, backend, 2, phase + "_restored", 12, restore=recovery,
                          buffer_bytes=4096, checkpoint_keep=1)
    final = "outdat/new/checkpoints/step000000000012/state.h5"
    compare_fields(restored / final, continuous / final)
    assert sum(p.stat().st_size for p in args.output.rglob("*") if p.is_file()) < 64 * 1024**2


@pytest.mark.parametrize("phase,prune_before_write", [
    ("batch_create", False), ("batch_create", True), ("batch_rename", True),
])
def test_third_checkpoint_failure(reference, fault_library, tmp_path, phase, prune_before_write):
    args, backend, continuous, _ = reference
    args = SimpleNamespace(**vars(args))
    args.output = tmp_path
    label = "cannot create checkpoint candidate" if phase == "batch_create" else "cannot publish/retain checkpoint"
    failed, _ = run_case(args, ROOT, backend, 2, "failed", 12, buffer_bytes=4096,
                         prune_before_write=prune_before_write,
                         publication_fault=(fault_library, phase, 12, 5), reject=label)
    checkpoints = failed / "outdat/new/checkpoints"
    assert (checkpoints / "step000000000005").exists() == (not prune_before_write)
    assert (checkpoints / "LATEST").read_text() == "step000000000010\n"
    assert not (checkpoints / "step000000000012").exists()
    recovery = checkpoints / "step000000000010"
    assert (recovery / "COMPLETE").is_file()
    restored, _ = run_case(args, ROOT, backend, 2, "restored", 12, restore=recovery, buffer_bytes=4096,
                           prune_before_write=prune_before_write)
    final = "outdat/new/checkpoints/step000000000012/state.h5"
    compare_fields(restored / final, continuous / final)


def test_prune_before_write_retains_two_complete_batches(reference, tmp_path):
    args, backend, continuous, _ = reference
    args = SimpleNamespace(**vars(args))
    args.output = tmp_path
    run, _ = run_case(args, ROOT, backend, 2, "completed", 12, buffer_bytes=4096, prune_before_write=True)
    checkpoints = run / "outdat/new/checkpoints"
    assert {p.parent.name for p in checkpoints.glob("*/COMPLETE")} == {
        "step000000000010", "step000000000012"}
    assert (checkpoints / "LATEST").read_text() == "step000000000012\n"
    final = "outdat/new/checkpoints/step000000000012/state.h5"
    compare_fields(run / final, continuous / final)


def test_first_resumed_write_reports_source(reference, fault_library, tmp_path):
    args, backend, _, seed = reference
    args = SimpleNamespace(**vars(args))
    args.output = tmp_path
    source = seed / "outdat/new/checkpoints/step000000000005"
    before = {p.name: p.read_bytes() for p in source.iterdir() if p.is_file()}
    failed, _ = run_case(args, ROOT, backend, 2, "resumed_create_failure", 12, restore=source,
        buffer_bytes=4096, checkpoint_keep=1,
        publication_fault=(fault_library, "batch_create", 10, 5), reject="cannot create checkpoint candidate")
    log = (failed / "run.log").read_text()
    assert "checkpoint context: batch=outdat/new/checkpoints/step000000000010" in log
    assert f"last_complete={source}" in log
    assert not list((failed / "outdat/new/checkpoints").rglob("COMPLETE"))
    assert not (failed / "outdat/new/checkpoints/LATEST").exists()
    assert before == {p.name: p.read_bytes() for p in source.iterdir() if p.is_file()}
    assert sum(p.stat().st_size for p in args.output.rglob("*") if p.is_file()) < 64 * 1024**2


@pytest.mark.parametrize("backend,phase", [("cpu", "batch_rename"), ("gpu", "latest_rename")])
def test_channel_first_save_failure_then_exact_recovery(tmp_path, backend, phase,
                                                       fault_library, record_property):
    references = Path(os.environ.get("ASTR_OUTPUT_CHANNEL_REFERENCE_ROOT",
        ROOT / "tests/gpu_validation/out/or4_channel_repartition_fixed_20261001"))
    candidates = []
    for path in references.glob("test_channel_repartition_keeps[0-9]*/channel_repartition.json"):
        report = json.loads(path.read_text())
        if report["backend"] == backend and report["exact"]:
            candidates.append((path.parent, report))
    assert len(candidates) == 1, "prepare the accepted exact channel reference for this backend"
    reference, report = candidates[0]
    args = channel_arguments(tmp_path, backend, report["source"][1], report["filter_workspace"])
    with args.executable.open("rb") as stream:
        assert hashlib.file_digest(stream, "sha256").hexdigest() == report["executable_sha256"], \
            "build changed: regenerate the channel reference, do not bypass its identity"
    assert report["source"] == report["target"] and report["source"][0] == 2
    assert report["state_max_abs"] == report["driver_max_abs"] == report["mean_max_abs"] == 0
    continuous = reference / (backend+"_np2_continuous")
    seed = reference / (backend+"_np2_seed/outdat/new")
    source = seed / "checkpoints/step000000000005"
    initial = seed / "resources/flowini3d.h5"
    before = fingerprints(seed)
    failed, _ = run_case(args, ROOT, backend, 2, phase, 12, restore=source,
        buffer_bytes=4096, checkpoint_keep=1, initial_resource=initial, archive_groups=groups("steps"),
        publication_fault=(fault_library, phase, 10, 5),
        reject="cannot publish/retain checkpoint")
    checkpoints = failed / "outdat/new/checkpoints"
    log = (failed / "run.log").read_text()
    assert "checkpoint context: batch=outdat/new/checkpoints/step000000000010" in log
    assert f"last_complete={source}" in log
    assert not (checkpoints / "LATEST").exists()
    assert not (checkpoints / "step000000000012").exists()
    if phase == "batch_rename":
        assert not (checkpoints / "step000000000010").exists()
        assert (checkpoints / "step000000000010.tmp/COMPLETE").is_file()
    else:
        candidate = checkpoints / "step000000000010"
        assert (candidate / "COMPLETE").is_file()
        compare_fields(candidate / "state.h5", continuous / "outdat/new/checkpoints/step000000000010/state.h5")
    assert fingerprints(seed) == before
    restored, _ = run_case(args, ROOT, backend, 2, "recovered", 12, restore=source,
        buffer_bytes=4096, checkpoint_keep=1, initial_resource=initial, archive_groups=groups("steps"))
    final = "outdat/new/checkpoints/step000000000012"
    compare_fields(restored / final / "state.h5", continuous / final / "state.h5")
    if backend == "cpu":
        compare_fields(restored / final / "statistics.h5", continuous / final / "statistics.h5")
    for name in ("control.bin", "insitu_control.bin"):
        assert (restored / final / name).read_bytes() == (continuous / final / name).read_bytes()
    assert archive_schedule_payload(restored / final / "archives.bin") == archive_schedule_payload(
        continuous / final / "archives.bin")
    assert fingerprints(seed) == before
    total = sum(p.stat().st_size for p in tmp_path.rglob("*") if p.is_file())
    assert total < 64*1024**2
    record = dict(backend=backend, axis=args.axis, filter_workspace=args.filter_workspace,
        failure_phase=phase, source_unchanged=True, exact_recovery=True,
        cpu_mean44_exact=backend=="cpu", source_step=5, rejected_save_step=10,
        final_step=12, test_root_bytes=total, executable_sha256=report["executable_sha256"])
    (tmp_path / "channel_failure_recovery.json").write_text(json.dumps(record, indent=2)+"\n")
    record_property("result", record)
