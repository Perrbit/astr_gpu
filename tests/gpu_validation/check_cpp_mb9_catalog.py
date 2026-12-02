"""Offline checks for the frozen two-step TGV and channel MB9 catalog pairs."""

import argparse
from collections import Counter
import csv
import json
import math
from pathlib import Path
import re

import h5py
import numpy as np
from PIL import Image

from run_output_restart_validation import compare_fields


STEPS = (0, 2)
FINAL_STATE = "outdat/new/checkpoints/step000000000002/state.h5"
FINAL_STATISTICS = FINAL_STATE.replace("state.h5", "statistics.h5")
SCALED_TOLERANCE = 2e-10


def sample_resources(case, ranks, backend):
    devices = {}
    for rank in range(ranks):
        path = case / f"outdat/render/resources.rank{rank:08d}.csv"
        with path.open() as stream:
            header = dict(re.findall(r"(\w+)=([^\s]+)", stream.readline()))
            rows = list(csv.DictReader(stream))
        device = header["device"]
        if backend == "gpufusion":
            assert header["memory_scope"] == "physical_device" and device.startswith("PCI-"), path
        else:
            assert device.startswith("GPU-"), path
        products = {}
        for row in rows:
            stage, *product = row["stage"].split(":")
            if product and stage in ("frame_before", "frame_after"):
                name, step = product
                products.setdefault(name, {}).setdefault(int(step), {})[stage] = int(row["device_increment_bytes"])
        devices[rank] = dict(device=device[4:],
                             sampled_device_increment_bytes=max(int(row["device_increment_bytes"]) for row in rows),
                             sampled_host_increment_bytes=max(int(row["host_increment_bytes"]) for row in rows),
                             sample_count=len(rows), product_device_samples=products)
    assert len({row["device"] for row in devices.values()}) == ranks, devices
    return devices


def read_jsonl(path):
    return [json.loads(line) for line in path.read_text().splitlines() if line.strip()]


def scaled_difference(reference, actual, label):
    a, b = np.asarray(reference, dtype=np.float64), np.asarray(actual, dtype=np.float64)
    assert a.shape == b.shape and np.isfinite(a).all() and np.isfinite(b).all(), label
    error = float(np.max(np.abs(a-b)) / max(1., float(np.max(np.abs(a)))))
    assert error <= SCALED_TOLERANCE, (label, error)
    return error


def frame_records(case):
    records = {}
    for path in (case / "outdat/new/render_products").glob("*/version*/segment*/frame.*.rank*.json"):
        item = json.loads(path.read_text())
        rank = int(path.stem.rsplit("rank", 1)[1])
        key = (item["id"], item["step"], rank)
        assert key not in records, path
        records[key] = item
    return records


def compare_reference(reference, current, *, visual_streamlines=False):
    """Compare published FP64 diagnostics separately from image rasterization."""
    assert read_jsonl(reference / "input.products.jsonl") == read_jsonl(current / "input.products.jsonl")
    fields, frame_errors, wall = {}, {}, {}
    with h5py.File(reference / FINAL_STATE) as a, h5py.File(current / FINAL_STATE) as b:
        np.testing.assert_array_equal(a["identity"][3:12], b["identity"][3:12])
        np.testing.assert_array_equal(a["partitions"][:], b["partitions"][:])
        for key in sorted(key for key in a if re.fullmatch(r"q\d{4}", key)):
            assert a[key].dtype == b[key].dtype == np.float64, key
            fields[key] = scaled_difference(a[key][:], b[key][:], key)
    expected, actual = frame_records(reference), frame_records(current)
    assert expected.keys() == actual.keys()
    for key, a in expected.items():
        b = actual[key]
        for field in ("step", "time", "phase", "rendering_pipeline", "definition"):
            assert b[field] == a[field], (key, field)
        if visual_streamlines and a["definition"]["kind"] == "streamlines":
            continue
        for field in ("local_points", "local_cells", "points"):
            assert b["product"].get(field) == a["product"].get(field), (key, field)
        if a["definition"]["kind"] == "streamlines":
            for field in ("trajectory_seed_count", "trajectory_particles", "termination_length",
                          "termination_step_budget", "termination_domain_exit", "termination_subminimum"):
                assert b["streamline"][field] == a["streamline"][field], (key, field)
        for field, x, y in (("bounds", a.get("physical_bounds"), b.get("physical_bounds")),
                            ("color_range", a["product"].get("actual_range"), b["product"].get("actual_range"))):
            if x is None or y is None:
                assert x is None and y is None, (key, field)
            else:
                frame_errors[":".join(map(str, (*key, field)))] = scaled_difference(x, y, (key, field))
    for step in STEPS:
        frame = f"frame.step{step:012d}.csv"
        paths = [list((case / "outdat/new/wall_products/pressure").glob(f"version*/segment*/{frame}"))
                 for case in (reference, current)]
        assert len(paths[0]) == len(paths[1]), frame
        if not paths[0]:
            continue
        a, b = (read_wall_csv(files[0]) for files in paths)
        for field in ("global_i", "step", "time"):
            assert [row[field] for row in a] == [row[field] for row in b], (frame, field)
        wall[step] = {field: scaled_difference([float(row[field]) for row in a],
                                               [float(row[field]) for row in b], (frame, field))
                      for field in ("x", "y", "z", "value")}
    return dict(max_scaled_tolerance=SCALED_TOLERANCE, terminal_state=fields,
                phase_matched_published_ranges=frame_errors, wall_profile=wall)


def read_wall_csv(path):
    with path.open() as stream:
        return list(csv.DictReader(line for line in stream if not line.startswith("#")))


def check_device_transport(log, ranks, definitions):
    """Check solver-emitted image packet counters outside the rendering time windows."""
    volume = {name for name, definition in definitions.items() if definition["kind"] != "wall_curve"}
    frame_keys = {(str(rank), str(step)) for rank in range(ranks) for step in STEPS}
    packets = re.findall(r"^ASTR_RUNTIME_INPUT rank=(\d+) id=(\S+) step=(\d+) selected_field_d2h_bytes=(\d+) ",
                         log, re.MULTILINE)
    assert Counter((rank, step, name) for rank, name, step, _ in packets) == {
        (rank, step, name): 1 for rank, step in frame_keys for name in volume
    }, packets
    assert all(int(download) == 0 for _, _, _, download in packets), packets
    transfers = re.findall(r"^ASTR_RUNTIME_TRANSFER rank=(\d+) step=(\d+) transport=(\S+) "
                           r"private_d2h_bytes=(\d+) private_h2d_bytes=(\d+)\s*$", log, re.MULTILINE)
    assert Counter((rank, step) for rank, step, *_ in transfers) == {
        key: len(volume) for key in frame_keys
    }, transfers
    assert all(mode == "device-aware" and int(down) == int(up) == 0
               for _, _, mode, down, up in transfers), transfers
    lines = re.findall(r"^ASTR_CPP_LINE_SUPPLY rank=(\d+) step=(\d+) "
                       r"private_d2h_bytes=(\d+) private_h2d_bytes=(\d+)\s*$", log, re.MULTILINE)
    streams = sum(definition["kind"] == "streamlines" for definition in definitions.values())
    assert Counter((rank, step) for rank, step, *_ in lines) == (
        {key: streams for key in frame_keys} if streams else {}
    ), lines
    assert all(int(down) == int(up) == 0 for _, _, down, up in lines), lines
    return dict(volume_packets=len(packets), streamline_supplies=len(lines),
                selected_field_d2h_bytes=0, mpi_host_staging_bytes=0)


def check_wall_line_downloads(case, log, ranks):
    # One wall line source is shared by the two charts and the numerical CSV.
    with h5py.File(case / FINAL_STATE) as state:
        local_x = state["partitions"][:].reshape(ranks, 8)[:, 3]
    supplies = re.findall(r"^ASTR_RUNTIME_WALL_GROUP rank=(\d+) step=(\d+) source=0 "
                          r"selected_lines=(\d+) selected_line_d2h_bytes=(\d+)\s*$",
                          log, re.MULTILINE)
    assert Counter((int(rank), int(step)) for rank, step, *_ in supplies) == {
        (rank, step): 1 for rank in range(ranks) for step in STEPS
    }, supplies
    ledger = []
    for rank, step, lines, byte_count in supplies:
        rank, step, lines, byte_count = map(int, (rank, step, lines, byte_count))
        assert lines == 1 and 0 < byte_count <= 6*8*(int(local_x[rank])+1), supplies
        ledger.append(dict(rank=rank, step=step, selected_line_d2h_bytes=byte_count))
    return ledger


def product_timings(log, ranks, products):
    """Keep native extraction and inclusive consumer durations separate."""
    native = re.findall(
        r"^ASTR_RUNTIME_STAGE_TIMING rank=(\d+) id=(\S+) step=(\d+) native_local_seconds=(\S+) "
        r"consensus_seconds=(\S+) consumer_inclusive_seconds=(\S+) status=(\d+)$", log, re.MULTILINE)
    report = {name: {step: {} for step in STEPS} for name in products}
    for rank, name, step, local, agreement, consumer, status in native:
        if name not in report:
            continue
        rank, step = int(rank), int(step)
        assert status == "0" and rank in range(ranks) and step in STEPS, (name, step, rank, status)
        fields = dict(native_local_seconds=float(local), consensus_seconds=float(agreement),
                      consumer_inclusive_seconds=float(consumer))
        assert all(math.isfinite(value) and value >= 0 for value in fields.values()), fields
        assert rank not in report[name][step], (name, step, rank)
        report[name][step][rank] = fields
    for name, frames in report.items():
        for step, per_rank in frames.items():
            assert set(per_rank) == set(range(ranks)), (name, step, per_rank)
    for payload in re.findall(r"^ASTR_INSITU_PIPELINE_TIMING (.+)$", log, re.MULTILINE):
        row = json.loads(payload)
        if row.get("product") in report:
            fields = report[row["product"]][row["step"]][row["rank"]]
            assert "pipeline_seconds" not in fields, row
            assert all(math.isfinite(value) and value >= 0 for value in row["seconds"].values()), row
            fields["pipeline_seconds"] = row["seconds"]
    return report


def check_catalog(off, on, backend, ranks, pipeline):
    authoritative = compare_fields(off / FINAL_STATE, on / FINAL_STATE)
    assert not any((off / "outdat").rglob("*.jpeg")), off
    for extension in ("vtp", "pvtp"):
        assert not any((on / "outdat").rglob(f"*.{extension}")), on
    log = (on / "run.log").read_text()
    bindings = re.findall(r"^ASTR_GPU_CPP rank=(\d+) backend=(\w+) device=\d+ ", log, flags=re.MULTILINE)
    assert sorted(bindings) == [(str(rank), backend) for rank in range(ranks)], bindings
    devices = sample_resources(on, ranks, backend)
    definitions = {item["id"]: item for item in read_jsonl(on / "input.products.jsonl")[1:]
                   if item["output"]["channel"] == "image"}
    assert definitions, on
    root = on / "outdat/new/render_products"
    assert {path.name for path in root.iterdir() if path.is_dir()} == definitions.keys(), root
    identity = "egl_pci" if backend == "gpufusion" else "egl_uuid"
    report = dict(backend=backend, ranks=ranks, pipeline=pipeline, devices=devices,
                  identical_state_datasets=authoritative, products={})
    if backend == "gpufusion":
        report["device_transport"] = check_device_transport(log, ranks, definitions)
        report["product_timings"] = product_timings(log, ranks, definitions)
    if any(item["kind"] == "wall_curve" for item in definitions.values()):
        report["identical_statistics_datasets"] = compare_fields(off / FINAL_STATISTICS, on / FINAL_STATISTICS)
        report["shared_wall_line_downloads"] = check_wall_line_downloads(on, log, ranks)
    for key, expected in definitions.items():
        (segment,) = (root / key).glob("version*/segment*")
        expected_frames = {f"frame.step{step:012d}.jpeg" for step in STEPS}
        assert {path.name for path in segment.glob("*.jpeg")} == expected_frames, segment
        for step in STEPS:
            frame = f"frame.step{step:012d}"
            with Image.open(segment / f"{frame}.jpeg") as image:
                assert image.format == "JPEG" and image.size == tuple(expected["output"]["image_size"]), frame
                assert np.count_nonzero(np.min(np.asarray(image.convert("RGB")), axis=2) < 200) > 100, frame
            receipts = sorted(segment.glob(f"{frame}.rank*.json"))
            publishers = range(1 if expected["kind"] == "wall_curve" else ranks)
            assert [path.name for path in receipts] == [f"{frame}.rank{rank:08d}.json" for rank in publishers], segment
            rows = []
            for rank, path in enumerate(receipts):
                receipt = json.loads(path.read_text())
                product = receipt["product"]
                assert (receipt["step"], receipt["phase"], receipt["rendering_pipeline"],
                        receipt["processing_backend"], product["image"]) == (step, "completed_step", pipeline,
                                                                             "device", "published"), path
                for field in ("id", "kind", "field", "source", "sampling"):
                    assert receipt["definition"][field] == expected[field], (path, field)
                if expected["kind"] == "wall_curve":
                    assert receipt["chart_backend"] == "existing-host-matplotlib", path
                    assert receipt["host_curve_bytes"] == product["points"] * 4 * 8, path
                    (csv_path,) = (on / "outdat/new/wall_products/pressure").glob(f"version*/segment*/{frame}.csv")
                    values = [float(row["value"]) for row in read_wall_csv(csv_path)]
                    assert product["actual_range"] == [min(values), max(values)], path
                    rows.append(dict(points=product["points"], host_curve_bytes=receipt["host_curve_bytes"]))
                else:
                    assert product["color_field"] == expected["field"], path
                    assert product[identity] == devices[rank]["device"], path
                    assert receipt["geometry_host_bytes"] == receipt["field_d2h_bytes"] == 0, path
                    context = {}
                    if backend == "gpufusion":
                        context = {key: product[key] for key in ("gl_vendor", "gl_renderer", "gl_version")}
                        assert all(context.values()), path
                        assert not any(driver in context["gl_renderer"].lower()
                                       for driver in ("llvmpipe", "softpipe", "swrast", "software rasterizer")), path
                    actual_range = product.get("actual_range")
                    if actual_range is not None:
                        assert len(actual_range) == 2 and all(map(math.isfinite, actual_range)), path
                    rows.append(dict(points=product["local_points"], cells=product["local_cells"],
                                     actual_range=actual_range, physical_bounds=receipt.get("physical_bounds"),
                                     **context))
            count = "points" if expected["kind"] == "wall_curve" else "cells"
            assert sum(row[count] for row in rows) > 0, (key, step)
            if backend == "gpufusion":
                for rank, device in devices.items():
                    samples = device["product_device_samples"][key][step]
                    assert set(samples) == {"frame_before", "frame_after"}, (key, step, rank)
            report["products"].setdefault(key, {})[step] = rows
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("off", type=Path)
    parser.add_argument("on", type=Path)
    parser.add_argument("--backend", choices=("cuda", "gpufusion"), required=True)
    parser.add_argument("--ranks", type=int, choices=(1, 2), required=True)
    parser.add_argument("--pipeline", choices=("standard-device", "direct-device"), required=True)
    parser.add_argument("--reference", type=Path, help="frozen same-topology reference, with the same catalog")
    parser.add_argument("--visual-streamlines", action="store_true",
                        help="leave cross-backend streamline geometry and colors to manual image review")
    args = parser.parse_args()
    report = check_catalog(args.off, args.on, args.backend, args.ranks, args.pipeline)
    if args.reference:
        report["cross_backend_reference"] = compare_reference(
            args.reference, args.on, visual_streamlines=args.visual_streamlines)
        if args.visual_streamlines:
            report["streamline_visual_review"] = "not performed by this checker"
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
