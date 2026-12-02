"""Report copies in DCU extraction/render windows without counting checkpoint I/O."""

import argparse
import json
import math
from pathlib import Path
import re


WINDOW = re.compile(
    r"^ASTR_DCU_PRODUCT_WINDOW rank=(\d+) id=(\S+) step=(\d+) begin_ns=(\d+) "
    r"prepared_ns=(\d+) render_ns=(\d+) end_ns=(\d+)$",
    re.MULTILINE,
)

PIXEL = re.compile(r"^ASTR_INSITU_PIXEL_READ ([^\n]+)$", re.MULTILINE)
TRACE_SIGNAL = re.compile(r"HIP_PROF \[[^\n]+?\] \[\d+\] \[ERROR\]: terminated by signal: (\d+)")


def check_trace_termination(stderr, rank):
    # hipprof can export a trace and return zero after its tracee dies.
    failure = TRACE_SIGNAL.search(stderr)
    if failure:
        raise ValueError(f"rank {rank}: hipprof tracee terminated by signal {failure[1]}")


def pixel_payloads(log, rank, rank_local):
    """Count the payload of actual GL reads; HIP does not measure this traffic."""
    aggregate = {}
    for line in PIXEL.findall(log):
        row = dict(field.split("=", 1) for field in line.split())
        if not rank_local and int(row["rank"]) != rank:
            continue
        fmt, kind = int(row["format"]), int(row["type"])
        try:
            label, bytes_per_pixel = {
                (6408, 5121): ("rgba8", 4), (6407, 5121): ("rgb8", 3),
                (6402, 5126): ("depth32f", 4),
            }[fmt, kind]
        except KeyError as error:
            raise ValueError(f"unclassified OpenGL pixel format/type: {line}") from error
        width, height, payload = map(int, (row["width"], row["height"], row["payload_bytes"]))
        if min(width, height) < 1 or payload != width * height * bytes_per_pixel:
            raise ValueError(f"invalid OpenGL pixel extent or byte count: {line}")
        key = (row["product"], int(row["step"]))
        stats = aggregate.setdefault(key, dict(host_pixel_payload_bytes=0, pbo_pixel_payload_bytes=0, reads=[]))
        pbo = int(row["pack_buffer"])
        stats["pbo_pixel_payload_bytes" if pbo else "host_pixel_payload_bytes"] += payload
        stats["reads"].append(dict(width=width, height=height, format=label, bytes=payload, pack_buffer=pbo,
                                   alignment=int(row["alignment"]), row_length=int(row["row_length"]),
                                   seconds=float(row["seconds"])))
    return aggregate


def trace_events(trace):
    events = []
    for record in trace["traceEvents"]:
        if record["ph"] != "X":
            continue
        category = record.get("cat")
        name = record["name"]
        if category not in ("HIPCOPY", "HIPOPS") and not (
            category == "HSA" and "copy" in name.lower()
        ):
            continue
        args = record["args"]
        events.append(dict(category=category, name=name, begin_ns=int(args["BeginNs"]),
                           end_ns=int(args["EndNs"]), bytes=int(args["Bytes"]) if "Bytes" in args else None))
    return sorted(events, key=lambda record: record["begin_ns"])


def measure_products(log, rank, events):
    windows = [(name, int(step), *map(int, times)) for r, name, step, *times in WINDOW.findall(log)
               if int(r) == rank]
    windows.sort(key=lambda window: window[2])
    if not windows:
        raise ValueError(f"no ASTR product windows for rank {rank}")
    result = []
    previous = 0
    for name, step, begin, prepared, render, end in windows:
        if not previous <= begin <= prepared <= render <= end:
            raise ValueError(f"unordered or overlapping product windows for {name}, step {step}")
        previous = end
        groups = {}
        for stage, left, right in (("extraction", begin, prepared),
                                   ("consensus", prepared, render), ("render", render, end)):
            inside = [event for event in events if left <= event["begin_ns"] < right and event["end_ns"] <= right]
            copies = [event for event in inside if event["category"] == "HIPCOPY" and event["name"] != "Memset"]
            groups[stage] = dict(
                seconds=(right-left)/1e9,
                d2h_bytes=sum(event["bytes"] for event in copies if event["name"] == "DeviceToHost"),
                copies=copies,
                hsa_copy_calls=[event for event in inside if event["category"] == "HSA"],
                kernels=[event["name"] for event in inside if event["category"] == "HIPOPS"],
                boundary_copies=[event for event in events if event["category"] == "HIPCOPY" and
                                 (event["begin_ns"] < left < event["end_ns"] or
                                  event["begin_ns"] < right < event["end_ns"])],
            )
        result.append(dict(product=name, step=step, begin_ns=begin, end_ns=end, stages=groups))
    return result


def require_device_work(groups, rank):
    if not any(stage["kernels"] for item in groups for stage in item["stages"].values()):
        raise ValueError(f"no device kernel in any product window for rank {rank}; check clock alignment")


def shared_wall_extraction(log, rank, steps):
    # The frozen wall fixture extracts one line per step, shared by both charts and the CSV.
    lines = [(int(step), int(count), int(size)) for r, step, count, size in re.findall(
        r"^ASTR_RUNTIME_WALL_GROUP rank=(\d+) step=(\d+) source=0 selected_lines=(\d+) "
        r"selected_line_d2h_bytes=(\d+)\s*$", log, re.MULTILINE) if int(r) == rank]
    if sorted(step for step, _, _ in lines) != sorted(steps) or any(n != 1 or size <= 0 for _, n, size in lines):
        raise ValueError(f"rank {rank}: missing or invalid shared wall line supply")
    timings = {}
    for stage, step, r, duration in re.findall(
            r"^ASTR_INSITU_STAGE_TIMING (runtime_wall_capture|runtime_wall_select_reduce) "
            r"(\d+)\s+(\d+)\s+(\S+)", log, re.MULTILINE):
        if int(r) != rank or int(step) not in steps:
            continue
        key, seconds = (stage, int(step)), float(duration)
        if key in timings or not math.isfinite(seconds) or seconds < 0:
            raise ValueError(f"rank {rank}: invalid shared wall timing for {key}")
        timings[key] = seconds
    if len(timings) != 2 * len(steps):
        raise ValueError(f"rank {rank}: incomplete shared wall extraction timings")
    return [dict(step=step, selected_line_d2h_bytes=size,
                 capture_seconds=timings["runtime_wall_capture", step],
                 selection_and_reduce_seconds=timings["runtime_wall_select_reduce", step])
            for step, _, size in sorted(lines)]


def check_render_traffic(log, rank, groups, catalog, rank_local):
    """Apply the frozen image contract to a single rank's HIP and GL ledgers."""
    kinds = {item["id"]: item["kind"] for item in catalog[1:] if item["output"]["channel"] == "image"}
    expected = {(name, step) for name in kinds for step in (0, 2)}
    traced = {(item["product"], item["step"]) for item in groups}
    if traced != expected or len(groups) != len(expected):
        raise ValueError(f"rank {rank}: trace window coverage differs from the image catalog")
    volume = [item for item in groups if kinds[item["product"]] != "wall_curve"]
    if volume:
        require_device_work(volume, rank)
    pixels = pixel_payloads(log, rank, rank_local)
    for item in groups:
        name, step = item["product"], item["step"]
        current = pixels.pop((name, step), dict(host_pixel_payload_bytes=0, pbo_pixel_payload_bytes=0, reads=[]))
        item["opengl_pixels"] = current
        if kinds[name] == "wall_curve":
            if current["reads"]:
                raise ValueError(f"rank {rank}: unexpected GL traffic for the wall chart {name}, step {step}")
        elif not current["host_pixel_payload_bytes"]:
            raise ValueError(f"rank {rank}: missing host pixel evidence for {name}, step {step}")
        render = item["stages"]["render"]
        if render["d2h_bytes"] or any(event["name"] == "DeviceToHost" for event in render["boundary_copies"]):
            raise ValueError(f"rank {rank}: unexpected HIP device-to-host copy in rendering {name}, step {step}")
    # Report startup/other GL reads separately instead of charging them to an image.
    report = dict(products=groups, other_pixel_reads=[
        dict(product=name, step=step, **record) for (name, step), record in sorted(pixels.items())
    ])
    wall_steps = {step for name, step in expected if kinds[name] == "wall_curve"}
    if wall_steps:
        report["shared_wall_extraction"] = shared_wall_extraction(log, rank, wall_steps)
    return report


def measure_vram(groups, rank, samples):
    identities = {(row["rank"], row["pci"]) for row in samples}
    if len(identities) != 1 or next(iter(identities))[0] != rank:
        raise ValueError(f"missing or mismatched VRAM identity for rank {rank}")
    pci = next(iter(identities))[1]
    if any(not 0 <= row["begin_ns"] <= row["end_ns"] or row["physical_device_used_bytes"] < 0
           for row in samples) or any(a["end_ns"] > b["begin_ns"] for a, b in zip(samples, samples[1:])):
        raise ValueError(f"invalid VRAM sampling interval for rank {rank}")
    if samples[0]["end_ns"] > groups[0]["begin_ns"] or samples[-1]["begin_ns"] < groups[-1]["end_ns"]:
        raise ValueError(f"missing a sample before or after the complete product window on rank {rank}")
    baseline = samples[0]["physical_device_used_bytes"]
    for item in groups:
        inside = [row for row in samples if item["begin_ns"] <= row["begin_ns"] <= row["end_ns"] <= item["end_ns"]]
        if not inside:
            raise ValueError(f"no VRAM sample inside {item['product']} step {item['step']} on rank {rank}")
        peak = max(row["physical_device_used_bytes"] for row in inside)
        item["vram"] = dict(pci=pci, initial_sample_bytes=baseline, product_sampled_peak_bytes=peak,
                            additional_sampled_peak_bytes=max(peak-baseline, 0), samples=len(inside))
    return dict(pci=pci, scope="physical device, sampled; sub-interval transient peaks may be missed",
                maximum_sample_spacing_ns=max(b["begin_ns"]-a["begin_ns"] for a, b in zip(samples, samples[1:])),
                whole_run_sampled_peak_bytes=max(row["physical_device_used_bytes"] for row in samples))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trace", type=Path)
    parser.add_argument("log", type=Path)
    parser.add_argument("--rank", type=int, required=True)
    parser.add_argument("--rank-local-log", action="store_true",
                        help="the log is raw stdout for --rank, not merged MPI output")
    parser.add_argument("--catalog", type=Path, help="require and correlate production image evidence")
    parser.add_argument("--rank-stderr", type=Path, help="raw trace-job stderr for --rank; required with --catalog")
    parser.add_argument("--vram", type=Path, help="rank-local PCI VRAM sample JSONL")
    args = parser.parse_args()
    if args.catalog and not args.rank_stderr:
        parser.error("--catalog requires --rank-stderr to check for tracee termination")
    if args.rank_stderr:
        check_trace_termination(args.rank_stderr.read_text(), args.rank)
    events = trace_events(json.loads(args.trace.read_text()))
    log = args.log.read_text()
    groups = measure_products(log, args.rank, events)
    memory = None
    if args.vram:
        samples = [json.loads(line) for line in args.vram.read_text().splitlines()]
        memory = measure_vram(groups, args.rank, samples)
    if args.catalog:
        catalog = [json.loads(line) for line in args.catalog.read_text().splitlines() if line.strip()]
        groups = check_render_traffic(log, args.rank, groups, catalog, args.rank_local_log)
    else:
        require_device_work(groups, args.rank)
    if memory is not None:
        if isinstance(groups, list):
            groups = dict(products=groups)
        groups["vram_sampling"] = memory
    print(json.dumps(groups, indent=2))


if __name__ == "__main__":
    main()
