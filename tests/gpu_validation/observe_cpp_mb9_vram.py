"""Sample a DCU's physical VRAM while one diagnostic rank runs."""

import argparse
import json
from pathlib import Path
import re
import subprocess
import time


PCI = re.compile(r"^# device=PCI-([0-9a-f]{4}:[0-9a-f]{2}:[0-9a-f]{2}\.[0-7])\s", re.I)
INTERVAL_SECONDS = .005


def read_device_pci(header):
    match = PCI.match(header)
    if not match:
        raise ValueError(f"invalid DCU resource observer identity: {header!r}")
    return match[1].lower()


def observe(rank, observer, samples, command):
    pci = None
    device = None
    with samples.open("x", buffering=1) as stream:
        child = subprocess.Popen(command)
        try:
            while True:
                if pci is None and observer.is_file():
                    with observer.open() as source:
                        header = source.readline()
                    if header.endswith("\n"):
                        pci = read_device_pci(header)
                        device = Path("/sys/bus/pci/devices") / pci / "mem_info_vram_used"
                if device is not None:
                    start = time.time_ns()
                    used = int(device.read_text())
                    end = time.time_ns()
                    stream.write(json.dumps(dict(rank=rank, pci=pci, begin_ns=start, end_ns=end,
                                                 physical_device_used_bytes=used))+"\n")
                status = child.poll()
                if status is not None:
                    if status == 0 and pci is None:
                        raise ValueError(f"no DCU resource observer appeared at {observer}")
                    return status
                time.sleep(INTERVAL_SECONDS)
        finally:
            child.wait()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rank", required=True, type=int)
    parser.add_argument("--observer", required=True, type=Path)
    parser.add_argument("--samples", required=True, type=Path)
    parser.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    if len(args.command) < 2 or args.command[0] != "--":
        parser.error("supply one diagnostic command after --")
    raise SystemExit(observe(args.rank, args.observer, args.samples, args.command[1:]))


if __name__ == "__main__":
    main()
