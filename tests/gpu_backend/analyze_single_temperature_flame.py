#!/usr/bin/env python3
"""Measure planar flame motion and aligned profiles from completed ASTR frames."""

import argparse
import json
from pathlib import Path

import h5py
import numpy as np


def crossing(x, temperature, level):
    # Include the exact-node crossing once, and reject ambiguous fronts.
    rises = np.flatnonzero((temperature[:-1] < level) & (temperature[1:] >= level))
    falls = np.flatnonzero((temperature[:-1] >= level) & (temperature[1:] < level))
    if len(rises) != 1 or len(falls):
        raise ValueError("expected one cold-to-hot crossing of the reference temperature")
    i = rises[0]
    return float(x[i] + (x[i+1]-x[i])*(level-temperature[i])/(temperature[i+1]-temperature[i]))


def window(x, values, ends):
    a, b = ends
    if not x[0] <= a < b <= x[-1]:
        raise ValueError(f"window {ends} is outside the sampled line")
    inner = (a < x) & (x < b)
    nodes = np.r_[a, x[inner], b]
    return nodes, np.interp(nodes, x, values)


def average(x, values, ends):
    nodes, samples = window(x, values, ends)
    return float(np.trapezoid(samples, nodes) / (nodes[-1] - nodes[0]))


def motion(frames):
    t = np.array([row["time_s"] for row in frames])
    front = np.array([row["front_m"] for row in frames])
    offset = t - t.mean()
    v = float(offset @ (front-front.mean()) / (offset @ offset))
    return dict(front_speed_m_s=v,
                max_front_fit_residual_m=float(np.max(np.abs(front-front.mean()-v*offset))),
                unburned_speed_m_s=average(t, [row["upstream_u_m_s"] for row in frames], (t[0], t[-1])))


def analyze(x, reference, frames, upstream, profile, time_window=None):
    if not np.all(np.isfinite(x)) or not np.all(np.diff(x) > 0.):
        raise ValueError("streamwise coordinates must be finite and strictly increasing")
    xr, tr, ur, rr = (reference[k] for k in ("x_m", "T_K", "u_m_s", "rho_kg_m3"))
    if not np.all(np.diff(xr) > 0.) or not np.all(tr > 0.) or not np.all(rr > 0.):
        raise ValueError("invalid reference line")
    threshold = .5 * (tr[0] + tr[-1])
    xr = xr - crossing(xr, tr, threshold)
    diagnostics = []
    for step, time, field in frames:
        if time_window is not None and not time_window[0] <= time < time_window[1]:
            continue
        if not np.isfinite(time) or not all(np.isfinite(v).all() for v in field.values()):
            raise ValueError(f"nonfinite frame at step {step}")
        temp, un, rho = (field[k] for k in ("temperature", "velocity_x", "density"))
        if np.any(temp <= 0.) or np.any(rho <= 0.):
            raise ValueError(f"nonpositive temperature or density at step {step}")
        front = crossing(x, temp, threshold)
        local = x - front
        if not xr[0] <= profile[0] < profile[1] <= xr[-1]:
            raise ValueError("comparison window extends beyond the reference")
        # Integrate absolute profile error on a common flame-relative mesh.
        errors = {}
        pairs = {"temperature": tr, "density": rr}
        pairs.update({key: reference[key.removeprefix("mass_fraction_")]
                      for key in field if key.startswith("mass_fraction_")})
        for name, target in pairs.items():
            nodes, values = window(local, field[name], profile)
            residual = np.abs(values - np.interp(nodes, xr, target))
            errors[name] = dict(mean_absolute=float(np.trapezoid(residual, nodes)/(nodes[-1]-nodes[0])),
                                max_absolute=float(residual.max()))
        diagnostics.append(dict(step=step, time_s=time, front_m=front,
                                upstream_u_m_s=average(local, un, upstream), aligned_errors=errors))
    if len(diagnostics) < 4 or any(
        left["time_s"] >= right["time_s"] or left["step"] >= right["step"]
        for left, right in zip(diagnostics, diagnostics[1:])
    ):
        raise ValueError("provide at least four frames in strictly increasing step and time order")
    middle = (len(diagnostics) // 2 if time_window is None else
              sum(row["time_s"] < .5*sum(time_window) for row in diagnostics))
    if middle < 2 or len(diagnostics) - middle < 2:
        raise ValueError("each physical-time subwindow needs at least two frames")
    fits = dict(full=motion(diagnostics), early=motion(diagnostics[:middle]), late=motion(diagnostics[middle:]))
    for fit in fits.values():
        fit["burning_speed_m_s"] = fit["unburned_speed_m_s"] - fit["front_speed_m_s"]
        fit["reference_relative_error"] = (fit["burning_speed_m_s"] - ur[0]) / ur[0]
    return dict(reference_speed_m_s=float(ur[0]), front_temperature_K=float(threshold),
                fits=fits, frames=diagnostics)


def read_frames(directories, line, species):
    names = ("temperature", "velocity_x", "density", *(f"mass_fraction_{s}" for s in species))
    for directory in directories:
        metadata = (directory / "FRAME").read_text().splitlines()
        if metadata[0] != "ASTR_BASIC_FRAME_1" or metadata[2].split()[-1] != "si":
            raise ValueError(f"expected completed SI ASTR volume output: {directory}")
        step, time = metadata[1].split()
        with h5py.File(directory / "data.h5") as f:
            if f.attrs["phase"] != b"completed_step" or f.attrs["units"] != b"si":
                raise ValueError(f"unexpected output phase or units: {directory}")
            yield int(step), float(time), {name: f[name][line] for name in names}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--geometry", type=Path, required=True)
    parser.add_argument("--line", type=int, nargs=2, metavar=("K", "J"), required=True)
    parser.add_argument("--upstream", type=float, nargs=2, metavar=("START_M", "END_M"), required=True)
    parser.add_argument("--profile", type=float, nargs=2, metavar=("START_M", "END_M"), required=True)
    parser.add_argument("--time-window", type=float, nargs=2, metavar=("START_S", "END_S"),
                        help="fit two equal physical-time subwindows of this interval")
    parser.add_argument("frames", type=Path, nargs="+")
    args = parser.parse_args()
    line = tuple(args.line)
    with h5py.File(args.geometry) as f:
        x = f["coordinates"][line + (slice(None), 0)]
    reference = np.genfromtxt(args.reference, delimiter=",", names=True)
    data = analyze(x, reference, read_frames(args.frames, line, reference.dtype.names[4:]),
                   args.upstream, args.profile, args.time_window)
    data.update(reference=str(args.reference), geometry=str(args.geometry), line_kj=line,
                frame_directories=[str(p) for p in args.frames],
                upstream_window_m=args.upstream, profile_window_m=args.profile, time_window_s=args.time_window)
    print(json.dumps(data, allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
