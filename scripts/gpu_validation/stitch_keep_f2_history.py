"""Stitch complete-step F2 samples from an explicitly ordered restart chain."""

import argparse
import json
from math import isfinite
from pathlib import Path

from analyze_keep_f2_scalars import MARKER


def read_segment(path, start, interval):
    rows = []
    with path.open() as stream:
        for line in stream:
            if not line.startswith(MARKER):
                continue
            step, time, kinetic, enstrophy, viscous = line[len(MARKER):].split()
            values = tuple(map(float, (time, kinetic, enstrophy, viscous)))
            if int(step) != start+len(rows)*interval or not all(map(isfinite, values)):
                raise ValueError(f'{path}: missing, out-of-order or invalid complete-step sample at {step}')
            rows.append((values, line.rstrip('\n')+'\n'))
    if not rows:
        raise ValueError(f'{path}: no complete-step samples at starting step {start}')
    return rows


def stitch(segments, interval, final_step):
    if interval <= 0 or final_step < 0 or final_step % interval:
        raise ValueError('Final step must be a nonnegative multiple of the positive sampling interval')
    if segments[0][0] != 0:
        raise ValueError('The first segment must start at step 0')
    merged, history = [], []
    previous_start = -1
    for start, path in segments:
        if start <= previous_start or start % interval:
            raise ValueError(f'{path}: segment start must increase and align with the sampling interval')
        rows = read_segment(path, start, interval)
        index = start//interval
        if index > len(merged):
            raise ValueError(f'{path}: missing accepted samples before checkpoint step {start}')
        overlap = index < len(merged)
        if overlap and merged[index][0] != rows[0][0]:
            raise ValueError(f'{path}: restored sample disagrees at checkpoint step {start}')
        history.append(dict(log=str(path.resolve()), start_step=start, samples=len(rows),
                            matched_checkpoint_sample=overlap,
                            discarded_prior_tail_samples=max(0, len(merged)-index-1)))
        merged[index:] = rows
        previous_start = start
    if len(merged) != final_step//interval+1:
        raise ValueError(f'Stitched samples do not cover exactly step 0 through {final_step}')
    return [line for _, line in merged], history


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--segment', nargs=2, action='append', required=True, metavar=('START_STEP', 'LOG'))
    parser.add_argument('--interval', type=int, required=True)
    parser.add_argument('--final-step', type=int, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    segments = [(int(start), Path(log)) for start, log in args.segment]
    lines, sources = stitch(segments, args.interval, args.final_step)
    with args.output.open('x') as out:
        out.writelines(lines)
    with args.output.with_name(args.output.name+'.json').open('x') as out:
        json.dump(dict(samples=len(lines), interval=args.interval, final_step=args.final_step, segments=sources),
                  out, indent=2)
        out.write('\n')


if __name__ == '__main__':
    main()
