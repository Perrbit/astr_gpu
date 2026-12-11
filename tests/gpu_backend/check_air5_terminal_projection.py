"""Compare the AIR5 device projection with an exact-rational test oracle."""

import argparse
from fractions import Fraction
import math
import os
from pathlib import Path
import subprocess
import tempfile


OXYGEN = (0, 1, 0, 1, Fraction(8, 15))
ELEMENTS = (tuple(1 - value for value in OXYGEN), OXYGEN)
ZERO = (0.0,) * 5
EPS = 2.0**-52


def effective(high, carry):
    return [Fraction(h) - Fraction(c) for h, c in zip(high, carry)]


def moment(row, values):
    return sum(a * v for a, v in zip(row, values))


def reference_cost(rho, old, raw, weights):
    target = [moment(a, old) for a in ELEMENTS]
    if abs(sum(old) - rho) > Fraction(128 * EPS) * rho:
        return None
    squared_weights = [Fraction(w)**2 for w in weights]
    best = None
    for mask in range(32):
        free = [s for s in range(5) if not mask & (1 << s)]
        gram00, gram01, gram11 = [
            sum(ELEMENTS[a][s] * ELEMENTS[b][s] * squared_weights[s] for s in free)
            for a, b in ((0, 0), (0, 1), (1, 1))
        ]
        b0, b1 = [target[e] - sum(ELEMENTS[e][s] * raw[s] for s in free) for e in range(2)]
        det = gram00 * gram11 - gram01**2
        if det:
            v0 = (b0 * gram11 - b1 * gram01) / det
            v1 = (b1 * gram00 - b0 * gram01) / det
        elif gram00:
            v0, v1 = b0 / gram00, 0
        elif gram11:
            v0, v1 = 0, b1 / gram11
        else:
            v0, v1 = 0, 0
        trial = [raw[s] + squared_weights[s] * (ELEMENTS[0][s] * v0 + ELEMENTS[1][s] * v1)
                 if s in free else Fraction(0) for s in range(5)]
        if min(trial) < 0 or [moment(a, trial) for a in ELEMENTS] != target:
            continue
        cost = sum((a - b)**2 / w for a, b, w in zip(trial, raw, squared_weights))
        if best is None or cost < best:
            best = cost
    return best


def frozen_case(trial_path):
    label = trial_path.name.split(".")[0]
    lines = trial_path.read_text().splitlines()
    assert lines[0].startswith("status=3 terminal=1 rhs=2 "), trial_path
    words = [float(v) for v in (trial_path.parent / (label + ".in")).read_text().split()[3:]]
    trial = [line.split() for line in lines[1:6]]
    high, carry = (tuple(float(row[col]) for row in trial) for col in (1, 2))
    weights = [words[0] * 1.e-13 + 1.e-9 * max(abs(w), abs(h - c))
               for w, h, c in zip(words[5:10], high, carry)]
    return label, words[0], words[5:10], words[11:16], high, carry, weights


def verify_substep(probe, source):
    label = source.name.split(".")[0]
    environment = dict(os.environ, ASTR_AIR5_SOURCE_EVALUATION="source-only")
    log = subprocess.run([str(probe.resolve()), "project-trial", str(source.parent / (label + ".in"))],
                         env=environment, text=True, check=True, capture_output=True).stdout.splitlines()
    before = [tuple(map(float, row.split()[1:3])) for row in log[1:7]]
    after = [tuple(map(float, row.split()[1:3])) for row in log[8:14]]
    assert log[7].startswith("projected_status=0 accepted=1 rejected=0 projected=1 "), log
    assert before[5] == after[5], ("candidate vibrational energy changed", log)
    assert all(high >= carry for high, carry in after[:5]), log
    print(label, log[7])


def verify_terminal_gates(probe, state):
    result = subprocess.run([str(probe.resolve()), "terminal-gates", str(state)],
                            check=True, text=True, capture_output=True)
    rows = [line.split() for line in result.stdout.splitlines()]
    good, budget, thermal = rows
    assert good[:2] == ["0", "1"], good
    assert budget[:3] == ["1", "0", "1"], budget
    assert thermal[:3] == ["2", "0", "1"], thermal
    assert all(int(row[3]) > 0 for row in rows), rows
    e_proj, e_combined, e_thermal = (float(row[4]) for row in rows)
    assert 0 < e_proj < 1 < e_combined, rows
    assert math.isclose(e_combined - e_proj, 0.75, rel_tol=2.e-14), rows
    assert e_thermal == e_proj, rows
    print(f"terminal-gates: e_proj={e_proj:.6f} e_combined={e_combined:.6f} "
          "over-budget and invalid Tv rejected without writes")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("probe", type=Path)
    parser.add_argument("frozen", type=Path, nargs="*")
    parser.add_argument("--gate-state", type=Path, help="Frozen cell01.in initial state")
    args = parser.parse_args()
    cases = [
        ("one-negative", 1., (.5, .5, 0., 0., 0.), ZERO, (.5625, .5, -.0625, 0., 0.), ZERO, (1.,)*5),
        ("two-negative", 1., (.5, .5, 0., 0., 0.), ZERO, (.625, .5625, -.125, -.0625, 0.), ZERO, (1.,)*5),
        ("nitrogen-only", 1., (1., 0., 0., 0., 0.), ZERO, (1., .125, -.0625, 0., -.0625), ZERO, (1.,)*5),
        ("weighted", 1., (.5, .25, .125, .0625, .0625), ZERO, (.5625, .1875, -.125, .125, .25),
         ZERO, (.125, .25, .0625, .25, .125)),
        ("carry", 1., (.5, .5, 0., 0., 0.), ZERO, (.5, .5, 0., 0., 0.),
         (0., 0., 2.0**-100, 0., 0.), (.5, .5, .125, .125, .125)),
        ("no-feasible-mass", 2., (.5, .5, 0., 0., 0.), ZERO, (.625, .5, -.125, 0., 0.), ZERO, (1.,)*5),
    ] + [frozen_case(path) for path in args.frozen]
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "species.in"
        with path.open("w") as file:
            print(len(cases), file=file)
            for _, rho, old, old_carry, raw, raw_carry, scale in cases:
                print(rho, *old, *old_carry, *raw, *raw_carry, *scale, file=file)
        result = subprocess.run([str(args.probe.resolve()), "project-species", str(path)],
                                check=True, text=True, capture_output=True)
    for case, line in zip(cases, result.stdout.splitlines(), strict=True):
        name, rho, old, old_carry, raw, raw_carry, weights = case
        old, raw = effective(old, old_carry), effective(raw, raw_carry)
        expected = reference_cost(rho, old, raw, weights)
        ok, faces, rms, *words = [float(x) for x in line.split()]
        assert bool(ok) == (expected is not None), (name, line, expected)
        if not ok:
            print(name, "rejected")
            continue
        projected = effective(words[:5], words[5:])
        assert min(projected) >= 0, (name, projected)
        assert abs(sum(projected) - rho) <= 128 * EPS * rho, name
        for a in ELEMENTS:
            v0 = moment(a, old)
            assert abs(moment(a, projected) - v0) <= 1.e-14 * v0, name
        cost = sum(((x - y) / Fraction(w))**2 for x, y, w in zip(projected, raw, weights))
        assert math.isclose(float(cost), float(expected), rel_tol=2.e-11), (name, float(cost), float(expected))
        assert math.isclose(rms, math.sqrt(float(cost) / 6.), rel_tol=2.e-11), name
        print(f"{name}: faces={faces:.0f} rms={rms:.9e}")
    for source in args.frozen:
        verify_substep(args.probe, source)
    if args.gate_state is not None:
        verify_terminal_gates(args.probe, args.gate_state)


if __name__ == "__main__":
    main()
