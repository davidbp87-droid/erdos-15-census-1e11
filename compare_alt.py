#!/usr/bin/env python3
"""Compare the original census15 log with the second program's log
(census15_alt.c, follow-up 2026-12-26). Integer fields must agree exactly
at every checkpoint; S/Sprev/mid (long-double sums, different summation
order) must agree to 2e-15. Includes a negative control."""
import re, sys

def parse(path):
    rows = {}
    for line in open(path):
        m = re.match(r"CHECK x=(\d+) pi=(\d+) F=(-?\d+) Fmin=(-?\d+) xmin=(\d+) "
                     r"Fmax=(-?\d+) xmax=(\d+) S=(-?[\d.]+) Sprev=(-?[\d.]+) mid=(-?[\d.]+)", line)
        if m:
            x = int(m.group(1))
            rows[x] = (tuple(int(m.group(i)) for i in range(2, 8)),
                       tuple(float(m.group(i)) for i in range(8, 11)))
    return rows

def compare(a, b):
    assert set(a) == set(b), (sorted(a), sorted(b))
    worst = 0.0
    for x in sorted(a):
        assert a[x][0] == b[x][0], (x, a[x][0], b[x][0])
        for u, v in zip(a[x][1], b[x][1]):
            worst = max(worst, abs(u - v))
            assert abs(u - v) <= 2e-15, (x, u, v)
    return worst

def main():
    a = parse("census15_1e11.log")
    b = parse("census15_alt_1e11.log")
    worst = compare(a, b)
    print(f"checkpoints compared: {len(a)} (x=10..10^11), integer fields identical, "
          f"max |S difference| = {worst:.3e}")
    # negative control: corrupting one integer field must be detected
    bad = dict(b); x = max(bad)
    ints, floats = bad[x]
    bad[x] = ((ints[0] + 1,) + ints[1:], floats)
    try:
        compare(a, bad); raise SystemExit("negative control FAILED")
    except AssertionError:
        print("negative control OK (corrupted pi(10^11) detected)")
    print("ALL CHECKS PASSED")

if __name__ == "__main__":
    main()
