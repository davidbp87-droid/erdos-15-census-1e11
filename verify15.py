#!/usr/bin/env python3
"""Independent check for Erdős #15 census: plain (non-segmented) sieve +
numpy cumulative sums, recomputes F extrema and S_N at decades to 10^6.
Negative control: deleting a prime must change the result."""
import math
import numpy as np
from fractions import Fraction

EXPECTED = {
    10: (4, 4, 0, 4), 100: (25, 2, -2, 8), 1000: (168, 46, -4, 66),
    10000: (1229, -290, -292, 68), 100000: (9592, 426, -398, 912),
    1000000: (78498, -3990, -4658, 940),
    10000000: (664579, -16926, -21748, 940),
}

def compute(X, mutate=False):
    sieve = bytearray(b"\x01") * (X + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(X**0.5) + 1):
        if sieve[i]:
            sieve[i*i::i] = b"\x00" * len(sieve[i*i::i])
    if mutate:
        sieve[999983] = 0
    is_p = np.frombuffer(bytes(sieve), dtype=np.uint8).astype(np.int64)
    pi_arr = np.cumsum(is_p)              # pi_arr[n] = pi(n)
    sign = 1 - 2 * (pi_arr % 2)           # (-1)^pi(n)
    F_arr = np.cumsum(sign)               # F_arr[x] = F(x), F_arr[0]=1? sign[0]=1
    # F(x)=sum_{n=1..x} (-1)^pi(n); subtract n=0 term (+1)
    F_arr = F_arr - 1
    primes = np.flatnonzero(is_p)
    out = {}
    for x in EXPECTED:
        if x > X: continue
        pi = int(pi_arr[x])
        F = int(F_arr[x]); Fmin = int(F_arr[1:x+1].min()); Fmax = int(F_arr[1:x+1].max())
        terms = [(-(i+1) if (i+1) % 2 else (i+1)) / int(p)
                 for i, p in enumerate(primes[:pi])]
        out[x] = (pi, F, Fmin, Fmax, math.fsum(terms))
    return out

def main():
    out = compute(10**6)
    for x, exp in EXPECTED.items():
        if x not in out: continue
        pi, F, Fmin, Fmax, S = out[x]
        assert (pi, F, Fmin, Fmax) == exp, (x, (pi, F, Fmin, Fmax), exp)
        print(x, pi, F, Fmin, Fmax, S)
    assert abs(out[10**6][4] - (-0.012745472348778180)) < 1e-14
    mut = compute(10**6, mutate=True)
    assert mut[10**6][:4] != EXPECTED[10**6], "negative control failed"
    print("negative control OK (mutated sieve changes result)")
    print("VERIFIED #15 independent sieve to 1e6")

if __name__ == "__main__":
    main()
