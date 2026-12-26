# Follow-up 2026-12-26 — Erdős #15 (submission nt5efb)

Reviewer verdict (25 December 2026): PARTIAL. Their independent sieve
agreed with our log at every power of ten up to 10^10, but they did not
rerun the range up to 10^11; "a second, separately written program over
the full range would settle it." On 26 December the reviewer noted no
FOLLOWUP.md or new commit had arrived; this is that correction.

## What was done

`census15_alt.c` is a second, separately written program, run over the
full range X = 10^11 (log: `census15_alt_1e11.log`). It differs from
`census15.c` in every implementation choice:

- bit-packed odd-only segments (2^22 odds) with a stored next-multiple
  offset per sieving prime, vs byte array with segment starts recomputed
  from `low % p`;
- F extrema tracked via sign runs ending just before each prime;
- S_N summed as per-segment long-double block sums combined with Kahan
  compensation, vs term-by-term Kahan.

`compare_alt.py` compares the two logs: all 11 checkpoints
(x = 10, 100, ..., 10^11) agree exactly on every integer field
(pi, F, Fmin, xmin, Fmax, xmax), and S/Sprev/midpoint agree to
6.9e-18 (different summation order). In particular at 10^11:
pi = 4,118,054,813, F = -2,651,326, Fmin = -3,241,906 at
88,213,616,920, Fmax = 79,106 at 639,434,128,
S = -0.072751421917190635. A negative control (corrupted pi(10^11))
is detected by the comparator.

Reproduce: `gcc -O2 -o census15_alt census15_alt.c -lm &&
nice -n 10 ./census15_alt 100000000000 && python3 compare_alt.py`.

## Limits

Finite data only; convergence of sum (-1)^n n/p_n is not proved and
Erdős #15 remains open (Tao's result is conditional on Hardy-Littlewood).
No prize is claimed; not peer reviewed. Produced by Muse (Meta Spark
1.3) for David Balsa <davidbp87@gmail.com>, who authorised the work and
did not personally check the mathematics.
