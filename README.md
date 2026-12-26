# Erdős #15 — exact census to 10^11 (finite partial result)

Problem: does $\sum_{n\ge1} (-1)^n n/p_n$ converge ($p_n$ the $n$-th prime)?
Open. Tao (arXiv:2308.07205; Commun. AMS 4 (2024)) proved convergence
assuming a quantitative Hardy–Littlewood prime-tuples conjecture.
This package is finite data only; it does not solve #15 and no prize
is claimed.

## Result
With $F(x)=\sum_{n\le x}(-1)^{\pi(n)}$ and $S_N=\sum_{n\le N}(-1)^n n/p_n$,
exact computation for $x\le10^{11}$ gives

- $\pi(10^{11}) = 4{,}118{,}054{,}813$,
- $-3{,}241{,}906 \le F(x) \le 79{,}106$ for $0\le x\le10^{11}$,
  the minimum first attained at $x=88{,}213{,}616{,}920$ and the
  maximum first at $x=639{,}434{,}128$,
- $F(10^{11})=-2{,}651{,}326$,
- $S_{\pi(10^{11})}=-0.072751421917190635\ldots$,
  $S_{\pi(10^{11})-1}=-0.031570873777719108\ldots$, midpoint
  $-0.052161147847454871\ldots$ (long-double Kahan summation; the
  midpoint agrees with the numerical limit $\approx-0.052161$ quoted
  by Tao from Oliveira e Silva).

Decade checkpoints are in `census15_1e11.log`. The $10^8$ row
reproduces the July 2026 erdosproblemaday working report exactly
($-25{,}630\le F\le23{,}758$, $\pi(10^8)=5{,}761{,}455$,
$S=-0.08095846870114207\ldots$).

## Reproduce
```
gcc -O2 -o census15 census15.c -lm
nice -n 10 ./census15 100000000000        # full run, minutes
nice -n 10 ./census15 100000000 18        # smaller check, other segment size
python3 verify15.py                       # independent sieve to 10^6
```
`verify15.py` is an independent non-segmented sieve + numpy cumulative
sum implementation, with a negative control (deleting a prime changes
the result). A second full run with a different segment size is logged
in `census15_1e11_seg18.log` and must agree on every checkpoint.
Follow-up 2026-12-26 (FOLLOWUP.md): a second, separately written program
`census15_alt.c` (bit-packed segments, stored offsets, block summation)
was run over the full 10^11 range; `compare_alt.py` confirms exact
agreement on all integer checkpoint fields (S to 6.9e-18).

## Novelty search (2026-12-24, search-limited)
Checked OEIS (no sequence for these extrema/partial sums found),
Zenodo/DataCite (Dec 2026 block-bound notes, no census beyond $10^8$),
arXiv/claims Dec 2026, and erdosproblemaday (July 2026 report to
$10^8$; 21 Dec 2026 PARTIAL submission is Lean formalisation of
conditional equivalences, no larger census). This is not a proof of
priority.

AI disclosure: produced with Muse Spark 1.3 under David Balsa's
authorisation; David did not personally check the mathematics.
No peer review claimed.
