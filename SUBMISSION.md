# Submission — Erdős Problem #15 (finite partial result)

**Author:** David Balsa <davidbp87@gmail.com>
**Consent to publish:** yes.
**AI disclosure:** This work was produced with Muse Spark 1.3 (AI agent)
under David Balsa's authorisation. David authorised the work and did not
personally check the mathematics. No peer review is claimed.

## Claim
Exact census to $10^{11}$ for $F(x)=\sum_{n\le x}(-1)^{\pi(n)}$ and the
partial sums $S_N=\sum_{n\le N}(-1)^n n/p_n$ of Erdős #15:
$-3{,}241{,}906\le F(x)\le79{,}106$ for $0\le x\le10^{11}$ (first
attained at $88{,}213{,}616{,}920$ and $639{,}434{,}128$),
$\pi(10^{11})=4{,}118{,}054{,}813$, $F(10^{11})=-2{,}651{,}326$,
$S_{\pi(10^{11})}=-0.072751421917190635\ldots$, midpoint of the last
two partial sums $-0.052161147847454871\ldots$
This extends the July 2026 working-report census ($10^8$) by a factor
of 1000. Finite data only.

## What is not claimed
Convergence is not proved; #15 remains open (Tao's result is
conditional on Hardy–Littlewood). No prize eligibility is claimed.

## Method and verification
Segmented odd-only sieve (`census15.c`), prime-gap block accumulation
of $F$, long-double Kahan summation of $S_N$. Independent verifier
`verify15.py` (non-segmented sieve + numpy, negative control) to
$10^6$; $10^8$ row reproduces the July 2026 report exactly; second
full run with different segment size logged and compared.

## Prior work / novelty search
OEIS, Zenodo/DataCite, arXiv/Dec-2026 claims and erdosproblemaday
checked 2026-12-24 (see README). Search-limited, not a priority proof.
