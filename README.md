# Erdős Problem #879 — exact G(n) at milestones 550,000 to 1,000,000

Finite partial result. This does not solve Erdős Problem #879 (its first
question remains open; the second was answered negatively by others), is
not complete, and is not prize-eligible; no prize for #879 was located.

Let G(n) be the maximum sum of a pairwise coprime subset of {1,...,n}
(OEIS A186736). Exact values, each with a primal-dual certificate in
`certs/`:

| n | G(n) |
|---:|---:|
| 550000 | 11971863458 |
| 600000 | 14153180831 |
| 650000 | 16494143508 |
| 700000 | 19010873133 |
| 750000 | 21699706254 |
| 800000 | 24587763056 |
| 850000 | 27622119665 |
| 900000 | 30833091235 |
| 950000 | 34203892618 |
| 1000000 | 37717171223 |

Anchors reproduced (not claimed new): G(100000)=460762887 and
G(500000)=9976565608, matching the Erdős Problem a Day table to 100,000
(verified 2026-12-27) and its July 2026 working-report sample at 500,000.

Moreover, at each milestone above, every optimal set consists solely of
1, prime powers, and products p^a*q with p <= sqrt(n) < q: no optimal
element has three or more distinct prime factors, and none has two
distinct prime factors both <= sqrt(n). This extends the certified
no-exception range for that structure statement from n <= 100,000
(all n, Erdős Problem a Day, 2026-12-27) to these ten milestones; it
says nothing about n between milestones.

## Certificate and proof

Write P_p for the largest power of the prime p not exceeding n.
A certificate gives (i) a matching of pairs (p,q,a) with p <= sqrt(n) < q,
meaning the primal set {1} u {p^a q : matched} u {P_r : r prime <= n,
r unmatched}, which is pairwise coprime (each prime used once) and sums
to G(n); and (ii) integer dual weights u_p = P_p + delta_p (delta_p = 0
unless listed) with 1 + sum_p u_p = G(n) and

  sum_{p | m} u_p >= m   for every 2 <= m <= n,

strict whenever omega(m) >= 3 or m has at least two prime factors
<= sqrt(n). Any pairwise coprime set uses each prime at most once, so
its sum is at most 1 + sum_p u_p = G(n), and an element of either
excluded shape would lose at least 1 against that bound. Hence the
primal set is optimal, G(n) is exact, and the structure statement
holds at n. No floating-point or solver output is trusted: the
certificates are integers and are rechecked from scratch.

## How the certificates were found

Baseline {1} u {P_p}; pair replacements p^a q (p <= sqrt(n) < q) with
positive gain a*q - P_p - q form a bipartite matching problem.
`solve.py` solves that matching LP and its dual with scipy/HiGHS
(checkpointed, one JSON per n, atomic writes, existing certs skipped),
asserting integrality of both optima. Generation is heuristic in the
sense that only the certificates matter; exactness rests solely on
the verification below.

## Verification

- `python3 verify.py` (standard library only): rechecks every
  certificate (primal sum/coprimality by prime usage, dual sum, all
  dual inequalities and strictness by sieve), the two anchors,
  brute-force G(10)=30, G(20)=99, G(30)=193, and negative controls
  (lowering a dual weight by 1, duplicating a primal element) which
  must be detected.
- `gcc -O2 -o verify2 verify2.c -lm && ./verify2 certs/*.json`:
  independent C re-check of the dual sums and all dual
  inequalities/strictness.
- `solve.log`, `verify.log`, `verify2.log`, `results.txt`,
  `SHA256SUMS` record the runs.

## Novelty check (2026-12-29, before computing and before publishing)

OEIS A186736 (b-file 2,500 terms; Links section not read in full —
stated gap), Erdős Problem a Day #879 submissions and working report
(table to 100,000 verified 2026-12-27; sample G(500000) July 2026;
structural Lean to 200,000), Zenodo/DataCite and teorth searches and
December 2026 claims (asymptotic/structural work, no milestone values
above 500,000 located), and exact-value web searches for the new
values. No G(n) value for n > 500,000 was located; index coverage of
Zenodo/DataCite is a stated gap. No priority claim beyond that.

## Authorship and disclosure

Signed: David Balsa <davidbp87@gmail.com>. Consent: yes. Produced with
Muse (Meta) Spark 1.3; David authorised it but did not personally check
the mathematics. No peer review.
