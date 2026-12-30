# Erdős #284 — exact f(k) for k ≤ 24 and k = 26, 27, 28 (finite partial)

**Bottom line: finite partial result only.** The asymptotic question in
Erdős Problem #284 — whether f(k) = (1+o(1)) k/(e−1), where f(k) is the
largest possible smallest denominator n₁ among representations
1 = 1/n₁ + … + 1/n_k with n₁ < … < n_k distinct — is already proved in the
literature (Croot; see NOVELTY.md) and is **not** reproved here. No complete
solution, emerald/diamond, or prize eligibility is claimed (#284 carries no
prize in the sources checked).

## Result

Exact values, with explicit witnesses and exhaustive non-existence proofs
for the next value of the minimum (data.json):

| k | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 | 22 | 23 | 24 | 25 | 26 | 27 | 28 | 29 | 30 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| f(k) | 2 | 2 | 3 | 3 | 3 | 4 | 4 | 5 | 6 | 6 | 7 | 7 | 8 | 8 | 9 | 9 | 10 | 10 | 11 | 11 | 12 | 12 | 12–13 | 14 | 14 | 15 | 15–16 | 15–16 |

So f is exact for 3 ≤ k ≤ 24 and for k = 26, 27, 28; f(25) ∈ {12,13} and
f(29), f(30) ∈ {15,16} are left unresolved by this computation (witnesses
for the lower bounds are included; the upper bounds come from exhaustive
search at m = 14 for k = 25 and m = 17 for k = 29, 30).

## Method

- Harmonic bound: f(k) ≤ U(k) := max{m : Σ_{i=0}^{k−1} 1/(m+i) ≥ 1}, since
  n_i ≥ n₁+i−1. U(k) is in data.json; where f(k)=U(k) no search is needed
  for the upper bound.
- Lower bound: explicit witness in data.json (exact reciprocal sum 1,
  checked by verify.py with Python fractions). Witnesses for k=25,29,30
  lower bounds are obtained from the k=24 / k=28 witnesses by splitting the
  largest denominator x into x+1 and x(x+1) (so f is non-decreasing).
- Upper bound below U(k): exhaustive DFS (solver.cpp) over increasing
  denominators ≥ m with exact rational remainder (unsigned __int128),
  bounds lo = max(start, ⌊1/rem⌋+1), hi = ⌊left/rem⌋, a max-sum prune
  (1/d + ln((d+left−1)/d) < rem), and an exact two-term finish
  (divisor enumeration (ax−b)(ay−b)=b² for large ranges, with
  Miller–Rabin/Pollard-rho factorisation; direct iteration otherwise).
  Node counts for every NO case are in data.json and are reproduced by
  run_tests.sh. Largest NO cases: (k,m)=(24,13) 10,687,257 nodes;
  (27,15) 5,299,566; (22,12) 1,225,140; (30,17) 1,606,174.
- Adversarial second implementation: solver_gmp.cpp (same DFS logic,
  GMP arbitrary-precision arithmetic, direct two-term iteration) reproduces
  the five largest NO cases with identical node counts
  (24,13), (27,15), (22,12), (30,17), (25,14). verify.py additionally
  re-derives every NO case with ≤20,000 nodes by an independent Python DFS,
  checks all witnesses/U(k)/bounds logic, and includes negative controls
  (tampered witness; positive YES controls).
- Witnesses were found by the same DFS (ascending, or randomised restarts
  with candidate-order penalty; randomised search is only used to *find*
  witnesses, never for non-existence).

## Reproduce

    ./run_tests.sh        # verify.py + compile solver + all NO cases

Requires g++, Python 3 (stdlib only), and libgmp (solver.cpp uses
mpz_invert in the large-range two-term finish; on this machine it links
/usr/lib/x86_64-linux-gnu/libgmp.so.10, elsewhere -lgmp).

## Disclosure

Signed: David Balsa <davidbp87@gmail.com>. Consent to publish: yes.
AI disclosure: Muse (Meta) Spark 1.3 did the computation and wrote the
code and this text; David authorised the work but did not personally check
the mathematics. No peer review is claimed.
