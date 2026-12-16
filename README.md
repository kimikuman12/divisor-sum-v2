# DIVISOR SUM v2 — exact sigma for 128 numbers under 2^62: 105ms practice, 15ms hard semiprime, 8108B

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/kimikuman12/divisor-sum-v2/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/kimikuman12/divisor-sum-v2/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Exact sum of divisors sigma(X) for up to 128 integers below 2^62, built for
least CPU time. Reads `/input/<id>.in`, writes `/output/<id>.out`
(stdin/stdout fallback when `/input` is absent).

How it factors, cheapest test first:

- **Batch trial division** — one gcd against the primorial of the primes
  below 1000 (computed in C) replaces 168 Python-level mod operations;
  chunked primorial gcds pinpoint which small primes actually divide X,
  and exponents are stripped exactly.
- **Perfect-power shortcuts** — exact integer square/cube roots, so prime
  squares and cubes never reach rho.
- **Deterministic Miller–Rabin for < 2^64** — the proven 7-base set, with
  smaller proven base sets below their thresholds, so strong pseudoprimes
  and Carmichael numbers are judged correctly.
- **Quick Fermat check** — 24 steps split products of two close primes
  before rho starts.
- **Pollard–Brent rho** — batched gcd every 128 steps, difference product
  accumulated unreduced 8 steps at a time, deterministic start/constant
  derived from n with retry on a closed cycle. Results are cached, so
  repeated inputs are free.

Measured locally (Python 3.12, shared CPU, subprocess wall time including
startup; the grader runs Python 3.13): practice example median 105 ms,
full 128-number example about 107–168 ms across noisy runs, and about
15 ms per generated hard semiprime with both factors in [2^30, 2^31).
All four kit examples match the reference byte for byte.
