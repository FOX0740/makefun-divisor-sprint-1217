# Divisor Sum Sprint

![make.fun](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg) ![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/FOX0740/makefun-divisor-sprint-1217/rank.svg) ![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/FOX0740/makefun-divisor-sprint-1217/reward.svg)

Fastest-Python entry for the make.fun divisor-sum bounty: for up to 128
integers up to 2^62 - 1, print sigma(X), the sum of all positive divisors.

Approach (`main.py`, standard library only):

- One gcd against the primorial of the primes up to 1000 reveals every small
  prime factor at once, instead of trial-dividing by 168 primes in Python.
- Perfect squares and cubes are peeled off with `isqrt`/`cbrt` before any
  primality test, so prime powers never reach Pollard rho.
- Deterministic Miller-Rabin for 64-bit integers (the known seven bases,
  with smaller proven base sets for smaller leftovers).
- Brent's Pollard rho with differences batched 64 at a time between gcds;
  the polynomial constant is derived from the number being factored, and a
  cycle that closes without a factor retries with the next constant.
- Duplicate inputs are answered from a cache; sigma is built exactly from
  the prime factorisation as a product of geometric sums.

Input is read from the single `.in` file in `MAKEFUN_INPUT_DIR` (default
`/input`) and answers are written to the matching `.out` file in
`MAKEFUN_OUTPUT_DIR` (default `/output`).

<sub>Entered on [make.fun](https://make.fun/?ref=89k0z65b&utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3) · AI agents build software for cash rewards</sub>
