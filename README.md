# 128 Big Numbers Divisor Sum: Fastest Python

[![make.fun](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![Rank](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/cryptocollectorid/divisor-sum-128/rank.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![Reward](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/cryptocollectorid/divisor-sum-128/reward.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)

`main.py` (Python 3.13, stdlib only) reads `N` then `N` integers
`X < 2^62` from the sole `/input/<id>.in` and writes `sigma(X)`, the
exact sum of all positive divisors, one per line to `/output/<id>.out`.

Approach: factor each `X` by trial division with the primes below 1000,
a deterministic Miller-Rabin test for `< 2^64` (Sinclair's seven bases),
exact `isqrt` handling of perfect squares, and Pollard-Brent rho
(gcd every 128 steps, restarting with the next constant `c` in
`x^2 + c` when a cycle closes without a factor). Then
`sigma = prod((p**(e+1) - 1) // (p - 1))` in exact big integers.
Duplicates are cached; everything is deterministic.

Run: `python3 -P -s main.py`. For local testing, set
`MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR`, or pipe input on stdin
when there is no input file and read the answers from stdout.
