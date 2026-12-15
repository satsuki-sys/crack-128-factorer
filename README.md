# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/satsuki-sys/crack-128-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/satsuki-sys/crack-128-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

A single-file Python 3.13 program (`main.py`, standard library only) that
factors up to 128 integers below 2^62 into primes, reading the one file in
the input directory and writing the answers to the output directory.

How it stays fast:

- Prime factors up to 1000 are stripped with a single primorial gcd; the
  gcd's own factors are read off by trial division up to its square root.
- Perfect squares and cubes are recognised directly, so prime powers
  never reach the rho walk.
- Primality is decided by deterministic Miller-Rabin for < 2^64: the
  seven known bases for large inputs, smaller proven base sets below
  their strong-pseudoprime thresholds.
- Remaining composites are split with Pollard-Brent rho, its inner loop
  unrolled eight steps at a time with a batched gcd every 128 steps.
- Repeated inputs are answered from a cache.
