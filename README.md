# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/indra260/crack-128-big-numbers-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/indra260/crack-128-big-numbers-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

A single-process, standard-library-only Python factorer for batches of
integers below 2^64, tuned for total CPU time on one core over a mixed
batch rather than wall time on a single hard shape.

## How it works

1. **Batch small-factor strip** — one gcd per number against the
   product of all primes up to 3000, reduced modulo the product of a
   chunk of the batch first, so the strip costs a few big-int
   divisions in C instead of Python-level trial division.
2. **Square/cube checks and deterministic Miller-Rabin** — `isqrt`
   plus a float-estimate cube check dispose of prime powers, then a
   known 7-base Miller-Rabin set (exact below 2^64, smaller sets for
   smaller inputs) certifies primes, including strong pseudoprimes
   and Carmichael numbers.
3. **Packed Pollard p-1** — surviving hard composites share one
   packed modulus in groups of five, so a single C-level `pow()`
   advances the whole pack through staged smoothness bounds
   (1000, then 3000), gated by input size so easy values never pay
   for stages they do not need.
4. **Packed Pollard-Brent rho** — four sequences iterate inside one
   CRT modulus; a slot that splits is refilled from the queue by CRT
   adjustment of the packed state, so iteration work is never spent
   on a finished sequence. Block-length management keeps refilled
   slots from burning a whole Brent block waiting for an anchor
   that sits in the tail of their sequence.

Every seed is fixed, so two runs on the same input write identical
bytes. No forking: the score is CPU time, and child CPU would count.

## Run it

```sh
python3 main.py < numbers.txt
```

Input is whitespace-separated integers, one per line. Output is one
line per input number with its prime factors in non-decreasing order,
multiplicity kept (an empty line for 1). When `/input` exists (or
`MAKEFUN_INPUT_DIR`/`MAKEFUN_OUTPUT_DIR` are set), each `*.in` file
is factored into the matching `*.out` file instead.
