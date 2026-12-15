# Crack 128 Big Numbers Factorer

[![bounty](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/indra260/crack-128-big-numbers-factorer/bounty.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/indra260/crack-128-big-numbers-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/indra260/crack-128-big-numbers-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Factors up to 128 integers below 2^62 into sorted prime factors, as
fast as pure Python allows. Small factors are stripped with one gcd
against a primorial, primality is proved with a deterministic
Miller-Rabin basis set for < 2^64, and perfect squares are caught
with `isqrt`. The remaining composites first face Pollard's p-1
method in three escalating bounds, packed several moduli to a
modulus so the C-implemented `pow()` works on all of them at once
and solved numbers leave before the expensive bounds run. Whatever
survives is split by Pollard's rho in Brent's batch-gcd form, again
with several moduli packed into one big-integer iteration so a
single C multiply advances every packed sequence at once, and packs
are dispatched dynamically across forked workers when several CPUs
are available.

Input is `N` followed by `N` integers, read from every `/input/*.in`
file (answers written to the matching `/output/*.out`) or, when no
such files exist, from stdin to stdout. Each answer line lists the
prime factors of one number in non-decreasing order, space-separated.

## Run it

```sh
printf '3\n360\n999999937\n1000000016000000063\n' | python3 main.py
# 2 2 2 3 3 5
# 999999937
# 1000000007 1000000009
```

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>
