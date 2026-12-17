#!/usr/bin/env python3
"""Fast deterministic factorer for batches of integers below 2**64.

Pipeline, tuned for total CPU on one core over a mixed batch:
  1. Batch small-factor strip: one gcd per number against the product
     of all primes up to 3000, reduced modulo the product of a chunk
     of the batch first (Bernstein-style batch gcd), so the strip
     costs a few big-int divisions in C instead of trial division.
  2. Perfect-square check via isqrt, then deterministic Miller-Rabin
     (known 7-base set for < 2**64, smaller sets for smaller inputs).
  3. Surviving hard composites go through staged Pollard p-1 where
     several numbers share one packed modulus, so a single C-level
     pow() advances the whole pack.
  4. Whatever is left goes through Pollard-Brent rho, again packed
     four sequences into one CRT modulus; a slot that splits is
     refilled from the queue by CRT adjustment so the pack never
     idles on a finished sequence.

Only the standard library is used and every seed is fixed, so two
runs on the same input write identical bytes.
"""

import os
import sys
from math import gcd, isqrt, prod

# ---------------------------------------------------------------- primes

def _sieve(limit):
    """All primes <= limit, via a bytearray sieve."""
    flags = bytearray(b"\x01") * (limit + 1)
    flags[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if flags[i]:
            step = i
            start = i * i
            flags[start::step] = b"\x00" * ((limit - start) // step + 1)
    return [i for i in range(2, limit + 1) if flags[i]]


_STRIP_LIMIT = 3000
_PRIMES = _sieve(_STRIP_LIMIT)


def _product_tree(values):
    """Product of a list, multiplied pairwise to keep operands balanced."""
    level = [prod(values[i:i + 32]) for i in range(0, len(values), 32)]
    while len(level) > 1:
        nxt = []
        for i in range(0, len(level) - 1, 2):
            nxt.append(level[i] * level[i + 1])
        if len(level) & 1:
            nxt.append(level[-1])
        level = nxt
    return level[0] if level else 1


# Product of every prime up to the strip limit (~4.3k bits).  A
# larger strip bound was measured slower overall: the extra factors
# it catches are cheaper for the p-1/rho stages than the bigger
# batch reductions and startup it costs on every run.
_PRIMORIAL = _product_tree(_PRIMES)


def _smooth_exponent(bound):
    """lcm(1..bound): product of the largest prime powers <= bound."""
    out = 1
    for p in _PRIMES:
        if p > bound:
            break
        q = p
        while q * p <= bound:
            q *= p
        out *= q
    return out


# Pollard p-1 stages: (minimum bit length worth trying, exponent ratio
# to raise the running value by at this stage).  A third stage to
# bound 10000 was measured net-negative on realistic mixes: at most a
# handful of hidden values have both factors above 2**28, so the
# stage's pow() cost on every large hard value outweighs the rho
# work it occasionally saves.
_E1 = _smooth_exponent(1000)
_E2 = _smooth_exponent(3000)
_PM1_STAGES = ((40, _E1), (48, _E2 // _E1))

# ------------------------------------------------------------- primality

# Deterministic Miller-Rabin base sets by size.
_BASES_SMALL = (2, 7, 61)                       # < 2**32
_BASES_MID = (2, 3, 5, 7, 11)                   # < 2_152_302_898_747
_BASES_BIG = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)  # < 2**64


def is_prime(n, coprime_to_strip=False):
    if n < 2:
        return False
    # The strip extracts each small prime only once, so a cofactor
    # can still carry small prime powers; the flag only licenses
    # skipping the trial loop for large odd values, where the
    # deterministic Miller-Rabin bases below decide on their own.
    if not coprime_to_strip or n <= _STRIP_LIMIT:
        for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
            if n % p == 0:
                return n == p
    elif n % 2 == 0:
        return False
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 4294967296:
        bases = _BASES_SMALL
    elif n < 2152302898747:
        bases = _BASES_MID
    else:
        bases = _BASES_BIG
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


# ------------------------------------------------------------ batch strip

def batch_strip(values):
    """gcd(v, primorial) for each v, computed chunk-wise in batch."""
    out = []
    primorial = _PRIMORIAL
    for i in range(0, len(values), 64):
        chunk = values[i:i + 64]
        reduced = primorial % prod(chunk)
        for v in chunk:
            out.append(gcd(v, reduced % v) if v > 1 else 1)
    return out


# ------------------------------------------------------------- packed p-1

def packed_pm1(hard, solved):
    """Staged Pollard p-1 over packs of five hard composites.

    hard: list of values; solved: dict value -> proper factor, filled
    in for every value a stage manages to split.  Returns the values
    still unsolved.
    """
    remaining = []
    for i in range(0, len(hard), 5):
        pack = hard[i:i + 5]
        modulus = prod(pack)
        acc = 2
        for min_bits, ratio in _PM1_STAGES:
            live = [v for v in pack if v.bit_length() >= min_bits]
            if not live:
                break
            if len(live) < len(pack):
                # Shrink the pack to the values this stage is for; the
                # rest go straight to rho (later stages only get
                # more selective, so they would never rejoin).
                remaining.extend(v for v in pack if v not in live)
                modulus = prod(live)
                acc %= modulus
                pack = live
            acc = pow(acc, ratio, modulus)
            g = gcd(acc - 1, modulus)
            if g == 1:
                continue
            survivors = []
            for v in pack:
                d = gcd(g, v)
                if 1 < d < v:
                    solved[v] = d
                elif d == v:
                    # Stage overshot this value entirely; deeper
                    # stages can only overshoot more, so rho takes it.
                    remaining.append(v)
                else:
                    survivors.append(v)
            pack = survivors
            if not pack:
                break
            modulus = prod(pack)
            acc %= modulus
        remaining.extend(pack)
    return remaining


# ------------------------------------------------------------ packed rho

def _single_rho(n, c):
    """Plain Pollard-Brent for one stubborn value; returns a factor."""
    y = 2
    r = 1
    while r <= (1 << 24):
        x = y
        q = 1
        done = 0
        while done < r:
            batch = min(128, r - done)
            xs = x
            for _ in range(batch):
                x = (x * x + c) % n
                q = q * (x - y) % n
            done += batch
            g = gcd(q, n)
            q = 1
            if g == n:
                x = xs
                for _ in range(batch):
                    x = (x * x + c) % n
                    g = gcd(x - y, n)
                    if 1 < g < n:
                        return g
                return None
            if g > 1:
                return g
        y = x
        r <<= 1
    return None


def packed_rho(hard, solved):
    """Pollard-Brent with four sequences packed into one modulus.

    A slot that splits is refilled with the next queued value by
    adjusting the packed state through CRT, so iteration work is
    never spent on a sequence that has already finished.
    """
    queue = list(hard)
    slots = queue[:4]
    del queue[:4]
    if not slots:
        return
    modulus = prod(slots)
    x = 2
    y = 2
    r = 1
    ejected = []

    def refill(index, old):
        """Replace slots[index] (value old) with the next queued value."""
        nonlocal modulus, x, y
        rest = modulus // old
        new = None
        while queue:
            candidate = queue.pop()
            if gcd(rest, candidate) == 1:
                new = candidate
                break
            # Shares a factor with a live slot, so CRT cannot place
            # it; the single-value fallback will split it instead.
            ejected.append(candidate)
        if new is None:
            del slots[index]
            modulus = rest
            if modulus > 1:
                x %= modulus
                y %= modulus
            return False
        # CRT: keep residues modulo rest, seed the new slot with 2.
        inv = pow(rest, -1, new)
        x = x + rest * (((2 - x) * inv) % new)
        y = y + rest * (((2 - y) * inv) % new)
        modulus = rest * new
        slots[index] = new
        return True

    while slots:
        y = x
        remaining = r
        truncated = False
        while remaining > 0 and slots:
            batch = min(128, remaining)
            xs = x
            q = 1
            for _ in range(batch):
                x = (x * x + 1) % modulus
                q = q * (x - y) % modulus
            remaining -= batch
            g = gcd(q, modulus)
            if g == 1:
                continue
            # At least one slot split (or locked up) in this batch.
            refilled = False
            index = 0
            while index < len(slots):
                v = slots[index]
                d = gcd(g, v)
                if d == 1:
                    index += 1
                    continue
                if d == v:
                    # Replay this slot alone to isolate the split.
                    xv = xs % v
                    yv = y % v
                    d = 1
                    for _ in range(batch):
                        xv = (xv * xv + 1) % v
                        d = gcd(xv - yv, v)
                        if 1 < d < v:
                            break
                    if not 1 < d < v:
                        ejected.append(v)
                        if refill(index, v):
                            refilled = True
                            index += 1
                        continue
                solved[v] = d
                if refill(index, v):
                    refilled = True
                    index += 1
            if refilled and remaining > 128:
                # A refilled slot's anchor is its seed, which may sit
                # in the tail of its sequence and never be revisited;
                # end this block soon so the anchor refreshes to a
                # point on the sequence instead of burning the whole
                # (possibly huge) block length waiting for it.
                remaining = 128
                truncated = True
        if truncated:
            # The block did not actually run r steps, so doubling r
            # would eventually create a giant block that burns its
            # whole length before the anchor can refresh.  Grow the
            # cap slowly instead; hard slots still get a cap above
            # their cycle length once the queue drains and blocks
            # stop truncating.
            r += 128
        else:
            r <<= 1
        if r > (1 << 23):
            ejected.extend(slots)
            slots = queue[:4]
            del queue[:4]
            if slots:
                modulus = prod(slots)
                x = 2
                r = 1

    for v in ejected:
        if v in solved:
            continue
        for c in (3, 5, 7, 11, 13):
            d = _single_rho(v, c)
            if d is not None and 1 < d < v:
                solved[v] = d
                break


# -------------------------------------------------------------- factoring

def factor_many(values):
    """Factor each value; returns a list of sorted prime-factor lists."""
    results = [None] * len(values)
    # Jobs whose factors still need work: (result slot, value, kind)
    # kind "small" means every prime factor is <= strip limit, so the
    # p-1 stages would be wasted on it; rho alone is plenty.
    pending = [(i, v, "any") for i, v in enumerate(values)]
    collected = [[] for _ in values]

    while pending:
        jobs = pending
        pending = []
        strips = batch_strip([v for _, v, _ in jobs])
        hard = []        # (slot, value, kind) composite, not a square
        for (slot, v, kind), g in zip(jobs, strips):
            if v <= 1:
                continue
            if g == 1:
                part, part_kind, coprime = v, kind, True
            elif g == v:
                part, part_kind, coprime = v, "small", False
            else:
                pending.append((slot, g, "small"))
                part, part_kind, coprime = v // g, "any", True
            if part == 1:
                continue
            root = isqrt(part)
            if root * root == part:
                pending.append((slot, root, part_kind))
                pending.append((slot, root, part_kind))
                continue
            # Cheap cube check: float estimate, then exact adjust.
            # Prime cubes would otherwise pay a full rho search.
            cube = int(part ** (1.0 / 3.0))
            while (cube + 1) ** 3 <= part:
                cube += 1
            while cube ** 3 > part:
                cube -= 1
            if cube > 1 and cube ** 3 == part:
                pending.append((slot, cube, part_kind))
                pending.append((slot, cube, part_kind))
                pending.append((slot, cube, part_kind))
            elif is_prime(part, coprime):
                collected[slot].append(part)
            else:
                hard.append((slot, part, part_kind))

        if not hard:
            continue
        solved = {}
        # Dedupe identical hard values before the expensive stages.
        unique = list(dict.fromkeys(v for _, v, _ in hard))
        kinds = {}
        for _, v, kind in hard:
            if kinds.get(v) != "any":
                kinds[v] = kind
        pm1_pool = [v for v in unique if kinds[v] == "any"]
        leftover = packed_pm1(pm1_pool, solved) if pm1_pool else []
        rho_pool = leftover + [v for v in unique if kinds[v] != "any"]
        if rho_pool:
            packed_rho(rho_pool, solved)
        for slot, v, kind in hard:
            d = solved[v]
            pending.append((slot, d, kind))
            pending.append((slot, v // d, kind))

    for i, factors in enumerate(collected):
        factors.sort()
        results[i] = factors
    return results


def solve_text(text):
    numbers = [int(tok) for tok in text.split()]
    if not numbers:
        return ""
    # Factor each distinct value once, then replay in input order.
    unique = list(dict.fromkeys(numbers))
    factored = factor_many(unique)
    by_value = dict(zip(unique, factored))
    lines = [" ".join(map(str, by_value[n])) for n in numbers]
    return "\n".join(lines) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR")
    if not in_dir and os.path.isdir("/input"):
        in_dir = "/input"
        out_dir = out_dir or "/output"
    if in_dir:
        out_dir = out_dir or in_dir
        os.makedirs(out_dir, exist_ok=True)
        for name in sorted(os.listdir(in_dir)):
            if not name.endswith(".in"):
                continue
            with open(os.path.join(in_dir, name), "r") as fh:
                answer = solve_text(fh.read())
            with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
                fh.write(answer)
    else:
        sys.stdout.write(solve_text(sys.stdin.read()))


if __name__ == "__main__":
    main()
