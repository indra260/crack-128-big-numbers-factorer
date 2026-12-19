#!/usr/bin/env python3
"""Batch factorer for up to 128 integers below 2**62, tuned for total
single-core CPU over a mixed hidden batch.

Pipeline:
  1. One batch gcd strips every prime factor up to 3000 from the
     whole batch at C speed (primorial reduced modulo a chunk
     product first), instead of Python-level trial division.
  2. Perfect squares fall to isqrt, perfect cubes to a float-estimate
     check, and deterministic Miller-Rabin certifies primes.
  3. Hard composites share packed moduli (several numbers multiplied
     into one CRT modulus): a single C-level pow() runs staged
     Pollard p-1 (smoothness bounds 1000, then 6000 for the largest
     values) for a whole pack at once.
  4. Whatever remains goes to Pollard-Brent rho with four sequences
     packed into one CRT modulus.  Each slot keeps its own Brent
     anchor residue and its own doubling anchor-refresh schedule
     inside the packed anchor, and a split slot is refilled from the
     queue (largest first) by CRT adjustment of the packed state.
     No iteration is spent on a solved sequence, no block is
     truncated because a neighbour refilled, and no slot idles for a
     giant block waiting for an anchor stuck in its sequence tail.

All seeds are fixed: identical input gives identical output bytes.
Standard library only, single process (child CPU would be charged).
"""

import os
import sys
from math import gcd, isqrt, prod

_STRIP_LIMIT = 3000     # batch-gcd strip bound
_RHO_PACK = 4           # rho sequences per packed modulus
_RHO_BATCH = 128        # rho steps between gcd checks
_PM1_PACK = 6           # values per packed p-1 modulus
_PM1_STAGES = ((40, 1000), (54, 6000))   # (min bit length, bound)


def _primes_upto(limit):
    flags = bytearray(b"\x01") * (limit + 1)
    flags[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if flags[i]:
            flags[i * i::i] = b"\x00" * ((limit - i * i) // i + 1)
    return [i for i in range(2, limit + 1) if flags[i]]


_PRIMES = _primes_upto(6000)


def _balanced_product(values):
    level = [prod(values[i:i + 24]) for i in range(0, len(values), 24)]
    while len(level) > 1:
        level = [level[i] * level[i + 1] if i + 1 < len(level) else level[i]
                 for i in range(0, len(level), 2)]
    return level[0] if level else 1


_PRIMORIAL = _balanced_product(
    [p for p in _PRIMES if p <= _STRIP_LIMIT])

_PM1_RATIOS = None


def _pm1_ratios():
    """[(min_bits, exponent_ratio)] for staged Pollard p-1, built
    lazily so batches with no hard composites never pay for the
    smoothness exponents."""
    global _PM1_RATIOS
    if _PM1_RATIOS is None:
        def smooth(bound):
            out = 1
            for p in _PRIMES:
                if p > bound:
                    break
                q = p
                while q * p <= bound:
                    q *= p
                out *= q
            return out
        ratios = []
        previous = 1
        for min_bits, bound in _PM1_STAGES:
            exponent = smooth(bound)
            ratios.append((min_bits, exponent // previous))
            previous = exponent
        _PM1_RATIOS = ratios
    return _PM1_RATIOS


# Deterministic Miller-Rabin base sets by size (exact in each range).
_BASES_32 = (2, 7, 61)                                # < 2**32
_BASES_MID = (2, 3, 5, 7, 11)                         # < 2152302898747
_BASES_62 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)  # < 2**64


def is_prime(n, stripped=False):
    if n < 2:
        return False
    if not stripped or n <= _STRIP_LIMIT:
        for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
            if n % p == 0:
                return n == p
    elif not n & 1:
        return False
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 4294967296:
        bases = _BASES_32
    elif n < 2152302898747:
        bases = _BASES_MID
    else:
        bases = _BASES_62
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def batch_strip(values):
    """gcd(v, primorial) for every v, chunked so the big primorial is
    reduced modulo a chunk product once instead of once per value."""
    out = []
    primorial = _PRIMORIAL
    for i in range(0, len(values), 64):
        chunk = values[i:i + 64]
        reduced = primorial % prod(chunk)
        for v in chunk:
            out.append(gcd(v, reduced % v) if v > 1 else 1)
    return out


def packed_pm1(hard, solved):
    """Staged Pollard p-1 over packs sharing one modulus; fills
    solved[value] with a proper factor where a stage splits it and
    returns the values still unsolved."""
    remaining = []
    for i in range(0, len(hard), _PM1_PACK):
        pack = hard[i:i + _PM1_PACK]
        modulus = prod(pack)
        acc = 2
        for min_bits, ratio in _pm1_ratios():
            live = [v for v in pack if v.bit_length() >= min_bits]
            if not live:
                break
            if len(live) < len(pack):
                remaining.extend(v for v in pack if v not in live)
                pack = live
                modulus = prod(pack)
                acc %= modulus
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
                    remaining.append(v)   # overshot; rho takes it
                else:
                    survivors.append(v)
            pack = survivors
            if not pack:
                break
            modulus = prod(pack)
            acc %= modulus
        remaining.extend(pack)
    return remaining


def _solo_rho(n, c):
    """Single-value Pollard-Brent fallback; returns a factor or None."""
    y = 2
    r = 1
    while r <= (1 << 24):
        anchor = y
        done = 0
        while done < r:
            batch = min(128, r - done)
            start = y
            q = 1
            for _ in range(batch):
                y = (y * y + c) % n
                q = q * (y - anchor) % n
            done += batch
            g = gcd(q, n)
            if g == n:
                y = start
                for _ in range(batch):
                    y = (y * y + c) % n
                    g = gcd(y - anchor, n)
                    if 1 < g < n:
                        return g
                return None
            if g > 1:
                return g
        r <<= 1
    return None


def packed_rho(hard, solved):
    """Pollard-Brent with four sequences packed into one CRT modulus.

    Each slot keeps its own Brent anchor residue and its own
    doubling refresh schedule inside the packed anchor, so a
    refilled slot never forces the pack to truncate a block or burn
    a giant one waiting for an anchor stuck in its sequence tail.
    A split slot is refilled from the queue by CRT adjustment of
    the packed state, keeping every iteration useful."""
    # Largest first: hard slots start immediately and refills get
    # progressively easier, so the pack never starves a hard slot
    # behind a stream of trivial refills.
    queue = sorted(hard)
    ejected = []
    # Initial slots must be pairwise coprime for the CRT anchor
    # adjustments; anything sharing a factor goes to the solo path.
    slots = []
    while queue and len(slots) < _RHO_PACK:
        cand = queue.pop()
        if all(gcd(cand, v) == 1 for v in slots):
            slots.append(cand)
        else:
            ejected.append(cand)
    modulus = prod(slots) if slots else 1
    x = 2
    anchor = 2
    ages = [0] * len(slots)            # steps since this slot entered
    limits = [_RHO_BATCH] * len(slots)  # age of next anchor refresh

    def refill(index, old):
        nonlocal modulus, x, anchor
        rest = modulus // old
        new = None
        while queue:
            cand = queue.pop()
            if gcd(rest, cand) == 1:
                new = cand
                break
            ejected.append(cand)      # shares a factor with a live slot
        if new is None:
            del slots[index]
            del ages[index]
            del limits[index]
            modulus = rest
            if modulus > 1:
                x %= modulus
                anchor %= modulus
            return False
        inv = pow(rest, -1, new)
        x = x + rest * (((2 - x) * inv) % new)
        anchor = anchor + rest * (((2 - anchor) * inv) % new)
        modulus = rest * new
        slots[index] = new
        ages[index] = 0
        limits[index] = _RHO_BATCH
        return True

    total_steps = 0
    while slots:
        batch = _RHO_BATCH
        start = x
        q = 1
        m = modulus
        a = anchor
        for _ in range(0, batch, 4):
            x = (x * x + 1) % m
            q = q * (x - a) % m
            x = (x * x + 1) % m
            q = q * (x - a) % m
            x = (x * x + 1) % m
            q = q * (x - a) % m
            x = (x * x + 1) % m
            q = q * (x - a) % m
        total_steps += batch
        for i in range(len(slots)):
            ages[i] += batch
        g = gcd(q, m)
        index = 0
        while g > 1 and index < len(slots):
            v = slots[index]
            d = gcd(g, v)
            if d == 1:
                index += 1
                continue
            if d == v:
                xv = start % v
                av = anchor % v
                d = 1
                for _ in range(batch):
                    xv = (xv * xv + 1) % v
                    d = gcd(xv - av, v)
                    if 1 < d < v:
                        break
                if not 1 < d < v:
                    ejected.append(v)
                    if refill(index, v):
                        index += 1
                    continue
            solved[v] = d
            if refill(index, v):
                index += 1
        # Per-slot Brent schedule: when a slot's age crosses its
        # limit, move only that slot's anchor residue onto its
        # current sequence point (CRT; other residues untouched) and
        # double its limit.  Each slot gets the classic
        # doubling-window guarantee on its own clock, regardless of
        # when its neighbours entered or left.
        for i, v in enumerate(slots):
            if ages[i] >= limits[i]:
                rest = modulus // v
                inv = pow(rest, -1, v)
                anchor = anchor + rest * (((x - anchor) * inv) % v)
                while limits[i] <= ages[i]:
                    limits[i] <<= 1
        if total_steps > (1 << 24):
            # Pathological lockup guard: hand everything left
            # (slots and queue) to the solo fallback.
            ejected.extend(slots)
            ejected.extend(queue)
            slots = []

    for v in ejected:
        if v in solved:
            continue
        for c in (3, 5, 7, 11, 13, 17):
            d = _solo_rho(v, c)
            if d is not None and 1 < d < v:
                solved[v] = d
                break


def factor_many(values):
    collected = [[] for _ in values]
    # (slot, value, small_only): small_only means every prime factor
    # is <= strip limit, so p-1 stages would be wasted on it.
    pending = [(i, v, False) for i, v in enumerate(values)]
    while pending:
        jobs, pending = pending, []
        strips = batch_strip([v for _, v, _ in jobs])
        hard = []
        for (slot, v, small), g in zip(jobs, strips):
            if v <= 1:
                continue
            if g == 1:
                part, part_small, stripped = v, small, True
            elif g == v:
                part, part_small, stripped = v, True, False
            else:
                pending.append((slot, g, True))
                part, part_small, stripped = v // g, False, True
            if part == 1:
                continue
            root = isqrt(part)
            if root * root == part:
                pending.append((slot, root, part_small))
                pending.append((slot, root, part_small))
                continue
            # Cheap cube check: float estimate, then exact adjust.
            # Prime cubes would otherwise pay a rho search.
            cube = int(part ** (1.0 / 3.0))
            while (cube + 1) ** 3 <= part:
                cube += 1
            while cube ** 3 > part:
                cube -= 1
            if cube > 1 and cube ** 3 == part:
                pending.extend([(slot, cube, part_small)] * 3)
                continue
            if is_prime(part, stripped):
                collected[slot].append(part)
            else:
                hard.append((slot, part, part_small))
        if not hard:
            continue
        solved = {}
        unique = list(dict.fromkeys(v for _, v, _ in hard))
        kinds = {}
        for _, v, small in hard:
            if kinds.get(v) is not False:
                kinds[v] = small
        unique.sort(reverse=True)
        pm1_pool = [v for v in unique if not kinds[v]]
        leftover = packed_pm1(pm1_pool, solved) if pm1_pool else []
        rho_pool = leftover + [v for v in unique if kinds[v]]
        if rho_pool:
            packed_rho(rho_pool, solved)
        for slot, v, small in hard:
            d = solved[v]
            pending.append((slot, d, small))
            pending.append((slot, v // d, small))
    for factors in collected:
        factors.sort()
    return collected


def solve_text(text):
    numbers = [int(tok) for tok in text.split()]
    if not numbers:
        return ""
    # Brief format: first integer is the count N, then N values.
    # (A bare value list without the count also works unless its
    # first value happens to equal the remaining count.)
    if len(numbers) > 1 and numbers[0] == len(numbers) - 1:
        numbers = numbers[1:]
    unique = list(dict.fromkeys(numbers))
    by_value = dict(zip(unique, factor_many(unique)))
    return "\n".join(
        " ".join(map(str, by_value[n])) for n in numbers) + "\n"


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
            if name.endswith(".in"):
                with open(os.path.join(in_dir, name)) as fh:
                    answer = solve_text(fh.read())
                with open(os.path.join(out_dir, name[:-3] + ".out"),
                          "w") as fh:
                    fh.write(answer)
    else:
        sys.stdout.write(solve_text(sys.stdin.read()))


if __name__ == "__main__":
    main()
