#!/usr/bin/env python3
"""Factor up to 128 integers below 2^62, as fast as pure Python allows.

Pipeline: strip small prime factors with one gcd against a primorial,
prove primality with the deterministic Miller-Rabin basis set for
< 2^64, catch perfect squares with isqrt, and split what is left in
two stages.

Stage one is Pollard's p-1 method in three escalating bounds.  The
exponentiation runs in C through pow(), several moduli share one
packed modulus, and numbers solved at a small bound leave the pack
before the expensive bounds run, so the big exponentiations only pay
for survivors.  A semiprime falls here whenever either factor's
p - 1 is smooth enough, which is often.

Stage two is Pollard's rho in Brent's batch-gcd form.  Several
composite moduli are packed into one big integer, so a single
C-implemented multiply advances every packed rho sequence at once;
a solved slot simply shrinks the packed modulus, which keeps
Brent's doubling block schedule intact for the survivors.  When the
machine offers several CPUs and many hard numbers remain, packs of
hard numbers are dispatched dynamically to forked workers as they
free up; total work is unchanged and any fork failure falls back to
solving in this process.
"""

import os
import select
import sys
from math import gcd, isqrt, prod


def _primes_upto(limit):
    """All primes <= limit, by a bytearray sieve."""
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i:limit + 1:i] = \
                b"\x00" * (((limit - i * i) // i) + 1)
    return tuple(i for i in range(2, limit + 1) if sieve[i])


_SMALL = _primes_upto(1000)
_PRIMORIAL = prod(_SMALL)

# Deterministic Miller-Rabin bases for every n < 2^64.
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

# Rho packing: moduli per packed iteration, rho steps between gcd
# checks, and hard numbers per dynamically dispatched work unit.
_PACK = 5
_BATCH = 64
_UNIT = 8
# Two workers measured best on a shared/throttled host: more workers
# than the effective CPU quota only add context switching.
_MAX_WORKERS = 2

# Pollard p-1 stage bounds, escalating.  Only hard chunks at least
# this large enter the p-1 stage; smaller chunks are cheaper for rho
# than for a five-figure-bit exponentiation.
_P1_BOUNDS = (1000, 3000, 10000)
_P1_MIN = 1 << 48
_P1_PACK = 3

# Fixed rho starting residue; reduced modulo each pack modulus it
# gives every component a different, deterministic start.
_SEED = 123456789012345678901234567890


def is_prime(n):
    """Exact primality for n < 2^64 (deterministic Miller-Rabin)."""
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = n - 1
    s = ((d & -d).bit_length()) - 1
    d >>= s
    for a in _BASES:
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


def _classify(n, resolved):
    """Strip easy factors of n (>= 2) into resolved; return hard left.

    A hard chunk is an odd composite, coprime to every prime <= 1000,
    and not a perfect square.  At most one chunk is returned, except
    for a square whose root is hard, which returns the root twice.
    """
    g = gcd(n, _PRIMORIAL)
    if g > 1:
        # g is squarefree; walk its prime factors out of n.
        for p in _SMALL:
            if g == 1:
                break
            if p * p > g:
                p = g
            if g % p == 0:
                while n % p == 0:
                    resolved.append(p)
                    n //= p
                if n == 1:
                    return []
                g //= p
    if is_prime(n):
        resolved.append(n)
        return []
    root = isqrt(n)
    if root * root == n:
        return _classify(root, resolved) + _classify(root, resolved)
    return [n]


def _balanced_packs(values, size):
    """Split values into packs of at most size, as equal as possible."""
    if not values:
        return []
    count = -(-len(values) // size)
    packs = []
    start = 0
    for i in range(count):
        take = -(-(len(values) - start) // (count - i))
        packs.append(values[start:start + take])
        start += take
    return packs


_P1_EXPONENTS = None


def _p1_exponents():
    """lcm(1..B) for each stage bound B, built once on first use."""
    global _P1_EXPONENTS
    if _P1_EXPONENTS is None:
        exponents = []
        for bound in _P1_BOUNDS:
            value = 1
            for p in _primes_upto(bound):
                power = p
                while power * p <= bound:
                    power *= p
                value *= power
            exponents.append(value)
        _P1_EXPONENTS = tuple(exponents)
    return _P1_EXPONENTS


def _pminus1(values, factors):
    """Pollard p-1 on values; record proper factors, return survivors.

    Values are grouped into small packs sharing one modulus.  Each
    stage raises the running residue to the ratio of successive
    lcm exponents, so no stage repeats earlier work, and a solved
    value leaves its pack (shrinking the modulus) before the next,
    more expensive stage.
    """
    groups = []
    for pack in _balanced_packs(values, _P1_PACK):
        modulus = 1
        for n in pack:
            modulus *= n
        groups.append([pack, modulus, 2])
    previous = 1
    for exponent in _p1_exponents():
        ratio = exponent // previous
        previous = exponent
        for group in groups:
            pack, modulus, residue = group
            if not pack:
                continue
            residue = pow(residue, ratio, modulus)
            hit_all = gcd(residue - 1, modulus)
            if hit_all > 1:
                still = []
                for n in pack:
                    hit = gcd(hit_all, n)
                    if 1 < hit < n:
                        factors[n] = hit
                    else:
                        still.append(n)
                if len(still) < len(pack):
                    pack = still
                    modulus = 1
                    for n in pack:
                        modulus *= n
                    if modulus > 1:
                        residue %= modulus
            group[0], group[1], group[2] = pack, modulus, residue
    return [n for pack, _, _ in groups for n in pack]


def _rho_pack(values, factors):
    """Brent rho on one pack; record a proper factor or None per value.

    The iteration y = y*y + 1 runs modulo the product of the active
    moduli, advancing every component sequence at once.  Brent's
    schedule doubles the block size r: advance r steps, then check
    r steps against the block start, accumulating the product of
    differences and taking one gcd per batch.  A solved slot shrinks
    the modulus; residues of the survivors are preserved by the
    reduction, so their schedules continue undisturbed.  None marks
    a value whose batch hit both factors at once even on replay;
    the caller retries those singly with a different polynomial.
    """
    active = list(values)
    modulus = 1
    for n in active:
        modulus *= n
    y = _SEED % modulus
    r = 1
    while active:
        x = y
        for _ in range(r):
            y = (y * y + 1) % modulus
        k = 0
        while k < r and active:
            take = _BATCH if _BATCH < r - k else r - k
            ys = y
            q = 1
            for _ in range(take):
                y = (y * y + 1) % modulus
                q = q * (x - y) % modulus
            g = gcd(q, modulus)
            k += take
            if g == 1:
                continue
            removed = False
            for n in list(active):
                hit = gcd(g, n)
                if hit == 1:
                    continue
                if hit == n:
                    # Replay this batch modulo n to isolate a factor.
                    yy = ys % n
                    xx = x % n
                    hit = 1
                    for _ in range(take):
                        yy = (yy * yy + 1) % n
                        hit = gcd(xx - yy, n)
                        if hit > 1:
                            break
                active.remove(n)
                removed = True
                factors[n] = hit if 1 < hit < n else None
            if removed and active:
                modulus = 1
                for n in active:
                    modulus *= n
                y %= modulus
                x %= modulus
            elif removed:
                break
        r <<= 1
        if r > 1 << 22:
            for n in active:
                factors[n] = None
            return


def _brent_single(n, seed):
    """One proper factor of composite n, retry path with fresh seed."""
    c = 1 + 2 * seed
    y = 2 + seed
    r = 1
    while True:
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        g = 1
        while k < r and g == 1:
            ys = y
            take = _BATCH if _BATCH < r - k else r - k
            q = 1
            for _ in range(take):
                y = (y * y + c) % n
                q = q * (x - y) % n
            g = gcd(q, n)
            k += take
        if g == 1:
            r <<= 1
            if r > 1 << 24:
                return _brent_single(n, seed + 1)
            continue
        if g == n:
            while True:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
                if g > 1:
                    break
        if 1 < g < n:
            return g
        return _brent_single(n, seed + 1)


def _solve_group(values):
    """Map each hard composite in values to one proper factor."""
    factors = {}
    big = [n for n in values if n >= _P1_MIN]
    small = [n for n in values if n < _P1_MIN]
    survivors = _pminus1(big, factors) if big else []
    survivors += small
    survivors.sort()
    for pack in _balanced_packs(survivors, _PACK):
        _rho_pack(pack, factors)
    for n in values:
        if not factors.get(n):
            factors[n] = _brent_single(n, 1)
    return factors



def _worker_count():
    """Usable CPUs, respecting affinity and the cgroup CPU quota."""
    try:
        workers = len(os.sched_getaffinity(0))
    except (AttributeError, OSError):
        workers = os.cpu_count() or 1
    try:
        with open("/sys/fs/cgroup/cpu.max") as handle:
            quota, period = handle.read().split()
        if quota != "max":
            workers = min(workers, -(-int(quota) // int(period)))
    except (OSError, ValueError):
        pass
    return max(1, min(workers, _MAX_WORKERS))


def _worker_loop(cmd_fd, res_fd):
    """Child side: solve units sent as lines, reply one line each."""
    pending = b""
    while True:
        while b"\n" not in pending:
            block = os.read(cmd_fd, 65536)
            if not block:
                return
            pending += block
        line, pending = pending.split(b"\n", 1)
        values = list(map(int, line.split()))
        solved = _solve_group(values)
        data = (" ".join("%d:%d" % (n, solved[n]) for n in values)
                + "\n").encode()
        view = memoryview(data)
        while view:
            view = view[os.write(res_fd, view):]


def _fork_solve(hard, workers):
    """Solve hard chunks in forked workers; None on total failure.

    Work is split into small units dispatched to whichever worker
    frees up first, so a worker stuck on an unlucky rho sequence
    does not hold a quarter of the input hostage.  Units a dead
    worker was holding are solved here instead.
    """
    units = [hard[i:i + _UNIT] for i in range(0, len(hard), _UNIT)]
    units.reverse()  # largest chunks first, for load balance
    sys.stdout.flush()
    pool = []  # [pid, cmd_fd, res_fd, buffer, in_flight unit or None]
    try:
        for _ in range(workers):
            cmd_r, cmd_w = os.pipe()
            res_r, res_w = os.pipe()
            pid = os.fork()
            if pid == 0:
                try:
                    for other in pool:
                        os.close(other[1])
                        os.close(other[2])
                    os.close(cmd_w)
                    os.close(res_r)
                    _worker_loop(cmd_r, res_w)
                except BaseException:
                    os._exit(1)
                os._exit(0)
            os.close(cmd_r)
            os.close(res_w)
            pool.append([pid, cmd_w, res_r, b"", None])
    except OSError:
        for pid, cmd_w, res_r, _, _ in pool:
            os.close(cmd_w)
            os.close(res_r)
            os.waitpid(pid, 0)
        return None

    factors = {}
    queue = list(units)
    alive = list(pool)

    def dispatch(worker):
        if not queue:
            worker[4] = None
            return True
        unit = queue.pop()
        try:
            data = (" ".join(map(str, unit)) + "\n").encode()
            view = memoryview(data)
            while view:
                view = view[os.write(worker[1], view):]
        except OSError:
            queue.append(unit)
            return False
        worker[4] = unit
        return True

    for worker in list(alive):
        if not dispatch(worker):
            alive.remove(worker)
    while alive and (queue or any(w[4] for w in alive)):
        ready, _, _ = select.select([w[2] for w in alive], [], [])
        for worker in list(alive):
            if worker[2] not in ready:
                continue
            try:
                block = os.read(worker[2], 65536)
            except OSError:
                block = b""
            if not block:
                if worker[4]:
                    queue.append(worker[4])
                    worker[4] = None
                alive.remove(worker)
                continue
            worker[3] += block
            while b"\n" in worker[3]:
                line, worker[3] = worker[3].split(b"\n", 1)
                for pair in line.decode().split():
                    head, _, tail = pair.partition(":")
                    factors[int(head)] = int(tail)
                worker[4] = None
                if not dispatch(worker):
                    alive.remove(worker)
                    break
    for pid, cmd_w, res_r, _, _ in pool:
        try:
            os.close(cmd_w)
        except OSError:
            pass
        try:
            os.close(res_r)
        except OSError:
            pass
        os.waitpid(pid, 0)
    # Anything a worker never returned is solved in this process.
    missing = [n for n in hard if n not in factors]
    if missing:
        factors.update(_solve_group(missing))
    if len(factors) == len(hard) and all(
            1 < factors[n] < n and n % factors[n] == 0 for n in hard):
        return factors
    return None


def _split_chunks(chunks):
    """Map each hard chunk to one proper factor, forking if worthwhile."""
    if len(chunks) >= 24:
        workers = min(_worker_count(), -(-len(chunks) // _UNIT))
        if workers > 1:
            solved = _fork_solve(chunks, workers)
            if solved is not None:
                return solved
    return _solve_group(chunks)


def _expand(hard):
    """Map each hard composite to its sorted prime factor list."""
    result = {}
    pending = {n: ([], [n]) for n in hard}
    while pending:
        chunks = sorted({chunk for _, left in pending.values()
                         for chunk in left})
        split = _split_chunks(chunks)
        following = {}
        for n, (resolved, left) in pending.items():
            still = []
            for chunk in left:
                d = split[chunk]
                still += _classify(d, resolved)
                still += _classify(chunk // d, resolved)
            if still:
                following[n] = (resolved, still)
            else:
                result[n] = sorted(resolved)
        pending = following
    return result


def factor_many(values):
    """Map each distinct value to its sorted prime factor list."""
    resolved = {}
    left = {}
    for value in values:
        if value < 2:
            resolved[value] = [] if value == 1 else [value]
            left[value] = []
            continue
        done = []
        left[value] = _classify(value, done)
        resolved[value] = done
    hard = sorted({chunk for chunks in left.values() for chunk in chunks})
    solved = _expand(hard) if hard else {}
    result = {}
    for value in values:
        factors = list(resolved[value])
        for chunk in left[value]:
            factors += solved[chunk]
        result[value] = sorted(factors)
    return result


def solve_text(text):
    """Factor the numbers described by one input file's text."""
    nums = list(map(int, text.split()))
    if not nums:
        return ""
    values = nums[1:1 + nums[0]]
    factored = factor_many(sorted(set(values)))
    return "\n".join(" ".join(map(str, factored[v])) for v in values) + "\n"


def main():
    in_dir = "/input"
    names = []
    if os.path.isdir(in_dir):
        names = sorted(name for name in os.listdir(in_dir)
                       if name.endswith(".in"))
    if names:
        os.makedirs("/output", exist_ok=True)
        for name in names:
            with open(os.path.join(in_dir, name)) as handle:
                result = solve_text(handle.read())
            with open(os.path.join("/output", name[:-3] + ".out"),
                      "w") as handle:
                handle.write(result)
    else:
        sys.stdout.write(solve_text(sys.stdin.read()))


if __name__ == "__main__":
    main()
