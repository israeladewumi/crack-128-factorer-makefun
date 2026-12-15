import os
import sys
from math import gcd, isqrt, prod

# Primes below 1000, grouped so a primorial gcd can localise small factors.
CHUNKS = (
    (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47),
    (53, 59, 61, 67, 71, 73, 79, 83, 89, 97),
    (101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167,
     173, 179, 181, 191, 193, 197, 199),
    (211, 223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281,
     283, 293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373,
     379, 383, 389, 397),
    (401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461, 463, 467, 479,
     487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563, 569, 571, 577,
     587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643, 647, 653, 659,
     661, 673, 677, 683, 691),
    (701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773, 787, 797,
     809, 811, 821, 823, 827, 829, 839, 853, 857, 859, 863, 877, 881, 883,
     887, 907, 911, 919, 929, 937, 941, 947, 953, 967, 971, 977, 983, 991,
     997),
)
PRIMORIALS = []
for _chunk in CHUNKS:
    _p = 1
    for _q in _chunk:
        _p *= _q
    PRIMORIALS.append(_p)
PRIMORIALS = tuple(PRIMORIALS)
FULL_PRIMORIAL = 1
for _p in PRIMORIALS:
    FULL_PRIMORIAL *= _p
del _chunk, _p, _q

# Deterministic Miller-Rabin bases for n < 2**64 (Sinclair's set).  Smaller
# n use proven smaller sets: (2, 7, 61) below 4759123141, and the first
# five primes below 2152302898747, the smallest strong pseudoprime to all
# five of them.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
SMALL_BASES = (2, 7, 61)
MID_BASES = (2, 3, 5, 7, 11)

# Pollard-Brent gcd batch, and how many composites share one packed run.
BATCH = 64
PACK = 8


def is_prime(n):
    """Deterministic primality for n >= 1009 with no prime factor < 1000."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 4759123141:
        bases = SMALL_BASES
    elif n < 2152302898747:
        bases = MID_BASES
    else:
        bases = BASES
    for a in bases:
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


def pollard_single(n, c):
    """Return a nontrivial factor of composite n via Brent's rho.

    Only used as a fallback when a packed run collides modulo both
    factors of n in the same step, so it starts from a different c.
    """
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                step = r - k
                if step > BATCH:
                    step = BATCH
                for _ in range(step):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += step
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def packed_factors(ns):
    """Return a nontrivial factor of each composite in ns.

    All components run the same Brent rho sequence y -> y*y + 1, packed
    into one integer modulo M = product(ns): reducing the packed state
    modulo any component gives that component's own sequence.  One
    Python-level loop therefore advances every component at once, at
    the cost of wider multiplications.  As soon as a component's factor
    is found it is dropped and M shrinks, so easy components do not
    ride along (and widen the arithmetic) while hard ones finish.
    """
    result = [None] * len(ns)
    active = list(range(len(ns)))
    modulus = 1
    for n in ns:
        modulus *= n
    y = 2
    r = 1
    q = 1
    while active:
        x = y
        for _ in range(r >> 2):
            y = (y * y + 1) % modulus
            y = (y * y + 1) % modulus
            y = (y * y + 1) % modulus
            y = (y * y + 1) % modulus
        for _ in range(r & 3):
            y = (y * y + 1) % modulus
        k = 0
        while k < r and active:
            ys = y
            step = r - k
            if step > BATCH:
                step = BATCH
            if len(active) == 1:
                # One component left: collecting differences and taking
                # their product in C (math.prod) beats a modular
                # multiplication per step at this width.  With several
                # components packed it does not, so they use the loop
                # below.
                remaining_steps = step
                while remaining_steps:
                    take = 16 if remaining_steps > 16 else remaining_steps
                    diffs = []
                    for _ in range(take):
                        y = (y * y + 1) % modulus
                        diffs.append(x - y)
                    q = q * (prod(diffs) % modulus) % modulus
                    remaining_steps -= take
            else:
                for _ in range(step >> 2):
                    y = (y * y + 1) % modulus
                    q = q * (x - y) % modulus
                    y = (y * y + 1) % modulus
                    q = q * (x - y) % modulus
                    y = (y * y + 1) % modulus
                    q = q * (x - y) % modulus
                    y = (y * y + 1) % modulus
                    q = q * (x - y) % modulus
                for _ in range(step & 3):
                    y = (y * y + 1) % modulus
                    q = q * (x - y) % modulus
            k += step
            if gcd(q, modulus) == 1:
                continue
            remaining = []
            for idx in active:
                n = ns[idx]
                g = gcd(q, n)
                if g == 1:
                    remaining.append(idx)
                elif g < n:
                    result[idx] = g
                else:
                    # Both factors divided the batch product.  Replay
                    # this batch modulo n alone to separate them.
                    xi = x % n
                    ysi = ys % n
                    found = n
                    for _ in range(step):
                        ysi = (ysi * ysi + 1) % n
                        gg = gcd(xi - ysi, n)
                        if gg != 1:
                            found = gg
                            break
                    if found < n:
                        result[idx] = found
                    else:
                        result[idx] = pollard_single(n, 2)
            active = remaining
            if active:
                modulus = 1
                for idx in active:
                    modulus *= ns[idx]
                y %= modulus
                x %= modulus
                # Past differences are coprime to every remaining
                # component (their gcds above were 1), so q restarts.
                q = 1
        r <<= 1
    return result


def strip_small(n, out):
    """Remove prime factors below 1000 from n, appending them to out."""
    if gcd(n, FULL_PRIMORIAL) == 1:
        return n
    for chunk, primorial in zip(CHUNKS, PRIMORIALS):
        if gcd(n, primorial) == 1:
            continue
        for p in chunk:
            if n % p == 0:
                while n % p == 0:
                    n //= p
                    out.append(p)
                if n == 1:
                    return 1
    return n


def solve_numbers(nums):
    """Return the sorted prime-factor list of each number in nums."""
    outs = []
    tasks = []
    for n in nums:
        out = []
        outs.append(out)
        rem = strip_small(n, out)
        if rem > 1:
            tasks.append((rem, [out]))
    while tasks:
        composites = []
        next_tasks = []
        for n, targets in tasks:
            if n < 1018081:
                # No prime factor below 1000 and n < 1009**2: prime.
                for out in targets:
                    out.append(n)
                continue
            root = isqrt(n)
            if root * root == n:
                next_tasks.append((root, targets))
                next_tasks.append((root, targets))
                continue
            if is_prime(n):
                for out in targets:
                    out.append(n)
                continue
            # A prime cube would otherwise cost a long rho run for a
            # factor that a floating cube root reveals directly.  The
            # adjustment loops make the float guess exact.
            root = round(n ** (1.0 / 3.0))
            while (root + 1) ** 3 <= n:
                root += 1
            while root ** 3 > n:
                root -= 1
            if root ** 3 == n:
                next_tasks.append((root, targets))
                next_tasks.append((root, targets))
                next_tasks.append((root, targets))
                continue
            composites.append((n, targets))
        tasks = next_tasks
        if not composites:
            continue
        # Merge identical composites so each distinct value is split
        # once, however many inputs share it as a remainder or cofactor.
        merged = {}
        for n, targets in composites:
            hit = merged.get(n)
            if hit is None:
                merged[n] = list(targets)
            else:
                hit.extend(targets)
        items = sorted(merged.items(), reverse=True)
        # Contiguous packs of similar-sized composites; dropping inside
        # packed_factors handles the ones that turn out to be easy.
        for start in range(0, len(items), PACK):
            pack = items[start:start + PACK]
            factors = packed_factors([n for n, _ in pack])
            for (n, targets), d in zip(pack, factors):
                tasks.append((d, targets))
                tasks.append((n // d, targets))
    for out in outs:
        out.sort()
    return outs


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    count = nums[0]
    values = nums[1:1 + count]
    # Factor each distinct value once, keeping input order for output.
    distinct = list(dict.fromkeys(values))
    factored = solve_numbers(distinct)
    by_value = {}
    for value, factors in zip(distinct, factored):
        by_value[value] = " ".join(map(str, factors))
    lines = [by_value[value] for value in values]
    return ("\n".join(lines) + "\n").encode()


def main():
    names = []
    try:
        names = [name for name in os.listdir("/input")
                 if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        result = solve(data)
        with open("/output/" + name[:-3] + ".out", "wb") as fh:
            fh.write(result)
    else:
        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
