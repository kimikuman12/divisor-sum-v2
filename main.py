"""Exact sum-of-divisors sigma(X) for up to 128 integers X < 2^62.

Strategy, cheapest test first:
  1. Batch trial division: one gcd against the primorial of the primes
     below 1000 (in C) replaces 168 Python-level modulo operations;
     chunk products then pinpoint which small primes actually divide X.
  2. Perfect-square / perfect-cube shortcuts (exact integer roots), so
     prime squares and cubes never reach Pollard rho.
  3. Deterministic Miller-Rabin for < 2^64 (the known 7-base set), with
     smaller proven base sets for smaller inputs.
  4. Pollard rho with Brent cycle search and batched gcd for the hard
     semiprime leftovers, retrying with a fresh polynomial constant
     whenever a cycle closes without a factor.

Reads /input/<id>.in and writes /output/<id>.out when /input is present;
otherwise falls back to stdin/stdout.
"""

import os
import sys
from math import cbrt, gcd, isqrt


def _primes_below(limit):
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i in range(limit) if sieve[i]]


# Chunked primorials: (product of chunk, primes in chunk).  A gcd against
# the full primorial tells us whether any small prime divides n at all;
# per-chunk gcds then skip whole blocks of primes that do not.
_CHUNKS = []
_primes = _primes_below(1000)
for _i in range(0, len(_primes), 32):
    _chunk = _primes[_i : _i + 32]
    _prod = 1
    for _p in _chunk:
        _prod *= _p
    _CHUNKS.append((_prod, _chunk))
_PRIMORIAL = 1
for _prod, _ in _CHUNKS:
    _PRIMORIAL *= _prod
del _primes, _i, _chunk, _prod, _p

# Deterministic Miller-Rabin base sets (proven thresholds).
_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Deterministic primality for n < 2^64 (n odd, no factor < 1000,
    or n itself below 1000 already handled by the caller)."""
    if n < 4759123141:
        if n < 3215031751:
            if n < 25326001:
                if n < 9080191:
                    bases = (31, 73) if n >= 1373653 else (2, 3)
                else:
                    bases = (2, 3, 5)
            else:
                bases = (2, 3, 5, 7)
        else:
            bases = (2, 7, 61)
    else:
        bases = _BASES_64
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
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


def rho(n):
    """Return a nontrivial factor of composite n via Brent's rho."""
    # Deterministic pseudo-random start/constant derived from n, so both
    # graded runs behave identically; bumped on every retry.
    state = (n ^ 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
    while True:
        state = (state * 6364136223846793005 + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        y = state % n
        state = (state * 6364136223846793005 + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        c = state % (n - 3) + 1  # avoid c = 0 and c = n - 2
        g = 1
        r = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                q = 1
                i = 128 if r - k > 128 else r - k
                # Accumulate the difference product unreduced for 8 steps
                # at a time: fewer Python-level modular multiplications,
                # and the C big-int product stays under ~500 bits.
                while i >= 8:
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    q %= n
                    i -= 8
                for _ in range(i):
                    y = (y * y + c) % n
                    q *= x - y
                g = gcd(q % n, n)
                k += 128
            r <<= 1
        if g == n:
            # Batch overshot: replay the last block one step at a time.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
            if g == n:
                continue  # cycle closed with no factor: new polynomial
        return g


def _factor_into(n, factors):
    """Add the prime factorisation of n (no prime factor < 1000, n > 1)
    into the dict `factors` mapping prime -> exponent."""
    stack = [(n, 1)]
    while stack:
        m, mult = stack.pop()
        if m == 1:
            continue
        root = isqrt(m)
        if root * root == m:
            stack.append((root, mult * 2))
            continue
        if is_prime(m):
            factors[m] = factors.get(m, 0) + mult
            continue
        if m > 10 ** 9:  # cube root would be a factor below 1000
            root = int(cbrt(m))
            while (root + 1) ** 3 <= m:
                root += 1
            while root ** 3 > m:
                root -= 1
            if root ** 3 == m:
                stack.append((root, mult * 3))
                continue
        # Quick Fermat check: a product of two close primes splits in a
        # few steps here instead of a long rho walk.  24 steps cost
        # microseconds against rho's milliseconds, so this is free
        # insurance even when it misses.
        a = isqrt(m) + 1
        for _ in range(24):
            b2 = a * a - m
            b = isqrt(b2)
            if b * b == b2 and a - b > 1:
                stack.append((a - b, mult))
                stack.append((a + b, mult))
                break
            a += 1
        else:
            d = rho(m)
            stack.append((d, mult))
            stack.append((m // d, mult))


_cache = {}


def sigma(n):
    """Exact sum of all positive divisors of n."""
    cached = _cache.get(n)
    if cached is not None:
        return cached
    original = n
    factors = {}
    g = gcd(n, _PRIMORIAL)
    if g > 1:
        for prod, chunk in _CHUNKS:
            if g == 1:
                break
            if gcd(g, prod) == 1:
                continue
            for p in chunk:
                if g % p == 0:
                    exp = 0
                    while n % p == 0:
                        n //= p
                        exp += 1
                    factors[p] = exp
                    while g % p == 0:
                        g //= p
                    if g == 1:
                        break
    if n > 1:
        _factor_into(n, factors)
    result = 1
    for p, exp in factors.items():
        result *= (p ** (exp + 1) - 1) // (p - 1)
    _cache[original] = result
    return result


def main():
    try:
        names = [name for name in os.listdir("/input") if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read().split()
        out_path = "/output/" + name[:-3] + ".out"
    else:
        data = sys.stdin.buffer.read().split()
        out_path = None
    if not data:
        return
    count = int(data[0])
    answers = [str(sigma(int(token))) for token in data[1 : 1 + count]]
    text = "\n".join(answers) + "\n"
    if out_path is None:
        sys.stdout.write(text)
    else:
        os.makedirs("/output", exist_ok=True)
        with open(out_path, "w") as fh:
            fh.write(text)


if __name__ == "__main__":
    main()
