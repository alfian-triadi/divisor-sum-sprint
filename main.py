"""Sum of divisors for up to 128 integers below 2^62, as fast as possible.

Reads the single input file in MAKEFUN_INPUT_DIR (default /input) and writes
answers to the matching file in MAKEFUN_OUTPUT_DIR (default /output).
Method: trial division by small primes (a primorial gcd covers the rest
below 1000), a perfect-square shortcut, deterministic Miller-Rabin for
< 2^64, and Pollard-Brent for the hard composite leftovers.  Sigma is then
built multiplicatively from the prime factorisation.
"""

import os
from math import gcd, isqrt

# Primes below 1000, generated once by a tiny sieve.
def _primes_below(limit):
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i in range(limit) if sieve[i]]


_SMALL = _primes_below(50)          # divided out directly
_MID = _primes_below(1000)[15:]     # 53 .. 997, via one primorial gcd
_PRIMORIAL = 1
for _p in _MID:
    _PRIMORIAL *= _p

# Deterministic Miller-Rabin bases for every n < 2^64.
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    d = n - 1
    s = (d & -d).bit_length() - 1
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


def _pollard(n):
    """A nontrivial factor of composite n (Brent's rho, batched gcd)."""
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y = 2
        g = 1
        r = 1
        q = 1
        x = ys = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = 128 if r - k > 128 else r - k
                while lim >= 8:  # unrolled: one q reduction per 8 steps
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
                    lim -= 8
                for _ in range(lim):
                    y = (y * y + c) % n
                    q *= x - y
                q %= n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1  # this polynomial cycled without splitting n; try another


def _factor_into(n, mult, out):
    """Add the prime factorisation of n (each exponent scaled by mult)."""
    stack = [(n, mult)]
    while stack:
        n, mult = stack.pop()
        if n == 1:
            continue
        for p in _SMALL:
            if p * p > n:
                break
            if n % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                out[p] = out.get(p, 0) + e * mult
                if n == 1:
                    break
        if n == 1:
            continue
        g = gcd(n, _PRIMORIAL)
        if g > 1:
            for p in _MID:
                if g == 1:
                    break
                if g % p == 0:
                    e = 0
                    while n % p == 0:
                        n //= p
                        e += 1
                    out[p] = out.get(p, 0) + e * mult
                    while g % p == 0:
                        g //= p
            if n == 1:
                continue
        r = isqrt(n)
        if r * r == n:
            stack.append((r, mult * 2))
            continue
        if _is_prime(n):
            out[n] = out.get(n, 0) + mult
            continue
        d = _pollard(n)
        stack.append((d, mult))
        stack.append((n // d, mult))


def sigma(x):
    factors = {}
    _factor_into(x, 1, factors)
    total = 1
    for p, e in factors.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = next(f for f in os.listdir(in_dir) if f.endswith(".in"))
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    count = int(data[0])
    cache = {}
    lines = []
    for token in data[1 : 1 + count]:
        x = int(token)
        ans = cache.get(x)
        if ans is None:
            ans = cache[x] = sigma(x)
        lines.append(str(ans))
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
