#!/usr/bin/env python3
"""Sum-of-divisors (sigma) batch solver.

Input  : every ``*.in`` file inside ``$MAKEFUN_INPUT_DIR`` (default
         ``/input``).  A file begins with a count ``k`` followed by ``k``
         integers ``n`` with ``1 <= n < 2**62``.
Output : for each input file ``X.in`` a file ``X.out`` is created inside
         ``$MAKEFUN_OUTPUT_DIR`` (default ``/output``) holding the exact
         sum of the positive divisors of each ``n``, one result per line.

Method : each ``n`` is split into prime powers with deterministic
         Miller-Rabin (valid for all ``n < 2**64``) plus Brent's
         Pollard-rho splitter, then ``sigma(n)`` is the product of the
         geometric sums ``(p**(e+1) - 1) // (p - 1)``.  Repeated values in
         a single batch share one memoised result.
"""

import os
from math import gcd
from random import Random

# Trial-division primes, screened before any heavy work.
_SMALL = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37,
    41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97,
)

# Miller-Rabin witnesses: deterministic for every n < 2**64.
_WITNESSES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """True iff n is prime; deterministic for n < 2**64."""
    if n < 2:
        return False
    for p in _SMALL:
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in _WITNESSES:
        if a % n == 0:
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


_prng = Random(0xC0FFEE)


def brent_rho(n):
    """Return a non-trivial factor of composite n (Brent's rho cycle)."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    while True:
        y = _prng.randrange(n)
        c = _prng.randrange(1, n)
        m = 128
        g = r = q = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += m
            r *= 2
        if g == n:
            while True:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
                if g > 1:
                    break
            if g == n:
                continue
        return g


def factorise(n):
    """Yield (prime, exponent) pairs of n's factorisation."""
    counts = {}
    todo = [n]
    while todo:
        m = todo.pop()
        if m == 1:
            continue
        if is_prime(m):
            counts[m] = counts.get(m, 0) + 1
        else:
            d = brent_rho(m)
            todo.append(d)
            todo.append(m // d)
    return counts


def sigma(n):
    """Sum of all positive divisors of n."""
    result = 1
    for p, e in factorise(n).items():
        result *= (p ** (e + 1) - 1) // (p - 1)
    return result


def run_batch(text):
    """Turn '<k> <n1> ... <nk>' into one sigma value per line."""
    tokens = text.split()
    if not tokens:
        return ""
    values = [int(t) for t in tokens[1:int(tokens[0]) + 1]]
    memo = {}
    lines = []
    for v in values:
        s = memo.get(v)
        if s is None:
            s = memo[v] = str(sigma(v))
        lines.append(s)
    return "\n".join(lines) + "\n"


def main():
    src_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    dst_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(dst_dir, exist_ok=True)
    for entry in sorted(os.listdir(src_dir)):
        if entry.endswith(".in"):
            with open(os.path.join(src_dir, entry)) as fh:
                payload = fh.read()
            with open(os.path.join(dst_dir, entry[:-3] + ".out"), "w") as fh:
                fh.write(run_batch(payload))


if __name__ == "__main__":
    main()
