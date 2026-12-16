#!/usr/bin/env python3
"""Batch evaluator of the divisor-sum function sigma(n).

Every ``*.in`` file in the input directory (env ``MAKEFUN_INPUT_DIR``,
default ``/input``) holds a leading count followed by that many integers
(1 <= n < 2^62).  For each value the exact sum of its positive divisors is
written, one per line, to the matching ``*.out`` file inside the output
directory (env ``MAKEFUN_OUTPUT_DIR``, default ``/output``).

Integers are split into prime powers via a deterministic Miller-Rabin
primality test (a fixed base set that is exact for all n < 2^64) combined
with Brent's accelerated Pollard rho splitter.  sigma(n) is then the
multiplicative product of (p^(e+1) - 1) / (p - 1) over primes p^e || n.
Duplicate values inside one batch are evaluated once through a memo table.
"""

import os
from math import gcd
from random import Random

TRIAL_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
MR_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Deterministic Miller-Rabin, exact for every n < 2^64."""
    if n < 2:
        return False
    for p in TRIAL_PRIMES:
        if n % p == 0:
            return n == p
    odd = n - 1
    twos = 0
    while odd % 2 == 0:
        odd //= 2
        twos += 1
    for base in MR_BASES_64:
        if base % n == 0:
            continue
        x = pow(base, odd, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(twos - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


_rng = Random(987654321)


def pollard_brent(n):
    """Return a non-trivial divisor of n using Brent's variant of rho."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    while True:
        y = _rng.randrange(0, n)
        c = _rng.randrange(1, n)
        m = 128
        g = 1
        r = 1
        x = y
        ys = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            q = 1
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += m
            r += r
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
            if g == n:
                continue
        return g


def factorise(n):
    """Return {prime: exponent} for n >= 1 (iterative rho splitting)."""
    factors = {}
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if is_prime(m):
            factors[m] = factors.get(m, 0) + 1
            continue
        d = pollard_brent(m)
        stack.append(d)
        stack.append(m // d)
    return factors


def sigma(n):
    """Exact sum of all positive divisors of n."""
    if n == 1:
        return 1
    total = 1
    for p, e in factorise(n).items():
        total *= (p ** (e + 1) - 1) // (p - 1)
    return total


def solve_text(text):
    """Evaluate one batch: '<k> <x1> ... <xk>' -> 's(x1)\\n...s(xk)\\n'."""
    nums = [int(tok) for tok in text.split()]
    if not nums:
        return ""
    batch = nums[1:nums[0] + 1]
    memo = {}
    rendered = []
    for v in batch:
        if v not in memo:
            memo[v] = str(sigma(v))
        rendered.append(memo[v])
    return "\n".join(rendered) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(in_dir, name)) as src:
            data = src.read()
        with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as dst:
            dst.write(solve_text(data))


if __name__ == "__main__":
    main()
