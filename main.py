"""Divisor Sum Sprint: Fastest Python.

Reads one test from /input/<id>.in (N, then N integers X <= 2^62-1) and writes
sigma(X) for each, one per line, to /output/<id>.out.

sigma(X) is built from X's prime factorisation: for X = prod p^e,
sigma = prod (p^(e+1) - 1) / (p - 1), computed with exact integers.
"""

import os
import sys
from math import gcd, isqrt

# Trial division covers everything below this bound; above it the number is
# tested for primality and, if composite, split by Pollard's rho.
LOW = 100


def sieve(limit):
    """Every prime below limit, as a list."""
    flags = bytearray([1]) * limit
    flags[0:2] = b"\x00\x00"
    for p in range(2, isqrt(limit - 1) + 1):
        if flags[p]:
            flags[p * p::p] = bytearray(len(range(p * p, limit, p)))
    return [i for i in range(limit) if flags[i]]


PRIMES = sieve(LOW)

# Bases that decide primality for every n < 3.3 * 10^24 (so certainly for
# every n < 2^64): a strong pseudoprime to all seven is not known below that.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n, small=True):
    """Deterministic Miller-Rabin for n < 2^64."""
    if n < 2:
        return False
    if small:
        for p in PRIMES:
            if n % p == 0:
                return n == p
    d = n - 1
    s = 0
    while not d & 1:
        d >>= 1
        s += 1
    for a in BASES:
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


def brent(n):
    """A non-trivial factor of the odd composite n.

    Brent's cycle search with the gcd batched over 128 steps: the inner loop
    stays pure arithmetic (one multiply-mod and one product-mod) and the
    expensive gcd runs once per batch instead of once per step.
    """
    gcd_ = gcd
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = 2
        ys = 2
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                stop = k + 128
                if stop > r:
                    stop = r
                while k < stop:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    k += 1
                g = gcd_(q, n)
            r <<= 1
        if g == n:
            # The batch over-reached: walk it again one step at a time.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd_(x - ys, n)
        if 1 < g < n:
            return g
        c += 1


def factor(n, acc):
    """Add the prime factors of n to the counter `acc`."""
    for p in PRIMES:
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            acc[p] = acc.get(p, 0) + e
    if n == 1:
        return
    # A leftover square is the one shape Pollard's rho is worst at (its root
    # is a sqrt(n)-sized factor) and isqrt is a single C call, so check it
    # before paying for the primality test.
    root = isqrt(n)
    if root * root == n:
        sub = {}
        factor(root, sub)
        for p, e in sub.items():
            acc[p] = acc.get(p, 0) + 2 * e
        return
    if is_prime(n, small=False):
        acc[n] = acc.get(n, 0) + 1
        return
    d = brent(n)
    factor(d, acc)
    factor(n // d, acc)


def sigma(n):
    acc = {}
    factor(n, acc)
    total = 1
    for p, e in acc.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    src = os.listdir("/input")[0]
    path = os.path.join("/input", src)
    with open(path, "rb") as fh:
        tokens = fh.read().split()
    count = int(tokens[0])
    numbers = [int(t) for t in tokens[1:1 + count]]
    answers = []
    seen = {}
    for x in numbers:
        got = seen.get(x)
        if got is None:
            got = seen[x] = str(sigma(x))
        answers.append(got)
    dst = os.path.join("/output", src[:-3] + ".out" if src.endswith(".in") else src + ".out")
    with open(dst, "w") as fh:
        fh.write("\n".join(answers))
        fh.write("\n")


if __name__ == "__main__":
    main()
