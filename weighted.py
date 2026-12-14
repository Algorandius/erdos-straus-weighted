"""An elementary sufficient test and an exact solver for a fixed shift.

No data files, external packages or floating point arithmetic are required.
Residues are coordinates (sign, exponent) in C_2 x C_m.
"""

import argparse
from functools import lru_cache
from math import gcd, prod


def factor(n):
    """Prime factors, with repetitions. Intended for modest inputs."""
    if n < 1:
        raise ValueError("positive input required")
    q = 2
    while q*q <= n:
        while n % q == 0:
            yield q
            n //= q
        q = 3 if q == 2 else q + 2
    if n > 1:
        yield n


@lru_cache(None)
def coordinates(c):
    """Table of signed logs for primes c=3 mod 4 and their odd powers."""
    if c < 3 or c % 4 != 3 or len(set(factor(c))) != 1:
        raise ValueError("use an odd power of a prime congruent to 3 mod 4")
    ell = next(factor(c))
    m = (c - c//ell)//2
    # Find a generator of the subgroup of squares by its exact order.
    for a in range(1, c):
        g = a*a % c
        if gcd(g, c) == 1 and all(pow(g, m//q, c) != 1 for q in set(factor(m))):
            break
    table = {}
    v = 1
    for i in range(m):
        table[v] = (0, i)
        table[-v % c] = (1, i)
        v = v*g % c
    if len(table) != 2*m or v != 1:
        raise ArithmeticError("invalid coordinate table")
    return m, table


@lru_cache(None)
def indices(m):
    return tuple(d for d in range(3, m+1, 2) if m % d == 0)


def aligned(red, blue, k):
    """The inverse-pair pattern in the equality case, in quotient C_k."""
    a = red[0] % k
    return (gcd(a, k) == 1 and all(x % k in (a, -a % k) for x in red)
            and all(x % k in (0, 2*a % k, -2*a % k) for x in blue))


def tests(m, red, blue):
    """Return three sufficient tests, from weaker to stronger.

    red = exponents of nonsquares after removing the minus sign.
    blue = exponents of squares. The full input has an even number of reds.
    True certifies a solution. False alone makes no prediction of failure.
    """
    r = len(red)
    if r == 0:
        return False, False, False
    if r % 2:
        raise ValueError("the total number of nonsquare factors must be even")
    plain = weighted = rigid = True
    for k in indices(m):
        if any(a % k == 0 for a in red):
            continue
        b = sum(a % k != 0 for a in blue)
        if r+b <= k-1:
            plain = False
        if r+2*b <= k-1:
            weighted = False
            if r+2*b < k-1 or aligned(red, blue, k):
                rigid = False
    return plain, weighted, rigid


def classify(c, factors):
    m, table = coordinates(c)
    groups = ([], [])
    for q in factors:
        sign, a = table[q % c]
        groups[sign].append(a)
    return m, groups[1], groups[0]


def witness(n, c, factors):
    """Find a divisor D of N^2 congruent to -N modulo c, N = n*x.

    Dynamic programming on actual residues, independent of discrete logs.
    Each prime copy contributes exponent 0, 1 or 2 to D.
    """
    if n < 2 or c < 1 or (n+c) % 4 or gcd(n, c) != 1:
        raise ValueError("require n >= 2, c > 0, 4 | n+c and gcd(n,c)=1")
    x = (n+c)//4
    N = n*x
    if prod(factors) != N:
        raise ValueError("factorization does not multiply to n*x")
    states = {1 % c: 1}
    for q in factors:
        nxt = {}
        for d in states.values():
            for e in (d, d*q, d*q*q):
                nxt.setdefault(e % c, e)
        states = nxt
    D = states.get(-N % c)
    if D is None:
        return None
    y, r1 = divmod(N+D, c)
    z, r2 = divmod(N+N*N//D, c)
    if r1 or r2 or min(x, y, z) < 1 or 4*x*y*z != n*(x*y+x*z+y*z):
        raise ArithmeticError("invalid Egyptian fraction")
    return x, min(y, z), max(y, z)


def solve(n, c):
    if n < 2 or c < 3 or (n+c) % 4 or gcd(n, c) != 1:
        raise ValueError("require n >= 2, c >= 3, 4 | n+c and gcd(n,c)=1")
    factors = list(factor(n)) + list(factor((n+c)//4))
    m, red, blue = classify(c, factors)
    return tests(m, red, blue), witness(n, c, factors)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Solve with x = (n+c)/4")
    parser.add_argument("n", type=int)
    parser.add_argument("c", type=int)
    args = parser.parse_args()
    try:
        flags, answer = solve(args.n, args.c)
    except ValueError as exc:
        parser.error(str(exc))
    print("Sufficient tests (unweighted, weighted, with equality):", flags)
    print("Exact result for this x:", answer if answer else "no completion at this shift")
