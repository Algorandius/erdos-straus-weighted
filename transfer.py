"""Transfers from a failed Erdős–Straus shift. Standard library, Python 3.10+.

Run "python transfer.py 1350889" to try one input. No target factorization
is needed by the gcd tests. The adaptive test factors the new cofactor.
"""
from argparse import ArgumentParser
from itertools import combinations, groupby
from math import gcd, prod

from cutoff import solve_ratio
from lengths import size
from weighted import factor, witness


def divisors(fs):
    values = [1]
    for q, copies in groupby(sorted(fs)):
        old = values.copy()
        for j, _ in enumerate(copies, 1):
            values.extend(v*q**j for v in old)
    return sorted(values)


def exact(p, c):
    return witness(p, c, [p, *factor((p+c)//4)])


def splits(fs):
    """All pairs u > v with uv dividing the source, excluding (source,1)."""
    ds = divisors(fs)
    n = prod(fs)
    for u in ds[1:-1]:
        for v in ds:
            if v >= u:
                break
            if n % (u*v) == 0:
                yield u, v


def from_three(p, pairs, d):
    """Require failure at 3. Return one hit per method, classical and signed."""
    if d % 12 != 11 or not 3 < d < p:
        raise ValueError("require d = 11 mod 12 and 3 < d < p")
    x = (p+d)//4
    hits = {}
    for u, v in pairs:
        g = gcd(u-v, x)
        if g % 3:
            raise ArithmeticError("source failure or split invalid")
        if (g+9) % d == 0:
            record = (u, v, g, solve_ratio(p, d, g//3, 3))
            hits.setdefault("split", record)
            if v == 1:
                hits.setdefault("plain", record)
                break
    return hits


def from_seven(p, ds, d):
    """Require failure at 7 and 7 | p+d. Use the square subgroup."""
    if d % 4 != 3 or not 7 < d < p or (p+d) % 7:
        raise ValueError("require eligible d and 7 | p+d")
    x = (p+d)//4
    for a in ds[1:-1]:
        g = gcd(a**3-1, x)
        if g % 7:
            raise ArithmeticError("source failure or divisor invalid")
        if (g+49) % d == 0:
            return a, g, solve_ratio(p, d, g//7, 7)
    return None


def jacobi(a, m):
    if m < 1 or m % 2 == 0:
        raise ValueError("positive odd modulus required")
    v = 1
    for r in factor(m):
        t = pow(a, (r-1)//2, r)
        v *= -1 if t == r-1 else t
    return v


def marker(q):
    """For a prime q = 1 mod 3, take the least suitable odd Jacobi modulus."""
    if q < 7 or q % 3 != 1:
        raise ValueError("require a prime q = 1 mod 3")
    for m in range(3, max(q, 12), 4):
        if jacobi(q, m) == -1:
            k = -3*pow(4*q, -1, m) % m
            if not 0 < k < q:
                raise ArithmeticError((q, m, k))
            return m, k, 3+4*k*q
    raise ArithmeticError(q)


def shortest(fs, target, d):
    """One signed product using the fewest prime copies for this target."""
    states = {1: (0, 1, 1)}
    for q in fs:
        new = states.copy()
        inv = pow(q, -1, d)
        for r, (cost, a, b) in states.items():
            for v, y, z in [(r*q % d, a*q, b), (r*inv % d, a, b*q)]:
                if v not in new or new[v][0] > cost+1:
                    new[v] = cost+1, y, z
        states = new
    return states.get(target % d)


def inherit(p, c, a, h, minimum=1, maximum=None):
    """Look for a minimal selection using every copy of a in the numerator.

    Use squarefree new primes from the interval (minimum, maximum].
    This routine assumes the caller has checked primality and source failure.
    """
    n, rem = divmod(p+c, 4)
    d = c+4*h*a
    if rem or a <= 1 or n % a or not c < d < p or gcd(p, d) != 1:
        raise ValueError("bad source, divisor or destination")
    old = tuple(factor(a))
    pool = sorted(r for r in set(factor(n//a+h))
                  if r > minimum and n % r and (maximum is None or r <= maximum))
    target = -pow(a, -1, d) % d
    if shortest(pool, target, d) is None:
        return None
    for length in range(1, len(pool)+1):
        for chosen in combinations(pool, length):
            ans = shortest(chosen, target, d)
            if ans is None or ans[0] != length:
                continue
            selection = old+chosen
            if size(selection, d) != len(selection):
                continue
            _, u, v = ans
            return d, chosen, a*u, v, solve_ratio(p, d, a*u, v)
    return None


def recycle(p, q):
    """Preserve q. Use only distinct new primes > d in the character kernel."""
    m, k, d = marker(q)
    n = (p+3)//4
    if n % q or p % 24 != 1:
        raise ValueError("ineligible source")
    if d >= p:
        return None
    fresh = sorted(r for r in set(factor(n//q+k)) if r > d and jacobi(r, m) == 1)
    answer = shortest(fresh, -pow(q, -1, d), d)
    if answer is None:
        return None
    cost, a, b = answer
    triple = solve_ratio(p, d, q*a, b)
    return d, m, cost, q*a, b, triple


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("p", type=int)
    parser.add_argument("--through", type=int, default=119)
    parser.add_argument("--factor-limit", type=int, default=1000)
    args = parser.parse_args()
    p = args.p
    if p <= 1 or p % 24 != 1 or list(factor(p)) != [p]:
        parser.error("enter a prime p = 1 mod 24 suitable for trial division")
    for c in (3, 7):
        if exact(p, c):
            print("Shift", c, "already works.")
            continue
        fs = list(factor((p+c)//4))
        print("Failed shift", c, "| source prime copies", fs)
        found = False
        pairs = list(splits(fs)) if c == 3 else divisors(fs)
        h = (c+1)//4
        for a in divisors(fs)[1:]:
            if a > args.factor_limit or c+4*h*a > args.through or c+4*h*a >= p:
                break
            if hit := inherit(p, c, a, h):
                print("Divisor", a, "| d, new primes, A, B, triple", hit)
                found = True
        for d in range(c+4, min(args.through, p-1)+1, 4):
            if (p+d) % c:
                continue
            hit = from_three(p, pairs, d) if c == 3 else from_seven(p, pairs, d)
            if hit:
                print("Target", d, "| gcd certificate", hit)
                found = True
        if c == 3:
            for q in sorted(set(fs)):
                if q <= args.factor_limit and (hit := recycle(p, q)):
                    print("Inherited", q, "| d, modulus, new count, A, B, triple", hit)
                    found = True
        if not found:
            print("No transfer found by these tests. This is inconclusive.")
