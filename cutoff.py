"""Prove primality and check 100 shifts without factoring the large cofactors.

Default: verify the committed certificate. --build: reconstruct it.
"""
from argparse import ArgumentParser
import json
from itertools import combinations
from math import gcd, isqrt, prod
from pathlib import Path

FILE = Path(__file__).with_name("cutoff.json")
EXTRA = Path(__file__).with_name("planted.json")


def check(test, context):
    if not test:
        raise ArithmeticError(context)


def small_prime(q):
    return q > 1 and all(q % d for d in range(2, isqrt(q)+1))


def power_over(q, limit):
    a = q
    while a <= limit:
        a *= q
    return a


PRIMES = [q for q in range(2, 401) if small_prime(q)]
M = prod(power_over(q, 401) for q in PRIMES if q != 19)
ORDINARY = (467, 557, 587, 617)
SPECIAL = (431, 461)


def progression(planted):
    pairs = [(M, 1), (19**3, 2), (401, -3), (419, -1)]
    if planted:
        pairs.extend((r, -15) for r in ORDINARY + SPECIAL)
    period = prod(q for q, _ in pairs)
    start = sum(b*(period//q)*pow(period//q, -1, q)
                for q, b in pairs) % period
    return start, period


def build(planted=False):
    start, period = progression(planted)
    for k in range(100000):
        p = start+k*period
        if any(p % d == 0 for d in range(3, 3000, 2)):
            continue
        # This is only a rejection filter.
        if pow(2, p-1, p) != 1:
            continue
        bases = {}
        for q in PRIMES:
            if q != 19:
                for a in range(2, 500):
                    if pow(a, p-1, p) == 1 and gcd(pow(a, (p-1)//q, p)-1, p) == 1:
                        bases[str(q)] = a
                        break
        if len(bases) == len(PRIMES)-1 and M*M > p:
            return {"p": str(p), "index": k, "bases": bases}
    raise ArithmeticError("exhausted search")


def check_prime(data, planted=False):
    start, period = progression(planted)
    p = int(data["p"])
    check(p > 617 and p == start+data["index"]*period, "progression")
    check(p % 24 == 1 and (p-1) % M == 0 and M*M > p, "known part")
    for q in PRIMES:
        if q == 19:
            continue
        a = data["bases"][str(q)]
        check(pow(a, p-1, p) == 1, ("power", q))
        check(gcd(pow(a, (p-1)//q, p)-1, p) == 1, ("order", q))
    # Every prime divisor l of p has M | l-1, forcing primality.
    for a in range(1, 20):
        check(pow(a, (p-1)//2, p) == (p-1 if a == 19 else 1), ("symbol", a))
    return p


def solve_ratio(p, c, a, b):
    x = (p+c)//4
    check((p+c) % 4 == 0 and (a+b) % c == 0 and (p*x) % (a*b) == 0, ("ratio", c))
    y, z = p*x//b*((a+b)//c), p*x//a*((a+b)//c)
    check(4*x*y*z == p*(x*y+x*z+y*z), ("triple", c))
    return x, y, z


def type_ii_hit(p, c):
    """Murakami's modulus test, independent of the signed search."""
    n = (c+1)//4
    return any((p*t+a) % c == 0 for a in range(1, n+1) if n % a == 0
               for t in range(1, n//a+1) if n % (a*t) == 0)


def planted_ratios(p):
    """Check both orientations of 12 minimal supports without full factorization."""
    from lengths import size
    for r in ORDINARY + SPECIAL:
        check(small_prime(r) and (p+15) % r == 0, r)
        check(r % 15 == (2 if r in ORDINARY else 11), r)
    unordered = set()
    for w in SPECIAL:
        for u, v in combinations(ORDINARY, 2):
            check(size((w, u, v), 15) == 3, (w, u, v))
            for a, b in [(w*u*v, 1), (u*v, w)]:
                _, y, z = solve_ratio(p, 15, a, b)
                unordered.add(tuple(sorted((y, z))))
    check(len(unordered) == 24, len(unordered))
    print("Verified 24 distinct unordered minimal completions at shift 15.")


def verify(data, planted=False):
    p = check_prime(data, planted)
    for c in range(3, 401, 4):
        cofactor = (p+c)//4
        states = {1}
        for q in PRIMES+[p]:
            count = 0
            if q == p:
                count = 1
            else:
                while cofactor % q == 0:
                    cofactor //= q
                    count += 1
            if count:
                local = {pow(q, i, c) for i in range(-count, count+1)}
                states = {v*w % c for v in states for w in local}
        check(c-1 not in states, ("unexpected hit", c))
        check(not type_ii_hit(p, c), ("unexpected Type II modulus", c))
    check(small_prime(401) and small_prime(419), "large primes")
    solve_ratio(p, 3, 401, 1)
    solve_ratio(p, 419, p, 1)
    print("Proved prime digits:", len(str(p)), "| index:", data["index"])
    print("Least positive quadratic nonresidue: 19")
    print("No signed witness from primes <= 400 plus p at any of 100 shifts <= 400.")
    print("Verified (c,A,B) = (3,401,1) and (419,p,1).")
    print("No Type II witness modulus through 400.")
    if planted:
        planted_ratios(p)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--build", action="store_true")
    rebuild = parser.parse_args().build
    for path, planted in [(FILE, False), (EXTRA, True)]:
        print(path.name)
        certificate = build(planted) if rebuild else json.loads(path.read_text(encoding="utf-8"))
        verify(certificate, planted)
        if rebuild:
            path.write_bytes((json.dumps(certificate, indent=2)+"\n").encode())
