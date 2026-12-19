"""Find disjoint first denominators using the Type II parameterization.

The finite routine explores a different size range from the asymptotic proof.
Its greedy output certifies a lower bound, never a maximality claim.
Python 3.10+, standard library only.
"""
from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
from math import gcd, isqrt, prod
from typing import NamedTuple

from experiment import check, primes, write
from transfer import divisors
from weighted import factor


class Certificate(NamedTuple):
    s: int
    u: int
    a: int
    k: int
    v: int
    d: int
    x: int
    y: int
    z: int


def verify(p, w):
    """Recompute each integer identity, independently of the lookup table."""
    s, u, a, k, v, d, x, y, z = w
    check(min(w) > 0 and gcd(a, u) == 1 and list(factor(s)) == [s], w)
    check(4*u*a*k == s+1 and s*v == a*p+u and a*d == u+v, w)
    check(4*x == p+d and d % 4 == 3 and d < p, w)
    check((x, y, z) == (u*k*v, p*a*u*k, p*a*v*k), w)
    check(4*x*y*z == p*(x*y+x*z+y*z), w)


def verify_family(p, shifts, family):
    source = [(p+c)//4 for c in shifts]
    check(all(0 < c < p and c % 4 == 3 for c in shifts), (p, shifts))
    for w in family:
        verify(p, w)
        check(all(gcd(w.x, t) == 1 for t in source), (p, w))
        source.append(w.x)


@lru_cache(maxsize=4)
def table(limit):
    """Enumerate s=4uak-1 prime, using a even and gcd(u,a)=1."""
    rows = []
    for s in range(7, limit+1, 8):
        if any(s % t == 0 for t in range(3, isqrt(s)+1, 2)):
            continue
        n = (s+1)//4
        options = {}
        for a in divisors(factor(n)):
            if a % 2:
                continue
            for u in divisors(factor(n//a)):
                if gcd(u, a) != 1:
                    continue
                r = -u*pow(a, -1, s) % s
                options.setdefault(r, []).append((u, a, n//(u*a)))
        rows.append((s, options))
    return rows


def pack(p, shifts=(3, 7, 11, 15, 19, 23), limit=5000):
    """Try primes s in increasing order and accept each compatible solution."""
    if p % 24 != 1 or not all(0 < c < p and c % 4 == 3 for c in shifts):
        raise ValueError("require p = 1 mod 24 above every source shift")
    used = prod((p+c)//4 for c in shifts)
    family = []
    for s, options in table(limit):
        for u, a, k in options.get(p % s, ()):
            v = (a*p+u)//s
            d = (u+v)//a
            x = u*k*v
            if not 0 < d < p or gcd(used, x) != 1:
                continue
            family.append(Certificate(s, u, a, k, v, d, x, p*a*u*k, p*a*v*k))
            used *= x
    verify_family(p, shifts, family)
    return family


def blocked_prime(p, factors):
    """The nontrivial large-prime range of Note III, Theorem 3."""
    if len(factors) < 2:
        return False
    q = factors[-1]
    u = (p+3)//(4*q)
    return 176*q > 9*(u+4)**2+671


def sweep(ceiling=10_000_000, limit=5000):
    counts, records = Counter(), {}
    labels = ["all", "miss_3", "miss_3_large_prime", "miss_3_prime_source"]
    shifts = tuple(range(3, 24, 4))
    for p in primes(ceiling):
        fs = list(factor((p+3)//4))
        groups = [labels[0]]
        if all(r % 3 == 1 for r in fs):
            groups.append(labels[1])
            if blocked_prime(p, fs):
                groups.append(labels[2])
            elif len(fs) == 1:
                groups.append(labels[3])
        family = pack(p, shifts, limit)
        for name in groups:
            counts[name, "total"] += 1
            for m in range(1, 6):
                counts[name, m] += len(family) >= m
            if name not in records or len(family) > len(records[name][1]):
                records[name] = p, family
    write("packing.csv", ["input_limit", "s_limit", "group", "inputs",
          "at_least_1", "at_least_2", "at_least_3", "at_least_4", "at_least_5",
          "largest_greedy_count", "first_at_largest"],
          ((ceiling, limit, name, counts[name, "total"],
            *(counts[name, m] for m in range(1, 6)),
            len(records[name][1]), records[name][0]) for name in labels if name in records))
    write("packing_examples.csv", ["group", "p", *Certificate._fields],
          ((name, p, *w) for name, (p, family) in records.items() for w in family))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("p", nargs="?", type=int, default=8803369)
    parser.add_argument("--through", type=int, default=23)
    parser.add_argument("--limit", type=int, default=5000)
    parser.add_argument("--sweep", action="store_true")
    args = parser.parse_args()
    if args.sweep:
        sweep(limit=args.limit)
    else:
        if args.p <= 1 or args.p % 24 != 1 or list(factor(args.p)) != [args.p]:
            parser.error("use a trial-divisible prime p = 1 mod 24")
        selected = tuple(range(3, args.through+1, 4))
        if args.through >= args.p:
            parser.error("keep the initial shifts below p")
        found = pack(args.p, selected, args.limit)
        print("Source shifts", selected)
        print("Certified disjoint solutions", len(found))
        for item in found:
            print(item)
        if not found:
            print("No hit in this finite search. This is inconclusive.")
