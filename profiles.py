"""Compare the exact squarefree extremal formula with direct enumeration."""

import csv
from collections import Counter
from itertools import product
from math import comb, gcd

from experiment import check, primes
from weighted import coordinates, factor


def formula(c, factors):
    """The exact binomial expression in Theorem 4, before taking a limit."""
    m, table = coordinates(c)
    count = Counter(table[q % c] for q in set(factors))
    totals = Counter()
    for a in range(1, m//2+1):
        if gcd(a, m) != 1:
            continue
        u = count[1, a] + count[1, -a % m]
        v = count[0, 2*a % m] + count[0, -2*a % m]
        for r in range(1, m+1, 2):
            b = (m-r)//2
            totals[r, b] += comb(u, r)*comb(v, b)
    return +totals


def brute(c, factors):
    """Each coprime pair (A,B) divides the available prime multiset.

    Ignore ratios with A>B to remove reciprocals. Check proper
    submultisets in all orientations, not only by deleting fixed signs.
    """
    freq = Counter(factors)
    squares = {v*v % c for v in range(1, c) if gcd(v, c) == 1}
    m = len(squares)
    candidates = Counter()
    options = [range(-e, e+1) for e in freq.values()]
    for exps in product(*options):
        A = B = 1
        for q, d in zip(freq, exps):
            if d > 0:
                A *= q**d
            elif d < 0:
                B *= q**(-d)
        if A < B and (A+B) % c == 0:
            candidates[tuple(map(abs, exps))] += 1
    all_minimal = 0
    profiles = Counter()
    for support, multiplicity in candidates.items():
        if any(other != support and all(x <= y for x, y in zip(other, support))
               for other in candidates):
            continue
        all_minimal += multiplicity
        r = sum(d for q, d in zip(freq, support) if q % c not in squares)
        b = sum(support)-r
        check(r % 2 == 1 and r+2*b <= m, (c, support))
        if r+2*b == m and max(support) == 1:
            profiles[r, b] += multiplicity
    return all_minimal, profiles


if __name__ == "__main__":
    sample = primes(100_000)
    with open("profiles.csv", "w", newline="", encoding="utf-8") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(["c", "sample", "all_minimal", "r", "b", "squarefree_extremal"])
        for c in (7, 11, 19, 23, 27, 31):
            m, _ = coordinates(c)
            observed = Counter()
            total = 0
            for p in sample:
                fs = [p]+list(factor((p+c)//4))
                n, profile = brute(c, fs)
                check(profile == formula(c, fs), (p, c, profile, formula(c, fs)))
                total += n
                observed.update(profile)
            print("shift, primes, minimal pairs, squarefree extremal:", c, len(sample),
                  total, sum(observed.values()), dict(observed))
            for r in range(1, m+1, 2):
                b = (m-r)//2
                writer.writerow([c, len(sample), total, r, b, observed[r, b]])
