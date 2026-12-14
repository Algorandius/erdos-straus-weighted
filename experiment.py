"""Rebuild the CSV tables in the working directory using Python 3.10+."""
import csv
from itertools import combinations_with_replacement
from math import isqrt
from pathlib import Path

from weighted import aligned, classify, factor, tests, witness

SHIFTS = (3, 7, 11, 19, 23, 27, 31, 43, 47, 59)
LIMIT = 1_000_000


def check(condition, context):
    if not condition:
        raise AssertionError(context)


def primes(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    for i in range(2, isqrt(limit)+1):
        if sieve[i]:
            sieve[i*i::i] = bytes((limit-i*i)//i+1)
    return [i for i in range(25, limit+1, 24) if sieve[i]]


def write(name, header, data):
    with Path(name).open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header)
        for row in data:
            writer.writerow(row)
            print(*row)


def special(p, c, xf):
    """A separate exact failure classification for c=11 and c=23."""
    squares = {q*q % c for q in range(1, c)}
    if all(q % c in squares for q in xf):
        return True
    d, a, b = {11: (3, 2, 6), 23: (6, 5, 14)}[c]
    rest = sorted(q % c for q in factor(((p+c)//4)//d) if q % c != 1)
    return rest in ([a], [b], [a, b])


def arithmetic():
    sample = primes(LIMIT)
    print("Primes in the sample:", len(sample))
    remaining = set(sample)
    for c in SHIFTS:
        totals = [0, 0, 0, 0, 0, 0]
        examples = [None, None, None]
        for p in sample:
            x = (p+c)//4
            xf = list(factor(x))
            factors = xf+[p]
            m, red, blue = classify(c, factors)
            plain, weight, sharp = tests(m, red, blue)
            sol = witness(p, c, factors)
            hit = sol is not None
            check(plain <= weight <= sharp <= hit, (p, c, red, blue))
            if hit:
                a, b, d = sol
                check(a == x and 4*a*b*d == p*(a*b+b*d+a*d), (p, c, sol))
                remaining.discard(p)
            if c in (11, 23):
                check(special(p, c, xf) != hit, ("classification", p, c, xf))
            for i, flag in enumerate([plain, weight, sharp, hit, not red, not hit and bool(red)]):
                totals[i] += int(flag)
            for i, flag in enumerate([weight and not plain, sharp and not weight, not hit and bool(red)]):
                if flag and examples[i] is None:
                    examples[i] = p
        yield [c, len(sample), *totals, len(remaining), *examples]
    print("First remaining primes for this list:", sorted(remaining)[:12])


def odd_sums(m, red, blue):
    """Compute the odd-sign slice in additive coordinates."""
    even, odd = {0}, set()
    for a in red:
        even, odd = (even | {(x+s*a) % m for x in odd for s in (-1, 1)},
                     odd | {(x+s*a) % m for x in even for s in (-1, 1)})
    for a in blue:
        odd |= {(x+s*a) % m for x in odd for s in (-1, 1)}
    return odd


def abstract():
    """Enumerate up to inversion, omitting neutral and immediate-hit terms."""
    for m, cap in [(3, 2), (5, 4), (7, 6), (9, 8), (11, 10), (15, 7)]:
        total = avoid = equality = proper = 0
        for r in range(2, cap+1, 2):
            for red in combinations_with_replacement(range(1, m//2+1), r):
                for b in range(cap-r+1):
                    for blue in combinations_with_replacement(range(1, m//2+1), b):
                        total += 1
                        odd = odd_sums(m, red, blue)
                        if 0 in odd:
                            continue
                        avoid += 1
                        # The least positive period equals the quotient order.
                        k = next(i for i in range(1, m+1)
                                 if all((a+i) % m in odd for a in odd))
                        proper += int(k != m)
                        w = r+2*sum(a % k != 0 for a in blue)
                        check(m % k == 0 and all(a % k for a in red), (m, red, blue))
                        check(w <= len(odd)*k//m <= k-1, (m, k, red, blue))
                        check(not tests(m, red, blue)[2], (m, k, red, blue))
                        if w == k-1:
                            equality += 1
                            check(aligned(red, blue, k), (m, k, red, blue))
        yield m, cap, total, avoid, equality, proper


def direct_samples():
    """Enumerate possible smaller denominators y, independently of factoring."""
    rows = 0
    for p in primes(1000):
        for c in SHIFTS:
            x = (p+c)//4
            N = p*x
            # y <= z implies N/c < y <= 2N/c.
            hit = any((N*y) % (c*y-N) == 0 for y in range(N//c+1, 2*N//c+1))
            truth = witness(p, c, [p]+list(factor(x))) is not None
            check(hit == truth, ("direct", p, c))
            rows += 1
    print("Direct denominator checks:", rows)


if __name__ == "__main__":
    direct_samples()
    write("groups.csv", ["m", "cap", "tested", "avoiding", "equality", "nontrivial_period"], abstract())
    write("primes.csv", ["c", "tested", "unweighted", "weighted", "rigidity",
          "exact", "all_squares", "other_failures", "remaining_cumulative",
          "first_weight_gain", "first_rigidity_gain", "first_other_failure"], arithmetic())
