"""Composite shifts: explicit constructions and a scan by increasing shift.
Python 3.10+; standard library only. See sequel.pdf.
"""

from collections import Counter
from math import gcd
from experiment import check, primes, write
from weighted import factor, witness
from cutoff import solve_ratio

GAPS = ((940801, 15, 2, 463), (496609, 51, 19, 1307), (532249, 55, 17, 38))


def powers(c):
    logs = {}
    a = 1
    while a not in logs:
        logs[a] = len(logs)
        a = 2*a % c
    check(c-1 not in logs and 2*len(logs) == sum(gcd(i, c) == 1 for i in range(c)), c)
    return logs


def reserve(p, c, logs, k, odd_factors):
    """Use k reserved twos, checking the direct route first."""
    x, m = (p+c)//4, len(logs)
    q = next((v for v in odd_factors if v % c not in logs), None)
    if q is None:
        return "miss"
    t = logs[-q % c]
    for route, a, b, exponent in (("direct", q, 1, t),
                                   ("complement", (x >> k)//q, p, -k-2-t)):
        for j in range(-k, k+1):
            if (exponent+j) % m == 0:
                solve_ratio(p, c, a << max(j, 0), b << max(-j, 0))
                return route
    raise ArithmeticError((p, c, t, k))


def threshold_checks():
    sample = primes(1_000_000)
    for c in (15, 23, 39, 55):
        logs = powers(c)
        minimum = max(1, (len(logs)+2)//3-1)
        counts = Counter()
        for p in sample:
            x = (p+c)//4
            k = (x & -x).bit_length()-1
            if k < minimum:
                continue
            fs = list(factor(x >> k))
            route = reserve(p, c, logs, k, fs)
            exact = witness(p, c, [p]+[2]*k+fs)
            check((exact is None) == (route == "miss"), (c, p))
            counts[route] += 1
        yield (c, len(logs), minimum, sum(counts.values()), counts["direct"],
               counts["complement"], counts["miss"])


def scan(limit, max_c):
    """Each prime is assigned only to the first prescribed x that works."""
    remaining = primes(limit)
    print("Input primes:", len(remaining))
    for c in range(3, max_c+1, 4):
        if not remaining:
            return
        passed, next_set = [], []
        for p in remaining:
            check(c < p, (c, p))
            triple = witness(p, c, [p]+list(factor((p+c)//4)))
            if triple is None:
                next_set.append(p)
            else:
                passed.append(p)
        kind = "prime" if list(factor(c)) == [c] else "composite"
        yield c, kind, len(passed), len(next_set), min(passed, default=None)
        remaining = next_set
    if remaining:
        print("Unresolved inputs within the scan:", remaining[:20])


def crt_hit(a, c, cap=1):
    """Finite test: one distinguished p and at most cap copies per prime <= 5."""
    x = (a+c)//4
    states = {1}
    factors = [a]
    for q in (2, 3, 5):
        for _ in range(cap):
            if x % q:
                break
            factors.append(q)
            x //= q
    for q in factors:
        states = {v*pow(q, e, c) % c for v in states for e in (-1, 0, 1)}
    return c-1 in states


def correlation_checks():
    for a, M, pair in [(1, 168, (3, 7)), (409, 552, (3, 23))]:
        for r in range(1, 5):
            representative = a+M*((r-a)*pow(M, -1, 5) % 5)
            hits = [crt_hit(representative, c) for c in pair]
            check(hits == [r == 2, r == (3 if M == 168 else 2)], (M, r))
            yield (M, a, pair[0], pair[1], r, *map(int, hits))


if __name__ == "__main__":
    for p, c, a, b in GAPS:
        check(((p+c)//4) % (a*b) == 0 and gcd(a, b) == 1, (p, c))
        print("p,c,A,B,triple:", p, c, a, b, solve_ratio(p, c, a, b))
    write("threshold.csv", ["shift", "order", "min_k", "eligible", "direct",
          "complement", "miss"], threshold_checks())
    write("coupling.csv", ["M", "a", "c1", "c2", "p_mod_5", "hit1", "hit2"],
          correlation_checks())
    write("first_shift.csv", ["shift", "kind", "first_hits", "remaining", "example"],
          scan(10_000_000, 299))
