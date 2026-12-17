"""Classify the two fixed-shift tests from Note III, with no shift cutoff.

The Type I loop derives its finite range from 4*j*w < 67*E.
The Type II loop uses (4*j*t*G-b)*(4*j*t*H-a) < 0.
Only standard-library integer arithmetic is used.
"""
from itertools import product
from math import gcd, prod

from cutoff import solve_ratio
from experiment import check, write
from transfer import divisors, exact
from weighted import factor

BASE = 210
SMALL = (2, 3, 5, 7)
REQUIRED = (11, 13, 53, 313, 1591, 28453)
OLD = (11, 13, 41, 43, 433, 1933, 4933)


def blocks(g, h):
    """The block g is shared and h=(d-67)/4."""
    return g*gcd(BASE, 527+h)


def below():
    for i in range(1, 17):
        d = 67-4*i
        for g in divisors(factor(i)):
            if gcd(g, BASE*67) != 1:
                continue
            bs = list(factor(blocks(g, -i)))
            for e in divisors(2*bs):
                if (4*e+1) % d == 0:
                    yield "I", g, -i//g, d, e, None, None
            for A in divisors(bs):
                for B in divisors(factor(prod(bs)//A)):
                    if A > B and gcd(A, B) == 1 and (A+B) % d == 0:
                        yield "II", g, -i//g, d, None, A, B


def type_one():
    bound = (67*BASE**2-1)//4
    # Precompute a prime divisor for every integer from 2 through bound.
    prime = list(range(bound+1))
    for q in range(2, bound+1):
        if prime[q] == q:
            for n in range(2*q, bound+1, q):
                prime[n] = q
    seeds = sorted(((prod(q**a for q, a in zip(SMALL, powers)),
                     prod(q for q, a in zip(SMALL, powers) if a))
                    for powers in product(range(3), repeat=4)), reverse=True)
    for w in range(1, bound+1):
        n, fs = w, []
        while n > 1:
            q = prime[n]
            if q not in SMALL and q != 67:
                fs.append(q)
            n //= q
        Ds = divisors(fs*2)
        for E, rad in seeds:
            if 4*w >= 67*E:
                break
            if gcd(w, E) != 1:
                continue
            for j in range(1, (67*E-1)//(4*w)+1):
                if gcd(j, E) != 1:
                    continue
                den = 67*E-4*j*w
                for D in Ds:
                    t, rem = divmod(4*w*w//D+E, den)
                    if rem or t % 4 != 3:
                        continue
                    g, rem = divmod(j*t*D+w, E)
                    if rem or gcd(g, BASE*67) != 1 or g*g % D:
                        continue
                    if (527+j*g) % rad:
                        continue
                    d = 67+4*j*g
                    e = E*g*g//D
                    check(4*e+1 == t*d and blocks(g, j*g)**2 % e == 0, (e, g, d))
                    yield "I", g, j, d, e, None, None


def type_two():
    for a in divisors(SMALL):
        for b in divisors(factor(BASE//a)):
            for j in range(1, (a-1)//4+1):
                for t in range(1, (a-1)//(4*j)+1):
                    for H in range(1, (a-1)//(4*j*t)+1):
                        G, rem = divmod(67*t-b*H, a-4*j*t*H)
                        if rem or G <= 0:
                            continue
                        g, A, B = G*H, a*G, b*H
                        if gcd(g, BASE*67) != 1 or gcd(A, B) != 1:
                            continue
                        if (527+j*g) % (a*b):
                            continue
                        d = 67+4*j*g
                        check(A+B == t*d and blocks(g, j*g) % (A*B) == 0, (d, A, B))
                        yield "II", g, j, d, None, A, B


def instantiate(p, row):
    kind, g, j, d, e, A, B = row
    x = (p+d)//4
    check(67+4*j*g == d and d < p and p % 26040 == 2041, (p, row))
    check(((p+67)//4) % g == 0 and x % blocks(g, j*g) == 0, (p, row))
    if kind == "I":
        z = gcd(e, x)
        A, B = p*(e//z), x//z
    return solve_ratio(p, d, A, B)


def generate():
    rows = sorted([*below(), *type_one(), *type_two()], key=lambda row: (row[3], row[0]))
    gs = {row[1] for row in rows}
    check(tuple(sorted(g for g in gs if not any(g != a and g % a == 0 for a in gs))) == REQUIRED, gs)
    for row in rows:
        _, g, _, d, *_ = row
        check(gcd(g, 31) == 1, g)
        m0 = -17*pow(210, -1, g) % g
        check(2041+26040*m0 > d, row)
    return rows


def examples(rows):
    for g, p in [(53, 855207721), (313, 54686041), (28453, 456930027481)]:
        check(list(factor(p)) == [p], p)
        n = (p+67)//4
        check(all(n % q for q in OLD), p)
        check(all(not exact(p, d) for d in (31, 59, 67)), p)
        row, = [r for r in rows if r[1] == g]
        print(g, p, list(factor(n)), instantiate(p, row))


if __name__ == "__main__":
    rows = generate()
    write("classification67.csv", ["kind", "g", "j", "d", "e", "A", "B"], rows)
    examples(rows)
