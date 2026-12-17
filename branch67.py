"""Fixed Type I shifts above 67 on p = 2041 mod 26040.

A single prime q outside the base modulus must divide x_67.
Classify witnesses supported by the guaranteed block of x_d.
This does not classify witnesses using additional factors.
"""
from functools import lru_cache
from math import gcd, prod
from itertools import product
from cutoff import small_prime, solve_ratio
from transfer import divisors
from weighted import factor
from experiment import check, write

BASE = 6510
PRIMES = (2, 3, 5, 7, 31)


@lru_cache(maxsize=None)
def good_prime(q):
    return gcd(q, BASE) == 1 and small_prime(q)


def candidates(E, L):
    """Generate integral (j,h,q) before checking the remaining conditions."""
    # j=0. Test every possible d first.
    for d in divisors(factor(4*E+1)):
        if d > 67 and d % 4 == 3:
            z = (d-67)//4
            for q in set(factor(z)):
                yield 0, z//q, q

    # j=1. The multiplier t is 3 mod 4. If 31|L, then 31|h.
    step = 31 if L % 31 == 0 else 1
    for t in range(3, (E-1)//step+1, 4):
        n = (67*t-1)//4
        # The congruence 2041*t = -1 mod L skips most multipliers.
        if (2041*t+1) % L:
            continue
        for h in range(step, (E-1)//t+1, step):
            q, rem = divmod(n, E-h*t)
            if not rem:
                yield 1, h, q

    # j=2. If 31|L then both h and v are divisible by 31.
    bound = (67*E-1)//(4*step*step)
    for H in range(1, bound+1):
        h = step*H
        for V in range(1, bound//H+1):
            v = step*V
            den = 67*E-4*h*v
            num = 67*v+h
            if num >= den and num % den == 0:
                yield 2, h, num//den


def generate():
    rows = set()
    for exponents in product(range(3), repeat=len(PRIMES)):
        E = prod(r**i for r, i in zip(PRIMES, exponents))
        L = prod(r for r, i in zip(PRIMES, exponents) if i)
        for j, h, q in candidates(E, L):
            if (527+h*q) % L or not good_prime(q):
                continue
            d = 67+4*h*q
            e = E*q**j
            t, rem = divmod(4*e+1, d)
            if rem:
                continue
            check((L*q)**2 % e == 0 and (2041+d) % (4*L) == 0, (q, d, e))
            # Independently check the implication for an integer in this class.
            m = -17*pow(210, -1, q) % q
            n = 2041+26040*m
            x = (n+d)//4
            check(x % (L*q) == 0, n)
            if gcd(n, d) == 1:
                g = gcd(x, e)
                solve_ratio(n, d, n*(e//g), x//g)
            rows.add((q, j, h, d, L, E, e, t, m))
    return sorted(rows)


if __name__ == "__main__":
    rows = generate()
    write("branch67.csv", ["q", "j", "h", "d", "L", "E", "e", "t", "m_mod_q"], rows)
    print("Distinct q", sorted({r[0] for r in rows}), "rows", len(rows))
