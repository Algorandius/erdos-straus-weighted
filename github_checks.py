"""Independent arithmetic checks for public GitHub examples, described in PRIOR_ART.md.

Only numerical inputs are used. No external programs, downloads or credentials.
"""
from collections import Counter
from itertools import product
from math import gcd, prod

from cutoff import small_prime, solve_ratio
from experiment import check
from transfer import exact
from weighted import factor


def square_divisors(p, d):
    """Enumerate actual divisors of (p x_d)^2. No state merging or signed DP."""
    powers = Counter(factor((p+d)//4))
    powers[p] += 1
    choices = [[r**i for i in range(2*e+1)] for r, e in powers.items()]
    for terms in product(*choices):
        yield prod(terms)


def compare(p, d):
    N = p*((p+d)//4)
    available = {t % d for t in square_divisors(p, d)}
    hits = (-N % d) in available
    check(hits == (exact(p, d) is not None), (p, d))
    return hits


def low_word(p, d):
    """Isolate just the uint64 multiplication, for two cases with gcd = 1."""
    N = p*((p+d)//4)
    word = N % (1 << 64)
    check(gcd(N, d) == gcd(word, d) == 1, d)
    available = {t % d for t in square_divisors(p, d)}
    return -N % d, -word % d, -N % d in available, -word % d in available


def census():
    for p, expected in [(8803369, 107), (514597369441, 47)]:
        check(p % 24 == 1 and small_prime(p), p)
        hits = [d for d in range(3, 108, 4) if compare(p, d)]
        check(hits[0] == expected, (p, hits))
        print(p, "successful shifts through 107", hits)
    p = 514597369441
    check(low_word(p, 47) == (38, 15, True, False), "deficit 47")
    check(low_word(p, 67) == (42, 1, False, True), "deficit 67")
    print("47 and 67, exact residue, low-word residue, both decisions",
          low_word(p, 47), low_word(p, 67))
    print("47 certificate", solve_ratio(p, 47, 6, p))


def branch():
    triggers = (11, 13, 41, 43, 433, 1933, 4933)
    for p, B in [(4742209557133801, 6850589), (1224142441, 599), (326856121, None)]:
        check(small_prime(p) and p % 26040 == 2041, p)
        T = (p+67)//124
        check(all((31*T) % r for r in triggers), (p, T))
        check(all(not compare(p, d) for d in (31, 59, 67)), p)
        check(compare(p, 3) == (p == 4742209557133801), p)
        check(compare(p, 315) == bool(B), p)
        if B:
            j, rem = divmod(31+B, 315)
            s = 124*j*((T+2)//B)-1
            check(not rem and small_prime(B) and (T+2) % B == 0, p)
            check(j*p+31 == B*s and j >= 2, (p, j))
            check(B % 315 != 314, B)
            print(p, "T", T, "B", B, "j", j, "s", s, solve_ratio(p, 315, 31, B))
        else:
            check(small_prime(T+2) and (T+2) % 3 == 1, p)
            check(all(not compare(p, d) for d in (7, 11, 15, 27, 191, 479)), p)
            print(p, "T", T, "prime T+2", T+2, "misses 315")


if __name__ == "__main__":
    census()
    branch()
