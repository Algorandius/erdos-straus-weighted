"""Independent checks for Research Note III. Run directly to regenerate audit.csv."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from math import gcd, prod
import unittest

from experiment import check, primes, write
from transfer import divisors, exact, inherit
from weighted import factor


@lru_cache(maxsize=20000)
def splits3(n):
    """All ordered factorizations into three factors, including ones."""
    ds = divisors(factor(n))
    return tuple((a, b, n//(a*b)) for a in ds for b in ds if n % (a*b) == 0)


def verify_splits(p, c, A, h):
    """Test every allocation for this (p,c,A,h), including nonreduced pairs."""
    d = c+4*h*A
    n = (p+d)//(4*A)
    case = (p, c, A, h)
    check((p+c) % (4*A) == 0 and c < d < p and exact(p, c) is None, case)
    plain = twisted = 0
    for a, b, C in splits3(A):
        for U, V, T in splits3(n):
            if (a*U+b*V) % d == 0:
                plain += 1
                if a*U >= b*V:
                    diff = 4*h*b*b*C*V-c*U
                    check(diff and diff % d == 0 and d <= max(c*U, U*U*V), case)
            S = U*U*T
            k, rem = divmod(4*a*a*C*S+1, d)
            check((rem == 0) == ((p*a*U+b*V) % d == 0), case)
            if rem == 0:
                twisted += 1
                check(4*a*C*(a*S-k*h*b) == k*c-1 > 0, case)
                check((c*c*S+4*h*h*b*b*C) % d == 0, case)
                check(4*d < 5*c*c*S*S, case)
    check(bool(plain+twisted) == (exact(p, d) is not None), case)
    if c == 3 and len(list(factor(A))) == 1:
        u = n-h
        if plain+twisted:
            check(176*A <= 9*(u+4)**2+671, case)
        if 64*A > 3*u*u+128*u:
            predicted = ((h == 1 and 176*A == 9*(u+1)**2+44) or
                         (h == 4 and 176*A == 9*(u+4)**2+671))
            check(predicted == bool(plain+twisted), case)
    return plain, twisted


def brute_inherit(p, c, A, h):
    """A small oracle. Try every fresh subset, orientation and deletion."""
    d = c+4*h*A
    m = (p+c)//4
    old = tuple(factor(A))
    pool = sorted(r for r in set(factor(m//A+h)) if m % r != 0)
    for k in range(1, len(pool)+1):
        for chosen in combinations(pool, k):
            if not any((A*prod(pow(q, e, d) for q, e in zip(chosen, signs))+1) % d == 0
                       for signs in product((-1, 1), repeat=k)):
                continue
            support = old+chosen
            if not any(0 in signs and
                       (prod(pow(q, e, d) for q, e in zip(support, signs))+1) % d == 0
                       for signs in product((-1, 0, 1), repeat=len(support))):
                return True
    return False


def audit(limit=100000):
    inputs = primes(limit)
    for c in (3, 7, 15, 27, 67):
        totals = Counter()
        for p in inputs:
            if p <= c or exact(p, c) is not None:
                continue
            totals["miss"] += 1
            for A in divisors(factor((p+c)//4)):
                if A > 100:
                    break
                for h in sorted({1, 2, 3, 4, (c+1)//4}):
                    if c+4*h*A >= p:
                        continue
                    plain, twisted = verify_splits(p, c, A, h)
                    totals["cases"] += 1
                    totals["plain"] += bool(plain)
                    totals["twisted"] += bool(twisted)
                    totals["both"] += bool(plain and twisted)
                    if A > 1 and 4*h > c:
                        answer = inherit(p, c, A, h)
                        check(bool(answer) == brute_inherit(p, c, A, h), (p, c, A, h))
                        totals["minimal_checks"] += 1
                        totals["retained"] += bool(answer)
        yield (limit, c, len(inputs), *(totals[key] for key in
               ("miss", "cases", "plain", "twisted", "both", "minimal_checks", "retained")))


class InheritanceTests(unittest.TestCase):
    def test_paper_examples(self):
        self.assertEqual(inherit(341233, 3, 49, 1),
                         (199, (2, 67), 6566, 1, (85358, 961189891662, 146388957)))
        for p, A in [(341233, 49), (1201, 7), (268993, 91)]:
            self.assertTrue(brute_inherit(p, 3, A, 1))
            verify_splits(p, 3, A, 1)
        for h in range(1, 7):
            self.assertEqual(verify_splits(5569, 3, 199, h), (0, 0))

    def test_quadratics(self):
        for u, q, h, b, offset in ((1033, 54673, 1, 2, 44), (3241, 538471, 4, 1, 671)):
            p, d = 4*u*q-3, 3+4*h*q
            self.assertEqual(p % 24, 1)
            for prime in (q, p):
                self.assertEqual(list(factor(prime)), [prime])
            self.assertGreater(64*q, 3*u*u+128*u)
            self.assertEqual(176*q, 9*(u+h)**2+offset)
            w, rem = divmod(u+h, 11*b)
            self.assertEqual(rem, 0)
            self.assertEqual(d, 99*w*w+4*h*h)
            self.assertEqual((p*q*w+b) % d, 0)
            self.assertGreater(verify_splits(p, 3, q, h)[1], 0)
            self.assertEqual([i for i in range(1, u) if exact(p, 3+4*i*q)], [h])
            x, y, z = exact(p, d)
            self.assertEqual(4*x*y*z, p*(x*y+x*z+y*z))

    def test_small_endpoints(self):
        candidates = []
        for u in range(2, 28):
            if any(q % 3 != 1 for q in factor(u)):
                continue
            for q in range(1+(9*(u+4)**2+671)//176, 2*u):
                if q % 3 == 1 and list(factor(q)) == [q]:
                    p = 4*u*q-3
                    self.assertNotEqual(list(factor(p)), [p])
                    candidates.append(p)
        self.assertEqual(candidates, [361, 985, 2353, 2809])
        for k in (1, 4, 7):
            for m in range(5, 44//k+1):
                if (k, m) == (1, 44) or not any(q >= 5 for q in factor(m)):
                    continue
                if k*m % 4:
                    continue
                for D in range(7, 64, 8):
                    e = pow(9, -1, 64)*(k*D-4) % 64
                    self.assertNotIn(e*m % 64, {i*i % 64 for i in range(64)})

    def test_parallel_and_pair_counts(self):
        for c in range(3, 48, 4):
            for A in range(1, 65):
                if gcd(c, A) > 1:
                    continue
                for h in ((c+1)//4, (c+5)//4):
                    d = c+4*h*A
                    for a, b, C in splits3(A):
                        if (a-A*b) % d == 0:
                            self.assertEqual((a, b, C), (A, 1, 1))
        for d in (7, 15, 27, 35, 63):
            units = [x for x in range(d) if gcd(x, d) == 1]
            pairs = Counter((x*y % d, x*pow(y, -1, d) % d)
                            for x in units for y in units)
            self.assertEqual(max(pairs.values()), 2**len(set(factor(d))))

    def test_small_audit(self):
        self.assertTrue(all(row[4] > 0 for row in audit(2500)))


if __name__ == "__main__":
    write("audit.csv", ["limit", "source", "sample_primes", "source_misses", "cases",
          "without_p", "with_p", "both", "minimal_checks", "retained"], audit())
