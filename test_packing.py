"""Small independent audits for Note IV. Standard library only."""
import csv
from fractions import Fraction
from itertools import combinations, product
from math import gcd, prod
from pathlib import Path
import unittest

from packing import Certificate, pack, table, verify_family
from transfer import exact
from weighted import factor


P = 5431561
C = (3, 7, 11, 15, 19, 23)


def collision_modulus(family, shifts):
    small = set()
    for w in family:
        for t in [w.u*w.k] + [abs(w.u-w.a*c) for c in shifts]:
            small.update(factor(t))
    for w, z in combinations(family, 2):
        small.update(factor(abs(w.u*z.a-z.u*w.a)))
    return prod(small-{2, 3})*prod(w.s for w in family)


class PackingTests(unittest.TestCase):
    def test_seed(self):
        self.assertEqual(list(factor(P)), [P])
        self.assertEqual(list(factor((P+3)//4)), [139, 9769])
        self.assertIsNone(exact(P, 3))
        for h in range(1, 139):
            self.assertIsNone(exact(P, 3+4*9769*h))
        rows = pack(P, C)
        self.assertEqual([w.d for w in rows], [236155, 17467, 8395])
        self.assertEqual([w.x for w in rows], [1416929, 1362257, 1359989])
        for w in rows:
            self.assertEqual(sum(Fraction(1, v) for v in (w.x, w.y, w.z)), Fraction(4, P))
            self.assertTrue(all(gcd(w.x, (P+c)//4) == 1 for c in C))
        for w, z in combinations(rows, 2):
            self.assertEqual(gcd(w.x, z.x), 1)
        m = collision_modulus(rows, C)
        self.assertEqual(m, 322861976596897630779042437488121915)
        self.assertEqual(gcd(m, 6*139*P*(P+3)), 1)
        # The congruences alone certify the families. No primality assertion here.
        for i in range(1, 16):
            n = P+24*139*m*i
            lifted = []
            for w in rows:
                v = (w.a*n+w.u)//w.s
                d = (w.u+v)//w.a
                lifted.append(Certificate(w.s, w.u, w.a, w.k, v, d, w.u*w.k*v,
                                          n*w.a*w.u*w.k, n*w.a*v*w.k))
            verify_family(n, C, lifted)

    def test_csv_certificates(self):
        grouped = {}
        with Path(__file__).with_name("packing_examples.csv").open(encoding="utf-8") as f:
            for row in csv.DictReader(f):
                key = row["group"], int(row["p"])
                grouped.setdefault(key, []).append(Certificate(*(int(row[x]) for x in Certificate._fields)))
        self.assertEqual(len(grouped), 4)
        for (_, p), rows in grouped.items():
            self.assertEqual(rows, pack(p, C))
            verify_family(p, C, rows)

    def test_residue_lookup(self):
        limit = 503
        rows = {s: options for s, options in table(limit)}
        for s in range(7, limit+1, 8):
            if list(factor(s)) != [s]:
                self.assertNotIn(s, rows)
                continue
            for p in range(s):
                direct = {(u, a, (s+1)//(4*u*a))
                          for a in range(2, (s+1)//4+1, 2)
                          for u in range(1, (s+1)//(4*a)+1)
                          if (s+1) % (4*u*a) == 0 and gcd(a, u) == 1 and (a*p+u) % s == 0}
                self.assertEqual(set(rows[s].get(p, ())), direct)

    def test_exact_set_cancellation(self):
        # Two old roots and one new root at each prime, allowing collisions in the old list.
        qs = (5, 7, 11)
        old = {q: {(-3) % q, (-13*pow(6, -1, q)) % q} for q in qs}
        fresh = {q: next(r for r in range(q) if r not in old[q]) for q in qs}
        total = prod(qs)
        expected = {flags: prod(len(old[q]) if flag else q-len(old[q])
                                for q, flag in zip(qs, flags)) for flags in product((0, 1), repeat=3)}
        self.assertEqual(sum(expected.values()), total)
        actual = {key: 0 for key in expected}
        for p in range(total):
            flags = tuple(int(p % q in old[q]) for q in qs)
            actual[flags] += 1
            for q in qs:
                if p % q == fresh[q]:
                    self.assertNotIn(p % q, old[q])
        self.assertEqual(actual, expected)

    def test_fixed_shifts(self):
        # Fixed shifts 19 and 43, both 19 mod 24. The gcd guards are checked directly.
        successes = 0
        for p in range(1, 2400000, 24):
            if (p+4) % (19*43) or p <= 43:
                continue
            xs = [(p+d)//4 for d in (19, 43)]
            if any(gcd(x, (p+c)//4) > 1 for x in xs for c in (3, 7, 11, 15)):
                continue
            self.assertEqual(gcd(*xs), 1)
            for d, x in zip((19, 43), xs):
                v = (x+1)//d
                self.assertEqual(Fraction(4, p), Fraction(1, x)+Fraction(1, p*v)+Fraction(1, p*v*x))
            successes += 1
        self.assertGreater(successes, 0)


if __name__ == "__main__":
    unittest.main()
