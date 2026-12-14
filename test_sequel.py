"""Extra independent checks for sequel.pdf. Run from the repository root."""

from collections import Counter
from itertools import combinations, product
from math import comb, prod
from unittest import TestCase, main

from composite import GAPS, crt_hit, powers, reserve
from cutoff import solve_ratio
from experiment import check, primes
from lengths import predicted, size, tuple_count, units
from weighted import factor, witness


def direct_squarefree(p):
    factors = set(factor((p+15)//4)) | {p}
    count = Counter(q % 15 for q in factors)
    predicted_count = 2*count[11]*(comb(count[2]+count[8], 2)+comb(count[7]+count[13], 2))
    actual = 0
    for seq in combinations(sorted(factors), 3):
        if size(seq, 15) != 3:
            continue
        for eps in product((-1, 1), repeat=3):
            if eps[0] == -1:  # identify a ratio with its reciprocal
                continue
            a = prod(q for q, e in zip(seq, eps) if e == 1)
            b = prod(q for q, e in zip(seq, eps) if e == -1)
            if (a+b) % 15 == 0:
                solve_ratio(p, 15, a, b)
                actual += 1
    check(predicted_count == actual, (p, predicted_count, actual))
    return actual


class SequelTests(TestCase):
    def test_ordered_tuples(self):
        W = sum(prod(seq) % 15 == 14 and size(seq, 15) == 3
                for seq in product(units(15), repeat=3))
        self.assertEqual(W, 12)
        self.assertEqual(tuple_count(predicted(15), 15), W)

    def test_progression(self):
        for t in range(1000):
            k, p = 3*t+2, 7752*t+5113
            self.assertEqual(p % 24, 1)
            self.assertEqual(solve_ratio(p, 55, 17, 38), (646*k, 17*k*p, 38*k*p))

    def test_intervals(self):
        for m in range(2, 121):
            for k in range(1, m+1):
                exps = {i % m for i in range(-k, k+1)}
                union = exps | {(i-k-2) % m for i in exps}
                self.assertEqual(len(union), min(m, 3*k+3))
                if 3*k+3 < m:
                    self.assertNotIn(k+1, union)

    def test_gaps(self):
        for p, c, a, b in GAPS:
            solve_ratio(p, c, a, b)
            for d in range(3, c, 4):
                self.assertIsNone(witness(p, d, [p]+list(factor((p+d)//4))))
        p = 8803369
        self.assertEqual(list(factor(p)), [p])
        solve_ratio(p, 107, 1, 18189)
        for c in range(3, 107, 4):
            self.assertIsNone(witness(p, c, [p]+list(factor((p+c)//4))))

    def test_extremal_cases(self):
        self.assertEqual(len(predicted(15)), 2)
        self.assertEqual(len(predicted(99)), 64)
        self.assertFalse(predicted(63))
        self.assertFalse(predicted(231))
        self.assertEqual(reserve(73, 15, powers(15), 1, [11]), "complement")

    def test_two_orientations(self):
        self.assertEqual(list(factor(11953)), [11953])
        self.assertEqual(size((2, 11, 17), 15), 3)
        y1 = sorted(solve_ratio(11953, 15, 374, 1)[1:])
        y2 = sorted(solve_ratio(11953, 15, 34, 11)[1:])
        self.assertNotEqual(y1, y2)

    def test_exact_count(self):
        counts = [direct_squarefree(p) for p in primes(100000)]
        self.assertEqual(len(counts), 1181)
        self.assertEqual(sum(counts), 178)
        print("c=15, squarefree extremal unordered ratios:", sum(counts))

    def test_two_crt_models(self):
        for base, modulus, c2, expected in [(1, 168, 7, 2), (409, 552, 23, 3)]:
            rows = [(crt_hit(p, 3), crt_hit(p, c2))
                    for p in range(base, base+5*modulus, modulus) if p % 5]
            self.assertEqual(rows.count((False, False)), expected)
            self.assertEqual(sum(a for a, _ in rows), 1)
            self.assertEqual(sum(b for _, b in rows), 1)


if __name__ == "__main__":
    main()
