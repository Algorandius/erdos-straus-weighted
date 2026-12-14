"""Focused regression tests. Run the three sweeps for the complete audit."""

from fractions import Fraction
from math import gcd
from unittest import TestCase, main

from weighted import classify, coordinates, factor, solve, tests, witness
from experiment import odd_sums, special
from profiles import brute, formula
from support import minimal


class ResearchTests(TestCase):
    def verify(self, p, triple):
        x, y, z = triple
        self.assertTrue(min(x, y, z) >= 1)
        self.assertEqual(sum(Fraction(1, t) for t in triple), Fraction(4, p))

    def test_examples(self):
        for p, c, expected in [(73, 11, (False, False, True)),
                               (409, 11, (False, True, True)),
                               (457, 23, (False, False, True)),
                               (937, 23, (False, True, True))]:
            flags, triple = solve(p, c)
            self.assertEqual(flags, expected)
            self.verify(p, triple)
        self.verify(80929, (20235, 156840402, 2930439090))
        self.verify(457, (120, 2385, 8719560))

    def test_local_misses(self):
        for p, c in [(97, 23), (193, 11), (97, 11), (73, 23)]:
            self.assertIsNone(solve(p, c)[1])
            self.assertTrue(special(p, c, list(factor((p+c)//4))))

    def test_proper_period_matters(self):
        # In C9 a full period can hide arbitrarily many coordinates equal to 3.
        red, blue = [1, 1], [3]*8
        self.assertEqual(odd_sums(9, red, blue), {1, 2, 4, 5, 7, 8})
        self.assertEqual(tests(9, red, blue), (False, False, False))

    def test_support_bound_sharp(self):
        for m in range(3, 26, 2):
            for r in range(1, m+1, 2):
                self.assertTrue(minimal(m, [1]*r, [2]*((m-r)//2)))
                self.assertFalse(minimal(m, [1]*r, [2]*((m-r)//2 + 1)))

    def test_composite_and_prime_power_shifts(self):
        for p, c in [(496609, 51), (532249, 55), (940801, 15)]:
            self.verify(p, witness(p, c, [p]+list(factor((p+c)//4))))
        for c in (3, 11, 27, 343, 1331):
            m, table = coordinates(c)
            self.assertEqual(set(table), {i for i in range(c) if gcd(i, c) == 1})
            self.assertEqual(len(table), 2*m)
            self.assertEqual(table[c-1], (1, 0))
        self.assertRaises(ValueError, coordinates, 15)
        self.assertRaises(ValueError, solve, 33, 11)

    def test_extremal_formula(self):
        for p, c in [(80929, 11), (193, 11), (73, 7), (97, 23)]:
            factors = [p]+list(factor((p+c)//4))
            m, red, blue = classify(c, factors)
            self.assertEqual(len(red) % 2, 0)
            self.assertEqual(brute(c, factors)[1], formula(c, factors))
            self.assertTrue(m % 2 and len(red)+len(blue) == len(factors))


if __name__ == "__main__":
    main()
