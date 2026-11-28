import unittest
from fractions import Fraction

from sturm_sequence_utils import (
    Polynomial,
    count_real_roots,
    isolate_real_roots,
    sturm_sequence,
)


class TestPolynomial(unittest.TestCase):
    def test_construction_strips_high_zeros(self):
        p = Polynomial([1, 2, 0, 0])
        self.assertEqual(p.coeffs, (Fraction(1), Fraction(2)))
        self.assertEqual(p.degree(), 1)

    def test_zero_polynomial(self):
        p = Polynomial([])
        self.assertTrue(p.is_zero())
        self.assertEqual(p.degree(), -1)

    def test_eval_and_sign(self):
        p = Polynomial([-2, 0, 1])  # x^2 - 2
        self.assertEqual(p.eval(0), Fraction(-2))
        self.assertEqual(p.eval(2), Fraction(2))
        self.assertEqual(p.sign_at(0), -1)
        self.assertEqual(p.sign_at(2), 1)

    def test_division(self):
        # (x^2 - 1) / (x - 1) = x + 1, remainder 0
        q, r = Polynomial([-1, 0, 1]).divmod(Polynomial([-1, 1]))
        self.assertEqual(q, Polynomial([1, 1]))
        self.assertTrue(r.is_zero())

    def test_division_by_zero(self):
        with self.assertRaises(ZeroDivisionError):
            Polynomial([1]).divmod(Polynomial([]))


class TestSturmSequence(unittest.TestCase):
    def test_sequence_alternates_signs(self):
        seq = sturm_sequence(Polynomial([-1, 0, 1]))  # x^2 - 1
        self.assertEqual(len(seq), 3)
        # p, p', -rem(p, p') = 1
        self.assertEqual(seq[0], Polynomial([-1, 0, 1]))
        self.assertEqual(seq[1], Polynomial([0, 2]))
        self.assertEqual(seq[2], Polynomial([1]))

    def test_constant_polynomial_sequence(self):
        seq = sturm_sequence(Polynomial([5]))
        self.assertEqual(seq, [Polynomial([5])])

    def test_zero_polynomial_sequence(self):
        self.assertEqual(sturm_sequence(Polynomial([])), [])


class TestCountRealRoots(unittest.TestCase):
    def test_linear(self):
        self.assertEqual(count_real_roots(Polynomial([-2, 1])), 1)

    def test_no_real_roots(self):
        # x^2 + 1
        self.assertEqual(count_real_roots(Polynomial([1, 0, 1])), 0)

    def test_two_real_roots(self):
        # x^2 - 1
        self.assertEqual(count_real_roots(Polynomial([-1, 0, 1])), 2)

    def test_double_root_counts_once(self):
        # (x - 1)^2 = x^2 - 2x + 1
        self.assertEqual(count_real_roots(Polynomial([1, -2, 1])), 1)

    def test_zero_polynomial_rejected(self):
        with self.assertRaises(ValueError):
            count_real_roots(Polynomial([]))


class TestIsolateRealRoots(unittest.TestCase):
    def test_linear_root_interval(self):
        intervals = isolate_real_roots(Polynomial([-2, 1]))
        self.assertEqual(len(intervals), 1)
        lo, hi = intervals[0]
        # The root is exactly 2, and intervals are half-open (lo, hi].
        self.assertTrue(lo < Fraction(2) <= hi)

    def test_two_roots_are_separated(self):
        intervals = isolate_real_roots(Polynomial([-1, 0, 1]))
        self.assertEqual(len(intervals), 2)
        self.assertTrue(intervals[0][1] <= intervals[1][0])

    def test_no_roots_gives_empty_list(self):
        self.assertEqual(isolate_real_roots(Polynomial([1, 0, 1])), [])

    def test_constant_polynomial_has_no_roots(self):
        self.assertEqual(isolate_real_roots(Polynomial([7])), [])

    def test_each_interval_contains_one_root(self):
        # (x - 1)(x + 2)(x - 3) = x^3 - 2x^2 - 5x + 6
        p = Polynomial([6, -5, -2, 1])
        intervals = isolate_real_roots(p)
        self.assertEqual(len(intervals), 3)
        for lo, hi in intervals:
            self.assertEqual(p.sign_at(lo) * p.sign_at(hi), -1)

    def test_zero_polynomial_rejected(self):
        with self.assertRaises(ValueError):
            isolate_real_roots(Polynomial([]))


if __name__ == "__main__":
    unittest.main()
