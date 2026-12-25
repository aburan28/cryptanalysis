"""Directed integer, root, full-point and witness controls."""
import unittest

from screen import (IntOps, Ops, exact_support, lift_test, neg, setup,
                    witness_search)


class IntegralLiftControls(unittest.TestCase):
    def test_counted_integer_roots(self):
        io = IntOps()
        self.assertEqual(io.sqrt(81), 9)
        self.assertEqual(io.sqrt(82), 9)
        self.assertIsNone(io.sqrt(-1))
        self.assertEqual(io.cbrt(1231), 10)
        self.assertGreater(io.c['root_iterations'], 0)
        self.assertGreater(io.price(), 0)

    def test_negative_centered_coordinates_and_bounds(self):
        p, a, b, r = 1231, -16, 1, 1259
        base, cost = setup(p, a, b, r)
        self.assertEqual((cost['actual_b'], cost['target_n']), (7, 7))
        P = base[0]
        self.assertGreater(P[0], p//2)
        self.assertTrue(lift_test(p, a, b, P, cost['h'], cost['k'])[0])
        self.assertTrue(lift_test(p, a, b, neg(P, p), cost['h'], cost['k'])[0])
        self.assertFalse(lift_test(p, a, b, (77, 904), cost['h'], cost['k'])[0])

    def test_distinct_six_witness_and_wrong_sign(self):
        p, a, b, r = 1231, -16, 1, 1259
        base, _ = setup(p, a, b, r)
        support = exact_support(p, a, base)
        Q = (77, 904)
        self.assertIn(Q, support)
        self.assertNotIn(neg(Q, p), support)
        I, count = witness_search(Ops(p), base, a, Q)
        self.assertEqual(len(set(I)), 6)
        self.assertGreater(count, 0)
        self.assertIsNone(witness_search(Ops(p), base, a, neg(Q, p))[0])

    def test_infinity_inverse_and_two_torsion(self):
        p, a, b, r = 1231, -16, 1, 1259
        base, _ = setup(p, a, b, r)
        op = Ops(p)
        self.assertEqual(op.point_add(None, base[0], a), base[0])
        self.assertIsNone(op.point_add(base[0], neg(base[0], p), a))
        # F_101 FactorDB fid 101 status P, fetched 2026-12-24 UTC.
        self.assertIsNone(Ops(101).point_add((0, 0), (0, 0), 1))


if __name__ == '__main__':
    unittest.main()
