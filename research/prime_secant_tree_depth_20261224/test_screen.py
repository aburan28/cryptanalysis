import unittest

from screen import O, Ops, build_base, enumerate_points, secant_split, span_test, tree_prefixes


class SecantTreeControls(unittest.TestCase):
    def setUp(self):
        self.p, self.a, self.b, self.r = 1019, 6, 19, 1061
        self.points = enumerate_points(self.p, self.a, self.b)
        self.P = self.points[0]

    def test_slope_roots_and_wrong_sign(self):
        op = Ops(self.p)
        R, S, repeated = next(secant_split(op, self.P, self.a, self.b, lam)
                               for lam in (0, 1, -1, 2, -2, 3, -3)
                               if secant_split(op, self.P, self.a, self.b, lam))
        self.assertFalse(repeated)
        self.assertIs(op.point_add(op.point_add(self.P, R, self.a), S, self.a), O)
        wrong = (R[0], (-R[1]) % self.p)
        self.assertIsNot(op.point_add(op.point_add(self.P, wrong, self.a), S, self.a), O)
        self.assertNotEqual((R[0], (R[1] + 1) % self.p), R)

    def test_tangent_double_and_all_equal(self):
        op = Ops(self.p)
        inv2 = (self.r + 1) // 2
        R = op.scalar(self.P, -inv2 % self.r, self.a)
        lam = (3 * R[0] * R[0] + self.a) * pow(2 * R[1], -1, self.p) % self.p
        X, Y, repeated = secant_split(op, self.P, self.a, self.b, lam)
        self.assertTrue(repeated)
        self.assertEqual((X, Y), (R, R))
        self.assertIs(op.point_add(self.P, op.point_add(R, R, self.a), self.a), O)
        flex = secant_split(Ops(7), (0, 1), 0, 1, 0)
        self.assertEqual(flex[:2], ((0, 1), (0, 1)))
        self.assertTrue(flex[2])

    def test_infinity_inverse_and_two_torsion(self):
        op = Ops(self.p)
        neg = (self.P[0], (-self.P[1]) % self.p)
        self.assertEqual(op.point_add(self.P, O, self.a), self.P)
        self.assertIs(op.point_add(self.P, neg, self.a), O)
        self.assertIs(Ops(7).point_add((0, 0), (0, 0), 1), O)

    def test_square_root_and_base_rejections(self):
        for p in (1019, 5009):
            op = Ops(p)
            for x in range(1, 25):
                self.assertIn(op.sqrt(x * x), (x % p, -x % p))
            nonsquare = next(x for x in range(2, p) if pow(x, (p - 1)//2, p) == p-1)
            self.assertIsNone(op.sqrt(nonsquare))
        B, rejected = build_base(Ops(self.p), self.a, self.b, 10)
        self.assertEqual(len(set(B)), 10)
        self.assertGreater(rejected, 0)
        self.assertNotIn(next(P for P in self.points if P not in B), B)

    def test_rank_closure_and_mutation(self):
        Q, B1, B2, R = self.points[:4]
        self.assertTrue(span_test([(Q, B1, B2)], [B1, B2], Q, self.r)['closed'])
        solved = span_test([(Q, B1, B2)], [B1, B2], Q, self.r,
                           {B1: 5, B2: 7})
        self.assertEqual(solved['candidate_log'], (-12) % self.r)
        self.assertFalse(span_test([(R, B1, B2)], [B1, B2], Q, self.r)['closed'])
        self.assertFalse(span_test([(Q, R, R)], [B1, B2], Q, self.r)['closed'])

    def test_growing_tree_counts_full_point_columns(self):
        B, _ = build_base(Ops(self.p), self.a, self.b, 10)
        Q = next(P for P in self.points if P not in B)
        rows, triples = tree_prefixes(self.p, self.a, self.b, self.r, B, Q)
        self.assertEqual(len(rows), 4)
        self.assertEqual(rows[-1]['success_rows'], len(triples))
        self.assertGreater(rows[-1]['generated_points'], rows[0]['generated_points'])
        self.assertGreaterEqual(rows[-1]['unresolved_dim'], 1)
        self.assertTrue(all(x['fp_ops'] >= 0 and x['fr_ops'] >= 0 for x in rows))
        greedy, _ = tree_prefixes(self.p, self.a, self.b, self.r, B, Q, 'greedy')
        self.assertEqual(greedy[0]['tested_slopes'], len((0, 1, -1, 2, -2, 3, -3)))
        self.assertGreaterEqual(greedy[0]['fp_ops'], rows[0]['fp_ops'])


if __name__ == '__main__':
    unittest.main()
