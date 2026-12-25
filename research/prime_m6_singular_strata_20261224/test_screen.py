import unittest

from screen import O, Ops, base, roots_and_points


class ExceptionalPointControls(unittest.TestCase):
    def setUp(self):
        self.op = Ops(1019)
        self.roots, self.points = roots_and_points(self.op, 6, 19)
        self.P = self.points[0]

    def test_infinity_inverse_and_repeated_abscissa(self):
        P = self.P
        neg = (P[0], (-P[1]) % self.op.p)
        self.assertEqual(self.op.point_add(P, O, 6), P)
        self.assertEqual(self.op.point_add(O, P, 6), P)
        self.assertIs(self.op.point_add(P, neg, 6), O)

    def test_double_and_all_equal_six_tuple(self):
        P = self.P
        self.assertEqual(self.op.point_add(P, P, 6), self.op.scalar(P, 2, 6))
        R = O
        for _ in range(6):
            R = self.op.point_add(R, P, 6)
        self.assertEqual(R, self.op.scalar(P, 6, 6))

    def test_wrong_sign_is_rejected(self):
        P = self.P
        neg = (P[0], (-P[1]) % self.op.p)
        self.assertNotEqual(P, neg)
        self.assertNotEqual(self.op.scalar(P, 3, 6), self.op.scalar(neg, 3, 6))

    def test_diagonal_s3_linear_root(self):
        p, a, b = self.op.p, 6, 19
        for P in self.points[:50]:
            x, y = P
            R = self.op.point_add(P, P, a)
            self.assertIsNot(R, O)
            z = R[0]
            # S3(x,x,z): the quadratic coefficient vanishes.
            value = (-4 * (x**3 + a*x + b) * z
                     + (x*x-a)**2 - 8*b*x) % p
            self.assertEqual(value, 0)

    def test_two_torsion_diagonal_has_no_finite_root(self):
        op = Ops(7)
        self.assertIs(op.point_add((0, 0), (0, 0), 1), O)
        # y=0 makes the linear coefficient vanish; constant is nonzero.
        self.assertEqual((0*0-1)**2 % 7, 1)

    def test_unique_base_and_rejections(self):
        B, rejected = base(self.op, 6, 19, self.roots, 10)
        self.assertEqual(len(set(B)), 10)
        self.assertGreater(rejected, 0)


if __name__ == "__main__":
    unittest.main()
