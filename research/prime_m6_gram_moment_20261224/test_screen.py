"""Directed controls for the six-minor Gram identity and group branches."""
import unittest

from screen import Ops, det, direct_moment, features, neg, score, setup


class GramControls(unittest.TestCase):
    def test_false_negative_and_score_collision(self):
        base, bf, _ = setup(1091, 1, 7, 1061)
        op = Ops(1091)
        positive = (29, 784)
        self.assertEqual(score(op, bf, positive), 911)
        self.assertTrue(direct_moment(Ops(1091), bf, positive)[1])
        self.assertEqual(score(Ops(1091), bf, (74, 287)), 226)
        self.assertEqual(score(Ops(1091), bf, (1035, 703)), 226)
        self.assertFalse(direct_moment(Ops(1091), bf, (74, 287))[1])
        self.assertTrue(direct_moment(Ops(1091), bf, (1035, 703))[1])
        self.assertNotIn(neg(base[0], 1091), [positive, (74, 287)])

    def test_isotropic_false_positive(self):
        _, bf, _ = setup(2203, 3, 9, 2113)
        q = (1040, 1141)
        self.assertEqual(score(Ops(2203), bf, q), 0)
        moment, zeros = direct_moment(Ops(2203), bf, q)
        self.assertEqual(moment, 0)
        self.assertEqual(zeros, [])

    def test_repeated_columns_are_excluded_from_population(self):
        base, bf, _ = setup(1091, 1, 7, 1061)
        repeated = bf[:6] + [bf[0]]
        q = neg(base[0], 1091)
        self.assertEqual(score(Ops(1091), repeated, q), 0)
        self.assertTrue(direct_moment(Ops(1091), repeated, q)[1])
        self.assertEqual(det(Ops(1091), [[1, 2], [0, 0]]), 0)
        self.assertEqual(det(Ops(1091), [[0, 1], [1, 0]]), 1090)

    def test_group_exceptional_branches(self):
        op = Ops(1091)
        P = (0, 213) if (213*213 - 7) % 1091 == 0 else setup(1091, 1, 7, 1061)[0][0]
        self.assertEqual(op.point_add(None, P, 1), P)
        self.assertEqual(op.point_add(P, neg(P, 1091), 1), None)
        self.assertEqual(op.point_add(P, P, 1), op.scalar(P, 2, 1))
        # The 2-torsion branch on the separately checked prime field F_101.
        torsion = Ops(101)
        self.assertEqual(torsion.point_add((0, 0), (0, 0), 1), None)
        self.assertEqual(torsion.sqrt(0), 0)


if __name__ == '__main__':
    unittest.main()
