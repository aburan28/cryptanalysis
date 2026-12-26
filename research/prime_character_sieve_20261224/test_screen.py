"""Directed exceptional controls for the character sieve and match fallback."""
import unittest

from screen import (Ops, character, eligible_points, exact_support, neg, rhs, setup,
                    triple_match, triple_table)


class CharacterControls(unittest.TestCase):
    def test_zero_nonresidue_and_rejected_root(self):
        op = Ops(10009)
        self.assertEqual(character(op, 0), 0)
        self.assertIsNotNone(op.sqrt(rhs(op, 0, 5, 8)))
        self.assertEqual(character(Ops(1201), 11), -1)
        self.assertIsNone(Ops(1201).sqrt(13))

    def test_full_point_sign_and_group_branches(self):
        p, a, b, r = 1201, 4, 13, 1213
        base, _ = setup(p, a, b, r)
        support = exact_support(p, a, base)
        Q = (468, 186)
        self.assertIn(Q, support)
        self.assertNotIn(neg(Q, p), support)
        self.assertEqual(character(Ops(p), Q[0]), character(Ops(p), neg(Q, p)[0]))
        op = Ops(p)
        self.assertEqual(op.point_add(None, base[0], a), base[0])
        self.assertIsNone(op.point_add(base[0], neg(base[0], p), a))
        self.assertEqual(op.point_add(base[0], base[0], a), op.scalar(base[0], 2, a))

    def test_overlap_rejection_and_verified_match(self):
        p, a, b, r = 1201, 4, 13, 1213
        base, _ = setup(p, a, b, r)
        op = Ops(p)
        triples, table = triple_table(op, base, a)
        first = triples[0][1]
        overlap_target = op.point_add(first, first, a)
        _, overlap = triple_match(op, base, a, overlap_target, triples, table)
        self.assertGreaterEqual(overlap, 1)
        Q = (330, 871)
        witness, _ = triple_match(op, base, a, Q, triples, table)
        self.assertIsNotNone(witness)
        self.assertEqual(len(set(witness)), 6)
        self.assertEqual(character(Ops(p), Q[0]), -1)

    def test_two_torsion_separate_prime_field(self):
        # F_101 was checked as FactorDB fid 101, status P, 2026-12-24 UTC.
        op = Ops(101)
        self.assertIsNone(op.point_add((0, 0), (0, 0), 1))
        self.assertEqual(op.sqrt(0), 0)

    def test_coincident_base_targets_excluded(self):
        base, _ = setup(1201, 4, 13, 1213)
        eligible = set(eligible_points(1201, 4, 13, base))
        self.assertNotIn(base[0], eligible)
        self.assertNotIn(neg(base[0], 1201), eligible)


if __name__ == '__main__':
    unittest.main()
