"""Directed rational representation, collision, and group controls."""
import unittest

from screen import (IntOps, Ops, exact_support, lift_test, neg, setup,
                    unique_noninverse, witness_search)


class RationalHeightControls(unittest.TestCase):
    def test_integer_root_gcd_and_height(self):
        io=IntOps()
        self.assertEqual(io.fourth_root(4421),8)
        self.assertEqual(io.sqrt(81),9)
        self.assertEqual(io.sqrt(82),9)
        self.assertIsNone(io.sqrt(-1))
        self.assertEqual(io.gcd(15,7),1)
        self.assertEqual(io.gcd(14,7),7)
        self.assertGreater(io.c['root_iterations'],0)

    def test_nonintegral_lift_and_full_point_witness(self):
        p,a,b,r=4421,-13,4,4297
        base,powers,cost=setup(p,a,b,r)
        self.assertEqual((len(base),cost['target_n']),(9,9))
        self.assertTrue(any(v>1 for _,v,_ in cost['base_representations']))
        Q=(1083,26)
        lift,*_=lift_test(p,a,b,Q,powers,cost['D'],cost['U'],cost['W'])
        self.assertEqual(lift,(15,7,76))
        support=exact_support(p,a,base)
        Q2=next(Q for Q in support if Q is not None)
        witness,_=witness_search(Ops(p),base,a,Q2)
        self.assertEqual(len(set(witness)),6)

    def test_collision_inverse_and_infinity(self):
        p,a,b,r=4421,-13,4,4297
        base,_,_=setup(p,a,b,r)
        P=base[0]
        rows=[(0,2,0,15,76,P),(0,3,0,15,76,P),
              (0,4,0,15,76,neg(P,p))]
        chosen,_,collisions=unique_noninverse(rows,p,3)
        self.assertEqual(chosen,[P])
        self.assertEqual(collisions,2)
        op=Ops(p)
        self.assertEqual(op.point_add(None,P,a),P)
        self.assertIsNone(op.point_add(P,neg(P,p),a))

    def test_two_torsion_and_wrong_sign(self):
        # F_101 FactorDB fid 101 status P, fetched 2026-12-24 UTC.
        self.assertIsNone(Ops(101).point_add((0,0),(0,0),1))
        p,a,b,r=4421,-13,4,4297
        base,_,_=setup(p,a,b,r)
        support=exact_support(p,a,base)
        Q=next(Q for Q in support if Q and neg(Q,p) not in support)
        self.assertIn(Q,support)
        self.assertNotIn(neg(Q,p),support)


if __name__=='__main__':
    unittest.main()
