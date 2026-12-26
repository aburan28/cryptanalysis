"""Directed correctness controls for the toy doubling-orbit screen."""
import unittest
from unittest.mock import patch
from screen import O, Ops, base_setup, count_points, select_target, support, trial


class DoublingOrbitControls(unittest.TestCase):
    def test_curve_order_generator_and_base(self):
        p,a,b,r=1031,2,2,971
        self.assertEqual(count_points(p,a,b),r)
        G,base,_,_,_=base_setup(p,a,b,r)
        self.assertEqual(Ops(p).scalar(G,r,a),O)
        self.assertEqual(len(base),round(r**(1/3)))
        self.assertEqual(len(set(base.values())),len(base))
        Q,_,_=select_target(p,a,b,base)
        self.assertNotIn(Q,base)

    def test_inverse_infinity_and_two_torsion(self):
        op=Ops(5)
        P=(0,0)
        self.assertIsNone(op.point_add(P,P,1))
        self.assertEqual(op.point_add(O,P,1),P)
        Q=(2,1)
        self.assertIsNone(op.point_add(Q,(2,4),1))

    def test_hit_wrong_sign_and_later_orbit_hit(self):
        p,a,r=1031,2,971
        G,_,_,_,_=base_setup(p,a,2,r)
        Q=Ops(p).scalar(G,2,a)
        neg_Q=(Q[0],(-Q[1])%p)
        miss=trial(Ops(p),Ops(r),G,Q,a,r,{neg_Q:r-2},1,0,1)
        self.assertFalse(miss['hit'])
        direct=trial(Ops(p),Ops(r),G,Q,a,r,{Q:2},1,0,1)
        self.assertTrue(direct['hit'])
        self.assertEqual((direct['log'],direct['j']),(2,0))
        later=trial(Ops(p),Ops(r),G,Q,a,r,{Ops(p).scalar(G,4,a):4},2,0,1)
        self.assertEqual((later['log'],later['j']),(2,1))

    def test_zero_coefficient_refused(self):
        p,a,r=1031,2,971
        G,base,_,_,_=base_setup(p,a,2,r)
        Q=Ops(p).scalar(G,2,a)
        with self.assertRaises(AssertionError):
            trial(Ops(p),Ops(r),G,Q,a,r,base,2,0,0)

    def test_repeated_base_scalar_and_coincident_target_rejected(self):
        class FixedDraws:
            def __init__(self): self.values=iter((0,1,1,2,3,4,5,6,7,8,9,10))
            def randrange(self,n): return next(self.values)
        with patch('screen.random.Random',return_value=FixedDraws()):
            _,base,_,_,rejected=base_setup(1031,2,2,971)
        self.assertEqual(rejected,2)
        Q0,_,_=select_target(1031,2,2,{})
        Q1,_,rejected_target=select_target(1031,2,2,{Q0:1})
        self.assertNotEqual(Q0,Q1)
        self.assertGreaterEqual(rejected_target,1)

    def test_forced_hash_collision_keeps_full_point_identity(self):
        class CollidingPoint(tuple):
            def __hash__(self): return 7
        class CollisionMapping:
            def __init__(self,entries):
                self.data={CollidingPoint(P):s for P,s in entries}
            def __contains__(self,P): return CollidingPoint(P) in self.data
            def __getitem__(self,P): return self.data[CollidingPoint(P)]
        p,a,r=1031,2,971
        G,_,_,_,_=base_setup(p,a,2,r)
        Q=Ops(p).scalar(G,2,a)
        neg_Q=(Q[0],(-Q[1])%p)
        mapping=CollisionMapping(((Q,2),(neg_Q,r-2)))
        self.assertEqual(len(mapping.data),2)
        self.assertEqual(trial(Ops(p),Ops(r),G,Q,a,r,mapping,1,0,1)['log'],2)
        self.assertEqual(mapping[neg_Q],r-2)

    def test_exact_support_by_full_group_enumeration(self):
        p,a,r=1031,2,971
        G,base,_,_,_=base_setup(p,a,2,r)
        for t in (1,4,16):
            hits=0
            for s in range(r):
                S=Ops(p).scalar(G,s,a)
                for j in range(t):
                    if S is O or S in base:
                        hits+=1
                        break
                    S=Ops(p).point_add(S,S,a)
            self.assertEqual(hits,support(base,r,t))
            self.assertLessEqual(hits,1+t*len(base))

    def test_sqrt_tonelli_and_nonsquare(self):
        op=Ops(2029)
        for y in (0,1,2,11,71):
            root=op.sqrt(y*y%2029)
            self.assertIsNotNone(root)
            self.assertEqual(root*root%2029,y*y%2029)
        self.assertIsNone(op.sqrt(next(x for x in range(2,2029) if pow(x,1014,2029)==2028)))


if __name__=='__main__':
    unittest.main()
