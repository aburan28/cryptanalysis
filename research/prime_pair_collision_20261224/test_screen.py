"""Directed exceptional controls for full-point collision tables."""
import unittest
from screen import Ops,base_build,neg,query3,query4,support,tables,targets

class CollisionControls(unittest.TestCase):
    def test_infinity_inverse_and_two_torsion(self):
        op=Ops(5003);P=(0,0);Q=(1,1)
        self.assertEqual(op.add(None,Q,1),Q)
        self.assertEqual(op.add(Q,None,1),Q)
        self.assertIsNone(op.add(P,P,1))
        self.assertIsNone(op.add(Q,neg(Q,5003),1))
        base,_=base_build(5003,3,343,5011)
        R=base[0]
        self.assertEqual(op.add(R,R,3),op.scalar(R,2,3))

    def test_root_recovery_and_counts(self):
        for p in (5003,10009):
            op=Ops(p);y=op.sqrt(4)
            self.assertIn(y,(2,p-2))
            self.assertGreater(op.c['root_calls'],0)
            self.assertEqual(op.fp(),op.c['A']+op.c['M']+op.c['S'])

    def test_duplicate_overlap_and_wrong_map(self):
        p,a=5003,3;op=Ops(p)
        base,_=base_build(p,a,343,5011)
        pair=(0,1,op.add(base[0],base[1],a))
        four=op.add(op.add(base[2],base[3],a),op.add(base[4],base[5],a),a)
        Q=op.add(pair[2],four,a)
        w,_,_,over,matches=query4(p,a,Q,[pair],{four:[(0,2,3,4),(2,3,4,5),(2,3,4,5)]})
        self.assertEqual(w,(0,1,2,3,4,5))
        self.assertEqual((over,matches),(1,3))
        w,_,_,over,matches=query4(p,a,Q,[pair],{four:[(0,2,3,4)]})
        self.assertIsNone(w);self.assertEqual((over,matches),(1,1))
        w,_,_,over,matches=query4(p,a,Q,[pair],{four:[(2,2,3,4)]})
        self.assertIsNone(w);self.assertEqual((over,matches),(1,1))
        w,*_=query4(p,a,Q,[pair],{neg(four,p):[(2,3,4,5)]})
        self.assertIsNone(w)

    def test_all_equal_triple_and_coincident_targets(self):
        p,a,b,r=5003,3,343,5011
        base,_=base_build(p,a,b,r)
        q,meta=targets(p,a,b,base,256)
        self.assertEqual(len(q),len(set(q)))
        self.assertTrue(set(q).isdisjoint(set(base)|{neg(P,p) for P in base}))
        op=Ops(p);Q=op.add(base[0],base[1],a)
        w,_,_,over,matches=query3(p,a,Q,{Q:[(0,0,0)]},[((1,2,3),None)])
        self.assertIsNone(w)
        self.assertGreaterEqual(over,0)
        self.assertGreaterEqual(matches,0)

    def test_full_point_wrong_sign(self):
        p,a,b,r=5003,3,343,5011
        base,_=base_build(p,a,b,r)
        pairs,four,_,_,_=tables(p,a,base)
        exact,_=support(p,a,base)
        Q=next(Q for Q in exact if Q and neg(Q,p) not in exact)
        self.assertIsNotNone(query4(p,a,Q,pairs,four)[0])
        self.assertIsNone(query4(p,a,neg(Q,p),pairs,four)[0])

if __name__=='__main__':unittest.main()
