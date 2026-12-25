"""Directed full-point displacement and exceptional-branch controls."""
import unittest
from screen import (Ops,base_build,batch_inv,displacement_F,neg,pair_build,
                    query_displacement,residual_rank4,support,targets)

class DisplacementControls(unittest.TestCase):
    def setUp(self):
        self.p,self.a,self.b,self.r=5003,15,9,5011
        self.base,_=base_build(self.p,self.a,self.b,self.r)
        self.pairs,self.by_point,_=pair_build(self.p,self.a,self.base)

    def test_rank_four_identity_and_wrong_sign(self):
        op=Ops(self.p);A=self.base[0];C=self.base[1]
        inv=op.I(op.D(C[0],A[0]))
        Q=residual_rank4(op,A,C,inv,self.a,self.b)
        self.assertEqual(Q,op.add(A,C,self.a))
        F=displacement_F(op,A,C,self.a,self.b)
        self.assertEqual((A[0]-C[0])**2*Q[0]%self.p,F)
        self.assertNotEqual(Q,neg(Q,self.p))

    def test_batch_inverse_and_zero_fallback(self):
        op=Ops(self.p)
        inv=batch_inv(op,[2,3,5])
        self.assertEqual([(x*y)%self.p for x,y in zip([2,3,5],inv)],[1,1,1])
        self.assertEqual(op.c['I'],1)
        self.assertEqual(batch_inv(op,[]),[])

    def test_infinity_inverse_doubling_and_torsion(self):
        op=Ops(self.p);P=self.base[0]
        self.assertEqual(op.add(None,P,self.a),P)
        self.assertIsNone(op.add(P,neg(P,self.p),self.a))
        self.assertEqual(op.add(P,P,self.a),op.scalar(P,2,self.a))
        self.assertIsNone(Ops(self.p).add((0,0),(0,0),1))
        S0=self.pairs[0][1];S1=self.pairs[1][1]
        Q=op.add(S1,neg(S0,self.p),self.a)
        _,_,_,meta=query_displacement(self.p,self.a,self.b,Q,self.base,self.pairs,self.by_point)
        self.assertGreater(meta['exception'],0)

    def test_six_distinct_witness_and_signed_miss(self):
        exact,_=support(self.p,self.a,self.base)
        Q=next(Q for Q in exact if Q and neg(Q,self.p) not in exact)
        w,_,_,_=query_displacement(self.p,self.a,self.b,Q,self.base,self.pairs,self.by_point)
        self.assertEqual(len(set(w)),6)
        self.assertIsNone(query_displacement(self.p,self.a,self.b,neg(Q,self.p),self.base,self.pairs,self.by_point)[0])

    def test_multimap_and_coordinate_target_law(self):
        op=Ops(self.p)
        P,Q,R=self.base[:3]
        T=op.add(op.add(P,Q,self.a),neg(R,self.p),self.a)
        synthetic=[P,Q,R,T,self.base[4],self.base[5]]
        pairs,by_point,_=pair_build(self.p,self.a,synthetic)
        self.assertTrue(any(len(v)>1 for v in by_point.values()))
        qs,_=targets(self.p,self.a,self.b,self.base,128)
        self.assertEqual(len(qs),len(set(qs)))
        self.assertTrue(set(qs).isdisjoint(set(self.base)|{neg(P,self.p) for P in self.base}))

    def test_wrong_pair_map_fails_closed(self):
        op=Ops(self.p)
        lookup={I:(j,S) for j,(I,S) in enumerate(self.pairs)}
        S01=lookup[(0,1)][1];S23=lookup[(2,3)][1];S45=lookup[(4,5)][1]
        Q=op.add(op.add(S01,S23,self.a),S45,self.a)
        forged={S45:[lookup[(4,6)][0]]}
        with self.assertRaises(AssertionError):
            query_displacement(self.p,self.a,self.b,Q,self.base,self.pairs,forged)

if __name__=='__main__':unittest.main()
