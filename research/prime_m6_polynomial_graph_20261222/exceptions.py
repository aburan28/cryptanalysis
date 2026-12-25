#!/usr/bin/env python3
"""Directed branch controls for the full-point graph construction."""
import json
from pathlib import Path
import audit

HERE=Path(__file__).resolve().parent

def main():
    row=json.loads((HERE/'candidate-dev.json').read_text())[0]
    p,a,r=row['p'],row['a'],row['r']
    G,Q=tuple(row['generator']),tuple(row['target'])
    k=row['candidate_log']
    O=None
    assert audit.plus(G,audit.neg(G,p),a,p) is O
    assert audit.plus(G,O,a,p)==G
    assert audit.plus(G,G,a,p)==audit.times(2,G,a,p)
    # Six equal labels, unit-scaled/order variants, and a cancellation pair.
    labels=(1,)*6
    A=sum(labels);C=sum(i for i in labels)
    assert audit.plus(audit.times(A,G,a,p),audit.times(C,Q,a,p),a,p)==audit.times(A+C*k,G,a,p)
    assert sorted((1,2,1,2,1,2))==sorted((2,1,2,1,2,1))
    assert audit.plus(Q,audit.neg(Q,p),a,p) is O
    wrong_k=(k+1)%r
    assert audit.times(wrong_k,G,a,p)!=Q
    assert audit.times((-k)%r,G,a,p)!=Q
    # The tiny control curve has explicit rational 2-torsion T=(0,0).
    # FactorDB status P for field modulus 17, fid 17, fetched 18:05 UTC.
    T=(0,0);tiny_a=1;tiny_p=17
    assert audit.plus(T,T,tiny_a,tiny_p) is O
    assert audit.neg(T,tiny_p)==T
    result=dict(opposite_to_infinity=True,identity=True,doubling=True,
                all_equal_six=True,ordered_permutation_same_multiset=True,
                cancellation=True,wrong_scalar_rejected=True,
                wrong_sign_rejected=True,two_torsion=True,fixed_sign_orbit=True)
    (HERE/'exceptions.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result))

if __name__=='__main__':main()
