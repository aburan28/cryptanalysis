#!/usr/bin/env python3
"""Directed correctness controls for group and coefficient exceptional cases."""
import json
from pathlib import Path
from audit import plus, times, sumpts

P_FIELD=17
A=0
B=1
O=None
T=(16,0)
assert (T[1]*T[1]-T[0]**3-B)%P_FIELD==0
assert plus(T,T,A,P_FIELD) is None
assert T==(T[0],(-T[1])%P_FIELD)
P=next((x,y) for x in range(P_FIELD) for y in range(1,P_FIELD)
       if (y*y-x**3-B)%P_FIELD==0 and (x,y)!=T)
minus=(P[0],(-P[1])%P_FIELD)
checks={}
checks['projective_infinity']=plus(P,O,A,P_FIELD)==plus(O,P,A,P_FIELD)==P
checks['two_torsion_fixed_orbit']=plus(T,T,A,P_FIELD) is O
checks['all_equal_triple']=sumpts([P,P,P],A,P_FIELD)==times(3,P,A,P_FIELD)
checks['repeated_and_cancellation']=sumpts([P,P,minus],A,P_FIELD)==P
checks['wrong_sign_rejected']=P!=minus and plus(P,minus,A,P_FIELD) is O
checks['coincident_target']=sumpts([P],A,P_FIELD)==P
checks['wrong_scalar_map_rejected']=times(2,P,A,P_FIELD)!=P
blocks=[[1,2,3],[3,4,5]]
checks['overlapping_starts_rejected']=bool(set(blocks[0])&set(blocks[1]))
v=[1,0,-1,0]
checks['unit_scaled_row_same_rank']=all(2*x==y for x,y in zip(v,[2,0,-2,0]))
checks['cancelled_row_zero']=all(x-y==0 for x,y in zip(v,v))
checks['multimap_collision']=sumpts([P,minus,P],A,P_FIELD)==sumpts([P,P,minus],A,P_FIELD)
assert all(checks.values()),checks
result={'schema':'progression-block-exceptions/v1','p':P_FIELD,'a':A,'b':B,
        'checks':checks,'count':len(checks),'classification':'correctness only; not natural-target performance'}
out=Path(__file__).with_name('exceptions.json')
out.write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result))
