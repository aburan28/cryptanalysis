"""Independent Sage replay of five-sum support and one-pin full-group yield."""
import json,math
from itertools import combinations
from sage.all import GF,EllipticCurve

PANEL=[(4099,3368,1303,4073,20),(65519,35217,65113,65831,24),
       (131071,35095,108302,131009,28),(524287,45093,323012,524497,30)]
for p,a,b,r,N in PANEL:
 F=GF(p);E=EllipticCurve(F,[a,b]);O=E(0)
 assert E.cardinality()==r
 found=[];rejected=0
 for xx in range(p//3):
  if len(found)==N+1:break
  v=F(xx)**3+F(a)*F(xx)+F(b)
  if not v.is_square():rejected+=1;continue
  yy=v.sqrt()
  if int(yy)%2:yy=-yy
  found.append(E(F(xx),yy))
 assert len(found)==N+1 and r*found[0]==O
 base=found[1:];assert len({int(P[0]) for P in base})==N
 Q=None
 for xx in range(p//2,p):
  v=F(xx)**3+F(a)*F(xx)+F(b)
  if not v.is_square():continue
  yy=v.sqrt()
  if int(yy)%2:yy=-yy
  Q=E(F(xx),yy);break
 assert Q is not None and Q not in base and -Q not in base
 allmask=(1<<N)-1;source_mask={};counts={};zero=0
 for ids in combinations(range(N),5):
  S=sum((base[j] for j in ids),O)
  mask=allmask^sum(1<<j for j in ids)
  source_mask[S]=source_mask.get(S,0)|mask
  counts[S]=counts.get(S,0)+1
  if S==O:zero+=1
 xkeys={int(S[0]) for S in source_mask if S!=O}
 excluded={O}|set(base)
 eligible=[];full=[];xper=[];badper=[]
 for j,P in enumerate(base):
  valid={S for S,mask in source_mask.items() if mask&(1<<j)}
  bad=sum((X-P) in valid for X in excluded)
  full.append(len(valid));xper.append(len({int(S[0]) for S in valid if S!=O}))
  badper.append(bad);eligible.append(len(valid)-bad)
 out=dict(p=p,r=r,n=N,subsets=math.comb(N,5),distinct_full=len(source_mask),
          distinct_x=len(xkeys),zero_subsets=zero,max_multiplicity=max(counts.values()),
          sign_false_points=2*len(xkeys)-sum(S!=O for S in source_mask),
          per_pin_full=full,per_pin_x=xper,per_pin_excluded=badper,
          per_pin_eligible=eligible,p_rel_num=sum(eligible),p_rel_den=N*r,
          fixed_q=[int(Q[0]),int(Q[1])])
 print(json.dumps(out,sort_keys=True))
