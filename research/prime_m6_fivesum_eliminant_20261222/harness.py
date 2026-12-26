#!/usr/bin/env python3
"""Count exact five-sum support and one-pin relation yield; no DLP solver."""
import itertools,json,math,resource

PANEL=[(4099,3368,1303,4073,20),(65519,35217,65113,65831,24),
       (131071,35095,108302,131009,28),(524287,45093,323012,524497,30)]

class Field:
 def __init__(self,p):self.p=p;self.m=self.s=self.a=self.i=self.leg=self.sqrt=self.ga=0
 def add(self,x,y):self.a+=1;return (x+y)%self.p
 def sub(self,x,y):self.a+=1;return (x-y)%self.p
 def mul(self,x,y):self.m+=1;return x*y%self.p
 def sqr(self,x):self.s+=1;return x*x%self.p
 def power(self,x,e):
  z=1
  while e:
   if e&1:z=self.mul(z,x)
   e//=2
   if e:x=self.sqr(x)
  return z
 def inv(self,x):
  assert x%self.p;self.i+=1
  return self.power(x,self.p-2)
 def row(self):return dict(m=self.m,s=self.s,a=self.a,i=self.i,leg=self.leg,sqrt=self.sqrt,ga=self.ga)

def point_at_x(p,a,b,x,F):
 x2=F.sqr(x);v=F.add(F.add(F.mul(x2,x),F.mul(a,x)),b)
 if v==0:return (x,0)
 F.leg+=1
 if F.power(v,(p-1)//2)!=1:return None
 F.sqrt+=1;y=F.power(v,(p+1)//4)
 assert F.sqr(y)==v
 return (x,y if y%2==0 else p-y)

def neg(P,p):return None if P is None else (P[0],(-P[1])%p)

def add(P,Q,p,a,F):
 F.ga+=1
 if P is None:return Q
 if Q is None:return P
 x,y=P;u,v=Q
 if x==u and (y+v)%p==0:return None
 if x==u:t=F.mul(F.add(F.mul(3,F.sqr(x)),a),F.inv(F.mul(2,y)))
 else:t=F.mul(F.sub(v,y),F.inv(F.sub(u,x)))
 X=F.sub(F.sub(F.sqr(t),x),u)
 return (X,F.sub(F.mul(t,F.sub(x,X)),y))

def scalar(k,P,p,a,F):
 S=None
 while k:
  if k&1:S=add(S,P,p,a,F)
  k//=2
  if k:P=add(P,P,p,a,F)
 return S

def exceptional_controls():
 F=Field(5);T=(0,0)
 assert add(None,T,5,1,F)==T and add(T,None,5,1,F)==T
 assert add(T,T,5,1,F) is None
 assert len(set((1,1,1,1,1)))!=5
 return F.row()

def run(p,a,b,r,N):
 base_scan=Field(p);pts=[];rejected=0
 for x in range(p//3):
  if len(pts)==N+1:break
  P=point_at_x(p,a,b,x,base_scan)
  if P is None:rejected+=1
  else:pts.append(P)
 assert len(pts)==N+1
 G,base=pts[0],pts[1:]
 order_ops=Field(p);assert scalar(r,G,p,a,order_ops) is None
 assert len({P[0] for P in base})==N
 target_scan=Field(p);Q=None;target_rejected=0
 for x in range(p//2,p):
  Q=point_at_x(p,a,b,x,target_scan)
  if Q is not None:break
  target_rejected+=1
 assert Q not in base and neg(Q,p) not in base
 allmask=(1<<N)-1
 source_mask={};source_count={};enumeration=Field(p);subsets=0;zero_subsets=0
 for ids in itertools.combinations(range(N),5):
  S=None;used=0
  for j in ids:S=add(S,base[j],p,a,enumeration);used|=1<<j
  source_mask[S]=source_mask.get(S,0)|(allmask^used)
  source_count[S]=source_count.get(S,0)+1
  subsets+=1
  if S is None:zero_subsets+=1
 assert subsets==math.comb(N,5)
 xkeys={P[0] for P in source_mask if P is not None}
 finite_full=sum(P is not None for P in source_mask)
 sign_false_points=2*len(xkeys)-finite_full
 assert sign_false_points>=0
 excluded={None,*base};eligible_counts=[];full_per_pin=[];x_per_pin=[];excluded_hits=[]
 exclusions=Field(p)
 for j,P in enumerate(base):
  bit=1<<j
  valid={S for S,mask in source_mask.items() if mask&bit}
  valid_x={S[0] for S in valid if S is not None}
  full_per_pin.append(len(valid));x_per_pin.append(len(valid_x))
  bad=0
  for X in excluded:
   residual=add(X,neg(P,p),p,a,exclusions)
   if residual in valid:bad+=1
  excluded_hits.append(bad);eligible_counts.append(len(valid)-bad)
 natural_num=sum(eligible_counts);natural_den=N*r
 assert 0<natural_num<=natural_den
 # A fixed coordinate-only target checks the actual table lookup path.
 query=Field(p);residual=add(Q,neg(base[0],p),p,a,query)
 x_hit=(residual is None and None in source_mask) or (residual is not None and residual[0] in xkeys)
 full_hit=residual in source_mask and bool(source_mask.get(residual,0)&1)
 assert not full_hit or x_hit
 # Verify one full-point witness where available; this is correctness only.
 verified=0;verification=Field(p)
 if full_hit:
  for ids in itertools.combinations(range(1,N),5):
   S=None
   for j in ids:S=add(S,base[j],p,a,verification)
   if S==residual:
    assert add(S,base[0],p,a,verification)==Q
    verified=1;break
 # x-only lookup must not be promoted to a full-point relation.
 wrong_sign_exists=any(P is not None and neg(P,p) not in source_mask for P in source_mask)
 assert wrong_sign_exists
 degree=len(xkeys)
 out=dict(p=p,r=r,n=N,subsets=subsets,distinct_full=len(source_mask),
          distinct_x=degree,zero_subsets=zero_subsets,max_multiplicity=max(source_count.values()),
          sign_false_points=sign_false_points,x_prefilter_probability=(2*degree+int(None in source_mask))/r,
          full_source_probability=len(source_mask)/r,per_pin_full=full_per_pin,
          per_pin_x=x_per_pin,per_pin_excluded=excluded_hits,
          per_pin_eligible=eligible_counts,p_rel_num=natural_num,p_rel_den=natural_den,
          p_rel=natural_num/natural_den,optimistic_n_trials=N*natural_den/natural_num,
          materialized_degree_lower_bound=degree,materialized_fp_coefficients=degree+1,
          one_op_materialized_lower_bound=degree+N*natural_den/natural_num,
          one_op_over_sqrt_r=(degree+N*natural_den/natural_num)/math.sqrt(r),
          fixed_q=Q,fixed_pin=base[0],fixed_x_hit=x_hit,fixed_full_hit=full_hit,
          fixed_verified=verified,base_scan_ops=base_scan.row(),base_rejections=rejected,
          target_scan_ops=target_scan.row(),target_rejections=target_rejected,
          order_ops=order_ops.row(),enumeration_ops=enumeration.row(),
          exclusion_ops=exclusions.row(),query_ops=query.row(),verification_ops=verification.row(),
          exceptional_ops=exceptional_controls(),peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
 print(json.dumps(out,sort_keys=True))

def main():
 for row in PANEL:run(*row)
if __name__=='__main__':main()
