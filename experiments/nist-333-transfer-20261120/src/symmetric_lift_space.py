#!/usr/bin/env python3
"""Exact rank-112 construction of Tian's eight symmetric lift functions."""
from __future__ import annotations
import argparse,itertools,json
from pathlib import Path
ROOT=Path(__file__).parents[1]
def add(a,b,p):
 o=dict(a)
 for m,c in b.items():
  o[m]=(o.get(m,0)+c)%p
  if not o[m]:del o[m]
 return o
def mul(a,b,p):
 o={}
 for (i,j),x in a.items():
  for (k,l),y in b.items():o[(i+k,j+l)]=(o.get((i+k,j+l),0)+x*y)%p
 return {m:c for m,c in o.items() if c}
def reduceq(a,q,p):
 lm=max(q);iv=pow(q[lm],-1,p);a=dict(a)
 while True:
  ds=[m for m in a if m[0]>=lm[0] and m[1]>=lm[1]]
  if not ds:return a
  m=max(ds);d=(m[0]-lm[0],m[1]-lm[1]);s=a[m]*iv%p;a=add(a,{(u[0]+d[0],u[1]+d[1]):-s*c%p for u,c in q.items()},p)
def basis(r,p):
 one={(0,0):1};x={(1,0):1};y={(0,1):1};w=add(x,{(0,1):-r%p},p);w=mul(w,w,p)
 return [one,x,mul(x,x,p),y,mul(y,y,p),mul(x,y,p),mul(w,x,p),mul(w,y,p)]
def columns(B,q,p):
 labs=[];out=[]
 for ids in itertools.combinations_with_replacement(range(8),3):
  c={}
  for z in itertools.permutations(ids):
   a=reduceq(mul(B[z[0]],B[z[1]],p),q,p);b=B[z[2]]
   for u,x in a.items():
    for v,y in b.items():c[u+v]=(c.get(u+v,0)+x*y)%p
  labs.append(ids);out.append({m:x for m,x in c.items() if x})
 return labs,out
def rref(A,p):
 A=[[x%p for x in r] for r in A];R=len(A);C=len(A[0]);pr=0;piv=[]
 for c in range(C):
  z=next((r for r in range(pr,R) if A[r][c]),None)
  if z is None:continue
  A[pr],A[z]=A[z],A[pr];iv=pow(A[pr][c],-1,p);A[pr]=[x*iv%p for x in A[pr]]
  for r in range(R):
   if r!=pr and A[r][c]:s=A[r][c];A[r]=[(x-s*y)%p for x,y in zip(A[r],A[pr])]
  piv.append(c);pr+=1
  if pr==R:break
 free=[c for c in range(C) if c not in piv];N=[]
 for f in free:
  v=[0]*C;v[f]=1
  for r,c in enumerate(piv):v[c]=-A[r][f]%p
  N.append(v)
 return piv,N
def load(label):
 if label=="P-224":
  c=json.loads((ROOT/"artifacts"/"p224_descended_quartic.json").read_text());a=json.loads((ROOT/"artifacts"/"p224_jacobian_prerequisites.json").read_text());p=int(c["field"]["p"]);Q={tuple(r["exponents_xyz"]):int(r["coefficient"])%p for r in c["terms"]};rs=[int(x["projective_xyz"][1]) for x in a["points"]]
 else:
  c=json.loads((ROOT/"artifacts"/"p256_full_bitangents.json").read_text());a=json.loads((ROOT/"artifacts"/"p256_jacobian_prerequisites.json").read_text());p=int(a["field_prime"],16);Q={tuple(r["exponents_xyz"]):int(r["coefficient"],16) for r in c["frobenius_descent"]["hilbert_90_descent"]["base_field_quartic"]};rs=[int(x["projective_xyz"][1],16) for x in a["points"]]
 return p,{(j,k):v for (i,j,k),v in Q.items()},rs
def curve(label):
 p,q,rs=load(label);B=basis(rs[1],p);labs,cols=columns(B,q,p);rows=sorted({m for c in cols for m in c});M=[[c.get(r,0) for c in cols] for r in rows];P,N=rref(M,p)
 def zero(v):
  o={}
  for s,c in zip(v,cols):
   for m,x in c.items():o[m]=(o.get(m,0)+s*x)%p
  return not any(o.values())
 return {"curve":label,"field_prime":hex(p),"coordinate_change":"(X,Y,Z)=(old_Y,old_Z,old_X); canonical bitangent Z=0","infinity_contacts_x_over_y":[hex(x) for x in rs],"riemann_roch_basis":["1","x","x^2","y","y^2","x*y","(x-r2*y)^2*x","(x-r2*y)^2*y"],"cubic_pole_cancellation":{"r2":hex(rs[1]),"u_and_v_numerators_divisible_by":"(X-r2*Y)^2","pole_bound_at_infinity_1_infinity_2":[6,4]},"symmetric_product_columns":len(labs),"diagonal_restriction_rows":len(rows),"diagonal_restriction_rank":len(P),"kernel_dimension":len(N),"all_kernel_vectors_vanish_on_pairwise_diagonal":all(zero(v) for v in N),"column_labels_zero_based_basis_indices":[list(x) for x in labs],"kernel_basis_sparse":[[{"column":i,"coefficient":hex(x)} for i,x in enumerate(v) if x] for v in N],"scope":"eight good symmetric functions; destination Weil-basis bridge remains open"}
def build_certificate():
 C={x:curve(x) for x in ("P-224","P-256")};return {"format":"nist-333-symmetric-lift-space-v1","method":"symbolic restriction of 120 symmetric triple products to a pairwise diagonal","curves":C,"all_rank_112":all(x["diagonal_restriction_rank"]==112 for x in C.values()),"all_kernel_dimension_8":all(x["kernel_dimension"]==8 for x in C.values()),"scope":"function-space gate only; no signed map"}
def main():
 a=argparse.ArgumentParser();a.add_argument("--out",type=Path);x=a.parse_args();s=json.dumps(build_certificate(),indent=2,sort_keys=True)+"\n";x.out.write_text(s) if x.out else print(s,end="")
if __name__=="__main__":main()
