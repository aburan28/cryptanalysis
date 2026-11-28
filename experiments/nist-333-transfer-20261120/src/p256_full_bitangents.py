#!/usr/bin/env python3
"""Exact P-256 28-bitangent construction and Frobenius/Hilbert-90 descent."""
from __future__ import annotations
import argparse, importlib.util, itertools, json, math, sys
from pathlib import Path

ROOT=Path(__file__).parents[1]
S=importlib.util.spec_from_file_location("finite_field_theta",ROOT/"src"/"finite_field_theta.py")
ft=importlib.util.module_from_spec(S); sys.modules["finite_field_theta"]=ft; S.loader.exec_module(ft)

def badd(a,b):
 o=dict(a)
 for m,c in b.items():
  o[m]=o.get(m,0)+c
  if not o[m]: del o[m]
 return o
def bscale(a,c): return {m:c*v for m,v in a.items() if c*v}
def bmul(a,b):
 o={}
 for (i,j),x in a.items():
  for (k,l),y in b.items(): o[(i+k,j+l)]=o.get((i+k,j+l),0)+x*y
 return {m:c for m,c in o.items() if c}

def square_equations(q,F):
 # coefficients of F(x,y,-a*x-b*y), indexed by y-degree
 C=[{} for _ in range(5)]
 for (i,j,k),c in q.items():
  for t in range(k+1):
   m=(t,k-t); d=j+k-t
   C[d][m]=C[d].get(m,F.zero)+c*((-1)**k)*math.comb(k,t)
 A,B,Cc,D,E=C; T=badd(bscale(bmul(A,Cc),4),bscale(bmul(B,B),-1))
 return badd(bmul(B,T),bscale(bmul(bmul(A,A),D),-8)), badd(bmul(T,T),bscale(bmul(bmul(bmul(A,A),A),E),-64))

def by_b(p,F):
 d=max(j for i,j in p); out=[[F.zero] for _ in range(d+1)]
 for (i,j),c in p.items():
  out[j]+=[F.zero]*max(0,i+1-len(out[j])); out[j][i]+=c
 return [ft.univariate_trim(x) for x in out]
def det(M,F):
 n=len(M); st={0:[F.one]}
 for r in range(n):
  ns={}
  for mask,v in st.items():
   for c in range(n):
    if mask>>c&1 or not M[r][c]: continue
    t=ft.univariate_mul(v,M[r][c])
    if (mask>>(c+1)).bit_count()%2:t=[-x for x in t]
    nm=mask|1<<c; ns[nm]=ft.univariate_add(ns.get(nm,[]),t)
  st=ns
 return ft.univariate_trim(st[(1<<n)-1])
def resultant(f,g,F):
 f,g=by_b(f,F),by_b(g,F); m,n=len(f)-1,len(g)-1; N=m+n; cols=[]
 for s in range(n): cols.append([[]]*s+f+[[]]*(N-s-len(f)))
 for s in range(m): cols.append([[]]*s+g+[[]]*(N-s-len(g)))
 return det([[cols[c][r] for c in range(N)] for r in range(N)],F)

_FC={}
def roots(p,F):
 import flint
 key=id(F)
 if key not in _FC:
  Z=flint.fmpz_mod_poly_ctx(F.p); K=flint.fq_default_ctx(modulus=Z(list(F.modulus)),var="z",fq_type="FQ",check_prime=False,check_modulus=False)
  _FC[key]=(K,flint.fq_default_poly_ctx(K))
 K,R=_FC[key]; P=R([K(list(c.coeffs)) for c in p]); out=[]
 for r,_ in P.roots():
  v=[int(x) for x in r.to_list()]; out.append(F.e(v+[0]*(F.degree-len(v))))
 return out
def eval_first(p,a,F):
 d=max(j for i,j in p); out=[F.zero]*(d+1)
 for (i,j),c in p.items(): out[j]+=c*a**i
 return ft.univariate_trim(out)
def normline(l,F):
 for c in reversed(l):
  if c:
   z=c.inverse(); return tuple(x*z for x in l)
 raise ValueError

def load():
 ext=ft.nist.build_p256()["basis_points"][0][0].ctx; F=ext.base
 a=json.loads((ROOT/"artifacts"/"p256_finite_field_theta.json").read_text())
 def v(x):
  if isinstance(x,dict):
   assert not any(int(y,16) for y in x["b"]); x=x["a"]
  return F.e([int(y,16) for y in x])
 q={tuple(r["exponents_xyz"]):v(r["coefficient"]) for r in a["quartic"]}
 ar=[normline(tuple(v(x) for x in l),F) for l in a["aronhold_lines"]]
 return F,q,ar

def affine_lines(q,F):
 f,g=square_equations(q,F); R=resultant(f,g,F); out=set(); aa=roots(R,F)
 for a in aa:
  h=ft.univariate_gcd(eval_first(f,a,F),eval_first(g,a,F))
  for b in roots(h,F):
   l=normline((a,b,F.one),F)
   if ft.line_is_bitangent(q,l,F): out.add(l)
 return out,{"resultant_degree":len(R)-1,"distinct_resultant_roots_in_f_p3":len(aa)}
def infinite_lines(q,F):
 out=set(); x=(F.one,F.zero,F.zero)
 if ft.line_is_bitangent(q,x,F):out.add(x)
 # F(s,-a*s,t): binary coefficient by t-degree, polynomial in a
 C=[[] for _ in range(5)]
 for (i,j,k),c in q.items():
  if len(C[k])<=j:C[k]+=[F.zero]*(j+1-len(C[k]))
  C[k][j]+=c*((-1)**j)
 A,B,Cc,D,E=C; T=ft.univariate_add([4*x for x in ft.univariate_mul(A,Cc)],[-x for x in ft.univariate_mul(B,B)])
 f=ft.univariate_add(ft.univariate_mul(B,T),[-8*x for x in ft.univariate_mul(ft.univariate_mul(A,A),D)])
 g=ft.univariate_add(ft.univariate_mul(T,T),[-64*x for x in ft.univariate_mul(ft.univariate_mul(ft.univariate_mul(A,A),A),E)])
 for a in roots(ft.univariate_gcd(f,g),F):
  l=normline((a,F.one,F.zero),F)
  if ft.line_is_bitangent(q,l,F):out.add(l)
 return out

def contact(q,l,F):
 a,b,c=l; z,o=F.zero,F.one
 if c: u,v=[o,z,-a/c],[z,o,-b/c]
 elif b:u,v=[o,-a/b,z],[z,z,o]
 else:u,v=[z,o,z],[z,z,o]
 for U,V in [(u,v),([x+y for x,y in zip(u,v)],v),(u,[x+y for x,y in zip(u,v)])]:
  r=ft.restricted_univariate(q,U,V,F)
  if len(r)!=5:continue
  d=[(i+1)*r[i+1] for i in range(4)]; h=ft.univariate_gcd(r,d)
  if len(h)==3:
   s=ft.univariate_mul(h,h); k=r[-1]/s[-1]
   if r==[k*x for x in s]:return U,V,h
 raise ArithmeticError
def rank(A):
 A=[r[:] for r in A]; rr=0
 for c in range(len(A[0])):
  p=next((i for i in range(rr,len(A)) if A[i][c]),None)
  if p is None:continue
  A[rr],A[p]=A[p],A[rr]; iv=A[rr][c].inverse(); A[rr]=[x*iv for x in A[rr]]
  for i in range(len(A)):
   if i!=rr and A[i][c]:
    s=A[i][c]; A[i]=[x-s*y for x,y in zip(A[i],A[rr])]
  rr+=1
 return rr
def syzygetic(q,ls,F):
 A=[]
 for n,l in enumerate(ls):
  u,v,h=contact(q,l,F); coords=[[v[i],u[i]] for i in range(3)]; pairs=((0,0),(1,1),(2,2),(0,1),(0,2),(1,2))
  cols=[]
  for i,j in pairs:
   w=ft.univariate_mul(coords[i],coords[j])+[F.zero]*3; cols.append(w[:3])
  for k in range(3):
   row=[cols[c][k] for c in range(6)]+[F.zero]*3; row[6+n]=-h[k]; A.append(row)
 return rank(A)<9
def xor(*xs):return tuple(sum(v)%2 for v in zip(*xs))
def parity(x):return sum(x[i]*x[i+3] for i in range(3))%2
def frobchar(x):
 t,b=x[:3],x[3:]; return xor(tuple(b)+tuple(t[i]^b[i] for i in range(3)),(0,0,0,1,1,1))
def labels(q,ls,ar,F):
 A=json.loads((ROOT/"artifacts"/"p256_aronhold_frobenius.json").read_text()); ac=[tuple(x) for x in A["aronhold_characteristics"]]; out=dict(zip(ar,ac)); pairs=list(itertools.combinations(range(7),2)); theory={}
 for c in {xor(ac[i],ac[j]) for i,j in pairs}:
  theory[tuple(parity(xor(c,ac[i],ac[j]))==1 for i,j in pairs)]=c
 for l in set(ls)-set(ar): out[l]=theory[tuple(syzygetic(q,(l,ar[i],ar[j]),F) for i,j in pairs)]
 assert len(out)==len(set(out.values()))==28
 assert all(not syzygetic(q,[ar[i] for i in t],F) for t in itertools.combinations(range(7),3))
 return out

def mm(A,B,F):return [[sum((A[i][k]*B[k][j] for k in range(3)),F.zero) for j in range(3)] for i in range(3)]
def mf(A,p):return [[x**p for x in r] for r in A]
def det3(A):return A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])-A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])+A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0])
def lmat(l,M,F):return normline(tuple(sum((l[i]*M[i][j] for i in range(3)),F.zero) for j in range(3)),F)
def sub(q,M,F):
 forms=[{(1,0,0):M[i][0],(0,1,0):M[i][1],(0,0,1):M[i][2]} for i in range(3)]; out={}
 for m,c in q.items():
  t={(0,0,0):c}
  for i,e in enumerate(m):
   for _ in range(e):t=ft.poly_mul(t,forms[i])
  out=ft.poly_add(out,t)
 return out
def prop(a,b,F):
 S=set(a)|set(b); m=next(x for x in S if b.get(x,F.zero)); k=a.get(m,F.zero)/b[m]
 return k,all(a.get(x,F.zero)==k*b.get(x,F.zero) for x in S)
def mj(A):return [[x.as_json() for x in r] for r in A]
def matrix_inverse(A,F):
 cols=[ft.solve_linear([r[:] for r in A],[F.e(int(i==j)) for i in range(3)]) for j in range(3)]
 return [[cols[j][i] for j in range(3)] for i in range(3)]

def descent(q,L,ar,F):
 p=F.p; by={c:l for l,c in L.items()}
 def target(c):return normline(tuple(x**p for x in by[frobchar(c)]),F)
 T=[target(L[l]) for l in ar[:4]]; c=ft.solve_linear([[T[j][i] for j in range(3)] for i in range(3)],list(T[3])); M=[[c[i]*x for x in T[i]] for i in range(3)]
 assert all(lmat(l,M,F)==target(ch) for l,ch in L.items())
 sc,ok=prop(sub(q,M,F),{m:x**p for m,x in q.items()},F); assert ok
 C=mm(mm(M,mf(M,p),F),mf(M,p*p),F); lam=C[0][0]; assert all(C[i][j]==(lam if i==j else F.zero) for i in range(3) for j in range(3))
 targetn=pow(lam.coeffs[0],-1,p); e=pow(3,-1,(p-1)//3); scale=F.e(pow(targetn,e,p)); N=[[scale*x for x in r] for r in M]
 assert mm(mm(N,mf(N,p),F),mf(N,p*p),F)==[[F.e(int(i==j)) for j in range(3)] for i in range(3)]
 I=[[F.e(int(i==j)) for j in range(3)] for i in range(3)]; B=[[I[i][j]+N[i][j]+mm(N,mf(N,p),F)[i][j] for j in range(3)] for i in range(3)]
 assert det3(B) and B==mm(N,mf(B,p),F)
 G=sub(q,B,F); pivot=sorted(G,reverse=True)[0]; z=G[pivot].inverse(); G={m:x*z for m,x in G.items()}; assert all(x**p==x for x in G.values())
 back=sub(G,matrix_inverse(B,F),F); _,rt=prop(back,q,F); assert rt
 # smoothness by three affine charts
 sp=ft.nist.sympy; x,y,zv=sp.symbols('x y z'); P=sum(v.coeffs[0]*x**m[0]*y**m[1]*zv**m[2] for m,v in G.items()); der=[sp.diff(P,t) for t in (x,y,zv)]; charts={}
 for t in (x,y,zv):
  rem=[u for u in (x,y,zv) if u!=t]; gb=sp.groebner([d.subs(t,1) for d in der],*rem,modulus=p,method='f5b'); charts[str(t)]=len(gb.polys)==1 and gb.polys[0].as_expr()==1
 assert all(charts.values())
 return {"orientation":"M maps C^(p) to C; pullback sends L_r to Frob(L_Frob(r))","matrix":mj(M),"all_28_labeled_line_correspondences":True,"quartic_pullback_proportional":True,"quartic_pullback_scalar":sc.as_json(),"projective_cocycle_scalar_identity":True,"projective_cocycle_scalar":lam.as_json(),"hilbert_90_descent":{"normalized_gl_cocycle":mj(N),"projective_to_gl_scaling":scale.as_json(),"hilbert_90_matrix":mj(B),"hilbert_90_equation_verified":True,"descent_matrix_invertible":True,"normalized_coefficients_fixed_by_frobenius":True,"exact_coordinate_round_trip_verified":True,"smoothness_chart_groebner_bases_are_units":charts,"projectively_smooth_over_algebraic_closure":True,"base_field_quartic":[{"exponents_xyz":list(m),"coefficient":hex(v.coeffs[0])} for m,v in sorted(G.items(),reverse=True)]}}

def build_certificate():
 F,q,ar=load(); a,el=affine_lines(q,F); inf=infinite_lines(q,F); ls=sorted(a|inf,key=lambda l:tuple(x.coeffs for x in l)); L=labels(q,ls,ar,F); D=descent(q,L,ar,F)
 return {"format":"p256-full-bitangent-certificate-v1","field":"F_(p^3)","method":"exact binary-quartic square equations, Sylvester elimination, and finite-field factorization","elimination":el,"affine_line_count":len(a),"infinite_line_count":len(inf),"distinct_projective_line_count":len(ls),"all_lines_independently_verify_as_bitangents":all(ft.line_is_bitangent(q,l,F) for l in ls),"all_28_theta_characteristics_assigned":len(L)==28,"label_method":"contact-conic syzygy fingerprints against the known Aronhold system","frobenius_descent":D,"lines":[{"characteristic":list(L[l]),"coefficients":[x.as_json() for x in l]} for l in ls],"scope":"line/descent certificate; no signed divisor map or DLP reduction is implied"}
def main():
 ap=argparse.ArgumentParser();ap.add_argument("--out",type=Path);a=ap.parse_args(); s=json.dumps(build_certificate(),indent=2,sort_keys=True)+"\n"
 if a.out:a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(s)
 else:print(s,end="")
if __name__=="__main__":main()
