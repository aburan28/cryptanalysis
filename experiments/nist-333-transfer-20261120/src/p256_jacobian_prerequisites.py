#!/usr/bin/env python3
"""Rational divisor-base data on the descended P-256 quartic."""
from __future__ import annotations
import argparse,importlib.util,json,sys
from pathlib import Path
ROOT=Path(__file__).parents[1]; S=importlib.util.spec_from_file_location("p256_full_bitangents",ROOT/"src"/"p256_full_bitangents.py"); fb=importlib.util.module_from_spec(S);sys.modules["p256_full_bitangents"]=fb;S.loader.exec_module(fb)
def evaluate(q,P,p):return sum(c*pow(P[0],m[0],p)*pow(P[1],m[1],p)*pow(P[2],m[2],p) for m,c in q.items())%p
def gradient(q,P,p):
 out=[]
 for k in range(3):
  z=0
  for m,c in q.items():
   if not m[k]:continue
   t=c*m[k]
   for i,e in enumerate(m):t*=pow(P[i],e-int(i==k),p)
   z+=t
  out.append(z%p)
 return tuple(out)
def build_certificate():
 F,_,_=fb.load();p=F.p; A=json.loads((ROOT/"artifacts"/"p256_full_bitangents.json").read_text()); v=lambda x:F.e([int(y,16) for y in x]); lines={tuple(r["characteristic"]):tuple(v(x) for x in r["coefficients"]) for r in A["lines"]}; fixed=[c for c in lines if fb.frobchar(c)==c]; assert fixed==[(1,1,1,1,1,1)]
 B=[[v(x) for x in r] for r in A["frobenius_descent"]["hilbert_90_descent"]["hilbert_90_matrix"]]; l=fb.lmat(lines[fixed[0]],B,F);assert l==(F.one,F.zero,F.zero)
 rows=A["frobenius_descent"]["hilbert_90_descent"]["base_field_quartic"]; qi={tuple(r["exponents_xyz"]):int(r["coefficient"],16) for r in rows}; K=fb.ft.nist.FFContext(p,[0,1]);q={m:K.e(c) for m,c in qi.items()};u,w,h=fb.contact(q,(K.one,K.zero,K.zero),K);c0,c1,c2=[x.coeffs[0] for x in h];d=(c1*c1-4*c0*c2)%p;assert pow(d,(p-1)//2,p)==1 and d
 s=fb.ft.field_sqrt(K.e(d),K).coeffs[0];di=pow(2*c2,-1,p);ts=sorted({((-c1+e*s)*di)%p for e in (-1,1)});points=[]
 for i,t in enumerate(ts,1):
  P=tuple((w[j].coeffs[0]+t*u[j].coeffs[0])%p for j in range(3));g=gradient(qi,P,p);points.append({"name":f"P{i}","projective_xyz":[hex(x) for x in P],"quartic_value_mod_p":hex(evaluate(qi,P,p)),"gradient_mod_p":[hex(x) for x in g],"smooth":any(g),"tangent_line":"X=0" if g[0] and g[1:]==(0,0) else None,"contact_multiplicity":2})
 passed=all(x["quartic_value_mod_p"]=="0x0" and x["smooth"] and x["tangent_line"]=="X=0" for x in points)
 return {"format":"nist-p256-jacobian-prerequisites-v1","curve_artifact":"artifacts/p256_full_bitangents.json","field_prime":hex(p),"frobenius_fixed_characteristic":list(fixed[0]),"rational_bitangent":{"line":"X=0","descended_from_fixed_characteristic":True,"contact_quadratic_low_to_high":[hex(c0),hex(c1),hex(c2)],"contact_discriminant":hex(d),"contact_discriminant_is_nonzero_square":True,"contact_parameters":[hex(x) for x in ts],"intersection_divisor":"2*P1 + 2*P2","canonical_divisor_verified":passed},"points":points,"jacobian_representation":{"chosen_rational_basepoint":"P1","degree_zero_encoding":"[D - deg(D)*P1] for an F_p-rational divisor D","generic_genus_three_encoding":"[D3 - 3*P1] with D3 effective of degree 3","rational_canonical_divisor":"K = 2*P1 + 2*P2","field_of_definition":"F_p"},"verification":{"all_checks_pass":passed},"scope_boundary":{"completed":"rational basepoint, divisor encoding, canonical divisor","not_completed":"destination level-2 Weil functions, signed lift, executable dual"}}
def main():
 a=argparse.ArgumentParser();a.add_argument("--out",type=Path);x=a.parse_args();s=json.dumps(build_certificate(),indent=2,sort_keys=True)+"\n";x.out.write_text(s) if x.out else print(s,end="")
if __name__=="__main__":main()
