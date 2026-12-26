#!/usr/bin/env sage -python
"""Reproduce the first frozen run's repeated-abscissa coefficient mismatch."""
import hashlib
import json
from pathlib import Path
from sage.all import GF, PolynomialRing
H=Path(__file__).parent
raw=(H/'candidate.json').read_bytes()
f=json.loads((H/'candidate-freeze.json').read_text())
assert hashlib.sha256(raw).hexdigest()==f['candidate_sha256']
row=json.loads(raw)['curves'][0]
p,a,b=row['p'],row['a'],row['b']
u=row['base'][1][0]
K=GF(p); Y=PolynomialRing(K,'Y'); Z=PolynomialRing(Y,'Z'); y=Y.gen(); z=Z.gen()
def s3(v,w):
 return (v-w)**2*z**2-2*((v+w)*(v*w+a)+2*b)*z+(v*w-a)**2-4*b*(v+w)
correct=s3(K(u),K(u)).resultant(s3(K(u),y))
# The original padded quadratic expression is a distinct polynomial.
import harness
F=harness.Field(p)
# Reproduce the original branch directly, without calling the corrected s4.
A=harness.s3_constant(F,u,u,a,b); B=harness.s3_variable(F,u,a,b)
C=harness.poly_sub(F,harness.poly_scale(F,B[0],A[2][0]),harness.poly_scale(F,B[2],A[0][0]))
D=harness.poly_sub(F,harness.poly_scale(F,B[1],A[2][0]),harness.poly_scale(F,B[2],A[1][0]))
E=harness.poly_sub(F,harness.poly_scale(F,B[0],A[1][0]),harness.poly_scale(F,B[1],A[0][0]))
wrong=harness.poly_sub(F,harness.poly_mul(F,C,C),harness.poly_mul(F,D,E))
assert [int(c) for c in correct.list()] != wrong
print('first frozen run invalid: repeated-abscissa S4 mismatch confirmed')
