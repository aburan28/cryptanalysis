#!/usr/bin/env python3
"""Independent direct full-curve replay of every frozen RR-zero trial."""
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent


def add(P, Q, a, p):
    if P is None: return Q
    if Q is None: return P
    x, y = P; u, v = Q
    if x == u and (y + v) % p == 0: return None
    slope = ((3*x*x + a) * pow(2*y, -1, p)) % p if P == Q else ((v-y) * pow(u-x, -1, p)) % p
    X = (slope*slope-x-u) % p
    return X, (slope*(x-X)-y) % p


def mul(k, P, a, p):
    T = None
    while k:
        if k & 1: T = add(T, P, a, p)
        P = add(P, P, a, p)
        k >>= 1
    return T


def ev(coeff, x, p):
    v = 0
    for c in reversed(coeff): v = (v*x+c) % p
    return v


def rank(mat, p):
    a = [list(row) for row in mat]
    k = 0
    for j in range(len(a[0])):
        q = next((i for i in range(k, len(a)) if a[i][j] % p), None)
        if q is None: continue
        a[k], a[q] = a[q], a[k]
        z = pow(a[k][j], -1, p)
        a[k] = [(v*z) % p for v in a[k]]
        for i in range(len(a)):
            if i != k:
                z = a[i][j]
                a[i] = [(v-z*w) % p for v, w in zip(a[i], a[k])]
        k += 1
        if k == len(a): break
    return k


def root_direct(c, d, p, points_by_x):
    nx = d//2+1
    A, B = c[:nx], c[nx:]
    out = []
    for x, ys in enumerate(points_by_x):
        ax, bx = ev(A, x, p), ev(B, x, p)
        for y in ys:
            if (ax+bx*y) % p == 0: out.append((x, y))
    return sorted(out)


def main():
    curves = json.loads((HERE/'curve-selection.json').read_text())['chosen']
    trials = json.loads((HERE/'candidate-dev.json').read_text())['trials']
    trials += json.loads((HERE/'candidate-holdout.json').read_text())['trials']
    controls = json.loads((HERE/'controls.json').read_text())
    results = []
    for row in curves:
        p, a, b, r, B, d = (row[k] for k in ('p','a','b','r','B','d'))
        ys = [[] for _ in range(p)]
        for y in range(p): ys[y*y % p].append(y)
        px = [ys[(x*x*x+a*x+b) % p] for x in range(p)]
        points = [(x,y) for x,z in enumerate(px) for y in z]
        assert len(points)+1 == r
        G = tuple(row['G'])
        assert mul(r, G, a, p) is None and G is not None
        for i, P in enumerate(points[:B]):
            assert (P[1]*P[1]-P[0]**3-a*P[0]-b) % p == 0
        mat=[]
        nx=d//2+1
        for x,y in points[:B]:
            mat.append([pow(x,i,p) for i in range(nx)] +
                       [pow(x,i,p)*y % p for i in range(d-nx)])
        assert rank(mat,p)==B
        chosen=[t for t in trials if t['p']==p]
        assert len(chosen)==256 and [t['trial'] for t in chosen]==list(range(256))
        for t in chosen:
            direct=root_direct(t['coefficients'],d,p,px)
            assert direct==sorted(map(tuple,t['zeros'])), (p,t['trial'],direct,t['zeros'])
            assert t['accepted']==(len(direct)>=B)
        direct_controls=[]
        for control in (u for u in controls if u['p']==p):
            k=control['bsgs']['log']
            assert k==control['rho32']['log']
            assert mul(k,G,a,p)==tuple(control['target'])
            assert tuple(control['target']) in points
            direct_controls.append(k)
        assert len(direct_controls)==4
        # Directed repeated abscissa, double branch, lower pole degree, and zero-count controls.
        x0=next(x for x,z in enumerate(px) if len(z)==2)
        cases={'constant':([1]+[0]*(d-1),0),
               'x_minus_x0':([(-x0)%p,1]+[0]*(d-2),2),
               'square_x_minus_x0':([(x0*x0)%p,(-2*x0)%p,1]+[0]*(d-3),2)}
        directed={}
        for label,(c,want) in cases.items():
            actual=root_direct(c,d,p,px)
            assert len(actual)==want
            directed[label]=len(actual)
        results.append(dict(p=p,r=r,B=B,rank=rank(mat,p),direct_trials=len(chosen),
                            direct_points_checked=len(points)*len(chosen),
                            control_logs=direct_controls,directed=directed))
        print(json.dumps(results[-1]),flush=True)
    (HERE/'audit.json').write_text(json.dumps(results,indent=2)+'\n')


if __name__=='__main__': main()
