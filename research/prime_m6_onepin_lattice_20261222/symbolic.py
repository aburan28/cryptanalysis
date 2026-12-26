#!/usr/bin/env sage -python
"""Exact specialized Semaev resultants and leading-degree controls."""
import gzip
import json
import time
from pathlib import Path
from sage.all import GF, PolynomialRing, EllipticCurve

HERE = Path(__file__).parent


def s3(u, v, a, b):
    return ((u*v-a)**2-4*b*(u+v),
            -2*((u+v)*(u*v+a)+2*b),
            (u-v)**2)


def s4(u, v, w, y, a, b):
    A = s3(u, v, a, b)
    B = s3(w, y, a, b)
    C = A[2]*B[0]-A[0]*B[2]
    D = A[2]*B[1]-A[1]*B[2]
    E = A[1]*B[0]-A[0]*B[1]
    return C*C-D*E


def s6_section(p, a, b, x2, x3, x4, x5, xr):
    K = GF(p)
    P = PolynomialRing(K, 'x')
    R = PolynomialRing(P, 'y')
    x = R(P.gen())
    y = R.gen()
    f = s4(x, K(x2), K(x3), y, K(a), K(b))
    g = s4(K(x4), K(x5), K(xr), y, K(a), K(b))
    return f.resultant(g)


def main():
    began = time.perf_counter()
    data = json.loads(gzip.decompress((HERE/'candidate.json.gz').read_bytes()))
    out = {'schema':'onepin-symbolic/1','rows':[]}
    for row in data['curves']:
        p,a,b = row['p'],row['a'],row['b']
        K = GF(p)
        E = EllipticCurve(K,[a,b])
        base = [E(x,y) for x,y in row['base']]
        pin = base[0]
        xs = [int(P[0]) for P in base[2:6]]
        degrees=[]
        infinity=0
        for source in row['sources']:
            T = E(*source['T'])
            R = T-pin
            if R == E(0):
                infinity += 1
                degrees.append(None)
                continue
            f = s6_section(p,a,b,*xs,int(R[0]))
            degrees.append(int(f.degree()))
        five = sum(base[1:6], E(0))
        assert five != E(0)
        true_f = s6_section(p,a,b,*[int(P[0]) for P in base[2:6]],int(five[0]))
        true_zero = true_f(int(base[1][0])) == 0
        assert true_zero
        out['rows'].append({'p':p,'r':row['r'],'degrees':degrees,
                            'infinity_residuals':infinity,'true_tuple_zero':true_zero,
                            'true_section_degree':int(true_f.degree()),
                            'true_section_terms':len(true_f.monomials())})
        print(row['r'], set(degrees), 'true',true_zero,flush=True)
    drops=[]
    for t in [(0,0,0,0,0),(1,1,1,1,1),(0,1,0,1,0),(1,2,3,4,5),
              (45,51,70,24,77)]:
        f=s6_section(101,2,3,*t)
        drops.append({'tuple':t,'degree':int(f.degree()),'is_zero':bool(f==0)})
    out['leading_drop_controls']=drops
    out['wall_s']=time.perf_counter()-began
    (HERE/'symbolic.json').write_text(json.dumps(out,indent=2,sort_keys=True,default=int)+'\n')
    print('controls', drops)


if __name__ == '__main__':
    main()
