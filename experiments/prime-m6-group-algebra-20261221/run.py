#!/usr/bin/env python3
"""Frozen bounded-height pair-filter screen on public prime-field curves."""
import hashlib
import itertools
import json
import math
import resource
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SEED = json.loads((ROOT / "SEEDS.json").read_text())
MASTER = bytes.fromhex(SEED["master_hex"])
CURVES = [(2579, 983, 1748, 2621, 4),
          (33647, 24268, 14204, 33547, 6),
          (63211, 54713, 13500, 63647, 7),
          (1000003, 484738, 561450, 999377, 10)]


def word(ci, domain, index):
    payload = (MASTER + b"\0" + SEED["study"].encode() + b"\0" +
               str(ci).encode() + b"\0" + domain.encode() + b"\0" +
               index.to_bytes(8, "big"))
    return int.from_bytes(hashlib.sha256(payload).digest()[:8], "big")


class Field:
    def __init__(self, p):
        self.p = p
        self.c = Counter()

    def a(self, x, y):
        self.c["A"] += 1
        return (x + y) % self.p

    def d(self, x, y):
        self.c["A"] += 1
        return (x - y) % self.p

    def m(self, x, y):
        self.c["M"] += 1
        return x * y % self.p

    def s(self, x):
        self.c["S"] += 1
        return x * x % self.p

    def exp(self, x, n, tag):
        out = 1
        for bit in bin(n)[2:]:
            out = out*out % self.p
            self.c[tag + "_S"] += 1
            if bit == "1":
                out = out*x % self.p
                self.c[tag + "_M"] += 1
        return out

    def inv(self, x):
        assert x % self.p
        self.c["I"] += 1
        return self.exp(x, self.p-2, "inv")

    def root(self, x):
        self.c["legendre"] += 1
        if self.exp(x, (self.p-1)//2, "leg") != 1:
            return None
        self.c["sqrt"] += 1
        y = self.exp(x, (self.p+1)//4, "sqrt")
        assert y*y % self.p == x
        return y if y % 2 == 0 else self.p-y


def neg(f, P):
    return None if P is None else (P[0], f.d(0, P[1]))


def add(f, a, P, Q):
    f.c["ec_add"] += 1
    if P is None or Q is None:
        f.c["infinity_branch"] += 1
        return Q if P is None else P
    x, y = P
    u, v = Q
    if x == u and (y != v or y == 0):
        f.c["inverse_or_torsion_branch"] += 1
        return None
    if x == u:
        f.c["double_branch"] += 1
        slope = f.m(f.a(f.m(3, f.s(x)), a), f.inv(f.m(2, y)))
    else:
        slope = f.m(f.d(v, y), f.inv(f.d(u, x)))
    xx = f.d(f.d(f.s(slope), x), u)
    return (xx, f.d(f.m(slope, f.d(x, xx)), y))


def points(f, a, b, ci, count, domain, lo, width, used):
    accepted, attempts = [], []
    counter = 0
    while len(accepted) < count:
        x = lo + word(ci, domain, counter) % width
        counter += 1
        f.c["x_candidate"] += 1
        rhs = f.a(f.a(f.m(f.s(x), x), f.m(a, x)), b)
        y = f.root(rhs)
        reason = "accepted"
        if x in used:
            reason = "duplicate_x"
        elif y is None:
            reason = "nonsquare"
        else:
            used.add(x)
            accepted.append((x, y))
        attempts.append([x, reason])
    return accepted, attempts


def triples(f,a,B,n):
    sides=[]
    for start in (0,3):
        side=[]
        for ix in itertools.product(range(n),repeat=3):
            side.append((ix,add(f,a,add(f,a,B[start][ix[0]],B[start+1][ix[1]]),B[start+2][ix[2]])))
        sides.append(side)
    return sides


def sum6(f,a,B,ix):
    s=None
    for j in range(6):s=add(f,a,s,B[j][ix[j]])
    return s


def cold_index(f,a,G,r):
    h=hashlib.sha256();table={};P=None
    for k in range(r):
        if P in table:raise AssertionError('early or repeated subgroup point')
        table[P]=k
        x,y=(0,0) if P is None else P
        for z in (k,x,y):h.update(int(z).to_bytes(8,'big'))
        P=add(f,a,P,G)
    assert P is None and len(table)==r
    return table,h.hexdigest()


def fft_convolution(r,lists):
    import numpy as np,time
    t0=time.perf_counter()
    spectrum=None
    for labels in lists:
        a=np.zeros(r,dtype=np.float64)
        a[labels]=1.0
        z=np.fft.rfft(a,n=r)
        spectrum=z if spectrum is None else spectrum*z
    raw=np.fft.irfft(spectrum,n=r)
    nearest=np.rint(raw)
    deviation=float(np.max(np.abs(raw-nearest)))
    minimum=float(np.min(raw))
    assert deviation<0.25 and minimum>-.25
    counts=nearest.astype(np.int64)
    assert int(np.sum(counts))==math.prod(map(len,lists))
    return counts,{'forward_real_ffts':6,'inverse_real_ffts':1,'transform_length':r,'spectrum_length':r//2+1,'spectral_complex_products':5*(r//2+1),'wall_s':time.perf_counter()-t0,'max_rounding_deviation':deviation,'minimum_raw_coefficient':minimum,'nonzero_coefficients':int(np.count_nonzero(counts)),'max_coefficient':int(np.max(counts)),'array_bytes_minimum':int(counts.nbytes+raw.nbytes+spectrum.nbytes)}


def exceptions():
    f=Field(127);P,T=(3,6),(126,0)
    assert add(f,2,P,neg(f,P)) is None
    assert add(f,2,T,T) is None
    assert add(f,2,None,P)==P
    assert P!=neg(f,P) and P[0]==neg(f,P)[0]
    duplicate=defaultdict(list)
    duplicate[P].extend([0,1]); assert duplicate[P]==[0,1]
    return {'infinity':True,'opposite_x':True,'two_torsion':True,'repeated_abscissa':True,'duplicate_bucket':True,'wrong_sign':True,'coincident_target_x_excluded_by_generator':True,'all_equal_triples_are_not_natural_input':True,'fixed_orbit_and_multimap_not_applicable':True}


def run_curve(ci,spec):
    p,a,b,r,n=spec;f=Field(p);used=set()
    base,ba=points(f,a,b,ci,6*n,'base',0,p//3,used)
    lo=(2*p+2)//3
    targets,ta=points(f,a,b,ci,64,'target',lo,p-lo,used)
    scan_cost=dict(f.c);f.c.clear()
    B=[base[j*n:(j+1)*n] for j in range(6)]
    table,table_digest=cold_index(f,a,base[0],r)
    index_cost=dict(f.c);f.c.clear()
    labels=[[table[P] for P in side] for side in B]
    target_labels=[table[Q] for Q in targets]
    counts,fft=fft_convolution(r,labels)
    left,right=triples(f,a,B,n)
    index=defaultdict(list)
    for ix,P in left:index[P].append(ix)
    direct_setup_cost=dict(f.c);f.c.clear()
    all_hits=[];target_rows=[];sample_hits=[]
    for ti,Q in enumerate(targets):
        hits=[]
        for ix,R in right:
            need=add(f,a,Q,neg(f,R))
            f.c['hash_lookup']+=1
            for jx in index.get(need,()):hits.append(jx+ix)
        assert len(hits)==int(counts[target_labels[ti]])
        probe_cost=dict(f.c);f.c.clear()
        for ix in hits:
            assert sum6(f,a,B,ix)==Q
            assert sum(labels[j][ix[j]] for j in range(6))%r==target_labels[ti]
            all_hits.append([ti,*ix])
        witness_cost=dict(f.c);f.c.clear()
        sampled=[]
        for k in range(256):
            ix=tuple(word(ci,'tuple',ti*256*6+k*6+j)%n for j in range(6))
            hit=sum6(f,a,B,ix)==Q
            if hit:
                sampled.append([k,*ix]);sample_hits.append([ti,k,*ix])
        sample_cost=dict(f.c);f.c.clear()
        target_rows.append({'Q':Q,'cyclic_label':target_labels[ti],'fft_count':int(counts[target_labels[ti]]),'direct_hits':len(hits),'sampled_hits':sampled,'direct_probe_cost':probe_cost,'direct_witness_cost':witness_cost,'tuple_256_cost':sample_cost})
    return {'p':p,'a':a,'b':b,'r':r,'N':n,'generator':base[0],'base':base,'targets':targets,'base_attempts':ba,'target_attempts':ta,'scan_cost':scan_cost,'cyclic_index_cost':index_cost,'cyclic_table_sha256':table_digest,'cyclic_table_entries':len(table),'factor_base_labels':labels,'target_labels':target_labels,'target_log_revealed_by_index':True,'fft':fft,'direct_setup_cost':direct_setup_cost,'target_rows':target_rows,'all_direct_hits':all_hits,'sampled_hits':sample_hits,'direct_count':len(all_hits),'sample_count':len(sample_hits),'uniform_any_hit_p_rel':fft['nonzero_coefficients']/r,'natural_any_hit_p_rel':sum(x['fft_count']>0 for x in target_rows)/64,'natural_tuple_p_rel':len(sample_hits)/(64*256),'peak_rss_bytes':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}


def main():
    out={'study':SEED['study'],'seed_sha256':hashlib.sha256((ROOT/'SEEDS.json').read_bytes()).hexdigest(),'exceptions':exceptions(),'curves':[]}
    for ci,spec in enumerate(CURVES):
        row=run_curve(ci,spec);out['curves'].append(row)
        print(f"r={row['r']} N={row['N']} direct={row['direct_count']} sampled={row['sample_count']} support={row['fft']['nonzero_coefficients']}",file=sys.stderr)
    print(json.dumps(out,indent=2,sort_keys=True))
if __name__=='__main__':main()
