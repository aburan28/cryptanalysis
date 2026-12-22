#!/usr/bin/env python3
"""Independent direct-law and brute-coordinate audit of the height screen."""

import gzip
import hashlib
import itertools
import json
from pathlib import Path


ROOT = Path(__file__).parent


def plus(P, Q, p, a):
    if P is None:
        return Q
    if Q is None:
        return P
    x, y = P
    u, v = Q
    if x == u and (y + v) % p == 0:
        return None
    if P == Q:
        slope = (3*x*x+a) * pow(2*y, -1, p) % p
    else:
        slope = (v-y) * pow(u-x, -1, p) % p
    z = (slope*slope-x-u) % p
    return z, (slope*(x-z)-y) % p


def times(P, k, p, a):
    out = None
    while k:
        if k & 1:
            out = plus(out, P, p, a)
        P = plus(P, P, p, a)
        k >>= 1
    return out


def small_points(p, a, b, H):
    out = set()
    for x in range(-H, H+1):
        rhs = (x*x*x+a*x+b) % p
        for y in range(-H, H+1):
            if y*y % p == rhs:
                out.add((x % p, y % p))
    return out


def support(base, p, a):
    out = set()
    for six in itertools.combinations(base, 6):
        point = None
        for P in six:
            point = plus(point, P, p, a)
        out.add(point)
    return out


def basis(P):
    x, y = P
    return (1, x, y, x*x, x*y, x*x*x, x*x*y)


def integer_det(matrix):
    # Fraction-free Bareiss; separate from the candidate's field arithmetic.
    n = len(matrix)
    a = [list(row) for row in matrix]
    sign = 1
    last = 1
    for k in range(n-1):
        pivot = next((i for i in range(k, n) if a[i][k]), None)
        if pivot is None:
            return 0
        if pivot != k:
            a[k], a[pivot] = a[pivot], a[k]
            sign = -sign
        q = a[k][k]
        for i in range(k+1, n):
            for j in range(k+1, n):
                numer = a[i][j]*q-a[i][k]*a[k][j]
                assert numer % last == 0
                a[i][j] = numer // last
            a[i][k] = 0
        last = q
    return sign*a[-1][-1]


def signed(v, p):
    return v if v <= p//2 else v-p


def seed_scalar(r, i):
    n = r-1
    lim = (1 << 256)//n*n
    for nonce in itertools.count():
        z = int.from_bytes(hashlib.sha256(
            f"prime-m6-height/1/{r}/{i}/{nonce}".encode()).digest(), "big")
        if z < lim:
            return z % n+1, nonce


def main():
    packed = (ROOT/'candidate.json.gz').read_bytes()
    freeze = json.loads((ROOT/'candidate-freeze.json').read_text())
    assert hashlib.sha256(packed).hexdigest() == freeze['gzip_sha256']
    raw = gzip.decompress(packed)
    assert hashlib.sha256(raw).hexdigest() == freeze['uncompressed_sha256']
    candidate = json.loads(raw)
    rho_bytes = (ROOT/'rho-reference.json').read_bytes()
    rho = json.loads(rho_bytes)
    assert len(rho['rows']) == len(candidate['rows']) == 4
    rows = []
    total_useful = 0
    for row, rr in zip(candidate['rows'], rho['rows']):
        p, a, b, r = (row[k] for k in ('p','a','b','r'))
        G, Q = tuple(row['G']), tuple(row['Q'])
        assert rr['p'] == p and rr['r'] == r
        assert tuple(rr['G']) == G and tuple(rr['Q']) == Q
        assert (G[1]**2-G[0]**3-a*G[0]-b) % p == 0
        assert (Q[1]**2-Q[0]**3-a*Q[0]-b) % p == 0
        assert times(G, r, p, a) is None and times(Q, r, p, a) is None
        assert rr['verified'] and times(G, rr['scalar'], p, a) == Q
        checks = {}
        for name, w in row['windows'].items():
            H = w['H']
            brute = small_points(p, a, b, H)
            assert brute == {tuple(P) for P in w['base']}
            assert w['uniform_window_probability_exact'] == len(brute)/(r-1)
            assert w['deterministic_window_probability_bound'] == (2*H+1)**2/(r-1)
            if name == 'nowrap':
                assert 5040*H**12 < p
                assert 5040*(H+1)**12 >= p
            base = sorted(brute)
            sums = support(base, p, a)
            assert len(sums) == w['support_size_auditor']
            assert len(list(itertools.combinations(base, 6))) == w['six_subset_visits_auditor']
            eligible = natural_true = useful = 0
            for natural in row['natural']:
                i = natural['i']
                u, nonce = seed_scalar(r, i)
                assert (u, nonce) == (natural['u'], natural['nonce'])
                T = times(Q, u, p, a)
                assert T is not None
                R = (T[0], -T[1] % p)
                assert tuple(natural['R']) == R
                hit = T in sums
                height = max(abs(signed(R[0], p)),abs(signed(R[1], p))) <= H
                z = natural[name]
                assert z['true_six_sum'] == hit
                assert z['target_eligible'] == height
                assert z['useful'] == (hit and height and len(base) >= 6)
                eligible += height
                natural_true += hit
                useful += z['useful']
            assert (eligible,natural_true,useful) == (w['eligible_targets'],w['natural_true'],w['useful'])
            controls = []
            if len(base) >= 6:
                for six in itertools.combinations(base,6):
                    T = None
                    for P in six:
                        T = plus(T,P,p,a)
                    if T is None:
                        continue
                    R = (T[0],-T[1] % p)
                    if R in six:
                        continue
                    pts = [R,*six]
                    mat = [basis((signed(P[0],p),signed(P[1],p))) for P in pts]
                    D = integer_det(mat)
                    assert D % p == 0
                    controls.append({'integer_det_zero':D==0,'integer_det_bits':abs(D).bit_length(),
                                     'target_in_window':max(abs(signed(R[0],p)),abs(signed(R[1],p))) <= H})
                    break
            checks[name] = {'base':len(base),'support':len(sums),'eligible':eligible,
                            'natural_true':natural_true,'useful':useful,
                            'direct_law_integer_det_controls':controls}
            total_useful += useful if name=='nowrap' else 0
        # The candidate represented R=-T by an uncharged modular subtraction.
        # Include one Fp addition per nonzero source in the corrected ledger.
        assert len(row['natural']) == 256
        rows.append({'r':r,'checks':checks,'rho_scalar':rr['scalar'],
                     'rho_cold_fp_ops':rr['total_fp_ops'],
                     'candidate_source_fp_ops_raw':row['trial_fp_ops'],
                     'candidate_source_fp_ops_corrected':row['trial_fp_ops']+256,
                     'candidate_source_mean_corrected':row['mean_trial_fp_ops']+1})
    out = {'schema':'prime-m6-height-audit/1',
           'candidate_sha256':freeze['uncompressed_sha256'],
           'rho_reference_sha256':hashlib.sha256(rho_bytes).hexdigest(),
           'no_wrap_total_useful':total_useful,'rows':rows}
    (ROOT/'audit.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    print('audit passed',len(rows),'rungs, no-wrap useful',total_useful)


if __name__ == '__main__':
    main()
