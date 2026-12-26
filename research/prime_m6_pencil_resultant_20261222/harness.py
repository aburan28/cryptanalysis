#!/usr/bin/env python3
"""Factorized factor-base resultant selector versus direct five-pin completion."""
import itertools
import json
import math
import resource
from pathlib import Path

from section_core import F, PANEL, basis, evaluate, row, select

HERE = Path(__file__).resolve().parent


def ec_neg(point, f):
    return None if point is None else (point[0], f.s(0, point[1]))


def ec_add(left, right, a, f):
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    u, v = right
    if x == u:
        if f.a(y, v) == 0:
            return None
        slope = f.m(f.a(f.m(3, f.sq(x)), a), f.inv(f.m(2, y)))
    else:
        slope = f.m(f.s(v, y), f.inv(f.s(u, x)))
    X = f.s(f.s(f.sq(slope), x), u)
    return X, f.s(f.m(slope, f.s(x, X)), y)


def dot(line, vec, f):
    z = 0
    for x, y in zip(line, vec):
        z = f.a(z, f.m(x, y))
    return z


def projective_root(l0, l1, f):
    if l0 == 0 and l1 == 0:
        return 'ALL'
    if l1 == 0:
        return None
    return f.m(f.s(0, l0), f.inv(l1))


def candidate_forms(point, vecs, f):
    out = []
    for sign in (1, -1):
        signed = point if sign == 1 else ec_neg(point, f)
        rr = row(signed, f)
        l0, l1 = dot(rr, vecs[0], f), dot(rr, vecs[1], f)
        out.append((sign, projective_root(l0, l1, f), (l0, l1)))
    return out


def section_vec(vecs, t, f):
    return vecs[1] if t is None else [f.a(x, f.m(t, y))
                                         for x, y in zip(*vecs)]


def difference(after, before):
    return {k: after[k]-before[k] for k in before}


def fp(counts):
    return counts['M'] + counts['S'] + counts['A']


def planted_control(base, a, b, p):
    f = F(p)
    target = None
    for P in base[:6]:
        target = ec_add(target, P, a, f)
    assert target is not None
    pins = base[:4]
    vecs = basis([row(P, f) for P in [ec_neg(target, f), *pins]], f)
    t = candidate_forms(base[4], vecs, f)[0][1]
    assert t != 'ALL'
    hit, recovered, poly = evaluate(section_vec(vecs, t, f), target,
                                    pins, set(base)-set(pins), a, b, f)
    assert hit and recovered >= 2
    return dict(target=target, fifth=base[4], sixth=base[5],
                parameter=t, recovered=recovered, degree=2 if poly[2] else 1)


def run(case):
    p, a, b, r, n = case
    f = F(p)
    base, q = select(f, a, b, n)
    setup = f.snapshot()
    direct_f = F(p)
    base_set = set(base)
    summaries = []
    for ids in itertools.islice(itertools.combinations(range(n), 4), 128):
        pins = [base[i] for i in ids]
        remaining = [(i, base[i]) for i in range(n) if i not in ids]
        start = f.snapshot()
        minus_q = ec_neg(q, f)
        vecs = basis([row(P, f) for P in [minus_q, *pins]], f)
        candidate = {}
        zero_forms = 0
        for i, point in remaining:
            for sign, t, coeff in candidate_forms(point, vecs, f):
                if t == 'ALL':
                    zero_forms += 1
                else:
                    candidate.setdefault(t, []).append((i, sign, coeff))
        assert zero_forms == 0, 'basepoint pencil requires separate handling'
        form_counts = f.snapshot()
        hit_params = []
        degree_drops = 0
        for t in sorted(candidate, key=lambda z: (-1 if z is None else z)):
            v = section_vec(vecs, t, f)
            hit, recovered, poly = evaluate(v, q, pins, base_set-set(pins), a, b, f)
            degree_drops += poly[2] == 0
            if hit:
                hit_params.append(t)
        direct_start = direct_f.snapshot()
        pin_sum = None
        for point in pins:
            pin_sum = ec_add(pin_sum, point, a, direct_f)
        residual = ec_add(q, ec_neg(pin_sum, direct_f), a, direct_f)
        direct_hits = []
        for i, point in remaining:
            sixth = ec_add(residual, ec_neg(point, direct_f), a, direct_f)
            if sixth in base_set and sixth != point and sixth not in pins:
                direct_hits.append((i, base.index(sixth)))
        # One six-word contributes two distinguished-fifth hits to this pencil.
        assert len(direct_hits) == 2*len(hit_params), (p, ids, direct_hits, hit_params)
        summaries.append(dict(ids=ids, q=q, basis=vecs,
                              candidate_forms=2*(n-4),
                              unique_params=len(candidate),
                              duplicate_forms=2*(n-4)-len(candidate),
                              zero_forms=zero_forms, projective_infinity=None in candidate,
                              positive_sign_forms=n-4, negative_sign_forms=n-4,
                              hit_params=len(hit_params), direct_hits=len(direct_hits),
                              degree_drops=degree_drops,
                              selector_setup=difference(form_counts, start),
                              selector_recovery=difference(f.snapshot(), form_counts),
                              direct_cost=difference(direct_f.snapshot(), direct_start)))
    total_selector = {k: sum(row['selector_setup'][k]+row['selector_recovery'][k]
                             for row in summaries) for k in f.c}
    total_direct = {k: sum(row['direct_cost'][k] for row in summaries)
                    for k in direct_f.c}
    fifth_tests = len(summaries)*(n-4)
    p_num, p_den = n-5, r
    selector_per_fifth = fp(total_selector)/fifth_tests
    direct_per_fifth = fp(total_direct)/fifth_tests
    return dict(p=p, a=a, b=b, r=r, n=n, q=q, setup=setup,
                planted_control=planted_control(base, a, b, p),
                first_128_pins=summaries, exact_natural_p_rel=[p_num,p_den],
                fifth_tests=fifth_tests,
                total_selector=total_selector, total_direct=total_direct,
                selector_per_fifth=selector_per_fifth,
                direct_per_fifth=direct_per_fifth,
                selector_nrelations_over_sqrt_r=selector_per_fifth*n*r/(n-5)/math.sqrt(r),
                direct_nrelations_over_sqrt_r=direct_per_fifth*n*r/(n-5)/math.sqrt(r),
                total_hit_params=sum(x['hit_params'] for x in summaries),
                total_direct_hits=sum(x['direct_hits'] for x in summaries),
                peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


if __name__ == '__main__':
    with (HERE/'results.jsonl').open('w') as out:
        for case in PANEL:
            d = run(case)
            out.write(json.dumps(d, sort_keys=True)+'\n')
            print(d['p'], d['fifth_tests'], d['total_hit_params'],
                  d['selector_per_fifth'], d['direct_per_fifth'])
