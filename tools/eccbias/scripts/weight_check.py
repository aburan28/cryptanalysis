#!/usr/bin/env python3
"""Compare the weight_v1 marginals (NAF weight, low-NAF rejection region, Hamming weight) of every source
under a root with a uniform reference arm on the same curve.

    scripts/weight_check.py <root> [--ref 'uniform+k_uniform'] [--json out.json]

The reference is the pooled set of synthetic sources whose version contains --ref (rejection-sampled
uniform scalars). For each other source and each feature the script reports the L1 distance of the
marginals, the analytic expected A/A distance for the two sample sizes (eccbias.core.table), their
ratio, and a G test of homogeneity (2 x k contingency, empty columns dropped) with a Bonferroni
correction over all (source, feature) tests. Weierstrass curves only: weight_v1 reads d in the width of n.
"""

import argparse
import json
import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))

from eccbias.core.dataset import DataSet  # noqa: E402
from eccbias.core.features import Distribution  # noqa: E402
from eccbias.core.table import expected_aa_distance  # noqa: E402


def g_test(a, b):
    """G statistic and dof for homogeneity of two count dicts over the same value set."""
    from scipy.stats import chi2
    keys = [k for k in set(a) | set(b) if a.get(k, 0) + b.get(k, 0) > 0]
    na, nb = sum(a.values()), sum(b.values())
    n = na + nb
    g = 0.0
    for k in keys:
        col = a.get(k, 0) + b.get(k, 0)
        for obs, row in ((a.get(k, 0), na), (b.get(k, 0), nb)):
            exp = row * col / n
            if obs > 0:
                g += 2 * obs * math.log(obs / exp)
    dof = max(len(keys) - 1, 1)
    return g, dof, float(chi2.sf(g, dof))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('root')
    ap.add_argument('--ref', default='uniform+k_uniform')
    ap.add_argument('--json')
    args = ap.parse_args()

    found = [ds for ds in DataSet.find(args.root) if os.path.exists(ds.dist_path('weight_v1'))]
    by_curve = {}
    for ds in found:
        by_curve.setdefault(ds.source.curve, []).append(ds)

    rows = []
    for curve, sets in sorted(by_curve.items()):
        refs = [ds for ds in sets if ds.source.category == 'Synthetic' and args.ref in str(ds.source.version)]
        if not refs:
            continue
        ref = None
        for ds in refs:
            d = Distribution.load(ds.dist_path('weight_v1'))
            ref = d if ref is None else ref.add(d)
        for ds in sets:
            if ds in refs:
                continue
            d = Distribution.load(ds.dist_path('weight_v1'))
            for i, name in enumerate(d.feature_names):
                ma, mb = d.marginal(i), ref.marginal(i)
                dist = ma.distance(mb)
                aa = expected_aa_distance(ma, mb)
                g, dof, p = g_test({k[0]: v for k, v in ma.counts.items()}, {k[0]: v for k, v in mb.counts.items()})
                low = None
                if name == 'naf_low':
                    low = ma.counts.get((True,), 0)
                rows.append({'curve': curve, 'source': ds.source.full_name(), 'feature': name, 'n': d.total,
                             'n_ref': ref.total, 'l1': dist, 'aa': aa, 'ratio': dist / aa if aa else float('nan'),
                             'G': g, 'dof': dof, 'p': p, 'naf_low_count': low})
    m = len(rows)
    for r in rows:
        r['p_bonf'] = min(1.0, r['p'] * m)
    print('{} tests (Bonferroni m = {}); reference: synthetic "{}" pooled per curve'.format(m, m, args.ref))
    print('{:<10} {:<70} {:<10} {:>7} {:>7} {:>6} {:>9} {:>9}'.format(
        'curve', 'source', 'feature', 'L1', 'A/A', 'ratio', 'p', 'p_bonf'))
    for r in rows:
        print('{:<10} {:<70} {:<10} {:7.4f} {:7.4f} {:6.2f} {:9.3g} {:9.3g}{}'.format(
            r['curve'], r['source'][:70], r['feature'], r['l1'], r['aa'], r['ratio'], r['p'], r['p_bonf'],
            '' if r['naf_low_count'] is None else '  low-NAF keys: {}'.format(r['naf_low_count'])))
    if args.json:
        with open(args.json, 'w') as f:
            json.dump({'reference': args.ref, 'tests': m, 'rows': rows}, f, indent=1)


if __name__ == '__main__':
    main()
