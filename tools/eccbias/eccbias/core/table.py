"""Comparing and clustering distributions of sources.

compare(a, b): per feature, the share of each value on both sides, the difference in percentage
points and a chi-square test; then the total variation distance of the joint distributions.

cluster(dists): hierarchical clustering (average linkage) of sources by the L1 distance of their joint
distributions, cut at a threshold; a dendrogram is drawn when an output path is given. Sources whose
keys are indistinguishable by the features land in one group, as in RSABias.

The chi-square p-values are reported, not used to decide: with many keys, negligible differences are
significant, and with few keys the total variation distance is inflated by sampling noise. Judge by
effect size (percentage points, distance) at the sample size shown, and compare against the A/A pair
of the same implementation, which shows the noise floor.
"""

import json
import math


def _chi2_p(table):
    """p-value of a chi-square independence test on a 2 x k table (k >= 2 with positive totals)."""
    import numpy as np  # analysis extra
    try:
        from scipy.stats import chi2_contingency
    except ImportError:
        return None
    arr = np.array(table, dtype=float)
    arr = arr[:, arr.sum(axis=0) > 0]
    if arr.shape[1] < 2 or arr.sum() == 0:
        return None
    return float(chi2_contingency(arr, correction=False)[1])


def compare(a, b, label_a='A', label_b='B'):
    """Compare two distributions of the same transformation. Returns a report dict."""
    if a.name != b.name:
        raise ValueError('Different transformations: {} vs {}'.format(a.name, b.name))
    report = {'transformation': a.name, 'records': {label_a: a.total, label_b: b.total}, 'features': [],
              'joint_tvd': a.tvd(b), 'joint_tvd_pp': 100 * a.tvd(b)}
    for i, name in enumerate(a.feature_names):
        ma, mb = a.marginal(i), b.marginal(i)
        na, nb = ma.normalized(), mb.normalized()
        values = sorted({k[0] for k in set(na) | set(nb)},
                        key=lambda v: (v is None, str(type(v)), v if v is not None else 0))
        rows = []
        for v in values:
            pa, pb = na.get((v,), 0.0), nb.get((v,), 0.0)
            rows.append({'value': v, label_a: 100 * pa, label_b: 100 * pb, 'diff_pp': 100 * (pb - pa)})
        table = [[ma.counts.get((v,), 0) for v in values], [mb.counts.get((v,), 0) for v in values]]
        report['features'].append({'name': name, 'rows': rows, 'tvd_pp': 100 * ma.tvd(mb),
                                   'chi2_p': _chi2_p(table)})
    only_a = sorted((k for k in a.counts if k not in b.counts), key=lambda k: -a.counts[k])[:10]
    only_b = sorted((k for k in b.counts if k not in a.counts), key=lambda k: -b.counts[k])[:10]
    report['only_in'] = {label_a: [(list(k), a.counts[k]) for k in only_a],
                         label_b: [(list(k), b.counts[k]) for k in only_b]}
    return report


def format_compare(report, label_a='A', label_b='B'):
    out = ['{}: {} records, {}: {} records; transformation {}'.format(
        label_a, report['records'][label_a], label_b, report['records'][label_b], report['transformation'])]
    for f in report['features']:
        p = f['chi2_p']
        out.append('\n{} (tvd {:.2f} pp, chi-square p = {})'.format(
            f['name'], f['tvd_pp'], 'n/a' if p is None else '{:.3g}'.format(p)))
        out.append('{:>12} {:>9} {:>9} {:>9}'.format('value', label_a + ' %', label_b + ' %', 'B-A pp'))
        for r in f['rows']:
            out.append('{:>12} {:9.2f} {:9.2f} {:+9.2f}'.format(str(r['value']), r[label_a], r[label_b], r['diff_pp']))
    out.append('\njoint total variation distance: {:.2f} pp'.format(report['joint_tvd_pp']))
    for side in (label_a, label_b):
        if report['only_in'][side]:
            out.append('combinations only in {}: {}'.format(
                side, ', '.join('{} x{}'.format(json.dumps(k), c) for k, c in report['only_in'][side])))
    return '\n'.join(out)


def source_distance(a, b, metric='marginal', norm=1):
    """Distance between two sources.

    'marginal': sum over features of the L1 distance of the marginals (2 x TVD each). This is what
    RSABias effectively does (it clusters each feature and multiplies the labels). It needs far fewer
    keys than the joint distance: the joint of scalar_v1 has about 5000 cells, so two samples of 1000
    keys from the same source are about 1.7 apart in joint L1 while their marginals differ by about 0.3.
    'joint': L_norm distance of the joint distributions.
    """
    if metric == 'joint':
        return a.distance(b, norm)
    return sum(a.marginal(i).distance(b.marginal(i), norm) for i in range(len(a.feature_names)))


def expected_aa_distance(a, b, metric='marginal'):
    """Expected distance between two independent samples of a's and b's sizes from one distribution
    (the pooled one): the A/A noise floor to compare a measured distance against.

    Per cell, |p1_hat - p2_hat| has mean about sqrt(2/pi) * sqrt(p (1-p) (1/n1 + 1/n2)) for a
    normal approximation; cells with tiny expected counts are handled by the same formula, which
    then slightly overstates the noise. Summed over cells and (for 'marginal') over features.
    """
    n1, n2 = a.total, b.total
    if n1 == 0 or n2 == 0:
        return float('nan')
    scale = math.sqrt(2 / math.pi) * math.sqrt(1 / n1 + 1 / n2)
    pooled = a.add(b)

    def cells_noise(dist):
        return sum(scale * math.sqrt(p * (1 - p)) for p in dist.normalized().values())
    if metric == 'joint':
        return cells_noise(pooled)
    return sum(cells_noise(pooled.marginal(i)) for i in range(len(a.feature_names)))


def distance_matrix(dists, metric='marginal', norm=1):
    import numpy as np  # analysis extra
    n = len(dists)
    m = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            m[i, j] = m[j, i] = source_distance(dists[i], dists[j], metric, norm)
    return m


def cluster(labels, dists, threshold=1.0, metric='marginal', norm=1, out_path=None, title=None,
            linkage_method='average'):
    """Group sources whose distributions lie within `threshold` of each other (see source_distance).

    Returns (groups dict {str(id): [labels]}, linkage matrix, distance matrix).
    """
    import numpy as np  # analysis extra
    from scipy.cluster import hierarchy
    from scipy.spatial.distance import squareform
    if len(dists) < 2:
        return {'1': list(labels)}, None, np.zeros((len(dists), len(dists)))
    dm = distance_matrix(dists, metric, norm)
    linkage = hierarchy.linkage(squareform(dm, checks=False), method=linkage_method)
    flat = hierarchy.fcluster(linkage, threshold, criterion='distance')
    groups = {}
    for lab, g in zip(labels, flat):
        groups.setdefault(str(int(g)), []).append(lab)
    # renumber in order of first appearance for stable output
    renum = {g: str(i + 1) for i, g in enumerate(sorted(groups, key=lambda g: labels.index(groups[g][0])))}
    groups = {renum[g]: members for g, members in groups.items()}
    if out_path:
        draw_dendrogram(linkage, labels, threshold, out_path, title)
    return groups, linkage, dm


def draw_dendrogram(linkage, labels, threshold, out_path, title=None):
    import matplotlib
    matplotlib.use('Agg')
    matplotlib.rcParams['svg.fonttype'] = 'none'  # text as text: a 70-label SVG is 30 KB, not 400 KB
    import matplotlib.pyplot as plt
    from scipy.cluster import hierarchy
    height = max(3.0, 0.35 * len(labels) + 1.5)
    fig = plt.figure(figsize=(10, height))
    hierarchy.dendrogram(linkage, labels=labels, orientation='left', color_threshold=threshold,
                         above_threshold_color='gray')
    plt.axvline(x=threshold, color='red', linestyle='--', linewidth=1)
    plt.xlabel('distance between sources (sum over features of L1 of marginals, 2 x TVD each)')
    if title:
        plt.title(title)
    plt.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def marginal_plot(dists, labels, feature_index, out_path, title=None):
    """Bar chart of one feature's marginal across sources (one row per source)."""
    import numpy as np  # analysis extra
    import matplotlib
    matplotlib.use('Agg')
    matplotlib.rcParams['svg.fonttype'] = 'none'
    import matplotlib.pyplot as plt
    values = sorted({k[0] for d in dists for k in d.marginal(feature_index).counts},
                    key=lambda v: (v is None, str(type(v)), v if v is not None else 0))
    fig, ax = plt.subplots(figsize=(10, max(2.5, 0.3 * len(labels) + 1.5)))
    data = np.array([[d.marginal(feature_index).normalized().get((v,), 0.0) for v in values] for d in dists])
    # clip the colour scale at the 98th percentile so one concentrated source does not flatten the rest
    im = ax.imshow(data, aspect='auto', cmap='viridis', vmin=0, vmax=max(float(np.percentile(data, 98)), 1e-9))
    ax.set_yticks(range(len(labels)))
    ax.set_yticklabels(labels, fontsize=7)
    ax.set_xticks(range(len(values)))
    ax.set_xticklabels([str(v) for v in values], fontsize=7, rotation=90 if len(values) > 12 else 0)
    ax.set_xlabel(dists[0].feature_names[feature_index])
    fig.colorbar(im, ax=ax, label='share of keys')
    if title:
        ax.set_title(title)
    plt.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def uniform_expectation(trans, curve):
    """Expected marginal distributions of scalar_v1-style features under uniform sampling in [1, n).

    Exact for msb/lsb/bitlen_deficit/below_wrap/half/clamped/mod by counting integers in [1, n) with
    each value (closed forms via integer arithmetic). Used as the reference arm in reports.
    """
    w = curve.width
    # Montgomery/Edwards keys are stored as raw W-bit strings (a seed, or a scalar clamped at use), so the
    # null model there is uniform over [0, 2^W), not over [1, n): the wrap feature then carries nothing.
    raw_bytes = curve.kind in ('montgomery', 'edwards')
    n = (1 << w) if raw_bytes else curve.order
    n_curve = n
    out = {}
    for f in trans.features:
        if raw_bytes and f.fn_name in ('below_wrap', 'half'):
            out[f.name] = {}
            continue
        # the canonical nonce kc = min(k, n - k) of a uniform k is uniform on [1, n/2)
        n = n_curve // 2 if f.input == 'kc' else n_curve
        if f.fn_name == 'msb':
            bits = int(f.params.get('bits', 5))
            shift = w - bits
            counts = {}
            for v in range(1 << bits):
                lo, hi = v << shift, ((v + 1) << shift)
                c = max(0, min(hi, n) - max(lo, 1))
                if c:
                    counts[v] = c / (n - 1)
            out[f.name] = counts
        elif f.fn_name == 'bitlen_deficit':
            cap = int(f.params.get('cap', 4))
            counts = {}
            for dft in range(cap + 1):
                if dft < cap:
                    lo, hi = 1 << (w - dft - 1), 1 << (w - dft)
                else:
                    lo, hi = 1, 1 << (w - dft)
                c = max(0, min(hi, n) - max(lo, 1))
                if c:
                    counts[dft] = c / (n - 1)
            out[f.name] = counts
        elif f.fn_name == 'lsb':
            bits = int(f.params.get('bits', 3))
            out[f.name] = {v: 1.0 / (1 << bits) for v in range(1 << bits)}
        elif f.fn_name == 'below_wrap':
            p = max(0, min(curve.wrap_bound, n) - 1) / (n - 1)
            out[f.name] = {False: 1 - p, True: p} if p > 0 else {False: 1.0}
        elif f.fn_name == 'half':
            out[f.name] = {True: (n // 2 - 1) / (n - 1), False: 1 - (n // 2 - 1) / (n - 1)}
        elif f.fn_name == 'clamped':
            # bit w-1 clear, bit w-2 set, low 3 bits clear: 2^(w-5) values, all below n when n > 2^(w-1)
            p = (1 << (w - 5)) / (n - 1) if n > (1 << (w - 1)) else None
            out[f.name] = {True: p, False: 1 - p} if p is not None else {}
        elif f.fn_name == 'mod':
            m = int(f.params.get('m', 3))
            out[f.name] = {v: 1.0 / m for v in range(m)}
    return out


def log_likelihood_vs_uniform(dist, expectation):
    """Per feature, the G statistic and p-value of the observed marginal against the uniform model."""
    try:
        from scipy.stats import chi2
    except ImportError:
        chi2 = None
    out = {}
    for i, name in enumerate(dist.feature_names):
        exp = expectation.get(name)
        if not exp:
            continue
        m = dist.marginal(i)
        total = m.total
        g = 0.0
        dof = 0
        for v, p in exp.items():
            o = m.counts.get((v,), 0)
            e = p * total
            if o > 0 and e > 0:
                g += 2 * o * math.log(o / e)
            dof += 1
        unexpected = sum(c for (v,), c in m.counts.items() if v not in exp)
        out[name] = {'G': g, 'dof': max(dof - 1, 1), 'unexpected_values': unexpected,
                     'p': None if chi2 is None else float(chi2.sf(g, max(dof - 1, 1)))}
    return out
