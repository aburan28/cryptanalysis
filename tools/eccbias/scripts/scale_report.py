#!/usr/bin/env python3
"""Tables for a scale-tier report from an analyze_lab_dataset.py package.

    scripts/scale_report.py <package dir> [--title T]  > tables.md

Prints, as Markdown: the source table (library version, curve, keys, host from provenance), the
admission controls of docs/SCALE_PROTOCOL.md §4.5, the A/A table, the groups per transformation,
the uniform-model findings at the Bonferroni level, and the attribution table. Numbers only; the
prose report is written around them.
"""
import argparse
import sys
import glob
import json
import math
import os

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))


def load(pkg):
    with open(os.path.join(pkg, 'summary.json')) as f:
        s = json.load(f)
    prov = {}
    for p in glob.glob(os.path.join(pkg, 'dist', '**', 'provenance.json'), recursive=True):
        with open(p) as f:
            d = json.load(f)
        with open(os.path.join(os.path.dirname(p), 'meta.json')) as f:
            m = json.load(f)
        src = m['source']
        name = ' '.join(str(src[k]) for k in ('category', 'name', 'version', 'generator', 'curve') if src.get(k))
        prov[name] = d
    return s, prov


def short(name):
    return (name.replace('Library ', '').replace('Synthetic synthetic ', 'synthetic ')
            .replace(' (OpenSSL 4.0.3 29 Sep 2026)', '').replace('(libsodium ?) ', ''))


def bonferroni_findings(pkg, alpha=1e-3):
    rows = []
    for md in sorted(glob.glob(os.path.join(pkg, 'uniform_check.*.md'))):
        trans = os.path.basename(md)[len('uniform_check.'):-3]
        lines = [l for l in open(md) if l.startswith('| ') and not l.startswith('| source') and '---' not in l]
        tests = sum(l.count('G=') for l in lines)
        level = alpha / max(tests, 1)
        header = [l for l in open(md) if l.startswith('| source')][0].strip().strip('|').split('|')
        for l in lines:
            cells = [c.strip() for c in l.strip().strip('|').split('|')]
            src = cells[0]
            if src.startswith('Synthetic'):
                continue
            for feat, cell in zip(header[2:], cells[2:]):
                if 'unexpected' in cell or ('p=' in cell and cell.split('p=')[1].split()[0].strip('*') not in ('n/a',)
                                            and float(cell.split('p=')[1].split()[0].strip('*')) < level):
                    rows.append((trans, short(src), feat.strip(), cell.replace('**', ''), known_structure(trans, src, feat.strip(), pkg)))
        yield trans, tests, level, rows
        rows = []


def _x25519_form(pkg, src):
    """'clamped' when every stored X25519 scalar of the source is RFC 7748-clamped (low 3 bits clear, top
    bits 01), 'anti-clamped' when every one has the opposite pattern (low 3 bits set, top bits 10, as
    BoringSSL's X25519_keypair stores it), else None. Read from the source's own scalar_v1 distribution."""
    from eccbias.core.dataset import DataSet
    from eccbias.core.features import Distribution
    for ds in DataSet.find(os.path.join(pkg, 'dist')):
        if ds.source.full_name() != src or not os.path.exists(ds.dist_path('scalar_v1')):
            continue
        d = Distribution.load(ds.dist_path('scalar_v1'))
        f = d.feature_names
        if not {'msb5', 'lsb3', 'clamped'} <= set(f):
            return None
        rows = [dict(zip(f, k)) for k in d.counts]
        if all(r['clamped'] for r in rows):
            return 'clamped'
        if all(r['lsb3'] == 7 and r['msb5'] != 'over' and r['msb5'] >> 3 == 2 and not r['clamped'] for r in rows):
            return 'anti-clamped'
        return None
    return None


def known_structure(trans, src, feat, pkg=None):
    """Explain flags that are documented behaviour rather than findings; None for a real finding."""
    if trans == 'scalar_v1' and src.endswith(' X25519') and feat in ('msb5', 'deficit', 'lsb3', 'clamped'):
        form = _x25519_form(pkg, src) if pkg else None
        if form == 'clamped':
            return 'stored clamped X25519 scalar (RFC 7748 clamp applied at generation)'
        if form == 'anti-clamped':
            return ('stored anti-clamped X25519 scalar (low 3 bits set, bit 254 clear, bit 255 set: '
                    'BoringSSL X25519_keypair, so that peers that skip the clamp fail every time)')
        return None
    if trans == 'nonce_v1' and ' gpg ' in src:
        return 'OpenPGP signature: hashes message plus metadata, so no nonce is recovered (values are null)'
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('pkg')
    a = ap.parse_args()
    s, prov = load(a.pkg)
    out = []
    # sources
    out.append('### Sources\n')
    out.append('| source | keys | verified | seconds | host |')
    out.append('|---|---:|---:|---:|---|')
    for name in sorted(s['sources']):
        p = prov.get(name, {})
        out.append('| {} | {} | {} | {} | {} |'.format(short(name), s['sources'][name].get('scalar_v1', ''),
                                                     p.get('verified', ''), p.get('seconds', ''),
                                                     p.get('host', '')[:12]))
    # admission controls
    out.append('\n### Admission controls (protocol §4.5)\n')
    out.append('| transformation | cut | groups | A/A pairs | max A/A ratio | control result |')
    out.append('|---|---:|---:|---:|---:|---|')
    for t, g in s['groups'].items():
        pairs = s['aa_pairs'].get(t, {})
        ratios = [v['distance'] / v['expected_aa'] for v in pairs.values() if v.get('expected_aa')]
        note = ''
        if t == 'control_mod3':
            note = 'one group: {}'.format('yes' if len(g) == 1 else 'NO ({} groups)'.format(len(g)))
        else:
            pos = [m for m in g.values() if len(m) == 1 and m[0].startswith('Synthetic') and 'uniform+k_uniform' not in m[0]]
            note = '{} planted arm(s) alone'.format(len(pos))
        out.append('| {} | {:.3f} | {} | {} | {} | {} |'.format(t, s['thresholds'][t]['cut'], len(g), len(pairs),
                                                              '{:.2f}'.format(max(ratios)) if ratios else '-', note))
    # A/A
    out.append('\n### A/A replicates (scalar_v1, nonce_v1)\n')
    out.append('| source (run1) | scalar d / floor | nonce d / floor | same group |')
    out.append('|---|---|---|---|')
    for a1, v in sorted(s['aa_pairs']['scalar_v1'].items()):
        n = s['aa_pairs'].get('nonce_v1', {}).get(a1)
        out.append('| {} | {:.3f} / {:.3f} | {} | {} |'.format(short(a1), v['distance'], v['expected_aa'],
                   '{:.3f} / {:.3f}'.format(n['distance'], n['expected_aa']) if n else '-',
                   'yes' if v['same_group'] and (n is None or n['same_group']) else 'NO'))
    # groups
    for t in ('scalar_v1', 'nonce_v1', 'encoding_v1'):
        out.append('\n### Groups: {} (cut {:.3f})\n'.format(t, s['thresholds'][t]['cut']))
        for gid, members in sorted(s['groups'][t].items(), key=lambda kv: -len(kv[1])):
            out.append('- **{}** ({}): {}'.format(gid, len(members), '; '.join(short(m) for m in sorted(members))))
    # uniform-model findings
    out.append('\n### Uniform-model flags at the Bonferroni level (library sources)\n')
    for trans, tests, level, rows in bonferroni_findings(a.pkg):
        real = [r for r in rows if r[4] is None]
        known = {}
        for r in rows:
            if r[4] is not None:
                known.setdefault(r[4], set()).add(r[1].rsplit(' ', 1)[0].replace(' run1', '').replace(' run2', ''))
        out.append('- `{}`: {} tests, level {:.1e}. Findings: {}.'.format(
            trans, tests, level, 'none' if not real else '; '.join('{} {} ({})'.format(r[1], r[2], r[3]) for r in real)))
        for why, srcs in known.items():
            out.append('  - known structure, {}: {}'.format(why, ', '.join(sorted(srcs))))
    # attribution
    out.append('\n### Attribution (tables from replicate 1, keys/signatures of replicate 2)\n')
    out.append('| transformation | table | n=1 top-1/2/3 | n=10 | n=100 | groups |')
    out.append('|---|---|---|---|---|---:|')
    for t, ev in s.get('evaluation', {}).items():
        for tag, r in ev.items():
            cells = []
            for b in ('1', '10', '100'):
                v = r.get(b)
                cells.append('{:.1f}/{:.1f}/{:.1f}'.format(*(100 * v['top'][k] / v['n'] for k in ('1', '2', '3')))
                             if v and v['n'] else '-')
            out.append('| {} | {} | {} | {} | {} | {} |'.format(t, tag, *cells, len(s['groups'][t])))
    print('\n'.join(out))


if __name__ == '__main__':
    main()
