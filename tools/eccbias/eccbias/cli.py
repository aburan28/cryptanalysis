"""eccbias command line.

  eccbias gen       generate a labelled dataset from an installed implementation or a synthetic control
  eccbias inspect   print the features of one key file (PEM/DER/OpenSSH) and what they imply
  eccbias dist      compute dist.json per source for a transformation
  eccbias compare   compare two dist.json files or directories (summed)
  eccbias group     cluster sources by their distributions; writes groups.json and a dendrogram
  eccbias build     build a Bayes table from distributions and groups
  eccbias classify  classify one or more key files (keys of one source are combined)
  eccbias evaluate  accuracy of a table on labelled datasets, alone and in batches
  eccbias report    uniform-model check of every source's scalar features (G test), as Markdown
"""

import argparse
import json
import os
import sys

from eccbias.core import features, dataset, table as tbl, classifier
from eccbias.core.key import ECKey


def _model_dir():
    return os.path.join(os.path.dirname(__file__), 'model')


def _trans(path_or_name):
    if os.path.exists(path_or_name):
        return features.Transformation.load(path_or_name)
    p = os.path.join(_model_dir(), 'transformations', path_or_name + '.json')
    if os.path.exists(p):
        return features.Transformation.load(p)
    raise SystemExit('No transformation "{}"'.format(path_or_name))


def _load_dists(root, trans_name):
    """[(DataSet, Distribution)] for every source under root with a dist for trans_name."""
    out = []
    for ds in dataset.DataSet.find(root):
        p = ds.dist_path(trans_name)
        if os.path.exists(p):
            out.append((ds, features.Distribution.load(p)))
    return out


def cmd_gen(args):
    from eccbias import harness
    opts = {}
    for kv in args.option or []:
        k, _, v = kv.partition('=')
        opts[k] = v
    gen = harness.get_generator(args.generator, **opts)
    if not gen.available():
        raise SystemExit('Generator {} is not available here'.format(args.generator))
    curves_ = args.curve or gen.curves()
    unsupported = [c for c in curves_ if c not in gen.curves() and not c.startswith('toy')]
    if unsupported:
        raise SystemExit('{} does not generate {}; it has: {}'.format(args.generator, ', '.join(unsupported),
                                                                      ', '.join(gen.curves())))
    if args.dist_only:
        from eccbias import scale
        for curve in curves_:
            scale.run_source(args.generator, curve, args.count, args.out, options=opts, sign=not args.no_sign,
                             shard_size=args.shard_size, jobs=args.jobs, sample=args.sample,
                             verify_every=0 if args.no_verify else args.verify_every, tag=args.tag)
        return
    for curve in curves_:
        src = gen.source(curve)
        if args.tag:
            src.version = '{} {}'.format(src.version, args.tag)
        w = dataset.Writer(args.out, src, compress=True)
        n = 0
        verified = 0
        for key in gen.generate(curve, args.count, sign=not args.no_sign):
            if not args.no_verify:
                ok = harness.verify_key(key)
                if ok is False:
                    raise SystemExit('{}: key {} does not match its public part (d*G != Q); refusing to record'
                                     .format(src.full_name(), key.get('id')))
                verified += 1 if ok else 0
            w.write(key)
            n += 1
        ds = w.close()
        print('{}: {} keys ({} verified d*G == Q) -> {}'.format(src.full_name(), n, verified, ds.path))


def cmd_inspect(args):
    with open(args.key, 'rb') as f:
        data = f.read()
    key = ECKey.import_standard_format(data)
    print('curve: {}  fingerprint(sha256 of public part): {}'.format(key['curve'], key.fingerprint()))
    print('encoding: {}'.format(json.dumps(key.get('enc'), sort_keys=True)))
    for name in ('scalar_v1', 'encoding_v1'):
        t = _trans(name)
        vec = t.apply(key)
        print('{}: {}'.format(t.name, dict(zip(t.feature_names, vec))))
    exp = tbl.uniform_expectation(_trans('scalar_v1'), key.curve)
    vec = dict(zip(_trans('scalar_v1').feature_names, _trans('scalar_v1').apply(key)))
    for name, probs in exp.items():
        p = probs.get(vec[name])
        if p is not None:
            print('  P[{} = {}] under uniform sampling: {:.3g}'.format(name, vec[name], p))
    if vec.get('clamped'):
        print('  note: the scalar carries the X25519 clamp (probability 2^-5 for a uniform scalar)')


def cmd_dist(args):
    trans = [_trans(t) for t in args.trans]
    for ds in dataset.DataSet.find(args.inp):
        if not ds.has_keys():
            continue
        vectors = {t.name: [] for t in trans}
        n = 0
        for key in ds.iterator():
            n += 1
            for t in trans:
                vectors[t.name].extend(t.vectors(key))
        for t in trans:
            d = features.Distribution.tally(t, vectors[t.name])
            out_dir = os.path.join(args.out, os.path.relpath(ds.path, args.inp)) if args.out else ds.path
            os.makedirs(out_dir, exist_ok=True)
            d.save(os.path.join(out_dir, 'dist.{}.json'.format(t.name)))
            if args.out and not os.path.exists(os.path.join(out_dir, 'meta.json')):
                meta = dict(ds.meta)
                meta['files'] = []  # distributions only: no key material in the output tree
                with open(os.path.join(out_dir, 'meta.json'), 'w') as f:
                    json.dump(meta, f, indent=2, sort_keys=True)
            print('{}: {} keys, {} {}-level vectors -> {}'.format(ds.source.full_name(), n, d.total, t.level,
                                                                    out_dir))


def _sum_dists(path, trans_name):
    if os.path.isfile(path):
        return features.Distribution.load(path)
    pairs = _load_dists(path, trans_name)
    if not pairs:
        raise SystemExit('No dist.{}.json under {}'.format(trans_name, path))
    total = pairs[0][1]
    for _, d in pairs[1:]:
        total = total.add(d)
    return total


def cmd_compare(args):
    a = _sum_dists(args.a, args.trans)
    b = _sum_dists(args.b, args.trans)
    rep = tbl.compare(a, b, args.label_a, args.label_b)
    if args.json:
        print(json.dumps(rep, indent=1, default=str))
    else:
        print(tbl.format_compare(rep, args.label_a, args.label_b))


def cmd_group(args):
    pairs = [(ds, d) for ds, d in _load_dists(args.inp, args.trans) if d.total > 0]
    if not pairs:
        raise SystemExit('No non-empty distributions found')
    labels = [ds.source.full_name() for ds, _ in pairs]
    dists = [d for _, d in pairs]
    os.makedirs(args.out, exist_ok=True)
    groups, linkage, dm = tbl.cluster(labels, dists, threshold=args.threshold, metric=args.metric,
                                      out_path=os.path.join(args.out, 'dendrogram.{}.svg'.format(args.trans)),
                                      title='{} ({} distance, threshold {})'.format(args.trans, args.metric,
                                                                                    args.threshold))
    noise = [[tbl.expected_aa_distance(a, b, args.metric) if a is not b else 0.0 for b in dists] for a in dists]
    with open(os.path.join(args.out, 'groups.{}.json'.format(args.trans)), 'w') as f:
        json.dump(groups, f, indent=2)
    with open(os.path.join(args.out, 'distances.{}.json'.format(args.trans)), 'w') as f:
        json.dump({'labels': labels, 'metric': args.metric,
                   'distance': [[round(x, 4) for x in row] for row in dm.tolist()],
                   'expected_aa_distance': [[round(x, 4) for x in row] for row in noise]}, f)
    if args.plots:
        for i in range(len(dists[0].feature_names)):
            tbl.marginal_plot(dists, labels, i, os.path.join(args.out, 'marginal.{}.{}.svg'.format(
                args.trans, dists[0].feature_names[i])))
    print(json.dumps(groups, indent=2))


def cmd_build(args):
    trans = _trans(args.trans)
    with open(args.groups) as f:
        groups = json.load(f)
    t = classifier.BayesTable(trans, groups, args.method, args.alpha)
    for ds, d in _load_dists(args.inp, trans.name):
        name = ds.source.full_name()
        if classifier.group_of(groups, name) is None:
            print('skipping {} (not in groups)'.format(name), file=sys.stderr)
            continue
        t.add_distribution(name, d)
    t.build()
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    t.save(args.out)
    print('table: {} groups, {} records -> {}'.format(len(t.group_ids), sum(t.records.values()), args.out))


def cmd_classify(args):
    t = classifier.BayesTable.load(args.table)
    vectors = []
    for path in args.keys:
        with open(path, 'rb') as f:
            key = ECKey.import_standard_format(f.read())
        vectors.extend(t.trans.vectors(key))
        print('{}: {} -> {}'.format(path, key['curve'], dict(zip(t.trans.feature_names, t.trans.apply(key)))
                                    if t.trans.level == 'key' else '{} signature vectors'.format(len(vectors))))
    ranked = t.classify(vectors)
    print('\n{} key(s) combined; groups by score (log P, higher is better):'.format(len(args.keys)))
    for g, s, impossible in ranked:
        members = t.groups[g]
        print('  group {:>3}: {:>10}  {}'.format(g, 'ruled out' if impossible else '{:.3f}'.format(s),
                                                '; '.join(members[:4]) + (' ...' if len(members) > 4 else '')))
    if args.out:
        with open(args.out, 'w') as f:
            json.dump([{'group': g, 'log_score': None if imp else s, 'ruled_out': imp, 'sources': t.groups[g]}
                       for g, s, imp in ranked], f, indent=2)


def cmd_evaluate(args):
    t = classifier.BayesTable.load(args.table)
    test_sets = []
    for ds in dataset.DataSet.find(args.inp):
        if not ds.has_keys():
            continue
        g = classifier.group_of(t.groups, ds.source.full_name())
        if g is None:
            print('skipping {} (not in groups)'.format(ds.source.full_name()), file=sys.stderr)
            continue
        vecs = []
        for key in ds.iterator():
            vecs.extend(t.trans.vectors(key))
        test_sets.append((g, vecs))
    res = classifier.evaluate(t, test_sets, batch_sizes=args.batch, top_n=(1, 2, 3))
    for b, r in res.items():
        n = r['n'] or 1
        print('batch {:>4}: {:>6} trials; top-1 {:.1%}  top-2 {:.1%}  top-3 {:.1%}'.format(
            b, r['n'], r['top'][1] / n, r['top'][2] / n, r['top'][3] / n))
    if args.out:
        with open(args.out, 'w') as f:
            json.dump(res, f, indent=2)


def cmd_report(args):
    trans = _trans(args.trans)
    lines = ['| source | keys | ' + ' | '.join(trans.feature_names) + ' |',
             '|---|---:|' + '---|' * len(trans.feature_names)]
    for ds, d in _load_dists(args.inp, trans.name):
        if d.total == 0:
            continue
        curve = ds.source.curve
        from eccbias.core import curves
        try:
            c = curves.get_curve(curve, ds.source.order)
        except curves.CurveException:
            continue
        exp = tbl.uniform_expectation(trans, c)
        g = tbl.log_likelihood_vs_uniform(d, exp)
        cells = []
        for name in trans.feature_names:
            r = g.get(name)
            if r is None:
                cells.append('-')
            else:
                flag = '**' if (r['p'] is not None and r['p'] < 1e-6) or r['unexpected_values'] else ''
                cells.append('{}G={:.1f} p={}{}{}'.format(flag, r['G'], 'n/a' if r['p'] is None else
                                                         '{:.2g}'.format(r['p']),
                                                         ' +{} unexpected'.format(r['unexpected_values'])
                                                         if r['unexpected_values'] else '', flag))
        lines.append('| {} | {} | {} |'.format(ds.source.full_name(), d.total, ' | '.join(cells)))
    print('\n'.join(lines))


def main(argv=None):
    p = argparse.ArgumentParser(prog='eccbias', description='Bias analysis and origin attribution of EC keys')
    sub = p.add_subparsers(dest='cmd', required=True)

    g = sub.add_parser('gen', help='generate a labelled dataset')
    g.add_argument('-g', '--generator', required=True)
    g.add_argument('-c', '--curve', action='append', help='curve name (repeatable); default: all the generator has')
    g.add_argument('-n', '--count', type=int, default=100)
    g.add_argument('-o', '--out', required=True, help='dataset root')
    g.add_argument('-O', '--option', action='append', help='generator option key=value (e.g. variant=clamp, seed=2)')
    g.add_argument('--tag', help='appended to the source version, e.g. "run2" for an A/A replicate')
    g.add_argument('--no-sign', action='store_true')
    g.add_argument('--no-verify', action='store_true', help='skip the independent d*G == Q check of every key')
    g.add_argument('--dist-only', action='store_true',
                   help='scale mode: sharded parallel workers tally distributions on the fly and keep a key sample')
    g.add_argument('--jobs', type=int, default=None, help='worker processes for --dist-only (default: cores - 1)')
    g.add_argument('--shard-size', type=int, default=5000, help='keys per shard for --dist-only')
    g.add_argument('--sample', type=int, default=5000, help='keys kept in sample.jsonl.gz for --dist-only')
    g.add_argument('--verify-every', type=int, default=20, help='check d*G == Q on every n-th key for --dist-only')
    g.set_defaults(func=cmd_gen)

    i = sub.add_parser('inspect', help='features of one key file')
    i.add_argument('key')
    i.set_defaults(func=cmd_inspect)

    d = sub.add_parser('dist', help='compute distributions')
    d.add_argument('-i', '--inp', required=True)
    d.add_argument('-o', '--out', help='write dist and meta (without key files) into this tree instead')
    d.add_argument('-t', '--trans', action='append', default=None)
    d.set_defaults(func=cmd_dist)

    c = sub.add_parser('compare', help='compare two distributions')
    c.add_argument('a')
    c.add_argument('b')
    c.add_argument('-t', '--trans', default='scalar_v1')
    c.add_argument('--label-a', default='A')
    c.add_argument('--label-b', default='B')
    c.add_argument('--json', action='store_true')
    c.set_defaults(func=cmd_compare)

    gr = sub.add_parser('group', help='cluster sources')
    gr.add_argument('-i', '--inp', required=True)
    gr.add_argument('-o', '--out', required=True)
    gr.add_argument('-t', '--trans', default='scalar_v1')
    gr.add_argument('--threshold', type=float, default=1.0,
                    help='cut the dendrogram here; compare with the expected A/A distance in distances.json')
    gr.add_argument('--metric', choices=['marginal', 'joint'], default='marginal')
    gr.add_argument('--plots', action='store_true', help='also draw one marginal heatmap per feature')
    gr.set_defaults(func=cmd_group)

    b = sub.add_parser('build', help='build a Bayes table')
    b.add_argument('-i', '--inp', required=True, help='distributions root')
    b.add_argument('-g', '--groups', required=True)
    b.add_argument('-t', '--trans', default='scalar_v1')
    b.add_argument('-m', '--method', choices=['complex', 'naive'], default='complex')
    b.add_argument('--alpha', type=float, default=0.0)
    b.add_argument('-o', '--out', required=True)
    b.set_defaults(func=cmd_build)

    cl = sub.add_parser('classify', help='classify key files (all from one source)')
    cl.add_argument('-T', '--table', required=True)
    cl.add_argument('-o', '--out')
    cl.add_argument('keys', nargs='+')
    cl.set_defaults(func=cmd_classify)

    e = sub.add_parser('evaluate', help='accuracy on labelled datasets')
    e.add_argument('-T', '--table', required=True)
    e.add_argument('-i', '--inp', required=True)
    e.add_argument('--batch', type=int, action='append', default=None)
    e.add_argument('-o', '--out')
    e.set_defaults(func=cmd_evaluate)

    m = sub.add_parser('merge', help='sum the distributions of one source measured in several directories')
    m.add_argument('-o', '--out', required=True)
    m.add_argument('dirs', nargs='+')
    m.set_defaults(func=lambda a: __import__('eccbias.scale', fromlist=['merge_sources']).merge_sources(a.out, a.dirs))

    r = sub.add_parser('report', help='uniform-model check of each source (Markdown)')
    r.add_argument('-i', '--inp', required=True)
    r.add_argument('-t', '--trans', default='scalar_v1')
    r.set_defaults(func=cmd_report)

    args = p.parse_args(argv)
    if args.cmd == 'dist' and not args.trans:
        args.trans = ['scalar_v1', 'nonce_v1', 'encoding_v1', 'control_mod3', 'weight_v1']
    if args.cmd == 'evaluate' and not args.batch:
        args.batch = [1, 10, 100]
    args.func(args)


if __name__ == '__main__':
    main()
