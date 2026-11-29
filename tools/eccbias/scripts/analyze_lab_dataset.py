#!/usr/bin/env python3
"""Turn a generated dataset tree into the committed demonstration package.

    scripts/analyze_lab_dataset.py <dataset root with keys> <output package dir>

Steps (all through the eccbias CLI/API so the package is reproducible from the keys):
  1. dist: dist.<trans>.json + meta.json (without key files) per source, for the four transformations
  2. group: clustering per transformation with dendrogram (SVG), groups.json, distances.json with the
     expected A/A distance per pair, marginal heatmaps for scalar_v1 and nonce_v1
  3. report: G tests against the uniform model (Markdown) for scalar_v1 and nonce_v1
  4. model: Bayes table built from the run1/seed1 half (training), evaluated on the run2/seed2 half
     (held-out A/A replicates), batches of 1, 10 and 100 keys / 1, 10, 100 signatures
  5. summary.json with every number the report quotes

Key material never enters the output directory; `dist` writes meta.json with an empty files list.
"""

import json
import os
import shutil
import subprocess
import sys

from eccbias.core import dataset, features, table as tbl, classifier, curves

TRANS = ['scalar_v1', 'nonce_v1', 'encoding_v1', 'control_mod3']


def run(*args):
    print('+', ' '.join(args), flush=True)
    return subprocess.run(list(args), check=True, capture_output=True, text=True).stdout


def is_train(name):
    return ' run1 ' in name or ' seed1 ' in name


def is_test(name):
    return ' run2 ' in name or ' seed2 ' in name


def main(root, out):
    os.makedirs(out, exist_ok=True)
    dist_dir = os.path.join(out, 'dist')
    groups_dir = os.path.join(out, 'groups')
    model_dir = os.path.join(out, 'model')
    for d in (dist_dir, groups_dir, model_dir):
        os.makedirs(d, exist_ok=True)

    # 1. distributions (compact JSON keeps every dist under the repository's 64 KiB data threshold)
    run('eccbias', 'dist', '-i', root, '-o', dist_dir, *sum([['-t', t] for t in TRANS], []))
    for dirpath, _, files in os.walk(dist_dir):
        for f in files:
            if f.startswith('dist.') and f.endswith('.json'):
                p = os.path.join(dirpath, f)
                with open(p) as fh:
                    d = json.load(fh)
                with open(p, 'w') as fh:
                    json.dump(d, fh, separators=(',', ':'))

    # 2. clustering
    summary = {'sources': {}, 'groups': {}, 'aa_pairs': {}, 'evaluation': {}}
    for t in TRANS:
        plots = ['--plots'] if t in ('scalar_v1', 'nonce_v1') else []
        run('eccbias', 'group', '-i', dist_dir, '-o', groups_dir, '-t', t, *plots)
        with open(os.path.join(groups_dir, 'groups.{}.json'.format(t))) as fh:
            summary['groups'][t] = json.load(fh)
        with open(os.path.join(groups_dir, 'distances.{}.json'.format(t))) as fh:
            dm = json.load(fh)
        labels = dm['labels']
        # A/A pairs: same source name with run1/run2 or seed1/seed2 swapped
        pairs = {}
        for i, a in enumerate(labels):
            if is_train(a):
                b = a.replace(' run1 ', ' run2 ').replace(' seed1 ', ' seed2 ')
                if b in labels:
                    j = labels.index(b)
                    pairs[a] = {'distance': dm['distance'][i][j], 'expected_aa': dm['expected_aa_distance'][i][j],
                                'same_group': any(a in m and b in m for m in summary['groups'][t].values())}
        summary['aa_pairs'][t] = pairs

    # records per source
    for ds in dataset.DataSet.find(dist_dir):
        name = ds.source.full_name()
        rec = {}
        for t in TRANS:
            p = ds.dist_path(t)
            if os.path.exists(p):
                rec[t] = features.Distribution.load(p).total
        summary['sources'][name] = rec

    # 3. uniform-model reports
    for t in ('scalar_v1', 'nonce_v1'):
        md = run('eccbias', 'report', '-i', dist_dir, '-t', t)
        with open(os.path.join(out, 'uniform_check.{}.md'.format(t)), 'w') as fh:
            fh.write('# G test against the uniform model: {}\n\n'.format(t) + md)

    # 4. model: train on run1/seed1, evaluate on run2/seed2 keys
    train_dir = os.path.join(out, '_train')
    test_dir = os.path.join(out, '_test')
    for d in (train_dir, test_dir):
        shutil.rmtree(d, ignore_errors=True)
    for ds in dataset.DataSet.find(dist_dir):
        name = ds.source.full_name()
        if is_train(name):
            shutil.copytree(ds.path, os.path.join(train_dir, os.path.relpath(ds.path, dist_dir)))
    for ds in dataset.DataSet.find(root):
        if is_test(ds.source.full_name()):
            os.makedirs(os.path.join(test_dir, os.path.relpath(ds.path, root)), exist_ok=True)
            for f in os.listdir(ds.path):
                os.symlink(os.path.join(ds.path, f), os.path.join(test_dir, os.path.relpath(ds.path, root), f))
    # alpha 0 keeps RSABias's "never seen = ruled out" semantics; alpha 0.5 (Laplace) is for sparse
    # joints such as nonce_v1 (4096 cells, 3000 training vectors per source), where a never-seen cell
    # of the true group otherwise rules it out as soon as a batch is large enough to hit one.
    for t in ('scalar_v1', 'nonce_v1', 'encoding_v1'):
        groups_path = os.path.join(groups_dir, 'groups.{}.json'.format(t))
        for method, alpha in (('complex', 0.0), ('complex', 0.5), ('naive', 0.5)):
            tag = '{}-a{}'.format(method, alpha)
            table_path = os.path.join(model_dir, 'table.{}.{}.json'.format(t, tag))
            run('eccbias', 'build', '-i', train_dir, '-g', groups_path, '-t', t, '-m', method, '--alpha', str(alpha),
                '-o', table_path)
            res_path = os.path.join(model_dir, 'evaluation.{}.{}.json'.format(t, tag))
            out_txt = run('eccbias', 'evaluate', '-T', table_path, '-i', test_dir, '--batch', '1', '--batch', '10',
                          '--batch', '100', '-o', res_path)
            print(t, tag)
            print(out_txt)
            with open(res_path) as fh:
                summary['evaluation'].setdefault(t, {})[tag] = json.load(fh)
            if alpha > 0:
                os.remove(table_path)  # smoothed tables enumerate the whole space (MBs); rebuild with `eccbias build`
    shutil.rmtree(train_dir)
    shutil.rmtree(test_dir)

    with open(os.path.join(out, 'summary.json'), 'w') as fh:
        json.dump(summary, fh, indent=1, sort_keys=True)
    print('wrote', out)


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
