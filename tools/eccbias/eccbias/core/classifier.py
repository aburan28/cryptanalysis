"""Bayes classification of a key's source group from feature distributions.

The model is the RSABias one: per group g, P(feature vector v | g) estimated from the training
distributions of the group's sources. "complex" (joint) uses the full vector; "naive" multiplies
per-feature marginals. A key's score for g is P(v | g) (equal priors); several keys from one source
multiply (sum of logs). A score of 0 means the group never produced that vector in training ("ruled
out"), which RSABias calls an impossible group. `alpha` > 0 adds Laplace smoothing instead, in which
case nothing is ever ruled out.

The table is stored as JSON: {"transformation", "method", "alpha", "groups": [...], "features": [...],
"records": {g: n}, "cells": {vector-string: [p_g...]}} for the joint model, or per-feature marginals
for the naive one. No pickles.
"""

import json
import math
import itertools

from eccbias.core.features import Distribution, _key_to_str, _str_to_key


class ClassifierException(Exception):
    pass


def group_of(groups, source_name):
    for g, members in groups.items():
        if source_name in members:
            return g
    return None


class BayesTable:

    def __init__(self, trans, groups, method='complex', alpha=0.0):
        self.trans = trans
        self.groups = {str(g): list(m) for g, m in groups.items()}
        self.group_ids = sorted(self.groups)
        self.method = method
        self.alpha = float(alpha)
        self.records = {g: 0 for g in self.group_ids}
        self.joint = {g: Distribution(trans.name, trans.feature_names, level=trans.level) for g in self.group_ids}
        self.cells = None
        self.marginal_cells = None

    # --- building ----------------------------------------------------------------------------

    def add_distribution(self, source_name, dist):
        g = group_of(self.groups, source_name)
        if g is None:
            raise ClassifierException('Source "{}" is in no group'.format(source_name))
        if dist.name != self.trans.name:
            raise ClassifierException('Distribution {} does not match transformation {}'.format(
                dist.name, self.trans.name))
        self.joint[g] = self.joint[g].add(dist)
        self.records[g] += dist.total

    def build(self):
        values = self.trans.values()
        n_cells = 1
        for v in values:
            n_cells *= len(v)
        if self.method == 'complex':
            self.cells = {}
            seen = set()
            for g in self.group_ids:
                seen.update(self.joint[g].counts)
            # enumerate only vectors that occur or, with smoothing, the whole space (if small)
            space = itertools.product(*values) if (self.alpha > 0 and n_cells <= 200000) else seen
            for vec in space:
                vec = tuple(vec)
                probs = []
                for g in self.group_ids:
                    c = self.joint[g].counts.get(vec, 0)
                    n = self.records[g]
                    probs.append((c + self.alpha) / (n + self.alpha * n_cells) if n + self.alpha * n_cells > 0 else 0.0)
                self.cells[_key_to_str(vec)] = probs
        else:
            self.marginal_cells = []
            for i, fvals in enumerate(values):
                table = {}
                for val in set(fvals) | {k[i] for g in self.group_ids for k in self.joint[g].counts}:
                    probs = []
                    for g in self.group_ids:
                        c = self.joint[g].marginal(i).counts.get((val,), 0)
                        n = self.records[g]
                        denom = n + self.alpha * len(fvals)
                        probs.append((c + self.alpha) / denom if denom > 0 else 0.0)
                    table[json.dumps(val)] = probs
                self.marginal_cells.append(table)
        return self

    # --- scoring -----------------------------------------------------------------------------

    def score_vector(self, vec):
        """P(vec | g) for every group, aligned with group_ids."""
        vec = tuple(vec)
        if self.method == 'complex':
            probs = self.cells.get(_key_to_str(vec))
            if probs is None:
                # never seen anywhere: smoothing floor or zero for all
                return [self.alpha / (self.records[g] + self.alpha) if self.alpha > 0 else 0.0 for g in self.group_ids]
            return list(probs)
        probs = [1.0] * len(self.group_ids)
        for i, val in enumerate(vec):
            row = self.marginal_cells[i].get(json.dumps(val))
            if row is None:
                return [0.0] * len(self.group_ids)
            probs = [p * q for p, q in zip(probs, row)]
        return probs

    def log_scores(self, vectors):
        """Sum of log P(v | g) over several vectors (several keys or signatures of one source)."""
        totals = [0.0] * len(self.group_ids)
        for vec in vectors:
            for i, p in enumerate(self.score_vector(vec)):
                totals[i] += math.log(p) if p > 0 else -math.inf
        return totals

    def classify(self, vectors):
        """Groups ranked by combined score: list of (group, log score, impossible?)."""
        ls = self.log_scores(vectors)
        ranked = sorted(zip(self.group_ids, ls), key=lambda t: -t[1])
        return [(g, s, s == -math.inf) for g, s in ranked]

    # --- storage -----------------------------------------------------------------------------

    def to_dict(self):
        d = {'transformation': self.trans.spec, 'method': self.method, 'alpha': self.alpha,
             'groups': self.groups, 'group_ids': self.group_ids, 'records': self.records}
        if self.method == 'complex':
            d['cells'] = self.cells
        else:
            d['marginal_cells'] = self.marginal_cells
        return d

    def save(self, path):
        with open(path, 'w') as f:
            json.dump(self.to_dict(), f)

    @staticmethod
    def load(path):
        from eccbias.core.features import Transformation
        with open(path) as f:
            d = json.load(f)
        t = BayesTable(Transformation(d['transformation']), d['groups'], d['method'], d['alpha'])
        t.records = {g: int(v) for g, v in d['records'].items()}
        t.cells = d.get('cells')
        t.marginal_cells = d.get('marginal_cells')
        return t


def evaluate(table, test_sets, batch_sizes=(1, 10, 100), top_n=(1, 2, 3), rng=None):
    """Accuracy of the table on labelled test datasets, alone and in batches of keys of one source.

    test_sets: list of (group, [vectors]) where vectors come from keys of one source.
    Returns {batch_size: {'n': count, 'top': {k: correct}, 'per_group': {g: {'n', 'correct'}}}}.
    """
    import random
    rng = rng or random.Random(0)
    results = {}
    for b in batch_sizes:
        res = {'n': 0, 'top': {k: 0 for k in top_n}, 'per_group': {}}
        for group, vectors in test_sets:
            vectors = list(vectors)
            rng.shuffle(vectors)
            for start in range(0, len(vectors) - b + 1, b):
                ranked = table.classify(vectors[start:start + b])
                order = [g for g, _, _ in ranked]
                res['n'] += 1
                pg = res['per_group'].setdefault(group, {'n': 0, 'correct': 0})
                pg['n'] += 1
                for k in top_n:
                    if group in order[:k]:
                        res['top'][k] += 1
                if order[0] == group:
                    pg['correct'] += 1
        results[b] = res
    return results
