#!/usr/bin/env python3
"""Exact rational cycle-relation quotient on the frozen F_31 feedback graph.

See genus5_feedback_relation_quotient_protocol.md. No random inputs.
"""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import genus5_pair_feedback_graph as graph


def build_edges():
    base = graph.base
    pts = base.points()
    assert len(pts) == 48
    records = []
    for a, b in combinations(pts, 2):
        for lam, vertex in graph.quadric_candidates(a, b):
            fiber = set(base.plane_points(a, b, vertex))
            if len(fiber) == 4:
                pair = (a, b)
                residual = tuple(sorted(fiber - {a, b}))
                assert len(residual) == 2
                records.append((pair, residual, lam, (a, b, vertex)))
    references = {}
    for pair, residual, lam, plane in sorted(records):
        references.setdefault(lam, plane)
    edges = {}
    directed = set()
    for pair, residual, lam, plane in records:
        rank = base.rank(references[lam] + plane)
        assert rank in (3, 4, 5)
        label = (lam, int(rank == 4))
        directed.add((pair, residual, label))
        key = tuple(sorted((pair, residual)))
        assert key not in edges or edges[key] == label
        edges[key] = label
    assert len(records) == 4000 and len(edges) == 2000
    assert len(directed) == 4000
    assert all((residual, pair, label) in directed
               for pair, residual, label in directed)
    assert len(set(edges.values())) == 156
    return edges


def components(edges):
    adj = defaultdict(set)
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    seen = set()
    for root in sorted(adj):
        if root in seen:
            continue
        todo = [root]
        seen.add(root)
        vertices = []
        while todo:
            u = todo.pop()
            vertices.append(u)
            for v in sorted(adj[u]):
                if v not in seen:
                    seen.add(v)
                    todo.append(v)
        vertex_set = set(vertices)
        yield sorted(vertices), [e for e in sorted(edges)
                                 if e[0] in vertex_set]


def nullspace(rows):
    """RREF over Q; return (rank, canonical free-column basis)."""
    a = [[Fraction(x) for x in row] for row in rows]
    n = len(a[0])
    pivots = []
    for col in range(n):
        h = len(pivots)
        pivot = next((i for i in range(h, len(a)) if a[i][col]), None)
        if pivot is None:
            continue
        a[h], a[pivot] = a[pivot], a[h]
        scale = a[h][col]
        a[h] = [x / scale for x in a[h]]
        for i in range(len(a)):
            if i != h and a[i][col]:
                scale = a[i][col]
                a[i] = [x - scale * y for x, y in zip(a[i], a[h])]
        pivots.append(col)
        if len(pivots) == len(a):
            break
    free = [j for j in range(n) if j not in pivots]
    basis = []
    for j in free:
        v = [Fraction(0) for _ in range(n)]
        v[j] = Fraction(1)
        for i, pivot in enumerate(pivots):
            v[pivot] = -a[i][j]
        assert all(sum(Fraction(x) * y for x, y in zip(row, v)) == 0
                   for row in rows)
        basis.append(v)
    return len(pivots), basis


def quotient_vector(coefficients, component_edges, edges, quadrics):
    labels = defaultdict(Fraction)
    for value, edge in zip(coefficients, component_edges):
        labels[edges[edge]] += value
    assert sum(labels.values()) == 0
    differences = [labels[(lam, 0)] - labels[(lam, 1)]
                   for lam in quadrics]
    canonical_sum = sum(labels[(lam, 0)] for lam in quadrics)
    return tuple(differences + [canonical_sum]), labels


def add_to_span(vector, pivots):
    v = list(vector)
    for pivot in sorted(pivots):
        factor = v[pivot]
        if factor:
            v = [x - factor * y for x, y in zip(v, pivots[pivot])]
    first = next((i for i, x in enumerate(v) if x), None)
    if first is None:
        return False
    scale = v[first]
    pivots[first] = [x / scale for x in v]
    return True


def number(x):
    return str(x.numerator) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"


def witness_record(coefficients, component_edges, edges, labels):
    return {
        "edge_coefficients": [
            {"pair_states": edge, "pencil": {"quadric": edges[edge][0],
                                             "ruling": edges[edge][1]},
             "coefficient": number(value)}
            for value, edge in zip(coefficients, component_edges) if value],
        "pencil_coefficients": [
            {"quadric": lam, "ruling": ruling, "coefficient": number(value)}
            for (lam, ruling), value in sorted(labels.items()) if value],
    }


def run():
    edges = build_edges()
    quadrics = sorted({lam for lam, _ in edges.values()})
    component_list = list(components(edges))
    assert len(component_list) == 96
    quotient_pivots = {}
    kernel_dim = 0
    canonical_count = 0
    noncanonical_count = 0
    noncanonical_components = 0
    first_witness = None
    for vertices, component_edges in component_list:
        index = {v: i for i, v in enumerate(vertices)}
        matrix = [[0] * len(component_edges) for _ in vertices]
        for j, (u, v) in enumerate(component_edges):
            matrix[index[u]][j] = 1
            matrix[index[v]][j] = 1
        rank, basis = nullspace(matrix)
        assert rank + len(basis) == len(component_edges)
        kernel_dim += len(basis)
        this_noncanonical = False
        for vector in basis:
            qv, labels = quotient_vector(vector, component_edges, edges, quadrics)
            if any(qv):
                noncanonical_count += 1
                this_noncanonical = True
                add_to_span(qv, quotient_pivots)
                if first_witness is None:
                    first_witness = witness_record(vector, component_edges,
                                                   edges, labels)
            else:
                canonical_count += 1
        noncanonical_components += int(this_noncanonical)
    here = Path(__file__)
    source = Path(graph.__file__)
    base_source = Path(graph.base.__file__)
    return {"study": "genus5-feedback-relation-quotient-v1",
            "script_sha256": sha256(here.read_bytes()).hexdigest(),
            "graph_source_sha256": sha256(source.read_bytes()).hexdigest(),
            "base_source_sha256": sha256(base_source.read_bytes()).hexdigest(),
            "field_prime": graph.base.P, "graph_edges": len(edges),
            "graph_components": len(component_list),
            "oriented_labels": len(set(edges.values())),
            "signless_incidence_kernel_dim_Q": kernel_dim,
            "canonical_basis_vectors": canonical_count,
            "noncanonical_basis_vectors": noncanonical_count,
            "components_with_noncanonical_basis_vector": noncanonical_components,
            "formal_label_quotient_rank_Q": len(quotient_pivots),
            "first_noncanonical_witness": first_witness}


if __name__ == "__main__":
    print(json.dumps(run(), sort_keys=True, separators=(",", ":")))
