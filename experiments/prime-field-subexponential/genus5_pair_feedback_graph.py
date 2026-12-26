#!/usr/bin/env python3
"""Deterministic rational pair-feedback graph on the frozen F_31 toy curve.

See genus5_pair_feedback_protocol.md. No random inputs or target DLP instances.
"""

from collections import deque
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import genus5_pair_pencil_control as base


def quadric_candidates(a, b):
    line = tuple(sum(pow(t, k, base.P) * a[j] * b[j]
                     for j, t in enumerate(base.T)) % base.P for k in range(3))
    for i, t in enumerate(base.T):
        diagonal = tuple(pow(t, k, base.P) for k in range(3))
        if base.rank((line, diagonal)) != 2:
            continue
        lam = base.cross(line, diagonal)
        entries = tuple(sum(lam[k] * pow(u, k, base.P) for k in range(3))
                        % base.P for u in base.T)
        if entries[i] != 0 or any(entries[j] == 0 for j in range(5) if j != i):
            continue
        vertex = tuple(int(j == i) for j in range(5))
        if base.rank((a, b, vertex)) != 3:
            continue
        yield lam, vertex


def canonical_cycle(nodes):
    seq = tuple(nodes)
    return min(tuple(rot[k:] + rot[:k])
               for direction in (seq, tuple(reversed(seq)))
               for rot in (direction,)
               for k in range(len(seq)))


def tree_cycle(u, v, parent):
    u_path = []
    x = u
    while x is not None:
        u_path.append(x)
        x = parent[x]
    v_path = []
    x = v
    while x is not None:
        v_path.append(x)
        x = parent[x]
    u_pos = {x: i for i, x in enumerate(u_path)}
    j = next(i for i, x in enumerate(v_path) if x in u_pos)
    i = u_pos[v_path[j]]
    return canonical_cycle(u_path[:i + 1] + list(reversed(v_path[:j])))


def graph_stats(edges):
    adj = {}
    for a, b in edges:
        adj.setdefault(a, set()).add(b)
        adj.setdefault(b, set()).add(a)
    seen = set()
    component_sizes = []
    best = None
    best_even = None
    for root in sorted(adj):
        if root not in seen:
            todo = [root]
            seen.add(root)
            size = 0
            while todo:
                u = todo.pop()
                size += 1
                for v in adj[u]:
                    if v not in seen:
                        seen.add(v)
                        todo.append(v)
            component_sizes.append(size)
        # Every-root BFS finds the shortest simple cycle and a witness.
        parent = {root: None}
        queue = deque([root])
        while queue:
            u = queue.popleft()
            for v in sorted(adj[u]):
                if v not in parent:
                    parent[v] = u
                    queue.append(v)
                elif parent[u] != v:
                    cyc = tree_cycle(u, v, parent)
                    if len(cyc) >= 3:
                        if best is None or (len(cyc), cyc) < (len(best), best):
                            best = cyc
                        if len(cyc) % 2 == 0 and (best_even is None or
                                (len(cyc), cyc) < (len(best_even), best_even)):
                            best_even = cyc
    return adj, sorted(component_sizes, reverse=True), best, best_even


def cycle_record(cycle, edges):
    if cycle is None:
        return None
    labels = []
    for u, v in zip(cycle, cycle[1:] + cycle[:1]):
        labels.append(edges[tuple(sorted((u, v)))])
    out = {"length": len(cycle), "pair_states": cycle,
           "pencil_labels": [{"quadric": lam, "ruling": ruling}
                             for lam, ruling in labels]}
    if len(cycle) % 2 == 0:
        coeff = {}
        for j, label in enumerate(labels):
            coeff[label] = coeff.get(label, 0) + (1 if j % 2 == 0 else -1)
        out["alternating_pencil_coefficients"] = [
            {"quadric": lam, "ruling": ruling, "coefficient": value}
            for (lam, ruling), value in sorted(coeff.items()) if value]
        quadrics = {lam for lam, _ in labels}
        out["canonical_ruling_identity"] = (
            all(coeff.get((lam, 0), 0) == coeff.get((lam, 1), 0)
                for lam in quadrics)
            and sum(coeff.get((lam, 0), 0) for lam in quadrics) == 0)
    return out


def run():
    pts = base.points()
    assert len(pts) == 48
    assert all(all(base.q(k, x) == 0 for k in range(3)) for x in pts)
    records = []
    totals = {"input_pairs": 0, "eligible_quadrics": 0,
              "split_four_point_candidates": 0,
              "other_rational_point_counts": 0}
    for pair in combinations(pts, 2):
        a, b = pair
        totals["input_pairs"] += 1
        for lam, vertex in quadric_candidates(a, b):
            totals["eligible_quadrics"] += 1
            fiber = set(base.plane_points(a, b, vertex))
            assert a in fiber and b in fiber
            if len(fiber) != 4:
                totals["other_rational_point_counts"] += 1
                continue
            residual = tuple(sorted(fiber - set(pair)))
            assert len(residual) == 2 and residual != pair
            totals["split_four_point_candidates"] += 1
            records.append((pair, residual, lam, (a, b, vertex)))
    assert len(records) == totals["split_four_point_candidates"]
    references = {}
    for pair, residual, lam, plane in sorted(records):
        references.setdefault(lam, plane)
    directed = set()
    for pair, residual, lam, plane in records:
        span_rank = base.rank(references[lam] + plane)
        assert span_rank in (3, 4, 5)
        ruling = int(span_rank == 4)
        directed.add((pair, residual, lam, ruling))
    assert len(directed) == len(records)
    edges = {}
    for pair, residual, lam, ruling in sorted(directed):
        assert (residual, pair, lam, ruling) in directed
        key = tuple(sorted((pair, residual)))
        label = (lam, ruling)
        assert key not in edges or edges[key] == label
        edges[key] = label
    assert len(directed) == 2 * len(edges)
    adj, component_sizes, shortest, shortest_even = graph_stats(edges)
    here = Path(__file__)
    source = Path(base.__file__)
    return {"study": "genus5-pair-feedback-graph-v1.1", "field_prime": base.P,
            "script_sha256": sha256(here.read_bytes()).hexdigest(),
            "base_source_sha256": sha256(source.read_bytes()).hexdigest(),
            "curve_point_count": len(pts), "counts": totals,
            "directed_edges": len(directed), "undirected_edges": len(edges),
            "quadric_parameter_count": len(references),
            "oriented_pencil_label_count": len(set(edges.values())),
            "active_pair_states": len(adj), "component_sizes": component_sizes,
            "cycle_rank": len(edges) - len(adj) + len(component_sizes),
            "shortest_cycle": cycle_record(shortest, edges),
            "shortest_even_cycle_found": cycle_record(shortest_even, edges)}


if __name__ == "__main__":
    print(json.dumps(run(), sort_keys=True, separators=(",", ":")))
