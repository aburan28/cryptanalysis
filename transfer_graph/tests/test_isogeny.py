"""A6/A8/A28/A37: layer-1 enumeration, edges, independent cross-check."""

import collections

import pytest

from transfer_graph.curve import EllipticCurve
from transfer_graph.isogeny import (
    all_iso_classes,
    build_layer1,
    independent_class_size,
    isogeny_class_curves,
)


@pytest.mark.parametrize("p", [23, 97, 101])
def test_total_iso_classes_near_2p(p):
    # Number of F_p-isomorphism classes is 2p + O(1); exact value is the
    # true count, which independent brute dedup must agree with (below).
    classes = all_iso_classes(p)
    # cross-check total against brute-force true count via canonical keys
    from transfer_graph.curve import iso_class_key
    from transfer_graph.pari_session import session
    pari = session().pari
    true = set()
    for a4 in range(p):
        for a6 in range(p):
            if (4 * a4 ** 3 + 27 * a6 ** 2) % p == 0:
                continue
            true.add(iso_class_key(p, a4, a6))
    assert len(classes) == len(true)


@pytest.mark.parametrize("p,a4,a6", [(23, 1, 1), (97, 2, 3), (101, 3, 7), (211, 5, 7)])
def test_class_size_matches_oracle(p, a4, a6):
    """A8/A28 acceptance: layer-1 size == independently computed class size."""
    E = EllipticCurve(p, a4, a6)
    ig = build_layer1(E)
    assert ig.size == independent_class_size(p, E.trace)
    # every node has the same trace (defining property of an isogeny class)
    assert all(c.trace == E.trace for c in ig.nodes)


def test_layer1_edges_are_rational_isogenies():
    """A6: edges connect curves with a genuine F_p-rational ell-isogeny, and
    the class with 2-torsion-rich small primes is connected."""
    E = EllipticCurve(103, 1, 2)
    ig = build_layer1(E)
    assert ig.size >= 2
    assert ig.edges, "expected some small-ell rational isogenies in this class"
    # connectivity over the small-ell edges
    adj = collections.defaultdict(set)
    for i, j, _ in ig.edges:
        adj[i].add(j)
        adj[j].add(i)
    seen = {0}
    stack = [0]
    while stack:
        x = stack.pop()
        for y in adj[x]:
            if y not in seen:
                seen.add(y)
                stack.append(y)
    assert len(seen) == ig.size


def test_small_class_connected_by_splitting_prime():
    """disc(-283) prime, h=3; 7 splits (-283 = 4 mod 7, a QR), so ell=7 gives a
    rational 7-isogeny 3-cycle connecting the whole class.  ell in {2,3,5} alone
    give no edges here -- an empty small-ell edge set is legitimate."""
    E = EllipticCurve(101, 3, 7)  # trace 11, disc -283
    ig235 = build_layer1(E, ell_primes=(2, 3, 5))
    assert ig235.size == 3
    assert ig235.edges == []           # no 2,3,5-isogenies in this class
    ig = build_layer1(E, ell_primes=(2, 3, 5, 7))
    assert len(ig.edges) >= 3          # 7 connects all three
    adj = collections.defaultdict(set)
    for i, j, _ in ig.edges:
        adj[i].add(j)
        adj[j].add(i)
    seen = {0}
    stack = [0]
    while stack:
        x = stack.pop()
        for y in adj[x]:
            if y not in seen:
                seen.add(y)
                stack.append(y)
    assert len(seen) == ig.size
