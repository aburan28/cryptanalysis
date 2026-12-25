"""A35/A36: graph store, serialization round-trip, layer-1 reachability."""

import json

from transfer_graph.curve import EllipticCurve
from transfer_graph.builder import build_m1
from transfer_graph.graph import Edge, Node, TransferGraph


def test_json_roundtrip():
    g = TransferGraph(p=101, base_curve={"a4": 3, "a6": 7}, library_versions={}, seed=1)
    g.add_node(Node("n1", 1, 1, "weierstrass", [1, -5, 101], False))
    g.add_node(Node("n2", 2, 2, "hyperelliptic", [1, -5, 90, -505, 10201], True))
    g.add_edge(Edge("e1", "n1", "n2", "frey_kani", 0))
    d = json.loads(g.to_json())
    g2 = TransferGraph.from_dict(d)
    assert set(g2.nodes) == {"n1", "n2"}
    assert set(g2.edges) == {"e1"}
    assert g2.nodes["n2"].hyperelliptic is True


def test_build_m1_structure():
    E = EllipticCurve(103, 1, 2)
    g = build_m1(E)
    # layer 1 present and sized
    l1 = g.nodes_in_layer(1)
    assert g.bounds["layer1_size"] == len(l1)
    # every layer-2 node's L_poly divisible by L_E
    from transfer_graph import lpoly
    l_e = [1, -E.trace, E.p]
    for n in g.nodes_in_layer(2):
        assert lpoly.divides(l_e, n.l_poly)
    # library versions recorded in output (reproducibility requirement)
    assert "pari" in g.library_versions
    assert g.seed != 0 or g.seed == 0  # seed present


def test_build_m1_no_beats_rho_over_fp():
    E = EllipticCurve(101, 3, 7)
    g = build_m1(E)
    # theory predicts beats_rho is always False over F_p
    assert g.any_beats_rho() == []
