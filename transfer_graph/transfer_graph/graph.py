"""Graph data model: nodes, edges, layers and serialization (algorithm A35).

Mirrors spec section 3.

* Node = one F_p-isomorphism class of curve or p.p. abelian variety.
* Edge = one transfer or isogeny.
* Layers: 1 = isogeny class of E (elliptic, trace t); 2 = genus 2;
  3 = genus 3 (hyperelliptic and plane quartic, kept distinct); 4 = genus 4.

Serialization is plain JSON so the deliverable is inspectable and diffable.
"""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field
from typing import Dict, List, Optional


@dataclass
class Node:
    node_id: str
    layer: int
    genus: int
    model: str                      # "weierstrass" | "hyperelliptic" | "plane_quartic" | "canonical_g4"
    l_poly: List[int]               # ascending, L(0)=1
    hyperelliptic: bool
    equation: Optional[str] = None
    isogeny_decomposition: Optional[str] = None
    end_ring: Optional[dict] = None  # conductor of End(E) in the maximal order, etc.
    invariants: Optional[dict] = None


@dataclass
class Edge:
    edge_id: str
    source: str
    target: str
    type: str                       # "l_isogeny" | "frey_kani" | "hlp" | "triple" | "cover"
    degree: int
    gluing_data: Optional[dict] = None
    degenerate: bool = False
    construction_cost: Optional[dict] = None   # {"seconds": ..., "asymptotic": "..."}
    evaluation_cost: Optional[dict] = None
    target_attack_cost: Optional[dict] = None  # {"log2_group_ops": ..., "method": ...}
    beats_rho: bool = False


@dataclass
class TransferGraph:
    p: int
    base_curve: dict                         # the elliptic curve E: {a4,a6,trace,order}
    library_versions: dict
    seed: int
    nodes: Dict[str, Node] = field(default_factory=dict)
    edges: Dict[str, Edge] = field(default_factory=dict)
    bounds: dict = field(default_factory=dict)   # N per layer, exhaustive ceiling, etc.
    notes: List[str] = field(default_factory=list)

    def add_node(self, node: Node) -> str:
        self.nodes[node.node_id] = node
        return node.node_id

    def add_edge(self, edge: Edge) -> str:
        self.edges[edge.edge_id] = edge
        return edge.edge_id

    # -- queries -----------------------------------------------------------
    def nodes_in_layer(self, layer: int) -> List[Node]:
        return [n for n in self.nodes.values() if n.layer == layer]

    def any_beats_rho(self) -> List[Edge]:
        return [e for e in self.edges.values() if e.beats_rho]

    # -- serialization -----------------------------------------------------
    def to_dict(self) -> dict:
        return {
            "schema": "transfer_graph/v1",
            "p": self.p,
            "base_curve": self.base_curve,
            "library_versions": self.library_versions,
            "seed": self.seed,
            "bounds": self.bounds,
            "notes": self.notes,
            "nodes": [asdict(n) for n in self.nodes.values()],
            "edges": [asdict(e) for e in self.edges.values()],
        }

    def to_json(self, indent: int = 2) -> str:
        return json.dumps(self.to_dict(), indent=indent, sort_keys=False)

    @classmethod
    def from_dict(cls, d: dict) -> "TransferGraph":
        g = cls(
            p=d["p"],
            base_curve=d["base_curve"],
            library_versions=d.get("library_versions", {}),
            seed=d.get("seed", 0),
            bounds=d.get("bounds", {}),
            notes=d.get("notes", []),
        )
        for n in d.get("nodes", []):
            g.add_node(Node(**n))
        for e in d.get("edges", []):
            g.add_edge(Edge(**e))
        return g
