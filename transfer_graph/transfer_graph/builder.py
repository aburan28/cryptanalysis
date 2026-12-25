"""Assemble the transfer graph (milestone M1: layer 1 + existence filter).

M1 scope (spec section 7, item 1): build layer 1 (the F_p-isogeny class of E,
wired by ell-isogenies) and run the Honda-Tate existence filter for the
genus-2 cofactors, emitting the admissible genus-2 isogeny classes as layer-2
nodes with their edges.  Every emitted node carries an L-polynomial divisible by
L_E (verified), and the layer-1 count is cross-checkable against an independent
oracle.

Construction of the actual genus-2 curves (Frey-Kani) is M2+; M1 populates the
graph with the *existence* layer and the cost estimates per candidate.
"""

from __future__ import annotations

from typing import Optional

from . import lpoly
from .costmodel import evaluate_edge, target_attack_estimate
from .curve import EllipticCurve
from .graph import Edge, Node, TransferGraph
from .isogeny import build_layer1
from .modes import DEFAULT_EXHAUSTIVE_MAX_P, Mode, select_mode
from .modes import ModeSpec
from .pari_session import session


def build_m1(
    E: EllipticCurve,
    ell_primes=(2, 3, 5, 7),
    exhaustive_max_p: int = DEFAULT_EXHAUSTIVE_MAX_P,
    include_existence: bool = True,
) -> TransferGraph:
    """Build layer 1 and the genus-2 existence layer for E."""
    sess = session()
    pc = E.point_count()
    g = TransferGraph(
        p=E.p,
        base_curve={"a4": E.a4, "a6": E.a6, "trace": pc.trace, "order": pc.order,
                    "sea_seconds": pc.seconds, "sea_method": pc.method},
        library_versions=sess.versions().as_dict(),
        seed=sess.seed,
        bounds={"exhaustive_max_p": exhaustive_max_p, "ell_primes": list(ell_primes)},
    )

    layer1_spec = ModeSpec.of(Mode.EXHAUSTIVE, exhaustive_max_p=exhaustive_max_p)
    mode1 = select_mode(E.p, None, layer1_spec)
    g.notes.append(f"layer1 mode={mode1.value}")

    if mode1 is Mode.EXHAUSTIVE:
        ig = build_layer1(E, ell_primes=ell_primes)
        idx_to_id = {}
        for i, c in enumerate(ig.nodes):
            nid = f"g1:{c.j}:{c.a4}:{c.a6}"
            idx_to_id[i] = nid
            g.add_node(Node(
                node_id=nid, layer=1, genus=1, model="weierstrass",
                l_poly=[1, -c.trace, E.p], hyperelliptic=False,
                equation=f"y^2 = x^3 + {c.a4}*x + {c.a6}",
                isogeny_decomposition="E (simple)",
                invariants={"j": c.j, "trace": c.trace},
            ))
        for (i, j, ell) in ig.edges:
            g.add_edge(Edge(
                edge_id=f"iso:{idx_to_id[i]}->{idx_to_id[j]}:{ell}",
                source=idx_to_id[i], target=idx_to_id[j],
                type="l_isogeny", degree=ell,
                construction_cost={"asymptotic": f"O(ell)=O({ell}) Velu"},
            ))
        g.bounds["layer1_size"] = ig.size
    else:
        # targeted mode: the single base node (full enumeration infeasible)
        nid = f"g1:{E.j_invariant()}:{E.a4}:{E.a6}"
        g.add_node(Node(
            node_id=nid, layer=1, genus=1, model="weierstrass",
            l_poly=[1, -pc.trace, E.p], hyperelliptic=False,
            equation=f"y^2 = x^3 + {E.a4}*x + {E.a6}",
            isogeny_decomposition="E (simple)",
            invariants={"j": E.j_invariant(), "trace": pc.trace},
        ))
        g.notes.append("layer1: full enumeration infeasible at this p (A8 is E-only); "
                       "base node only")
        g.bounds["layer1_size"] = None

    if include_existence:
        _add_genus2_existence(g, E, exhaustive_max_p)
    return g


def _add_genus2_existence(g: TransferGraph, E: EllipticCurve, exhaustive_max_p: int) -> None:
    base_id = f"g1:{E.j_invariant()}:{E.a4}:{E.a6}"
    cands = lpoly.existence_filter_genus2(E.p, E.trace)
    admissible = [c for c in cands if c.admissible]
    g.bounds["genus2_candidates"] = len(cands)
    g.bounds["genus2_admissible"] = len(admissible)
    attack = target_attack_estimate(E.p, genus=2, model="hyperelliptic")
    ell = E.order  # subgroup of prime order ~ p; use order as proxy for ell~p
    for c in admissible:
        nid = f"g2:cof_t={c.cofactor_trace}:Lc={'_'.join(map(str, c.l_poly))}"
        # L_E | L_C verified by construction + checked here
        assert lpoly.divides([1, -E.trace, E.p], c.l_poly)
        g.add_node(Node(
            node_id=nid, layer=2, genus=2, model="abelian_surface(ExE')",
            l_poly=c.l_poly, hyperelliptic=True,
            isogeny_decomposition=f"E x E'(trace {c.cofactor_trace})",
            invariants={"point_counts_k1_k2": c.point_counts,
                        "cofactor_trace": c.cofactor_trace,
                        "split_product": c.is_product_obstruction},
        ))
        verdict = evaluate_edge(E.p, ell, attack)
        if verdict.beats_rho:
            g.notes.append(
                f"ESCALATE beats_rho on {nid}: total={verdict.total_transfer_log2:.1f} "
                f"< rho={verdict.rho_log2:.1f} bits -- bug or result, see README section 'beats_rho'")
        g.add_edge(Edge(
            edge_id=f"frey_kani_existence:{base_id}->{nid}",
            source=base_id, target=nid,
            type="frey_kani", degree=0,
            gluing_data={"stage": "existence-only (Honda-Tate); construction is M2+"},
            degenerate=bool(c.is_product_obstruction),
            target_attack_cost={"log2_group_ops": attack.log2_group_ops,
                                "method": attack.method,
                                "constant_fitted": attack.constant_fitted},
            beats_rho=verdict.beats_rho,
        ))
