"""A1-A40 algorithm registry: modes, status and tests (spec section 11).

This is the single source of truth for the coverage table.  Each entry declares
the modes the algorithm supports (E / T / Est, enforced in code via ``modes``),
its implementation status, and the test(s) that cover it.  The README coverage
table is generated from here (``python3 -m transfer_graph.registry``), so the
table can never drift from the declared modes.

Status vocabulary (spec requirement): implemented-and-tested / budgeted /
estimate-only / not-started.  An algorithm is never "implemented-and-tested"
without a test naming it.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import List, Tuple

from .modes import Mode, modes_str


IMPLEMENTED = "implemented+tested"
BUDGETED = "budgeted"
ESTIMATE_ONLY = "estimate-only"
PARTIAL = "partial"
NOT_STARTED = "not-started"


@dataclass(frozen=True)
class Algo:
    code: str
    name: str
    modes: Tuple[Mode, ...]
    status: str
    tests: str
    note: str = ""

    @property
    def modes_label(self) -> str:
        return modes_str(self.modes)


E, T, Est = Mode.EXHAUSTIVE, Mode.TARGETED, Mode.ESTIMATE_ONLY

REGISTRY: List[Algo] = [
    # A. Field and curve arithmetic
    Algo("A1", "Arbitrary-precision F_p / F_{p^k} arithmetic", (E, T), IMPLEMENTED,
         "test_arithmetic.py", "PARI t_INTMOD/t_FFELT; never fixed-width ints"),
    Algo("A2", "Elliptic-curve group law over F_p and extensions", (E, T), IMPLEMENTED,
         "test_curve.py", "PARI ellinit/elladd/ellmul"),
    Algo("A3", "SEA point counting (trace t, #E)", (E, T), IMPLEMENTED,
         "test_curve.py::test_sea", "ellsea; 1024-bit needs seadata-big (budgeted)"),
    Algo("A4", "Budgeted factorisation (ECM+NFS) of t^2-4p", (E, T, Est), PARTIAL,
         "test_endomorphism.py", "PARI factor/ECM present; NFS (CADO) absent -> budgeted/Est"),
    Algo("A5", "Endomorphism ring, conductor, volcano climbing", (E, T), PARTIAL,
         "test_endomorphism.py", "conductor from factored t^2-4p; climbing budgeted"),
    # B. Isogenies (genus 1)
    Algo("A6", "ell-isogeny via Velu/sqrt-Velu, modular poly Phi_ell", (E, T), IMPLEMENTED,
         "test_isogeny.py::test_layer1_edges", "ellmodulareqn + polrootsmod"),
    Algo("A7", "Volcano navigation (horizontal/vertical)", (E,), PARTIAL,
         "test_endomorphism.py", "edges labelled; full climb not started"),
    Algo("A8", "Isogeny-class enumeration (all trace-t curves)", (E,), IMPLEMENTED,
         "test_isogeny.py::test_class_size_matches_oracle", "j+twist; cross-checked vs brute dedup"),
    Algo("A9", "ell-isogeny graph expansion/mixing check (reproduce 9.2)", (E,), PARTIAL,
         "test_isogeny.py::test_connected", "graph built; mixing metric not started"),
    # C. Torsion, pairings, gluing data
    Algo("A10", "ell-torsion, torsion-field degree k, Weil/Tate pairing", (E, T), PARTIAL,
         "test_torsion.py", "elltors/ellweilpairing wired; degree-k map partial"),
    Algo("A11", "Galois-compatible anti-isometry enumeration E[n]->E'[n]", (E, T), NOT_STARTED,
         "-", "Frey-Kani input; X_E^-(n) parametrisation for n<=5 pending (M3)"),
    # D. Genus-2 construction
    Algo("A12", "Frey-Kani (n,n)-gluing: Richelot(2), explicit(3), theta(gen)", (E, T), NOT_STARTED,
         "-", "M2/M3"),
    Algo("A13", "Igusa-Clebsch invariants + dedup", (E, T), PARTIAL,
         "test_invariants.py", "PARI genus2igusa wired; dedup helper present"),
    Algo("A14", "Mestre reconstruction (curve from invariants)", (E, T), NOT_STARTED, "-", "M2"),
    Algo("A15", "(ell,ell)-isogenies between genus-2 Jacobians", (E, T), NOT_STARTED, "-", "AVIsogenies absent; M3"),
    # E. Genus-3 construction
    Algo("A16", "HLP gluing (E to genus-2 Jac along 2-torsion)", (E, T), NOT_STARTED, "-", "M4"),
    Algo("A17", "Triple-elliptic gluing (E x E' x E'')", (E,), NOT_STARTED, "-", "M4"),
    Algo("A18", "Trigonal (2,2,2)-isogeny hyperell->quartic (reproduce 9.1)", (E, T), NOT_STARTED, "-", "M4; ca-ic hec has quartic IC"),
    Algo("A19", "Dixmier-Ohno / Shioda invariants + dedup", (E, T), NOT_STARTED, "-", "M4"),
    Algo("A20", "Quartic reconstruction from Dixmier-Ohno", (E,), NOT_STARTED, "-", "M4"),
    # F. Genus-4 and general covers
    Algo("A21", "Cover enumeration: Riemann-Hurwitz + monodromy tuples", (E,), NOT_STARTED, "-", "M6 budgeted"),
    Algo("A22", "Field-of-definition / descent check for covers", (E,), NOT_STARTED, "-", "M6"),
    # G. Existence filter and L-polynomials
    Algo("A23", "Honda-Tate Weil-poly enumeration (dim g-1 cofactors)", (E, T), PARTIAL,
         "test_lpoly.py::test_existence_filter", "genus-2 elliptic cofactor done; dim-2 cofactor (g3) pending"),
    Algo("A24", "Divisibility test: does L_E divide L_C", (E, T), IMPLEMENTED,
         "test_lpoly.py::test_divides", "exact integer polynomial division"),
    Algo("A25", "L-poly verification [L_C(1)]D=0 on random divisors", (E, T), PARTIAL,
         "test_lpoly.py::test_l_value", "interface + L(1); divisor arithmetic with M2+"),
    Algo("A26", "Jacobian-existence obstructions (HNR g2, Howe g3)", (E, T), PARTIAL,
         "test_lpoly.py::test_point_counts", "point-count + Waterhouse necessary conds; full HNR split pending"),
    Algo("A27", "LMFDB cross-check oracle", (E,), PARTIAL,
         "test_oracle.py", "local av_fq index + API hooks; dataset env-gated"),
    Algo("A28", "Brute-force sweep (all genus-g curves, test divisibility)", (E,), PARTIAL,
         "test_isogeny.py::test_class_size_matches_oracle", "genus-1 brute dedup done; genus-2 sweep pending"),
    # H. Attacks and cost model
    Algo("A29", "Pollard rho (on E and in Jac)", (E, Est), PARTIAL,
         "test_costmodel.py::test_rho", "rho cost formula; reuse ca-ic rho for execution"),
    Algo("A30", "Genus-2 index calculus (GTTD, double large primes)", (E, Est), PARTIAL,
         "test_costmodel.py", "estimate wired; execution via ca-ic hec"),
    Algo("A31", "Genus-3 hyperelliptic index calculus", (E, Est), PARTIAL,
         "test_costmodel.py", "estimate wired; execution via ca-ic hec"),
    Algo("A32", "Diem non-hyperelliptic (quartic) index calculus", (E, Est), PARTIAL,
         "test_costmodel.py", "estimate wired; execution via ca-ic hec c34"),
    Algo("A33", "Semaev summation polys + user's F4 Groebner solver", (E,), NOT_STARTED,
         "-", "must use f4_fp (spec 6.3)"),
    Algo("A34", "Cost-constant fitting + extrapolation", (E, T, Est), PARTIAL,
         "test_costmodel.py", "extrapolation done; fitting from benchmarks pending (M5)"),
    # I. Graph and orchestration
    Algo("A35", "Graph store (nodes/edges/layers) + serialization", (E, T), IMPLEMENTED,
         "test_graph.py", "JSON v1 round-trip"),
    Algo("A36", "Reachability and path-cost analysis", (E, T), PARTIAL,
         "test_graph.py::test_layer1_reachable", "layer-1 connectivity; full path cost M5"),
    Algo("A37", "Global deduplication by invariants", (E, T), PARTIAL,
         "test_isogeny.py", "layer-1 iso key done; higher-genus invariants M2+"),
    Algo("A38", "Coverage report (gluing vs brute-force ground truth)", (E,), NOT_STARTED, "-", "M5"),
    Algo("A39", "beats_rho evaluation + escalation", (E, T, Est), IMPLEMENTED,
         "test_costmodel.py::test_beats_rho", "honest boolean + escalation + gap_bits"),
    # J. Formalisation
    Algo("A40", "Lean statements/proofs of core lemmas", (Est,), NOT_STARTED,
         "-", "offline; M7 optional"),
]


def table_rows() -> List[dict]:
    return [
        {"code": a.code, "name": a.name, "modes": a.modes_label,
         "status": a.status, "tests": a.tests, "note": a.note}
        for a in REGISTRY
    ]


def markdown_table() -> str:
    lines = [
        "| Code | Algorithm | Modes | Status | Tests | Notes |",
        "|------|-----------|-------|--------|-------|-------|",
    ]
    for a in REGISTRY:
        lines.append(
            f"| {a.code} | {a.name} | {a.modes_label} | {a.status} | `{a.tests}` | {a.note} |"
        )
    return "\n".join(lines)


def summary() -> dict:
    out: dict = {}
    for a in REGISTRY:
        out[a.status] = out.get(a.status, 0) + 1
    return out


if __name__ == "__main__":  # pragma: no cover
    print(markdown_table())
    print()
    print("Summary:", summary())
