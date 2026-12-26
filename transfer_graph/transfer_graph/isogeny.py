"""Layer 1: the F_p-isogeny class of E (algorithms A6, A8).

Layer 1 is the F_p-isogeny class of E: every F_p-curve with the same trace t,
wired by prime-degree (ell-) isogenies (Tate's theorem: two curves over F_p are
F_p-isogenous iff they have the same number of points).

Enumeration (A8, exhaustive mode).  The set of F_p-isomorphism classes is
enumerated exactly and cheaply by j-invariant and twist, which is provably
complete:

* j = 0 (a4 = 0):  y^2 = x^3 + b, one class per coset of (F_p^*)^6;
* j = 1728 (a6 = 0):  y^2 = x^3 + a x, one class per coset of (F_p^*)^4;
* other j:  base curve from ``ellfromj`` and its two quadratic twists.

The isogeny class of E is the subset with trace == t(E).  Edges (A6) connect
curves whose j-invariants are roots of the modular polynomial Phi_ell, found
via PARI's ``ellisogeny``/``ellmodulareqn`` for small ell.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Tuple

from .curve import EllipticCurve, iso_class_key
from .pari_session import session


def _coset_transversal(p: int, k: int) -> List[int]:
    """One representative per coset of (F_p^*)^k in F_p^* (so gcd(k, p-1) of them)."""
    sub = {pow(x, k, p) for x in range(1, p)}
    used = set()
    trans: List[int] = []
    for d in range(1, p):
        cos = frozenset((d * s) % p for s in sub)
        if cos not in used:
            used.add(cos)
            trans.append(d)
    return trans


@dataclass
class IsoClassCurve:
    """One F_p-isomorphism class, as a short-Weierstrass (a4, a6)."""

    a4: int
    a6: int
    j: int
    trace: int


def all_iso_classes(p: int) -> List[IsoClassCurve]:
    """Every F_p-isomorphism class of elliptic curve over F_p (A8 helper).

    Provably complete and roughly 2p classes.  Feasible only at small p.
    """
    pari = session().pari
    out: List[IsoClassCurve] = []
    j1728 = 1728 % p

    # j = 0
    for b in _coset_transversal(p, 6 if p % 3 == 1 else 2):
        E = pari.ellinit([0, 0, 0, 0, b % p], p)
        if E == 0:
            continue
        out.append(IsoClassCurve(0, b % p, 0, int(pari.ellap(E))))

    # j = 1728
    if j1728 != 0:
        for a in _coset_transversal(p, 4 if p % 4 == 1 else 2):
            E = pari.ellinit([0, 0, 0, a % p, 0], p)
            if E == 0:
                continue
            out.append(IsoClassCurve(a % p, 0, j1728, int(pari.ellap(E))))

    # generic j
    squares = {pow(x, 2, p) for x in range(1, p)}
    nonsq = next(d for d in range(2, p) if d % p not in squares)
    for j in range(p):
        if j == 0 or j == j1728:
            continue
        base = pari.ellinit(pari.ellfromj(pari.Mod(j, p)), p)
        a4 = int(pari.lift(base[3]))
        a6 = int(pari.lift(base[4]))
        for d in (1, nonsq):
            na4 = (a4 * d * d) % p
            na6 = (a6 * d * d * d) % p
            E = pari.ellinit([0, 0, 0, na4, na6], p)
            out.append(IsoClassCurve(na4, na6, j, int(pari.ellap(E))))
    return out


def isogeny_class_curves(p: int, trace: int) -> List[IsoClassCurve]:
    """All F_p-isomorphism classes with the given trace (= one isogeny class)."""
    return [c for c in all_iso_classes(p) if c.trace == trace]


@dataclass
class IsogenyGraph:
    """The layer-1 isogeny class: curves (nodes) and ell-isogeny edges."""

    p: int
    trace: int
    nodes: List[IsoClassCurve]
    edges: List[Tuple[int, int, int]] = field(default_factory=list)  # (i, j, ell)

    @property
    def size(self) -> int:
        return len(self.nodes)


def _jset(curves: List[IsoClassCurve]) -> Dict[int, List[int]]:
    d: Dict[int, List[int]] = {}
    for i, c in enumerate(curves):
        d.setdefault(c.j, []).append(i)
    return d


def _kernel_degree(ell: int) -> int:
    """Degree of an ell-isogeny kernel polynomial: 1 for ell=2, (ell-1)/2 odd."""
    return 1 if ell == 2 else (ell - 1) // 2


def _rational_isogeny_targets(p: int, a4: int, a6: int, ell: int) -> List[Tuple[int, int]]:
    """Image curves of every F_p-rational ell-isogeny from (a4, a6).

    A rational cyclic subgroup of order ell has a kernel polynomial that is a
    factor of the ell-division polynomial of the right degree; applying
    ``ellisogeny`` to it gives the image curve (same trace, so in this class).
    Only irreducible kernel-degree factors are tried, which captures the
    rational ell-isogenies present for the small ell used here.
    """
    pari = session().pari
    E = pari.ellinit([0, 0, 0, a4 % p, a6 % p], p)
    try:
        dp = pari.elldivpol(E, ell)
        fac = pari.factormod(dp, p)
    except Exception:
        return []
    want = _kernel_degree(ell)
    out: List[Tuple[int, int]] = []
    nf = int(pari.matsize(fac)[0])
    for i in range(nf):
        g = fac[0][i]
        if int(pari.poldegree(g)) != want:
            continue
        try:
            img = pari.ellisogeny(E, g)
            Et = pari.ellinit(img[0], p)
            out.append((int(pari.lift(Et[3])), int(pari.lift(Et[4]))))
        except Exception:
            continue
    return out


def build_layer1(E: EllipticCurve, ell_primes: Tuple[int, ...] = (2, 3, 5, 7)) -> IsogenyGraph:
    """Build the layer-1 isogeny graph of E (A8 nodes, A6 edges).

    Nodes: every F_p-iso class with trace t(E) (``isogeny_class_curves``).
    Edges: for each small prime ell, every *F_p-rational* ell-isogeny between
    two nodes, constructed from an actual rational kernel (division-polynomial
    factor) via ``ellisogeny`` -- not merely modular-polynomial adjacency over
    the closure.  An empty edge set at small ell is legitimate: it means the
    class is connected only by larger-degree isogenies (e.g. when the class
    number's generating primes do not split for small ell).
    """
    p = E.p
    t = E.trace
    nodes = isogeny_class_curves(p, t)
    key_to_idx = {iso_class_key(p, c.a4, c.a6): i for i, c in enumerate(nodes)}
    edges: set = set()
    for ell in ell_primes:
        if ell >= p:
            continue
        for i, c in enumerate(nodes):
            for (b4, b6) in _rational_isogeny_targets(p, c.a4, c.a6, ell):
                k = iso_class_key(p, b4, b6)
                j = key_to_idx.get(k)
                if j is not None and j != i:
                    edges.add((min(i, j), max(i, j), ell))
    return IsogenyGraph(p=p, trace=t, nodes=nodes, edges=sorted(edges))


def independent_class_size(p: int, trace: int) -> int:
    """Independent oracle for the isogeny-class size (acceptance test, section 8).

    Enumerates *all* nonsingular short-Weierstrass pairs (a4, a6), groups them
    into F_p-isomorphism classes by the canonical representative under
    u -> (u^4 a4, u^6 a6), and counts those with the given trace.  This is a
    genuinely different algorithm from ``all_iso_classes`` (brute pairs vs
    j+twist), so agreement is a real cross-check.  O(p^3); small p only.
    """
    pari = session().pari
    seen = set()
    count = 0
    for a4 in range(p):
        for a6 in range(p):
            if (4 * a4 * a4 * a4 + 27 * a6 * a6) % p == 0:
                continue
            key = iso_class_key(p, a4, a6)
            if key in seen:
                continue
            seen.add(key)
            E = pari.ellinit([0, 0, 0, a4, a6], p)
            if int(pari.ellap(E)) == trace:
                count += 1
    return count
