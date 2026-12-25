"""Elliptic curves over F_p and their L-polynomials (algorithms A2, A3, A24).

* A2 -- the group law and basic curve operations, delegated to PARI.
* A3 -- SEA point counting (``ellsea``/``ellap``), required to work at 1024 bits;
  the time taken is logged.
* L_E(T) = 1 - t T + p T^2 with t = p + 1 - #E(F_p); this is the degree-2
  factor every genus-g transfer target's L-polynomial must be divisible by
  (spec section 2, "L-polynomial divisibility criterion").

Field elements are PARI t_INTMOD objects; ``p`` is a Python int only as a
label/size.  No fixed-width arithmetic.
"""

from __future__ import annotations

import time
from dataclasses import dataclass
from typing import List, Optional, Tuple

from .pari_session import session


@dataclass
class PointCount:
    """Result of counting #E(F_p), with the method and wall-clock time."""

    p: int
    trace: int        # t = p + 1 - #E
    order: int        # #E(F_p)
    method: str       # "sea" | "ellap" | "naive"
    seconds: float


@dataclass
class EllipticCurve:
    """E : y^2 = x^3 + a4 x + a6 over F_p (short Weierstrass), arbitrary p."""

    p: int
    a4: int
    a6: int
    _ell: object = None  # PARI ellinit handle
    _count: Optional[PointCount] = None

    def __post_init__(self) -> None:
        pari = session().pari
        # Construct over F_p via t_INTMOD coefficients -> exact, arbitrary p.
        self._ell = pari.ellinit([0, 0, 0, self.a4 % self.p, self.a6 % self.p], self.p)
        if self._ell == 0 or self._ell is None:
            raise ValueError(f"singular curve: a4={self.a4}, a6={self.a6} over F_{self.p}")

    # -- construction helpers ---------------------------------------------
    @classmethod
    def from_j(cls, p: int, j: int) -> "EllipticCurve":
        pari = session().pari
        base = pari.ellinit(pari.ellfromj(pari.Mod(j % p, p)), p)
        a4 = int(pari.lift(base[3]))
        a6 = int(pari.lift(base[4]))
        return cls(p=p, a4=a4, a6=a6)

    # -- A3: SEA point counting -------------------------------------------
    def point_count(self, force_sea: bool = False) -> PointCount:
        if self._count is not None:
            return self._count
        pari = session().pari
        t0 = time.perf_counter()
        if force_sea or self.p.bit_length() > 30:
            # ellsea returns the cardinality #E(F_p); the trace is p + 1 - #E.
            card = int(pari.ellsea(self._ell, 0))
            trace = self.p + 1 - card
            method = "sea"
        else:
            trace = int(pari.ellap(self._ell))
            method = "ellap"
        secs = time.perf_counter() - t0
        self._count = PointCount(
            p=self.p, trace=trace, order=self.p + 1 - trace, method=method, seconds=secs
        )
        return self._count

    @property
    def trace(self) -> int:
        return self.point_count().trace

    @property
    def order(self) -> int:
        return self.point_count().order

    # -- L_E(T) = 1 - t T + p T^2 -----------------------------------------
    def l_polynomial(self) -> List[int]:
        """Coefficients [1, -t, p] of L_E(T), ascending powers of T."""
        t = self.trace
        return [1, -t, self.p]

    def weil_polynomial(self) -> List[int]:
        """Characteristic poly of Frobenius x^2 - t x + p, ascending powers."""
        t = self.trace
        return [self.p, -t, 1]

    # -- A2: a random F_p-point of the curve ------------------------------
    def random_point(self):
        pari = session().pari
        return pari.ellrandom(self._ell)

    def j_invariant(self) -> int:
        return int(session().pari.lift(self._ell[12]))

    def __repr__(self) -> str:  # pragma: no cover - cosmetic
        return f"EllipticCurve(p={self.p}, a4={self.a4}, a6={self.a6})"


def iso_class_key(p: int, a4: int, a6: int) -> Tuple[int, int, int]:
    """Canonical F_p-isomorphism key for a short-Weierstrass curve.

    Two curves (a4, a6) and (a4', a6') are F_p-isomorphic iff there is
    u in F_p^* with a4' = u^4 a4 and a6' = u^6 a6.  The canonical representative
    is ``min_{u} (u^4 a4 mod p, u^6 a6 mod p)``; we return it prefixed with the
    j-invariant so the key is stable and self-describing.

    This is an exact F_p-isomorphism invariant (unlike ``(j, trace)``, which
    merges the two twists when the trace is 0).  It is O(p) per curve, which is
    fine for the small p where this exhaustive key is used.
    """
    a4 %= p
    a6 %= p
    best: Tuple[int, int] | None = None
    for u in range(1, p):
        u2 = (u * u) % p
        u4 = (u2 * u2) % p
        u6 = (u4 * u2) % p
        cand = ((u4 * a4) % p, (u6 * a6) % p)
        if best is None or cand < best:
            best = cand
    pari = session().pari
    j = int(pari.lift(pari.ellinit([0, 0, 0, a4, a6], p)[12]))
    return (j, best[0], best[1])
