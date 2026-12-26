"""transfer_graph -- Elliptic Curve Transfer Graph (build spec implementation).

Given E/F_p, build the graph of transfers of E's DLP into Jacobians of genus
2, 3 and 4 curves over the same F_p, with per-edge construction, evaluation and
target-attack costs and the beats_rho check.

Arbitrary precision throughout via PARI/GP (cypari2); no fixed-width field
arithmetic.  Three operating modes (exhaustive / targeted / estimate-only) are
declared and enforced per algorithm.  See the package README for the A1-A40
coverage table and the milestone status.
"""

from __future__ import annotations

from .curve import EllipticCurve
from .graph import Edge, Node, TransferGraph
from .modes import Mode, ModeError
from .pari_session import session

__all__ = [
    "EllipticCurve",
    "TransferGraph",
    "Node",
    "Edge",
    "Mode",
    "ModeError",
    "session",
    "build_m1",
]


def build_m1(*args, **kwargs):
    """Lazy import to keep ``import transfer_graph`` light."""
    from .builder import build_m1 as _b
    return _b(*args, **kwargs)
