"""Per-edge cost model and the beats_rho check (algorithms A5, A29-A34, A39).

All costs are reported as log2 of the group-operation count, with the method
named.  q = p and the target subgroup has prime order ell ~ p.

Baseline (A29).  Pollard rho on E: sqrt(pi * ell / 2) group operations.
Genus-2 index calculus (A30, GTTD double large primes): Otilde(q).
Genus-3 hyperelliptic index calculus (A31): Otilde(q^{4/3}).
Genus-3 plane quartic, Diem (A32): Otilde(q).
General non-hyperelliptic g >= 3: Otilde(q^{2-2/(g-1)}).

These are asymptotic exponents; the leading constants are fitted empirically in
exhaustive mode (A34) and plugged in here.  Until a fit is recorded the constant
is 1 (exponent-only estimate), and the estimate is marked ``constant_fitted:
false`` so nothing is over-claimed.

A39: ``beats_rho`` is true only if construction + evaluation + target attack is
cheaper than rho on E.  Theory predicts this is always false over F_p; any true
value is a bug or a result and is escalated (logged, surfaced), never explained
away.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Optional


def rho_cost_log2(ell: int) -> float:
    """log2 of the expected Pollard-rho group-operation count on order ell."""
    # sqrt(pi * ell / 2)
    return 0.5 * (math.log2(math.pi) + math.log2(ell) - 1.0)


@dataclass
class AttackEstimate:
    genus: int
    model: str
    method: str
    exponent: float            # c in Otilde(q^c)
    log2_group_ops: float
    constant_fitted: bool
    ran: bool = False          # True only when an attack actually executed (E mode)
    seconds: Optional[float] = None


def target_attack_estimate(
    p: int, genus: int, model: str, fitted_constants: Optional[dict] = None
) -> AttackEstimate:
    """Estimate (or report the executed cost of) the DLP attack in Jac(C).

    ``model`` in {"hyperelliptic", "plane_quartic"}.  ``fitted_constants`` maps
    (genus, model) -> (log2_constant, exponent) from A34; absent, exponent-only.
    """
    q = p
    if genus == 1:
        method, exp = "rho", 0.5
    elif genus == 2:
        method, exp = "gttd_index_calculus", 1.0
    elif genus == 3 and model == "hyperelliptic":
        method, exp = "g3_hyperelliptic_index_calculus", 4.0 / 3.0
    elif genus == 3 and model == "plane_quartic":
        method, exp = "diem_quartic_index_calculus", 1.0
    elif genus >= 3:
        method, exp = "diem_general", 2.0 - 2.0 / (genus - 1)
    else:
        raise ValueError(f"unsupported genus {genus}")

    log2_const = 0.0
    fitted = False
    if fitted_constants and (genus, model) in fitted_constants:
        log2_const, exp = fitted_constants[(genus, model)]
        fitted = True

    log2_ops = log2_const + exp * math.log2(q)
    return AttackEstimate(
        genus=genus, model=model, method=method, exponent=exp,
        log2_group_ops=log2_ops, constant_fitted=fitted,
    )


@dataclass
class EdgeCostVerdict:
    rho_log2: float
    construction_log2: Optional[float]
    evaluation_log2: Optional[float]
    attack_log2: float
    total_transfer_log2: float
    beats_rho: bool
    escalate: bool
    gap_bits: float            # rho_log2 - total_transfer_log2 (distance remaining)


def evaluate_edge(
    p: int,
    ell: int,
    attack: AttackEstimate,
    construction_log2: Optional[float] = None,
    evaluation_log2: Optional[float] = None,
) -> EdgeCostVerdict:
    """A39: does this transfer beat rho on E?  Report the gap either way.

    Per the success criterion (CLAUDE.md): report the gap to the matched rho as
    the distance remaining, not a pass/fail gate.  ``beats_rho`` is the honest
    boolean; ``escalate`` mirrors it so a true value is never silently dropped.
    """
    rho = rho_cost_log2(ell)
    parts = [attack.log2_group_ops]
    if construction_log2 is not None:
        parts.append(construction_log2)
    if evaluation_log2 is not None:
        parts.append(evaluation_log2)
    # combine in log2 by log-sum-exp (costs add linearly, then back to log2)
    total = _log2_sum(parts)
    beats = total < rho
    return EdgeCostVerdict(
        rho_log2=rho,
        construction_log2=construction_log2,
        evaluation_log2=evaluation_log2,
        attack_log2=attack.log2_group_ops,
        total_transfer_log2=total,
        beats_rho=beats,
        escalate=beats,
        gap_bits=rho - total,
    )


def _log2_sum(log2_values) -> float:
    """log2(sum 2^v) stably."""
    if not log2_values:
        return float("-inf")
    m = max(log2_values)
    return m + math.log2(sum(2.0 ** (v - m) for v in log2_values))
