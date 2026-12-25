"""A5/A29-A34/A39: cost model and the beats_rho escalation."""

import math

from transfer_graph import costmodel


def test_rho():
    ell = 2 ** 60
    c = costmodel.rho_cost_log2(ell)
    # ~ 0.5*log2(pi*ell/2)
    assert abs(c - 0.5 * math.log2(math.pi * ell / 2)) < 1e-9


def test_exponents():
    p = 2 ** 64
    assert costmodel.target_attack_estimate(p, 2, "hyperelliptic").exponent == 1.0
    assert abs(costmodel.target_attack_estimate(p, 3, "hyperelliptic").exponent - 4 / 3) < 1e-12
    assert costmodel.target_attack_estimate(p, 3, "plane_quartic").exponent == 1.0
    # general g=4 non-hyperelliptic: 2 - 2/(g-1) = 2 - 2/3
    assert abs(costmodel.target_attack_estimate(p, 4, "canonical_g4").exponent - (2 - 2 / 3)) < 1e-12


def test_beats_rho_false_for_genus2_over_fp():
    """Theory: over F_p the genus-2 Otilde(q) transfer never beats rho (~q^{1/2})."""
    p = 2 ** 64
    ell = p
    est = costmodel.target_attack_estimate(p, 2, "hyperelliptic")
    v = costmodel.evaluate_edge(p, ell, est)
    assert not v.beats_rho
    assert not v.escalate
    # distance remaining is positive (rho cheaper)
    assert v.gap_bits < 0  # transfer costs MORE than rho -> gap negative


def test_beats_rho_escalates_when_true():
    """A39: a (hypothetical) cheap attack must set beats_rho and escalate."""
    p = 2 ** 64
    ell = p
    # fabricate an estimate far below rho to exercise the escalation path
    est = costmodel.AttackEstimate(
        genus=2, model="hyperelliptic", method="hypothetical",
        exponent=0.1, log2_group_ops=5.0, constant_fitted=True,
    )
    v = costmodel.evaluate_edge(p, ell, est)
    assert v.beats_rho and v.escalate
    assert v.gap_bits > 0
