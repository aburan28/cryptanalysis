# Phase-2a correction: a CB divisor relation changes under a chord origin

Date: 2026-12-02. Corrected 2026-12-20. Standing: producer-side analysis,
`[pcc:unverified]`.

The earlier version incorrectly set `-9m_O` to zero after changing from the
flex origin to a chord origin. The correct criterion is that the all-ones
vector is a relation in the chord-origin law exactly when `9m_O=0` in the
source group. That condition does not follow from Cayley–Bacharach.
[pcc:unverified]

## Context

`research/xedni_scaling_20261118/README.md` preregisters Phase 2 hypothesis
(a): Cayley–Bacharach pencil-enforced lifting with
`dim ker_Q B(P_1..P_9) = 2` — choose `P_9` on the intersection of two lifted
cubics over `Z` so that `P_1 + ... + P_9 ~ 3H` over `Q` holds automatically,
and test whether lifting a mod-`p` Cayley–Bacharach 9-tuple can be solved
below the generic `O(sqrt(p))` cost. This note records an obstruction that
any protocol for that hypothesis must address before a natural run.

## Correct source-group equation

Over the source curve `E(F_p)` at good reduction, a degree-nine divisor
`D = Σ_{i=1..9} P_i` cut out by a second plane cubic satisfies
`D ~ 3H|_E`. With the Weierstrass flex as identity this gives
`Σ m_i ≡ 0 (mod ord)`. When the ninth point is forced this way, its multiplier
is determined by the other eight: with the target among the first eight,
`m_8 = t`,

```text
m_9 = -(m_1 + ... + m_7 + t)   (mod ord).
```

For a chord origin `O` of source scalar `m_O`, the all-ones vector instead
has shifted sum

```text
Σ_{i=1..9} (m_i - m_O) = (Σ_{i=1..9} m_i) - 9 m_O ≡ -9 m_O.
```

The forced flex-origin sum is an identity and does not recover `t`: the
unknown appears in both `m_8` and the forced `m_9`. But it is generally
**not** an all-ones relation in the chord-origin group. The previous final
equality to zero silently assumed `9m_O=0`. The same condition for a multiple
`k` of the all-ones vector is `9k m_O=0`. [pcc:unverified]

[`chord_shift_control.py`](chord_shift_control.py) gives a geometric finite
counterexample, not just a symbolic scalar assignment. On
`E/F_29: y^2=x^3+x+12`, `G=(2,14)` has order 23. The nine distinct points
with multipliers `(1,2,3,4,5,6,7,8,10)` have flex-origin sum zero; their
`9 x 10` cubic incidence matrix has rank eight, so a second cubic exists.
The chord through `G` and `2G` has residual origin `O=20G=(3,19)`, distinct
from all nine selected points. The all-ones chord-origin sum is
`-9(20)=4 mod 23`, not zero. [pcc:unverified]

## Consequences for a Phase-2a protocol

1. A CB condition certifies the flex-origin divisor identity. To count the
   all-ones vector as an exact relation under a selected chord origin, certify
   `9m_O=0` and check the exact lifted group law. A mere second cubic is
   insufficient for this origin-local claim.
2. Any candidate relation, whether all-ones or not, must constrain the
   target after accounting for **every** source point whose multiplier was
   forced using that target. A second independent relation may supply
   information, but independence from the all-ones vector alone is not a
   recovery certificate.
3. The remaining measurable content of the construction is structural: the
   height of the forced ninth lift (heuristically the sum of the eight
   input heights, versus the short-pool preselection heights in
   `research/xedni_scaling_20261118/SCALING_CONTROLS.json`) and the cost of
   the pencil construction itself.

## Required gate

Before any natural Phase-2a run: exhibit, on a fixed exact control, a
certified lifted relation whose full source equation has an invertible
coefficient on the planted unknown **after substituting every forced
point's target dependence**, and replay the recovered scalar. An all-ones
CB identity alone does not pass that gate. [pcc:unverified]

The corrected law and finite control are shown in the editable
[`pipeline.dot`](pipeline.dot), rendered [`pipeline.svg`](pipeline.svg), and
[`REPORT.pdf`](REPORT.pdf). No Xedni experiment or natural row was rerun.
[pcc:unverified]

Sources: `research/xedni_scaling_20261118/README.md` (Phase 2 hypotheses;
`dim ker_Q B = 2`); `research/xedni_target_relation_20261118/RESULTS.md`
(the shifted source equation and its recovery semantics);
`research/xedni_plane_group_20261117/README.md` (the chord-origin relation
equation `Σ n_i (m_i - m_O) ≡ 0`); classical Cayley–Bacharach / AF+BG
(Max Noether) as cited there. `[pcc:unverified]`
