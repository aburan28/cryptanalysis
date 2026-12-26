# Fixed-genus implicit relation operator is missing

- **Status:** `open`, narrowed by an exact explicit-seed operator
- **Kind:** proof gap and implementation gap
- **Affected work:** [bootstrap-percolation limit](../experiments/prime-field-subexponential/bootstrap_percolation_limit.md), [implicit section-incidence result](../experiments/prime-field-subexponential/implicit_section_incidence_limit.md), [fixed-genus inversion target](../experiments/prime-field-subexponential/prime_field_subexponential.md)
- **Next action owner:** fixed-genus prime-field inversion screen
- **Last updated:** 2026-12-04

## Problem

We cannot establish `p^o(1)` total work for generic fixed-genus Jacobian DLP
over growing prime fields because no compact operator is known that exposes
enough target-dependent relation alternatives without enumerating a positive
power of `p` edges or point unknowns.

The frozen AND--OR model charges both on-demand alternatives and global edge
construction. For seed density `b=p^(alpha-1)` and fixed relation arity `k`,
escaping the small fixed point requires `b^(-(k-1)+o(1))` alternatives per
target. The requested algorithm must include setup, relation collection,
linear algebra, individual-log descent, and verification.

## Evidence and uncertainty

- **Observed:** The exact arity-four controls and retained calibration are in
  `bootstrap_percolation_ledger.json`. Mean-field maximum absolute errors are
  0.667, 0.842, 0.880, and 0.910 for `p=11,31,53,61`; curve relations are not
  independent at the first bridge. [pcc:unverified]
- **Observed:** Pair-line hashing exactly reconstructs all 17,314 accepted
  sections on every target and all 76 retained seed panels, including 1,354
  tangent-limit relations. Its explicit-seed query cost is `O(B^2)`, but the
  `B^4/p^2` mixing capacity still requires `B=p^(1/2-o(1))`.
  [pcc:unverified]
- **Derived or proved:** A rank-`d` grid of `M` points built from known-log
  group generators has at most `k^d M` distinct `k`-fold sums. Thus a
  subexponential grid has subexponential fixed-arity coverage, regardless of
  how many formal words it admits; see the
  [progression note](../experiments/prime-field-subexponential/known_log_progression_limit.md).
  This excludes only this compact known-log representation. [pcc:unverified]
- **Derived or proved:** Inside the stated independent-child model, the exact
  critical constant is `(k-1)^(k-1)/k^k`. Global edges plus seed linear
  algebra optimize to exponent `2k/(k+1)`, which is `8/5` at arity four.
  This is not an unconditional lower bound. [pcc:unverified]
- **Derived or proved:** For a fixed explicit seed independent of a uniform
  order-`r` subgroup target, one-step four-word coverage is at most
  `min(1,e_4((m_x)_x)/r) <= min(1,B^4/r)`, even with correlated relations and
  free seed logs. This does not bound the degree-one conditional target
  distribution used by the finite cascade controls. [pcc:unverified]
- **Suspected explanation:** The pair-line transform gives a compact query on
  an explicit seed, but a useful large seed may not admit both a compressed
  representation and a compressed log functional.
- **Missing capability:** A `p^o(1)` representation of a sufficiently large
  logged set and its log functional, with target coverage and extraction
  guarantees that do not expand the points or relation matrix.
- **What this evidence does not establish:** It does not exclude a correlated
  curve construction, growing-arity circuit, different decreasing invariant,
  or subexponential algorithm outside explicit bootstrap.

## What would unblock it

- [ ] Give an operator of `p^o(1)` representation and evaluation cost that,
  on a generic target, supplies the effect of
  `b^(-(k-1)+o(1))` alternatives without enumerating them or `Theta(p)` atoms.
- [ ] Prove `p^-o(1)` target inversion success and compose it with
  `p^o(1)` seed setup, sparse linear algebra, and final Jacobian verification.
  [pcc:unverified]

These conditions are sufficient to escape the explicit-bootstrap accounting
barrier; they would still require an independently checked end-to-end proof
before establishing the requested algorithm.

## Next discriminating step

- **Action or proof obligation:** Determine whether the pair-line incidence
  transform has a compressed dual action on a structured large logged set, so
  a target relation and its log sum can be extracted without listing points.
- **Inputs and controls:** The exact genus-two arity-four section family, the
  now-retained pair-line evaluator, structured versus random large-set
  encodings, and explicit relation/log-sum agreement on all toy targets.
- **Execution limits and stop condition:** Keep the first dual-action screen
  untimed and exact; stop the lane if its representation, log preparation, or
  one target query materializes `p^epsilon` states for fixed `epsilon>0`.
- **Outcomes and next actions:** A compact dual action advances to an
  extraction proof; polynomial state or log-preparation growth closes that
  representation; disagreement with explicit relation/log sums is an
  implementation defect; an infrastructure failure yields no mathematical
  evidence.
- **Recheck trigger:** A concrete compressed incidence representation or a
  proved target-conditioned batch-evaluation lemma. [pcc:unverified]

## Resolution and history

Unresolved. Explicit fixed-arity bootstrap was charged on 2026-12-04. The
same-day pair-line control then supplied the missing explicit-seed evaluator
but failed the `p^o(1)` coverage charge, narrowing the obstruction to a
compressed large logged set and log functional. Recording it does not
establish a research result.
