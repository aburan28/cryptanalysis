# Fixed-genus implicit relation operator is missing

- **Status:** `open`
- **Kind:** proof gap and implementation gap
- **Affected work:** [bootstrap-percolation limit](../experiments/prime-field-subexponential/bootstrap_percolation_limit.md), [fixed-genus inversion target](../experiments/prime-field-subexponential/prime_field_subexponential.md)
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
- **Derived or proved:** Inside the stated independent-child model, the exact
  critical constant is `(k-1)^(k-1)/k^k`. Global edges plus seed linear
  algebra optimize to exponent `2k/(k+1)`, which is `8/5` at arity four.
  This is not an unconditional lower bound. [pcc:unverified]
- **Suspected explanation:** Algebraic correlations may admit an implicit
  batched representation, but the observed correlations alone give neither
  an evaluator nor an individual-log recovery procedure.
- **Missing capability:** A compact target-conditioned relation operator with
  proved coverage, cost, and extraction guarantees.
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

- **Action or proof obligation:** Construct a symbolic batched-section
  incidence operator and determine whether target-conditioned reachability can
  be evaluated without expanding its section parameters into explicit edges.
- **Inputs and controls:** The exact genus-two arity-four section family and
  all four retained prime-field fixtures; compare implicit evaluation with
  explicit closure on every target and include changed-target controls.
- **Execution limits and stop condition:** Keep the first screen untimed and
  exact; stop the lane if its representation or one target query materializes
  `p^epsilon` states for a fixed `epsilon>0`.
- **Outcomes and next actions:** A compact exact evaluator advances to an
  extraction proof; polynomial state growth closes that representation;
  disagreement with explicit closure is an implementation defect; an
  infrastructure failure yields no mathematical evidence.
- **Recheck trigger:** A concrete compressed incidence representation or a
  proved target-conditioned batch-evaluation lemma. [pcc:unverified]

## Resolution and history

Unresolved. This record names the surviving obligation after explicit
fixed-arity bootstrap was charged on 2026-12-04. Recording it does not
establish a research result.
