# Correction: cubic incidence rank and point relations

Date: 2026-12-20. Status: independently checked finite counterexample; the
original scaling experiments have not been rerun. [pcc:unverified]

## Claim corrected

The prior `README.md` said that nine rational points on a plane cubic with a
rank-nine cubic incidence matrix necessarily generate a rank-nine subgroup of
its rational Picard group. It used that claim as a Cayley--Bacharach rank-nine
obstruction. The implication is false. Cubic incidence rank describes degree-
three forms vanishing at the selected points; it does not compute the integer
kernel of their images in the elliptic-curve group. [pcc:unverified]

## Exact counterexample

Take `E/Q: y^2=x^3-x+1`, discriminant `-368`, and `G=(0,1)`. Let
`P_i=[i]G` for `i=1,...,9`. [`rank9_counterexample.py`](rank9_counterexample.py)
uses `Fraction` group addition, checks all nine points on the nonsingular
curve, checks that they are distinct, and performs rational Gaussian
elimination on the matrix of ten cubic monomials at those points. Its result
is

```text
rank_Q B(P_1,...,P_9) = 9;    dim ker_Q B = 1;
rank <P_1,...,P_9> <= 1.
```

The last inequality needs no global Mordell--Weil rank computation: every
`P_i` is an integer multiple of the same `G`. For example, the nontrivial
point relation `P_1 + P_2 - P_3 = O` holds despite incidence rank nine. This
already disproves the asserted rank-nine conclusion. [pcc:unverified]

An independent SymPy `Matrix.rank()` replay returned nine, and all nine
affine rational points matched the projective coordinates in the retained
target-origin control after division by their `Z` coordinates. This checks
the script's row reduction and group-addition output against separate code
and data. [pcc:unverified]

This correction uses an exact executable finite counterexample. A faithful
Lean proof of the nine large rational coordinates and their incidence-matrix
rank has not been completed. The existing Lean fresh-mask theorems do not
state the withdrawn implication. [pcc:unverified]

## What remains

The recorded short-pool heights, modular kernel implementation, five toy
discrete-log solves, and their counted cost ratios are unchanged. The Lean
fresh-mask bound should be read with its actual hypotheses; it does not prove
that incidence rank nine forces Mordell--Weil rank nine, nor does the finite
solve ladder determine an asymptotic exponent. A second independent cubic
through nine points may provide a particular complete-intersection divisor
relation. It is not necessary for other integer group relations, as this
counterexample shows. The proposed pencil-enforced lift remains a hypothesis
to test, with full construction and recovery costs owed. [pcc:unverified]

The revised [editable pipeline](pipeline.dot) and [SVG](pipeline.svg) remove
the unsupported implication. The corrected [PDF](xedni_scaling_20261118.pdf)
includes the diagram and a compact statement of the unchanged measurements.
The quantitative [`scaling_results.svg`](scaling_results.svg) was checked
against `SCALING_CONTROLS.json` and remains current because no measured value
changed. No curve registry or isogeny graph changes: no new curve route or
isogeny is asserted. [pcc:unverified]

## Sources checked

- The original scaling report, proof summary, figure and retained controls in
  this directory. [pcc:unverified]
- The independently retained first-nine-multiples control in
  `research/xedni_target_origin_20261118/control.py`. [pcc:unverified]
- Jacobson, Koblitz, Silverman, Stein and Teske, “Analysis of the xedni
  calculus attack,” *Designs, Codes and Cryptography* 20 (2000), 41–64, as
  cited by the original report. The counterexample addresses a later
  inference in this repository, not a theorem attributed to that paper.
  [pcc:unverified]
