# Destination level-2 Weil-basis bridge protocol

Frozen 2026-11-29 before any new NIST execution. This protocol continues the
fixed P-224/P-256 `(3,3,3)` quotient study. It does not change a source curve,
kernel, theta marking, descended quartic, or rational divisor base. All output
has producer-unverified standing. [pcc:unverified]

## Fixed inputs

- `artifacts/p224_finite_field_theta.json` and
  `artifacts/p256_finite_field_theta.json`: the 64-characteristic quotient
  theta construction and Aronhold marking.
- `artifacts/p224_descended_quartic.json` and the base-field quartic inside
  `artifacts/p256_full_bitangents.json`: the retained descended quartics.
- `artifacts/p256_full_bitangents.json`: all 28 labeled P-256 bitangents and
  the exact Hilbert-90 coordinate change.
- `artifacts/p224_marking_descent_verification.json`: all 28 recovered P-224
  theta labels, the reconstructed coordinate change, and their independent
  descent replay.
- `artifacts/p224_jacobian_prerequisites.json` and
  `artifacts/p256_jacobian_prerequisites.json`: the rational canonical
  bitangent, its two contact points, and the degree-three divisor convention.
- `artifacts/symmetric_lift_space.json`: the fixed eight-dimensional kernel
  among the 120 symmetric triple products.

P-224 is not allowed to borrow P-256's bitangent marking. Its original
external descent artifact did not retain the Hilbert-90 coordinate matrix or
the 28 labeled descended bitangents, so reconstruction and an independent
receipt were mandatory. That provenance gate now passes through the retained
P-224 marking/descent verification artifact. A projectively equivalent
unmarked quartic remains insufficient.

`src/marking_descent_receipt.py` is the fail-closed admission boundary for
those reconstructed data. It independently checks the source and descended
quartics under the supplied coordinate matrix, all 28 source and descended
bitangents, the 28 coordinate round trips, Frobenius closure of the labelled
line set, and the characteristic labels
recomputed from contact-conic syzygetic
fingerprints against the ordered seven-line Aronhold system. A changed matrix
entry is a mandatory rejection control. The retained P-256 marking is the
independent executable architecture control; it does not supply any P-224
value. The retained P-224 receipt supplies its own 28 labels and coordinates.
The verifier also enumerates every Aronhold completion of the first four
ordered anchors among the supplied 28 lines. On the retained P-256 control,
six lines can serve as a fifth anchor and they form exactly two unordered
three-line completions. One is the retained completion and one is distinct.
Thus the four canonical lines alone do not identify the original seven-line
marking even in the control; a P-224 receipt must supply and bind the final
three anchors rather than select one arbitrarily. [pcc:unverified]
`src/destination_weil_bridge.py --curve P-224 --marking-verification ...`
consumes only a qualified receipt, rotates the retained rational
bitangent from `X=0` to the bridge's `Z=0` chart, and binds the receipt hash in
the bridge inputs. The retained generic P-224 run has rank eight on eight
training triples and passes sixteen held-out triples; the historical
special-contact fit is retained as a negative control. [pcc:unverified]

## Construction

For P-256, pull every labeled bitangent through the retained Hilbert-90
matrix, then permute coordinates so the rational canonical bitangent is
`Z=0`. Check all 28 lines against the base-field quartic. The characteristic
attached to `Z=0` must equal the retained Frobenius-fixed characteristic.

Represent a finite effective degree-three divisor by a monic cubic `u(x)` and
quadratic `v(x)` satisfying `F(x,v(x),1)=0 mod u`. Represent a bitangent's two
contact points by their exact quadratic contact algebra, including the vertical
line case. Conic residual intersections implement translation by the
associated 2-torsion class. Every residual calculation must check the full
intersection factorization, the curve equation, squarefreeness, and the line
or conic incidence it used.

Construct eight normalized even Weil functions indexed by the isotropic
subgroup with characteristic codes `0..7`. A two-bitangent product must retain
both path orders when available and check the commutator sign. Normalize at a
declared origin divisor using the retained quotient theta squares. Required
identities are:

1. all 64 torsion values for the eight functions;
2. the eight theta-null signed-sum identities at the origin;
3. the normalized group law on a generic divisor and its eight translates;
4. the expected Heisenberg sign action on the eight Kummer coordinates.

Evaluate Tian's eight symmetric good functions and the eight destination
Kummer coordinates on eight fixed noncollinear triples of contact points.
Solve the exact `8 x 8` change-of-basis matrix. Sixteen unused triples must
match without refitting. Changing one matrix entry must reject at least one
held-out triple.

## Acceptance and nonclaims

The certificate must bind the source artifact hashes, field, bitangent labels,
origin divisor, theta-null vector, Weil normalizations, path choices, exact
change-of-basis matrix, training triples, held-out triples, and mutation
control. Rank eight plus held-out equality completes only the destination
Weil-basis bridge. It does not recover a signed divisor from a source Kummer
point, construct the dual, solve a discrete logarithm, or demonstrate a
speedup.

No new execution may start until the repository checkpoint gate succeeds.
The benchmark gate is irrelevant to these exact correctness checks, and no
timing is to be reported from them.
