# NIST P-224 quartic lacks independent Frobenius counts

- **Status:** `open` [pcc:unverified]
- **Kind:** implementation gap; access/tool limit; independent-certificate gap
- **Affected work:** [NIST transfer report](../experiments/nist-333-transfer-20261120/report.md), obligation 6 in [requirements](../experiments/nist-333-transfer-20261120/requirements.md), draft PR #2173
- **Next action owner:** Codex / NIST transfer task
- **Last updated:** 2026-11-29

## Problem

The descended P-224 plane quartic does not yet have an L-polynomial computed
independently of the theta/isogeny construction, because direct counts over
`F_p`, `F_(p^2)`, and `F_(p^3)` have not been produced on a checkpoint-admitted
counter.

The expected polynomial `(1-tT+pT^2)^3` is exact from the source `E^3`
isogeny class, but using it to certify the destination would be circular. The
owner acceptance criterion requires an independent coefficientwise quotient
certificate.

## Evidence and uncertainty

- **Observed:** `artifacts/p224_frobenius_certificate.json` records the expected
  seven coefficients and explicitly marks independent certification false.
  `src/independent_frobenius_verifier.py` now reconstructs `c1,c2,c3` from
  three direct counts by Newton identities, obtains `c4,c5,c6` from the genus-
  three functional equation, checks a count round trip, and compares all seven
  coefficients. Its small-field and mutation controls pass. No P-224 count
  receipt exists. [pcc:unverified]
- **Derived or proved:** three exact curve counts at extension degrees one,
  two, and three determine the genus-three L-polynomial under the standard
  functional equation. This does not produce those counts.
- **Suspected explanation:** no mathematical mismatch is currently observed;
  the missing evidence is an unrun large-field point-count implementation.
- **Missing capability:** a checkpoint-admitted direct curve counter or an
  independent Schoof–Pila/torsion certificate with enough CRT modulus.
- **What this evidence does not establish:** the expected polynomial is not an
  independent certificate, and developer tests do not say that the accepted
  quartic has that polynomial.

## What would unblock it

- [ ] Bind the accepted quartic, point-counter program, raw output, and exact
  `#C(F_(p^k))` values for `k=1,2,3` by SHA-256 in a
  `genus3-independent-point-counts-v1` certificate.
- [ ] Pass `src/independent_frobenius_verifier.py`, including coefficientwise
  equality, functional-equation checks, count round trip, and a changed-count
  rejection control.
- [ ] Independently replay the certificate before changing assessment
  standing.

These conditions would certify the quotient isogeny class independently of
theta reconstruction. They would not construct the point map, dual, or a
complexity reduction.

## Next discriminating step

- **Action or proof obligation:** after checkpoint admission, run a direct
  genus-three point counter on the fixed P-224 quartic at degrees one through
  three and feed only its bound receipt to the verifier.
- **Inputs and controls:** the exact 15-term quartic artifact; one small-field
  curve with enumerated counts as a positive control; a one-unit count mutation
  as a negative control; no theta or quotient values in the counter.
- **Execution limits and stop condition:** correctness-only run with no timing
  claim. Stop on a curve-hash mismatch, incomplete extension degree, nonintegral
  Newton coefficient, failed functional equation, or coefficient mismatch.
- **Outcomes and next actions:** a match closes only obligation 6; a mismatch
  reopens descent/quotient identification; infrastructure failure changes no
  mathematical conclusion.
- **Recheck trigger:** valid checkpoint transport or access to a maintained
  independent plane-quartic point-count backend.

A planned step is not a completed experiment. Apply the existing execution,
review, budget, and archival rules before acting on it.

## Resolution and history

2026-11-29: problem opened when the independent-count verifier was implemented
but the scientific checkpoint gate remained unavailable. Unresolved.
