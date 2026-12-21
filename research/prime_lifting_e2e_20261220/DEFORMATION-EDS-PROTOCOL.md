# Cross-deformation EDS diagonal-relation protocol

Protocol `EXP-PRIME-DEFORMATION-EDS-20261221-V1`, frozen before implementation and outcomes. This tests the
first concrete way a cross-deformation relation could eliminate the per-lift EDS unknowns: a low-degree
relation on the reduction diagonal, which could then propagate to deformation jets.

## Mechanism and rank invariant

For `Q=[d]P`, define the auditor-only EDS ratio `rho_d=W_(d-1)(P)/W_d(P)`. Public finite-field features are

`x=x(Q), y=y(Q), s=Phi(Q), t=Phi(Q-P)`,

where `Phi` is the coordinate-only Lauter–Stange perfectly periodic value. Use all monomials of total degree at
most 2 in `(x,y,s,t,rho)`. There are 15 public monomials and 6 monomials containing `rho`, 21 total.

Let `R_public` and `R_full` be their exact ranks over `F_p` on every nondegenerate target. Define

`target_relation_count = 6 - (R_full - R_public)`.

This is the number of independent target-involving relations modulo the public-feature span. It is meaningful
with 51 rows and 21 columns. The value 6 is the expected no-relation outcome; a smaller value supplies an
explicit polynomial candidate. A relation solely among public features is not counted as an EDS selector.

Repeat with the first deformation derivative. On `E_lambda: y^2=x^3+(a+p*lambda)x+b` modulo `p^2`, compute
compatible torsion lifts and `rho_d(lambda)` for `lambda=0,1,2`. Set
`delta_d=(rho_d(1)-rho_d(0))/p mod p`. Test the required first-order Lie-deformation identity

`rho_d(2)-rho_d(0) = 2*(rho_d(1)-rho_d(0)) mod p^2`

on every row. Then apply the same public-feature rank test to `delta_d`. Failure of the exact deformation
identity is an implementation error; a bounded rank null is not a proof that no higher-degree relation exists.

## Fixed input, custody and controls

Development arithmetic uses `E/F_7:y^2=x^3+3`, order 13, `P=(1,2)`; its 11 nondegenerate rows do not admit the
21-column rank screen and are used only for arithmetic controls. The frozen panel is
`E/F_67:y^2=x^3+3x+5`, order 53, `P=(1,3)`, all `d=2,...,52` (51 rows), precision 1 for the diagonal screen
and precision 2 for `lambda=0,1,2`.

The evaluator generates target coordinates and hides `d` from feature/Phi construction. EDS `rho` and `delta`
are auditor values used only as possible target columns. Exact finite-field point arithmetic certifies all
feature inputs. A positive mechanism result requires an explicit polynomial, independent evaluation on every
row, and a fresh-curve successor; rank alone is insufficient.

Controls frozen before outcomes:

1. **Planted quadratic detector:** replace the target by
   `z=1+2x+3y+4s+5t+x^2+x*y+s*t mod p`. The detector must report at least one target-involving relation,
   and this exact polynomial must vanish on all 51 rows.
2. **Matched pseudo-random target:** `z_d=1+(SplitMix64(seed,d) mod (p-1))`, with master seed
   `0x0000000000000042` and per-row initialization/mixing specified in `DEFORMATION-EDS-SEEDS.json`.
   It must have target relation count 6. A control failure makes the report unresolved.
3. **Deformation controls:** every section must satisfy reduction, lifted-curve and exact `r`-torsion checks;
   the lambda-2 first-order identity above must hold on all rows.
4. **Replay:** two complete invocations must be byte-identical.

## Outputs and cost

Retain every target coordinate, public feature, auditor target value, deformation residual, public/full ranks,
target relation count, all nullspace polynomials for any signal, control outcomes, failures and operation
counters. Count ring additions/subtractions, multiplications, inversions, group operations, EDS steps and
rank-elimination operations separately. No wall-time comparison or benchmark record is used.

Resource ceiling: 200,000,000 ring/field operations and 120 seconds per invocation. Exceeding either is a
retained failed run. Raw reports go to `raw/deformation-eds-p67/` and qualification logs to
`raw/deformation-eds-qualification/` on NAS.

## Decision

- **Positive mechanism signal:** actual `rho` or `delta` has target relation count below 6, all controls pass,
  and an explicit target-involving polynomial independently vanishes on all rows. Derive a coordinate-only
  solver and its full cost before any algorithm claim.
- **Bounded quadratic null:** actual counts are 6, deformation and planted/random controls pass. No quadratic
  diagonal relation exists on this frozen panel; this does not exclude higher-degree or genuinely higher-jet
  relations.
- **Unresolved:** any arithmetic, deformation, planted or random control fails.

Even an explicit relation is only a lead. A sub-rho algorithm requires a coordinate-only EDS selector, scalar
replay on fresh growing inputs, total setup/query work `o(sqrt(r))`, and matched same-target rho.
