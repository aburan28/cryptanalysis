# Requested scope

The request is to finish the open work identified in the 2026-11-19 status
review of the NIST genus-three `(3,3,3)` isogeny lead.

| Requirement | Acceptance evidence |
|---|---|
| Reproduce the NIST mod-3 eligibility claim | Exact NIST parameters, Frobenius action on `E[3]`, exhaustive Lagrangian enumeration, and negative controls for the other NIST prime curves |
| Produce explicit P-224 and P-256 kernels | Torsion-field definitions, exact 3-torsion basis points, three kernel generators, 27-element/rank/isotropy/transversality checks, and Frobenius-stability checks |
| Establish subgroup preservation | Proof that the prime-order NIST subgroup has trivial intersection with a 3-primary kernel and a conditional dual-isogeny recovery certificate |
| Construct the genus-3 quotient and explicit point map | Plane-quartic equation over the working field, executable `(3,3,3)` isogeny, homomorphism tests, dual-composition test, and exceptional-point accounting |
| Audit the repeated-product specialization | Complete scalar-diagonal subgroup census, stronger candidate selection where available, bounded complex-fiber theta controls, and an explicit statement of the remaining `End(E)`-linear/finite-field gap |
| Assess computational advantage | Pollard-rho comparison, Tian destination-cost model, construction/transfer/recovery accounting, and explicit separation of measured from modeled evidence |
| Preserve a reproducible handoff | Commands, inputs, outputs, tests, source links, environment manifest, obligation table, and every remaining blocker |

No production key-recovery or discrete-logarithm campaign is in scope. Public
curve structure, bounded algebraic checks, and cost modeling are in scope.

## Owner continuation, 2026-11-29

The following six requirements are additive and are not discharged by the
existing Kummer-level or theorem-level evidence.

| # | Requested deliverable | Acceptance evidence | Starting state |
|---:|---|---|---|
| 1 | Construct the P-224 map `E^3 -> J_C` on the accepted quartic | Exact Tian theta-function basis match; source-image roots; signed effective divisors; interpolated global formulas; held-out and mutation checks | `partial`: 23 source fixtures have 276 verified ordered roots and 46 divisor candidates. Both lifts of every retained fixture replay the localized eleven-equation system and Kummer image with exact destination-Jacobian rank six; `s1` separates all 23 already oriented finite pairs. All 23 selected classes now reconstruct from three basis images in the actual destination group, and every explicit negative recovers the alternate lift. Exact factored source Kummer/good coordinates have weight at most 54. The root census is still producer-supplied, and generic degree, a rational odd section/global sign, exceptional charts, and a global identity remain open |
| 2 | Verify the correspondence end to end | Actual-group-law homomorphism checks; exceptional/projective/closed-point cases; exact selected 27-element kernel; executable `pi^dagger pi=[3]` and `pi pi^dagger=[3]` | `partial`: kernel fibers at Kummer level, conditional polarization theorem, inverse-orbit checks, and a 23-fixture three-basis actual-group-law homomorphism/sign replay now pass; basis-sign and source-coefficient mutations are rejected. No generic forward/transpose backend, exceptional coverage, kernel equality in that backend, or executable composition exists |
| 3 | Build practical quartic-Jacobian arithmetic and NIST-subgroup retraction | Rational reference divisor; signed divisor encoding; addition/negation/scalar multiplication; map evaluation; inverse/retraction on fixed NIST-subgroup fixtures | `partial`: an explicit conic base divisor and local exact Khuri–Makdisi backend encode all 46 interpolation candidates at rank 14, execute the 18-relation orientation graph, and reconstruct all 23 retained classes plus their negatives from three basis images; generic map evaluation, exceptional charts, scalar subgroup fixtures, and retraction remain open |
| 4 | Reconstruct P-256 separately | Independent non-scalar-Frobenius theta reconstruction, descent, marking, bridge, signed roots, and map checks; no P-224 marking reuse | `partial`: local quartic/28-bitangent descent and portable marking-receipt replay pass; exact admitted bridge run and signed map are open |
| 5 | Search only complexity-changing mechanisms | Either a rigorously typed smaller-base-field transfer preserving the NIST subgroup, or a genus-3 relation algorithm with complete modeled exponent `<1/2`; matched full-cost controls before any performance claim | `open`: standard same-field Tian/Diem route is already refuted against rho |
| 6 | Independently certify the quotient | Frobenius polynomial of the descended quartic's Jacobian computed independently of theta reconstruction and matched coefficientwise to the polynomial of `E^3` | `partial`: expected polynomial is recorded; independent quartic point counts are open |

Every row remains [pcc:unverified]. A developer test, generated polynomial
system, local descent, or merged PR advances only its named interface; it does
not by itself satisfy the corresponding row.

The signed-fixture ladder now extends to 23 exact source inputs. Eighteen
destination additions orient all nineteen non-retained signs without
interpolation, including both sets of four held-out signs. The weight-three
rational, weight-four polynomial, and shared-denominator weight-four rational
models are each rejected by all 24 applicable held-out coordinates after exact
training replay. Empirical degree escalation has stopped. The symbolic source
pass supplies factored weight-at-most-54 coordinates and a localized Tian graph
presentation. Exact replay now shows 23 reduced two-lift finite fibers and a
single finite separator. A separate three-basis replay reconstructs all 23
selected destination classes and their inverse lifts by exact group arithmetic
and rejects two prospective mutations, but it does not independently certify
the Gröbner census or generic degree. A rational odd section or equivalent
generic signed group-law chart is the next discriminating gate, followed by a
second affine divisor chart, exceptional/projective fibers, and the same
mutation controls. The transpose and both multiplier-three compositions remain
later gates.
