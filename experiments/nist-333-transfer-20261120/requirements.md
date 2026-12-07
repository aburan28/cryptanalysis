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
| 1 | Construct the P-224 map `E^3 -> J_C` on the accepted quartic | Exact Tian theta-function basis match; source-image roots; signed effective divisors; interpolated global formulas; held-out and mutation checks | `partial`: all 28 theta labels/descent data, a rank-eight generic destination bridge, four exact coordinate-input systems, 48 verified roots, signed `P,Q,P+Q,2P` divisor classes, and eight permutation-invariant `(U,V)` samples are available. The exact rank audit proves four selected samples underdetermine the first sign-sensitive rational model; the next rung is 13 generic training plus four held-out fixtures. Global interpolation and exceptional fibers remain open |
| 2 | Verify the correspondence end to end | Actual-group-law homomorphism checks; exceptional/projective/closed-point cases; exact selected 27-element kernel; executable `pi^dagger pi=[3]` and `pi pi^dagger=[3]` | `partial`: kernel fibers at Kummer level, conditional polarization theorem, inverse-orbit checks, and exact destination `P+Q`/`2P` relations pass on a generic four-fixture ladder; no global forward/transpose backend or executable composition |
| 3 | Build practical quartic-Jacobian arithmetic and NIST-subgroup retraction | Rational reference divisor; signed divisor encoding; addition/negation/scalar multiplication; map evaluation; inverse/retraction on fixed NIST-subgroup fixtures | `partial`: an explicit conic base divisor and local exact Khuri–Makdisi backend encode all eight ladder candidates at rank 14 and execute inverse, doubling, and addition checks; general map evaluation, exceptional charts, scalar fixtures, and retraction remain open |
| 4 | Reconstruct P-256 separately | Independent non-scalar-Frobenius theta reconstruction, descent, marking, bridge, signed roots, and map checks; no P-224 marking reuse | `partial`: local quartic/28-bitangent descent and portable marking-receipt replay pass; exact admitted bridge run and signed map are open |
| 5 | Search only complexity-changing mechanisms | Either a rigorously typed smaller-base-field transfer preserving the NIST subgroup, or a genus-3 relation algorithm with complete modeled exponent `<1/2`; matched full-cost controls before any performance claim | `open`: standard same-field Tian/Diem route is already refuted against rho |
| 6 | Independently certify the quotient | Frobenius polynomial of the descended quartic's Jacobian computed independently of theta reconstruction and matched coefficientwise to the polynomial of `E^3` | `partial`: expected polynomial is recorded; independent quartic point counts are open |

Every row remains [pcc:unverified]. A developer test, generated polynomial
system, local descent, or merged PR advances only its named interface; it does
not by itself satisfy the corresponding row.

The additive signed-fixture ladder now passes: independent coordinate-only
`P` and `Q` inputs, exact lifts for `P`, `Q`, `P+Q`, and `2P`, unique Tian
orbit signs under the actual destination group law, and both finite identities.
The next discriminating gate is a global coordinate interpolation with new
held-out generic fixtures, a second affine divisor chart, exceptional and
projective fibers, and the same mutation/saturation controls. The transpose
and both multiplier-three compositions remain later gates.
