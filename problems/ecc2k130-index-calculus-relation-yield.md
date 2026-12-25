# ECC2K-130 index-calculus relation yield

- **Status:** `open`
- **Kind:** empirical bottleneck and implementation gap
- **Affected work:** [fixed-parameter workflow](../suite/docs/ic/FIXED_PARAMETERS.md), [exact parameter profile](../suite/docs/ic/params/ecc2k130-fixed.json), [cold full-rank control](../experiments/ecc2k130-cold-fullrank-20261006/RESULT.md), [PR #1758](https://github.com/isogeny-labs/cryptanalysis/pull/1758)
- **Next action owner:** ECC2K-130 index-calculus research
- **Last updated:** 2026-12-25

## Problem

The exact public ECC2K-130 curve, subgroup, generator, target, basis conversion,
and frozen Hamming-weight-two factor base can now be constructed and checked by
the Rust CLI, but the challenge scalar cannot yet be recovered because no
full-size factor base and decomposition method has demonstrated sufficient
ordinary-target relation yield at an affordable complete campaign cost.

The affected instance is the Certicom Koblitz curve K_0 over GF(2^131), with the
published prime-order subgroup, generator, and target in
`suite/docs/ic/params/ecc2k130-fixed.json`. The requested acceptance criterion is
an end-to-end run that collects enough independently checked relations, obtains
the necessary rank, descends the public target, and replays the resulting scalar
as `Q = kP` on the exact curve.

## Evidence and uncertainty

- **Observed:** The checked-in weight-two profile materializes 14 signed
  Frobenius-orbit columns and 3,668 signed points in both the native Rust
  preflight and the durable workflow. The fixed-parameter guide records its
  three-summand uniform-target counting ceiling as approximately 1.21e-29.
  These statements are producer self-checks pending independent PCC standing.
  [pcc:unverified]
- **Observed:** The n=131 native preflight checks the exact curve, generator,
  target, Frobenius transport, basis map, and factor-base census without using a
  target scalar. Focused unit and CLI integration tests exercise that path.
  [pcc:unverified]
- **Derived:** The cofactor-projected weight-two base in PR #4 has 8,384 subgroup
  points. For uniformly selected targets, five-summand coverage is at most
  `8384^5 / 680564733841876926932320129493409985129 < 6.09e-20`; this holds without a random-sum heuristic. [pcc:unverified]
- **Derived:** At degree 131, `X^131 - 1` has invariant factor degrees 1 and 130.
  The native degree-one base has no prime-subgroup points, while the degree-130
  trace-zero space has `2^130` elements and cannot be enumerated as a factor base. [pcc:unverified]
- **Implementation limit:** PR #4 repairs the three-summand SAT domain trie so
  exact 131-bit abscissae retain their high bits. The existing generic chained
  four-or-more-summand polynomial system still caps the field at 64 bits and reports exhaustion rather than a false refutation. [pcc:unverified]
- **Encoding control:** A native full-width `S₃` Boolean circuit now accepts
  finite polynomial-coordinate domains. A constructed projected-base pair
  passes the exact ECC2K-130 SAT and group-addition checks, and a perturbed
  target abscissa is refuted. It is a two-summand control with no measured
  ordinary-target relation yield. [pcc:unverified]
- **Succinct-domain control:** Native SAT equations now express projected
  normal-weight membership without enumerating abscissae. With a known seed
  and its six arithmetic field vectors fixed, the exact-curve consistency
  control passes. Fixing only the seed left the SAT solver running beyond
  two minutes on one CPU core before it was interrupted, so no affordable
  membership-query cost or relation yield is established. [pcc:unverified]
- **Inversion-free membership:** Eliminating the two inverse variables gives
  a one-product polynomial equation for x([4]) on the exact K0 curve. The
  native SAT encoding requires a verified prime-subgroup target point; a
  constructed positive returned SAT with independent rational-lift and group
  replay, while the published target returned UNSAT and agreed with the
  group-preimage predicate. The total unisolated test times were 0.19 s and
  29.62 s respectively, so no uniform query-cost or five-summand relation
  yield conclusion follows. [pcc:unverified]
- **Joint projected S3:** An exact-width SAT circuit now joins two implicit
  projected normal-weight domains to binary S3, with rational-lift and group
  replay of candidate pairs. A fully fixed constructed pair passes and an
  altered target fails; both fixed-seed/free-arithmetic and fully free
  constructed-pair queries exceeded separate 30 s caps without a verdict.
  This is a two-summand correctness control, not a five-summand relation
  oracle or ordinary-target yield. [pcc:unverified]
- **Five-summand witness verifier:** The exact-field path checks projected
  normal-weight seeds, S6, all rational sign choices, direct group addition,
  and a canonical signed Frobenius row. A constructed weight-five witness
  passed with row replay; the same fixed seeds did not verify against the
  published target. This supplies no candidate-generation algorithm or
  ordinary-target relation yield. [pcc:unverified]
- **Joint five-summand SAT screen:** An exact-width chain of four S3 equations
  joins five implicit projected weight-five domains. It has 390,224 Boolean
  variables, 1,122,681 CNF clauses, and 8,777 XOR rows for the published
  target. A fixed constructed five-point witness passes exact replay and an
  altered target is UNSAT; unrestricted public-target queries with and without
  seed-bit branch priority each timed out at 30 s with no verdict. Peak RSS
  was about 1.1 GB for the bounded query. No natural relation or yield rate
  follows. [pcc:unverified]
- **XOR-aware backend screen:** A streaming Rust exporter wrote the same
  public-Q circuit as 27,679,916 bytes of extended DIMACS (SHA-256
  `a9140940de7eb577e63ebf7f33ee35ab6549db5fb801b00be37e58b20d7e2e8f`)
  in 3.088 s wall and 702,404 KB peak RSS. PyCryptoSat 5.19.0 loaded it in
  1.917 s and returned `unknown` after 31.066 s of one-thread solving under
  a 30 s internal limit. The full process took 33.177 s wall and 302,596 KB
  peak RSS. No model or relation was produced. This one censored run does not
  establish a solver speed comparison or noncoverage. [pcc:unverified]
- **S3 algebraic reduction:** The equivalent binary form
  `((x+y)z+xy)^2+xyz+1=0` reduced the exact five-sum circuit to 389,700
  variables, 1,105,520 stored CNF clauses, and 8,253 XOR rows. A fixed
  witness still passed independent S6/group replay and an altered fixed
  target was UNSAT. Cold public-Q construction took 2.510 s wall and
  648,132 KB peak RSS; an unrestricted public-Q query still timed out at
  30.076 s wall and 1,052,596 KB peak RSS without a verdict. This is a
  bounded structural reduction, not ordinary-target yield. [pcc:unverified]
- **Fixed-side hybrid pilot:** The native Rust circuit fixes a known
  projected normal seed and its seven implied field registers, leaving four
  weight-five summands free. With predeclared seed `0x3`, the public-Q solve
  timed out at 30.059 s wall and 1,052,780 KB peak RSS without a verdict.
  Constructed fixed-wire positive and altered-target negative controls
  passed. A fixed point's four-summand uniform-target coverage ceiling is
  below `0.00021627`; this single censored pilot provides no relation or
  noncoverage finding. [pcc:unverified]
- **Mixed parity backend:** Opt-in lowering of XOR rows with at most four
  literals moved 3,003 rows into 13,108 stored CNF clauses, leaving 5,250
  native XOR rows for the exact public-Q five-S3 circuit. Exhaustive small
  parity equivalence and fixed exact-curve S6/group controls passed. The
  unrestricted public-Q query timed out at 30.048 s wall, 746,028 KB peak
  RSS, without a verdict; setup took 2.446 s. This censored run is no
  relation or speed result. [pcc:unverified]
- **Exact weight-five projected-base census:** Cyclic-gap necklace enumeration
  and 37 cursor shards processed all 2,364,078 normal-coordinate Frobenius
  x-orbits at weight at most five. Exactly 1,181,808 lifted rationally, one
  projected to the identity, and 1,181,807 distinct projected columns
  remained. An audit found no projected abscissa in `F₂`, so the signed
  Frobenius-closed base has exactly 309,633,434 points. Cold shard collection
  took 546.910 s aggregate wall at 11,648 KB peak child RSS; dedup took
  2.461 s and 126,124 KB peak RSS. Complete artifacts occupy 133,704,268
  bytes. The weight-three prefix matched its independent 1,392-column
  census. `|F|^5/N ≈ 4181.86` is the exact average ordered representation
  count over uniform targets, not a measured ordinary-target yield. The
  1,181,807 factor-base columns still require independent relations and rank;
  this census supplies neither. [pcc:unverified]
- **Adjacent-Frobenius union:** On exact ECC2K-130 K0, the native Rust
  control verified `x(P+Frob(P))=x(P)+1/x(P)` and `[1+lambda]P` by group
  addition. A full hash-checked 37-shard traversal found 1,181,807 distinct
  transformed orbits and zero overlap with the original projected weight-five
  base, yielding 619,266,868 signed points with the same 1,181,807 log
  columns. It took 450.555 s wall and 280,488 KB peak child RSS. There were
  zero direct overlap rows; the larger base has no measured ordinary-target
  decomposition yield. [pcc:unverified]
- **Two-arm adjacent-union SAT control:** The exact Rust S3 circuit selects
  original or adjacent-Frobenius leaves and verifies candidates by rational
  lifting, S6, group addition and a signed row on the original columns. Three
  prospectively capped fixed-wire tests (full native XOR, full mixed XOR,
  masked two-arm) exhausted a 2-GiB address-space cap before SAT/UNSAT. A
  separately frozen 4-GiB test of the same masked two-arm binary passed its
  planted positive and altered-target negative controls in 11.617 s wall,
  2,470,128 KB peak child RSS. A subsequent frozen four-target
  [ordinary panel](../suite/docs/ic/runs/ecc2k130-two-arm-ordinary-20261225/RESULT.md)
  used the masked circuit and a native coordinate-input Rust collector. All
  four fresh 35-second/4-GiB queries timed out after construction without a
  solver verdict or model; verified yield and rank were zero under this
  budget. This rejects the bounded implementation as an affordable relation
  source in that gate, without proving noncoverage. The full union circuit
  remains unvalidated under that cap.
  [pcc:unverified]
- **Fixed-target S3 A/B:** Specializing the last S3 link to its known target
  abscissa removed two general field multipliers, 35,108 Boolean variables,
  68,775 clauses and 655 XOR rows from the masked circuit. Constructed
  exact-witness and altered-target controls passed. On the same four frozen
  [ordinary targets](../suite/docs/ic/runs/ecc2k130-fixed-target-ordinary-20261225/RESULT.md),
  all four updated queries again timed out at 35 seconds without a model.
  Peak RSS fell about 12.3% per matched target, but verified relation yield
  and rank remained zero under the cap. This closes the bounded SAT
  reduction as a viable relation source under that budget, without a
  noncoverage or asymptotic conclusion. [pcc:unverified]
- **Dual-endpoint six-source pullback:** Exact group-root clauses replaced the
  first and last S3 gadgets, reducing the constructed circuit to 130,601
  variables, 369,417 clauses and 6,510 XOR rows. Rootless, sparse guard,
  constructed witness, signed-row replay and altered-target controls passed.
  All eight prospectively frozen coordinate-only [ordinary branch queries](../suite/docs/ic/runs/ecc2k130-dual-endpoint-20261225/RESULT.md)
  timed out at 35 seconds without a solver verdict or model. The new relation
  count and rank are zero. This is a solver/resource obstruction under that
  cap, not evidence that the target has no six-point decomposition or that
  the factor base is unsuitable. [pcc:unverified]
- **Event-driven XOR on dual endpoints:** The same exact circuit passed a
  constructed six-point control with independent signed-row replay and an
  altered-target UNSAT check under original-row parity propagation. Across
  eight fresh coordinate-only [ordinary branches](../suite/docs/ic/runs/ecc2k130-dual-event-20261225/RESULT.md),
  last telemetry snapshots showed 3,636–4,866 completed conflicts within
  60 seconds, yet every branch timed out without a model. Verified relation
  yield and independent rank were zero. This indicates more bounded SAT
  exploration, not an index-calculus relation oracle or a matched speedup;
  solver time remains the observed bottleneck. [pcc:unverified]
- **Unary rational-lift pruning on dual endpoints:** Exact singleton seed
  guards blocked unliftable first and middle sources in capped controls while
  preserving a constructed six-point group and signed-row witness. On eight
  prospectively frozen coordinate-only [ordinary branches](../suite/docs/ic/runs/ecc2k130-dual-unary-20261225/RESULT.md),
  each query logged unary blocks and a finite first pair, then timed out at
  60 seconds without a solver verdict or model. Verified yield and new rank
  remained zero. The repeated early source-support behavior and absence of
  a model leave a joint decomposition-search obstruction, not a proved
  coverage obstruction or an asymptotic result. [pcc:unverified]
- **Exact-width symmetrized S4 component:** A Rust GF(2^131) coefficient/Horner
  circuit passed fixed constructed-group SAT, independently nonroot UNSAT and
  a deterministic algebraic-tuple control. Its isolated 153,474-variable,
  445,043-clause, 7,024-XOR size after short-XOR lowering is larger than the
  prior entire dual-endpoint six-source circuit. The [bounded screen](../suite/docs/ic/runs/ecc2k130-s4-circuit-20261225/RESULT.md)
  has no integrated ordinary-target query or relation yield. [pcc:unverified]
- **Joint S4 residual-root screen:** A full-width six-source Rust circuit with
  exact guarded up-to-eight group roots passed planted group/signed-row and
  altered-target controls at 158,553 variables, 453,551 clauses and 7,810
  XOR rows. Its first [fresh coordinate-only ordinary branch](../suite/docs/ic/runs/ecc2k130-s4-residual-20261225/RESULT.md)
  timed out at 60 seconds without a verdict or model; last telemetry showed
  four conflicts, below the frozen 100-conflict continuation gate. Seven
  branches were unattempted, verified yield on the one attempt was zero and
  no independent rank was gained. [pcc:unverified]
- **Karatsuba product resource gate:** An optional exact GF(2^131) Boolean
  product uses 2,699 coefficient ANDs instead of 17,161, and passed four
  true-product SAT / flipped-output UNSAT pairs. The standalone gadget
  trades 51,483 to 8,097 clauses for 131 to 8,554 XOR rows. The
  [prospectively capped full two-arm control](../suite/docs/ic/runs/ecc2k130-karatsuba-union-20261225/RESULT.md)
  exhausted its 4-GiB address-space limit during construction, before a
  circuit size or exact point witness. No ordinary target was queried;
  this rejects the all-Karatsuba implementation under that cap, not a
  hybrid product backend or a mathematical decomposition. [pcc:unverified]
- **Derived:** The native weight-at-most-three projected census has 1,392 signed
  columns and 364,704 subgroup points. Its five-sum uniform-target coverage is
  at most `364704^5 / N < 9.49e-12`; a five-sum counting ceiling of one needs at least 58,421,660 base points. [pcc:unverified]
- **Implementation:** PR #4 now has a coordinate-input projected-base membership
  predicate using four `[4]` preimages rather than an explicit orbit table.
  This removes storage for membership queries, but does not find decompositions or change the low-weight coverage ceilings. [pcc:unverified]
- **Derived:** Every projected normal-weight-at-most-four base has at most
  `2*sum_{j=0}^4 C(131,j)=24,182,864` points. Thus five-summand uniform-target
  coverage is at most `(24,182,864)^5/N < 0.01216`, even with no sum collisions. [pcc:unverified]
- **Exact weight-four six-summand capacity:** The checked prefix of the prior
  complete census has 46,111 signed Frobenius columns and 12,081,082 signed
  subgroup points. Its exact average ordered six-sum count is about 4,568 per
  uniform target, while the log-column count is about 25.63 times below the
  weight-five base. The [reused-artifact census](../suite/docs/ic/runs/ecc2k130-weight4-six-20261225/RESULT.md)
  measures no ordinary-target relation yield or cold weight-four setup. [pcc:unverified]
- **Weight-four dual-endpoint ordinary screen:** Exact weight-four group and
  signed-row positive plus wrong-target UNSAT controls passed on a 129,821-
  variable, 367,875-clause, 6,510-XOR circuit. The frozen [two-target,
  four-branch panel](../suite/docs/ic/runs/ecc2k130-weight4-dual-20261225/RESULT.md)
  passed its first-branch continuation gate, then all eight branch processes
  timed out at 60 seconds without a model or verified row. New independent
  rank remained zero; the high average ordered six-sum count did not become
  measured relation yield under this solver budget. [pcc:unverified]
- **Observed:** The retained cold full-rank experiment explicitly concludes
  that its toy-curve controls do not supply n=131 relation yield, rank, target
  descent, or an end-to-end attack. [pcc:unverified]
- **Derived or proved:** No impossibility theorem is established. Each counting
  ceiling applies only to its stated base family, summand count, and uniformly
  distributed subgroup targets. In particular, the weight-at-most-four
  five-summand ceiling of `0.01216` does not exclude a useful collector with
  lower per-query cost; its actual base size, yield, and query cost remain
  unknown. [pcc:unverified]
- **Suspected explanation:** The frozen base is too sparse for practical random
  relation production. A wider or differently structured base may improve
  yield, but its decomposition cost and linear-algebra size may erase that gain.
- **Missing capability:** A frozen n=131 candidate with measured ordinary-target
  yield, a resumable affordable collector, enough independent equations for the
  induced factor-base columns, and a completed public-target descent.
- **What this evidence does not establish:** It does not establish that index
  calculus cannot solve ECC2K-130, that no useful factor base exists, or that a
  bounded failed run is evidence of challenge security.

## What would unblock it

- [ ] Freeze a full-size factor-base and decomposition protocol whose blinded
  ordinary-target control produces reproducible nonzero relation yield whose
  witnesses pass independent group-addition replay, with complete setup, query,
  storage, and verification accounting. [pcc:unverified]
- [ ] Complete a resumable exact-parameter campaign that reaches the required
  independent rank, descends the published target, and emits a scalar replayed
  as `Q = kP` by an independent verifier.

The first condition establishes a viable relation source, not a solve. Both
conditions are sufficient for the requested scalar-recovery conclusion only
after the repository's evidence and independent-verification gates give the
result standing.

## Next discriminating step

- **Action or proof obligation:** Replace the four chained S3 links with a
  materially cheaper exact decomposition search before expanding the blind
  panel. A useful candidate must return a natural target witness, not just a
  fixed-wire control, and expose a costed signed Frobenius row.
- **Inputs and controls:** Retain the exact ECC2K-130 curve/subgroup, the
  frozen weight-five source and four blinded target coordinates as a baseline;
  add prospective targets only under a new protocol. Verify every candidate
  by independent exact group addition and report base size, rank and full
  cold costs.
- **Execution limits and stop condition:** Use the existing reviewed experiment
  and allocation rules; stop at its prospective query and resource limits or
  when its predeclared yield decision threshold is reached. This record does
  not authorize a new compute budget.
- **Outcomes and next actions:** A reproducible nonzero yield advances to a
  frozen rank-and-cost campaign. Zero yield is a bounded negative result for
  that candidate and redirects factor-base design. Excessive setup or query
  cost rejects the candidate on accounting grounds. Infrastructure failure is
  retained separately and does not update the mathematical hypothesis.
- **Recheck trigger:** A new full-size factor base, decomposition oracle,
  ordinary-target yield artifact, or complete campaign receipt.

A planned step is not a completed experiment. Apply the existing execution,
review, budget, and archival rules before acting on it.

## Resolution and history

Unresolved. On 2026-11-18 the exact-parameter Rust preflight removed the
wide-field parameter and factor-base construction gap; the relation-yield,
rank, target-descent, and scalar-replay obligations remain open. Completing
this record or merging its PR does not establish a research result.
