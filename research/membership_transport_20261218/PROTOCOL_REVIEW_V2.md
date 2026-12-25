# Membership & Transport Panel v2 — protocol review

## Verdict

**REVISE — DO NOT FREEZE OR RUN THE HOLDOUT PANEL.** [pcc:unverified] v2 incorporates most of the v1 mathematical corrections: the polynomial/L[1/2] coordinates are separated, the two A1 contrasts are now distinct and numerically correct, the collapsed RR classes are gone, evaluator custody replaces public holdout scalars, rank and verified logs are separate requirements, and the A5/A6 claims are appropriately narrowed. The implementation and Lean sections now honestly report pending work rather than claiming support.

Seven protocol defects still need correction, and the pinned replay/proof/implementation artifacts remain pre-freeze blockers. This was a static review only; no experiments, tests, protocol edits, or commits were made.

## Remaining exact blockers

### R1. The A2/A3 rejection assertion contradicts `identity_only`

**Locations:** §2 A2/A3; §7 A2/A3 prediction.

The protocol correctly says that a proper-subgroup predicate on the prime-order subgroup is either accept-all or identity-only. It then requires `probe.rejected = 0` on nonidentity probes for **both** cases. For an identity-only nontrivial isogeny-kernel predicate, every nonidentity probe must be rejected, so the registered assertion and the §7 prediction are false as written.

**Required correction:** split the run-level assertions by predicate:

- power-residue levels and the F3T trace-zero level: every nonidentity probe is accepted, hence `probe.rejected = 0`;
- a certified identity-only isogeny level: every nonidentity probe is rejected, hence `probe.accepted = 0` and `probe.rejected` equals the number of nonidentity probes.

Retain the added-cost assertion separately for both controls.

### R2. The RR probe stream still lacks a complete distinct-relation/yield definition

**Location:** §2 A4.

The dimension correction is right, and `(5,3)`, `(7,4)`, `(8,5)` have correctly been deleted. However, `(r-subset, pencil function)` counts probes, not necessarily distinct divisors or independent relations. The draft does not say how dependence of prescribed zero conditions, lower-pole functions, repeated zeros, duplicate divisors, and duplicate rows are enumerated or removed. The condition `distinct available probes ≥ 8× those required` therefore has no fully defined denominator or relation-yield meaning.

**Required correction:** register, for every admitted `(F,d,r,k)`, the exact projective-function enumeration before and after each exclusion; the independence test for prescribed zeros; divisor/row deduplication; sampling without replacement or its duplicate model; and the resulting expected accepted distinct-row yield. Define `required` in the availability check in terms of those distinct, admissible probes. Keep the heuristic splitting law, but do not infer relation yield from `κ_eff = d-r` alone.

### R3. The primary slope estimator does not define how T1 and T2 enter it

**Locations:** §3 Workloads; §6 Seeds/Estimator; G1/G2/G4.

Each holdout seed now has two separate cold runs per size, one T1 and one T2, but `Δe_j` is described only as a difference of per-seed OLS slopes. It is unspecified whether the fit uses two observations at each size, averages costs or log-costs, fits separate target-type slopes, or treats one target type as primary. The same ambiguity affects per-size paired log-cost equivalence tests and the tuning-derived choice of `J`.

**Required correction:** pre-register one target-type rule for every primary contrast, including pairing, aggregation, variance/clustering, censoring, and equivalence tests. If T1 and T2 are separate contrasts, include them explicitly in the multiplicity family; if they are averaged, define the average on the log-cost scale before fitting.

### R4. Censoring is still dropped from the primary paired analysis

**Locations:** §5 Censoring; §6 Estimator.

§5 says capped runs are `retained in every paired analysis`, while §6 says `Censored sizes are dropped within that seed` and makes Tobit only a reported secondary fit. Dropping capped observations from the primary slope is exactly the outcome-dependent selection that B10 prohibited; a secondary Tobit fit does not repair the primary estimand.

**Required correction:** make a censoring-aware paired analysis primary, with common registered caps and a defined likelihood/interval-censored slope estimator, and use uncensored-only fits only as sensitivity analyses. Retain every cap in the primary fit and failure map. State separately that G1's `COMPLETE everywhere` requirement prevents a censored arm from earning support; that gate consequence is not permission to delete the observation from the cost analysis.

### R5. The confirmatory G1 family is not instantiated, and the headline conflicts with A4

**Locations:** §6 confirmatory-family paragraph and G1; §7 A1/A4 rows and Headline; §10 final sentence.

`The confirmatory family is the set of G1 tests` is circular because no arm/family/contrast is assigned to G1 in §7. F2 A1 contrast (II) is labelled diagnostic, while the other A1 families are report-only. Meanwhile A4 has registered nonzero exponent predictions but only consistency/G4 labels. The headline `no arm other than A1 changes e` directly contradicts A4's positive `Δe` predictions, and the final G0 → G1 route does not say how those A4 exponent claims may be reported.

**Required correction:** enumerate the primary G1 hypotheses by arm, family, contrast (I or II), phase/total cost, and target-type rule before Holm adjustment. Mark every other result exploratory/report-only. Change the headline to the mathematically consistent statement that no arm other than A1 is predicted to **improve** `e` `[pcc:unverified]`; explicitly classify A4 as a predicted worsening and state which gate permits that claim.

### R6. B1's frozen budget remains undefined on registered families

**Location:** §5 B1 budget; §2 B2/B3 family lists.

B1 runs on all families, but its budget is derived from B2 tuning medians even though B2 is absent on F4 and F3T. `B2's registered null slope` is also not an executable rule for F1/F1T, whose registered coordinate uses an L[1/2] constant `A`, not a polynomial slope `e`.

**Required correction:** give a family-specific budget formula and named reference workload for every F1/F1T/F2/F3/F3T/F4/F5 size. Use the registered `s` coordinate and model for prime fields, name the replacement reference for F4/F3T, and state how the two tuning sizes determine the extrapolation. Freeze the resulting numeric budgets before evaluator-key generation.

### R7. Evaluator-derived streams and T1 commitments are not yet executable encodings

**Locations:** §3 Public streams, Custody, Targets.

The public ChaCha20 streams are well specified, and keeping `K_eval` out of solver manifests repairs the original log leak. The evaluator side is not equally executable: `K_eval stream` is not assigned a cipher/hash-counter construction, domain-separated labels, nonce/counter schedule, or rejection-byte rule; the T1 `salt` has no generation or reveal rule; and `SHA-256(x ‖ salt)` lacks fixed-width/endian encodings.

**Required correction:** specify the evaluator stream construction and exact labels for instances, T1 scalars, T2 targets, and salts; fixed-width unsigned encodings and rejection sampling; commitment ordering; and revelation of `K_eval`, salts, and consumed-stream metadata after result-table hashing. These details must be sufficient for independent bitwise regeneration without exposing `x` to solvers.

### R8. Exact pre-freeze artifacts are still absent, although now honestly disclosed

**Locations:** §2 C0; §8; §9; §10.

`H_dec14`, the C0 config hash, and its pinned tolerance remain placeholders. L0–L10 have no proof map/build evidence, and every gated implementation is NOT IMPLEMENTED or CONFORMANCE-ONLY. These are not hidden claims in v2, but they remain absolute freeze blockers.

**Required correction:** before freeze, insert the immutable C0 revision/config/result hashes and tolerance; supply `lean/MAP.md`, declaration hypotheses, axiom audits, and passing `lake build`; and change every gated matrix row to END-TO-END only after its arbitrary-cold-target, replay, and full-cost acceptance tests. No G0–G5 outcome is interpretable before then.

## B1–B12 disposition

| Item | Disposition | Verification |
|---|---|---|
| **B1** | **Corrected** | `e` is restricted to F2/F3/F5 polynomial finite-window slopes; `A` is used for F1/F1T finite-window L[1/2] constants; F4/F3T use per-size G5 counts; spans are registered per family and no asymptotic claim is made. |
| **B2** | **Math corrected; C0 artifact pending (R8)** | Common-B mechanism and separately optimized mechanism+width contrasts are distinct; `L` is independently sized within `U∖B`; heuristic LA/yield assumptions are registered for tuning checks. |
| **B3** | **Partial — R1** | Triviality controls, coset distinction, `character_exponent`, and exclusion of `SmallPkmTower` are correct. The nonidentity rejection assertion is wrong for identity-only levels. |
| **B4** | **Partial — R2** | The one-dimensional projective classes are deleted and all admitted classes satisfy `l-r ≥ 2`. Exact distinct-probe/divisor/yield handling remains incomplete. |
| **B5** | **Partial — R3/R4/R5** | The four-point fixed-instance β-grid, binomial intervals, paired seed-cluster bootstrap, tuning-based `J`, feasible ladders, 90% TOST CI, comparators, and Holm language correct the listed v1 defects. Target-type estimation, censoring, and the actual confirmatory family remain undefined. |
| **B6** | **Partial — R7** | Secret evaluator custody, public tuning-only seeds, cold primary versus amortized secondary workloads, T2 identity rejection, cofactor clearing, and no repeated-holdout selection are corrected. Exact evaluator encodings remain. |
| **B7** | **Corrected** | `B_eff`, full column rank, group-reverification of every stored/composed row, verified logs for every original column, and source-target verification are separate. Union-find is the instrument; online elimination, `RelationRank`, and dense substitutes are excluded. Partial storage is charged. |
| **B8** | **Corrected** | Exact-order scalar checks, full base/row compatibility, lifting and original-column verification, fixed-orbit exclusion, pole exclusion, F4 congruences, restricted G2/G4/G6 families, and ideal-only gain predictions are present. |
| **B9** | **Corrected** | A6(i) has deterministic map/dual/image certificates and source-log verification; spot-checks are supplemental; Weil inputs must be independent; F4 native IC is removed; F3 A6(ii) awaits a genuinely different cover; graph/CM claims are bounded to the registered walk. |
| **B10** | **Partial — R4/R6** | Field, scalar, word, rejected/setup, memory, replay, and sensitivity accounting are substantially repaired. Primary censor handling and B1 budget construction still violate executable paired-analysis requirements. |
| **B11** | **Corrected** | Joint prime rejection, exact registry certificates, squarefree models, cofactor/order conditions, mixed-radix controls, and u128 admission rules address the v1 width and instance-law defects. Unsupported sizes may not enter freeze unless Stage-1 conformance passes. |
| **B12** | **Protocol status corrected; artifacts pending (R8)** | Lean declarations are obligations rather than claimed proofs, and the implementation matrix/stage gates accurately deny present end-to-end support. Freeze remains blocked until actual artifacts replace that status. |

## Independent arithmetic checks

### A1 exponent contrasts

At fixed `β0 = κ/(κ+1)`, subtraction of the LP-off probe exponent from the registered 1LP/2LP exponents gives

- `Δe^probe_1LP = -(1-β0)/(2γ) = -1/(2(κ+1)γ)`;
- `Δe^probe_2LP = -(1-β0)/γ = -1/((κ+1)γ)`.

The LA exponent is unchanged at common `B`, so total `Δe = 0` when quadratic LA dominates. At `β2 = (κ-1)/κ`,

`e2-e0 = 2(κ-1)/(κγ) - 2κ/((κ+1)γ) = -2/(κ(κ+1)γ)`.

Thus F2's `-1/6` probe and `-1/6` total contrasts, F5/F3 n=3's `-1/12` and `-1/18`, and F3 n=4's `-1/20` and `-1/40` are arithmetically correct. They remain conditional on the explicitly registered yield/density/LA heuristics.

### RR classes and predictions

For F2 `(5,2)`, `κ_eff=3`; for F5 `(7,3)` and `(8,4)`, `κ_eff=4`; for F5 `(7,2)`, `κ_eff=5`. All have nontrivial projective pencils. At common `B`,

`Δe^probe = (κ_eff-κ)/((κ+1)γ)`,

and separate optimization gives

`Δe = 2κ_eff/((κ_eff+1)γ) - 2κ/((κ+1)γ)`.

These formulas yield exactly the registered `+1/6/+1/12`, `+1/12/+1/30`, and `+1/6/+1/18` pairs. The arithmetic is correct; R2 concerns whether the implementation produces the assumed distinct-relation stream.

## Rank, cost, custody, and implementation assessment

- **Rank/log gate:** accepted in design. A randomized rank certificate with registered error at most `2^-40`, full original-base log verification, and source-group target verification are separately required for COMPLETE. Neither is treated as a substitute for the other.
- **Cost/replay gate:** accepted in design except R4/R6. The registered counter includes non-field work, all executed paths and partial storage are charged, sensitivity flips are flagged, and only mathematical/discrete outputs require bitwise replay; timings/RSS correctly use tolerances.
- **Custody:** the evaluator-only 256-bit secret and commitment/revelation order repair the v1 target-log leak. R7 must be fixed for independent replay and exact implementation.
- **Implementation matrix:** accepted as an honest status report, not as evidence of feasibility. Its current NOT IMPLEMENTED rows, pending Lean build, and C0 placeholders prohibit freeze under the protocol's own §0 and §10 rules.

## Acceptance condition

A subsequent revision is acceptable in design only after R1–R7 are resolved without changing the now-correct exponent equations or weakening the rank, verification, custody, and full-cost requirements. Actual freeze additionally requires every artifact in R8 and successful completion of the protocol's staged acceptance tests.

## Re-review addendum (2026-12-18): R1–R7 [pcc:unverified]

**Design verdict: REVISE for three localized consistency defects (R5–R7); R1–R4 are resolved. R8 remains an absolute freeze gate.** [pcc:unverified] This addendum supersedes the R1–R7 dispositions above, not their original findings. No new mathematical defect was found in the previously verified exponent contrasts, RR dimensions, triviality argument, rank/log requirements, or cost model.

| Item | Re-review disposition | Exact remaining action |
|---|---|---|
| **R1** | **Resolved** | §2 and §7 now split accept-all power-residue/trace controls from identity-only isogeny controls and assign the correct nonidentity acceptance/rejection counts. Added cost is separate. |
| **R2** | **Resolved in design** | §2 A4 now requires exact enumeration before/after exclusions, independence tests, divisor/row deduplication, sampling without replacement, a distinct-admissible-probe definition of `required`, and a deduplicated-stream yield model. Executable registry evidence remains part of R8. |
| **R3** | **Resolved** | §3 Primary target-type rule fixes arithmetic averaging of T1/T2 paired log-cost differences before each seed fit, within-seed clustering, the same rule for equivalence and `J`, and exploratory-only target-specific analyses. |
| **R4** | **Resolved in design** | §6 makes the interval-censored paired slope likelihood primary, retains all caps at the common registered cap, and demotes uncensored-only OLS/Tobit to sensitivity analyses. G1 COMPLETE semantics are separate. Implementation of the registered likelihood remains part of R8. |
| **R5** | **Not fully resolved — internal gate-label contradiction** | §6 declares exactly one confirmatory G1 hypothesis, A1 F2 contrast (II), total cold cost. §7 still labels that same row `diagnostic`. Change the §7 gate to **G1 (sole confirmatory hypothesis)**; G0(a)'s contrast-(II) CI may remain diagnostic. Also replace `across that declared family of primary size-specific tests` with wording for the single declared hypothesis, or enumerate the alleged additional size-specific tests and adjust multiplicity accordingly. The corrected A4 worsening/headline language is accepted. |
| **R6** | **Not fully resolved — F1T reference is absent** | §5 globally derives B1's budget from B2 and explicitly includes F1T in the prime-field extrapolation, but §2 registers B2 only for F1, F2, F3, and F5. Either add F1T to B2 with its tuning/end-to-end scope or name a separate F1T reference workload and fitted `A` model. The polynomial and F4/F3T budget corrections are accepted. Numeric frozen budgets remain part of R8. |
| **R7** | **Not fully resolved — T2 bypasses the registered evaluator stream** | §3 Custody defines a `t2/<F>/<k>/<j>/<t>` evaluator ChaCha20 label and says holdout targets derive from `K_eval`, but §3 Targets still defines T2 solely from public `SHA-256("target|" ‖ F ‖ k ‖ j ‖ t)`. Replace that input with the output of the registered `t2` evaluator stream, including resampling consumption, or explicitly reconcile the two derivations without exposing T1 scalars. The T1 stream, salt, encoding, commitment ordering, and revelation corrections are accepted. |

### Acceptance after this re-review

Design acceptance requires only the R5–R7 corrections above, with no weakening of the resolved R1–R4 rules. **Regardless of those corrections, R8 is unchanged and absolute:** immutable C0 pins and tolerances, the complete Lean proof map/axiom audit/passing build, and END-TO-END implementation/replay/full-cost evidence for every gated arm are mandatory before freeze. Until R8 is satisfied, **DO NOT FREEZE OR RUN THE HOLDOUT PANEL**, and no G0–G5 result is interpretable.

## Final design re-review (2026-12-18): R5–R7

**DESIGN ACCEPTED.** All three localized issues are fixed, and R1–R7 are now resolved in design without weakening the previously accepted mathematical, custody, rank/log, censoring, or cost requirements.

- **R5 resolved:** §6 now applies Holm adjustment to the single declared hypothesis, and §7 labels A1 F2 contrast (II), total cold cost, as `G1 (sole confirmatory hypothesis)`. The diagnostic role of its G0(a) CI is not a conflicting gate assignment.
- **R6 resolved:** §2 now registers B2 for F1T as well as F1/F2/F3/F5, so §5's B2-derived F1T budget has a named reference workload. The polynomial-coordinate and F4/F3T B3 budget rules remain consistent.
- **R7 resolved:** §3 Targets now feeds the registered `t2/<F>/<k>/<j>/<t>` evaluator-stream output to HashToGroup and requires all resampling-consumed stream bytes to be logged. This matches the custody schedule and supports independent regeneration after revelation.

This is **design acceptance only, not freeze acceptance or permission to run holdouts**. **R8 remains an absolute freeze gate:** immutable C0 revision/config/result pins and tolerance, the complete Lean proof map with axiom audits and a passing build, staged acceptance evidence, and END-TO-END arbitrary-cold-target/replay/full-cost implementation for every gated arm are still mandatory. Until all R8 artifacts and numeric freeze-time budgets are in place, **DO NOT FREEZE OR RUN THE HOLDOUT PANEL**, and no G0–G5 outcome is interpretable.
