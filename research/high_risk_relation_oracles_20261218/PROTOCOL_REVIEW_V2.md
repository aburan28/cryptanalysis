# Protocol V2 Review — High-Risk Relation Oracles

**Verdict: REVISE.** V2 corrects most of B1–B12, including all three short-model transforms, the finite-field recovery rule, exact-arithmetic backend, DEC conventions, ML holdouts/shuffles, secrecy controls, and implementation status. Five specification defects remain. In particular, the main QREL lattice can certify its zero relation, the XFER relation-count test is not exact for the stated statistic, a non-computable empirical null does not actually block SUPPORT, and the ML baseline cost contains an undefined, manipulable term. No experiments were run for this review.

## B1–B12 disposition

| Item | Disposition | Review finding |
|---|---|---|
| B1 | **Corrected** | Displayed and alternative bases are distinguished, the unimodular matrices have the stated determinants, and provenance/lift metadata are present. The 389.a1 transform is correctly repaired to `X=36x+12`. |
| B2 | **Partial; V2-1** | Arbitrary-precision logs, integers, scale, period row, disconnected-component handling, residuals, stability, and HNF controls are now specified. The candidate domain nevertheless admits `a=0`, and the optional height Cholesky positivity rule is not rigorous. |
| B3 | **Corrected** | `BigInt`/`BigRational`, an explicit certification bit cap, no wrapping/float fallback, and reduced planted `k` address the overflow and feasibility defects. |
| B4 | **Corrected** | `[2520]T=O` is the general mod-torsion certificate, `T` is returned, trivial-torsion fixtures may use `T=O`, and height is diagnostic only. |
| B5 | **Corrected** | The order proof is sound, direct and IC-useful relations are distinguished, emitted certificates differ from rejected candidates, and every claimed recovery ends with independent `[x_hat]P=Q` verification. |
| B6 | **Partial; V2-2** | The identical-box MITM and its feasibility bound are implementable, and infeasibility is correctly labelled non-computable rather than passed by the analytic heuristic. The conditional-binomial statistic is invalid for pooled distinct-relation counts. |
| B7 | **Corrected, subject to V2-5** | DEC-S and DEC-B are separate, baselines use the same convention, and setup/memory/LA/descent enter end-to-end cost. Only the zero-recovery value of `C_rec` remains undefined. |
| B8 | **Partial; V2-3 and V2-5** | Ratio direction, boundary 4, precedence, currency meet, exact model probability, and censoring are corrected. The written precedence still allows SUPPORT when the empirical null is non-computable. |
| B9 | **Partial; V2-4** | Rejected-candidate inference, generation, training, setup, LA, descent, Wilson bounds, and compact-form restrictions are present. `K0` is undefined and setup overlaps separately billed terms. |
| B10 | **Corrected** | Typed cell-specific labels, four-component class-disjoint holdouts, public-only features, full-pipeline retrains/recalibration, permutation p-values, Wilson intervals, and ECE are specified. |
| B11 | **Corrected** | Domain-separated ChaCha20 streams, verifier-only target randomness, two-sided commitments, reveal deadlines, abort invalidation, sandboxing, dependency review, replay, and decoy standards address the secrecy review. Planted-only success is correctly not equated with secret dependence. |
| B12 | **Corrected** | The document prominently says “exact toy helpers only; panel not implemented,” stages acceptance by cell, and makes B11 mandatory before committed targets. |

## Exact blockers

### V2-1 — QREL must exclude the zero relation, and the optional height positivity test needs a valid error proof

At §5, the period row itself is

`r_omega = [0 | 1 | round(2^B omega_1)]`.

The extraction condition `||a||_infinity <= A_max` admits its `a=0,k=1` candidate. Sign normalization is undefined for this candidate, while `certify_relation_mod_torsion` on the empty weighted point sum returns `T=O` and accepts. Thus the main lattice can produce a stable, certified zero relation; this also conflicts with the random-matched requirement of zero certified relations.

**Required correction:** before sign normalization, stability, certification, HNF construction, or any count, require `a != 0` and reject the all-zero relation explicitly. Add a unit control showing that the period row cannot become a certified relation.

The optional height alternative also declares Cholesky valid when every computed pivot exceeds `m*eta_j`. Entrywise Gram error alone does not bound the errors of subsequent Schur-complement quotients and updates by `m*eta_j`; fixed-rounding Cholesky introduces additional error. This pivot inequality therefore is not a rigorous positive-definiteness certificate.

**Required correction:** either remove the optional alternative or use interval/rigorous Cholesky with error bounds for every Schur-complement update and a certified positive lower bound for the true Gram matrix. Exact relation certification still limits this defect to candidate generation, but the advertised rigorous height route cannot remain as written.

### V2-2 — The XFER conditional-binomial test does not apply to `U_o,U_n` [pcc:unverified]

Section 6 defines `U_o` and `U_n` as numbers of **distinct** verified useful relations `[pcc:unverified]` and then asserts `U_o | (U_o+U_n=T) ~ Bin(T,1/2)` under the null. Distinct-relation counts are not a set of `T` independent, paired, exchangeable trials. The arms can find overlapping relations, one relation can subsume duplicate candidates, and the two search strategies have different exposure and dependence structures. Equal candidate budget alone supplies neither independence nor conditional exchangeability. The displayed exact p-value therefore need not control its stated level.

**Required correction:** define the sampling unit and an exact paired or stratified randomization test for that unit. For example, paired candidate outcomes can support an exclusive-success McNemar/sign test only when both arms evaluate the same preregistered candidate opportunities and dependence across opportunities is handled by stratification. Keep the paired exact McNemar recovery test, which does not have this defect. Do not gate on the pooled distinct-count binomial formula.

### V2-3 — A non-computable empirical null can still return SUPPORT

Section 6 says an infeasible null makes XFER INCONCLUSIVE, but the total verdict in §9 does not implement that rule. If the null is non-computable, neither §6 test need “fail,” so step 2 need not fire. With sufficient recoveries and `rho_cost>=4`, step 3 returns SUPPORT before step 5’s “including a non-computable empirical null” is reached.

**Required correction:** make computation and evaluation of every required empirical null an explicit precondition of both SUPPORT and EQUIV, while preserving Integrity-KILL and Cost-KILL precedence. Otherwise return INCONCLUSIVE. Add a gate test with non-computable §6 nulls, passing recovery counts, and `rho_cost>=4`; the required result is INCONCLUSIVE, not SUPPORT.

### V2-4 — `C0` is not determined because `K0` is undefined, and setup terms overlap

Section 8 defines `K` for the guided arm but never defines `K0`. Since `C0` contains `K0*c_gen`, an implementation can choose `K0` independently of the baseline stopping rule and inflate the comparator until `C1<C0`. This prevents a reproducible full-cost gate.

In addition, §0 defines setup `S` as including training, labeling, and data generation, whereas §8 adds `C_train`, `K0*c_gen`, and `K*c_gen` separately. Unless `S0/S1` are narrowed, the same work can be billed twice and implementations can classify it inconsistently.

**Required correction:** preregister the unguided stopping rule and derive `K0` from it, consistently with the conservative `R/p0_UB` attempt count; it cannot be a free report parameter. Define `S0/S1` in these formulas as disjoint residual setup excluding every separately billed training, labeling, data-generation, and candidate-generation component (or remove those components from the separate terms). State the same partition for classical-guided cost. Add an accounting test in which each scored, rejected, tested, and training candidate is charged exactly once.

### V2-5 — Define zero-recovery cost so the report and verdict remain total

Sections 7 and 9 divide by `#recoveries` in `C_rec` but do not define the zero-recovery case, despite §10 claiming a total, decidable verdict function.

**Required correction:** set `C_rec=+infinity` when `#recoveries=0` (with the corresponding downstream ratio/gate convention), and specify that cost evaluation is bypassed only when an earlier Integrity-KILL or Cost-KILL already determines the verdict. Add zero-recovery gate controls in both currencies.

## Short-model verification

The following substitutions and point images check exactly:

- **37.a1:** `x=X/4`, `y=Y/8-1/2` transforms `y^2+y=x^3-x` into `Y^2=X^3-16X+16`; `(0,0) -> (0,4)` and `4^2=16`.
- **389.a1:** `x=(X-12)/36`, `y=Y/216-1/2` transforms `y^2+y=x^3+x^2-2x` into `Y^2=X^3-3024X+46224`. The images `(-24,324)`, `(12,108)`, and `(48,108)` have right-hand sides `104976=324^2`, `11664=108^2`, and `11664=108^2`, respectively.
- **5077.a1:** `x=X/4`, `y=Y/8-1/2` transforms `y^2+y=x^3-7x+6` into `Y^2=X^3-112X+400`. The images `(-8,28)`, `(-4,28)`, and `(0,20)` have right-hand sides `784=28^2`, `784=28^2`, and `400=20^2`, respectively.

The V2 correction to the erroneous 389.a1 transform in the original review is therefore confirmed; no further B1 model blocker remains.

## Resolution review — 2026-12-18

**Design verdict: ACCEPT.** All five blockers above are resolved in the current `PROTOCOL_V2.md`. There are no remaining blockers from V2-1 through V2-5. This accepts the protocol design only: the panel remains unimplemented under Stage 0, and the required unit, gate, accounting, replay, and differential controls still have to be implemented and passed before any experimental claim.

- **V2-1 — Resolved.** §5 now rejects `a=0` before sign normalization, stability, certification, HNF construction, or counting; explicitly rejects the all-zero relation; and requires the period-row unit control. The height-lattice/Cholesky alternative is excluded from the panel, so its insufficient positivity argument is no longer used.
- **V2-2 — Resolved.** §6 replaces pooled distinct-count binomial inference with paired candidate opportunities and an exclusive-success McNemar/sign randomization test stratified by target/class. It retains the paired exact McNemar recovery test and the `0.01/#sizes` multiplicity rule.
- **V2-3 — Resolved.** §9 makes computable, evaluated empirical nulls explicit preconditions of both SUPPORT and EQUIV and states that a non-computable null prevents SUPPORT. The requested non-computable-null gate case now has the required INCONCLUSIVE result without changing earlier kill precedence.
- **V2-4 — Resolved.** §8 derives `K₀` from the preregistered unguided stopping rule consistently with `R/p₀_UB`, defines `S₀/S₁` as disjoint residual setup, applies the same partition to classical-guided cost, and requires exactly-once accounting controls.
- **V2-5 — Resolved.** §7 defines `C_rec=+infinity` when there are no recoveries, makes the downstream gate a failure, permits cost bypass only after an earlier determining kill, and requires zero-recovery controls in both currencies.
