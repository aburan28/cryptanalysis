# Protocol review — jets / torsion / twist experiments

**Review verdict: DO NOT FREEZE v1 as written.** The core shared-`x` twist setup, `S3`, the 2-isogeny formulas, and the split-augmented-algebra existence no-go are sound. However, several current T-checks are mathematically false, and some H-checks do not test the stated comparison. The most serious error is treating every recursive-resultant zero as a semantic group relation. That error propagates into A2, B1/B2, C1/C2/C4, and the implementation-failure rules.

This is a static mathematical and implementability review of `PROTOCOL_DRAFT.md` and `suite/src/cryptanalysis/jets_torsion_twist.rs`. No experiments were run.

## 1. Fatal correctness flaws in the current draft

### F1. Recursive resultants have non-semantic zeros; disagreement with `is_rel` is not necessarily an implementation failure

Draft lines 7, 47, 56, 62, 64, 84–98 assume that a zero of the recursive polynomial path necessarily lifts to a group relation. This is false when the quadratics in a resultant lose degree.

For example, in the displayed formula for `S4`, if `x1=x2` and `x3=x4`, then both leading coefficients `a` and `a'` are zero. The displayed resultant formula is therefore identically zero, irrespective of the remaining coefficients. Generically these tuples do **not** admit four points summing to zero. Similar leading-coefficient-at-infinity artifacts propagate into `S5`.

**Required correction before freeze:** [pcc:unverified]

1. Distinguish `raw_resultant_zero` from `semantic_relation_zero` at every stage.
2. For every raw zero, enumerate the sign choices and call the semantic oracle. If none exists, label it `resultant_artifact`, not `HALT`.
3. An implementation failure is instead any of:
   - a semantic relation whose coordinate tuple is not a raw zero;
   - a claimed witness that fails `is_rel`;
   - a nonzero-leading-coefficient/non-degenerate case proved `[pcc:unverified]` to be in the semantic equivalence domain but mishandled;
   - disagreement between two correct resultant implementations.
4. Report raw zeros, artifacts, semantic relations, and non-degenerate semantic relations separately. All relation yields and rank matrices must use semantic relations only.
5. C1 may still compute gradients at raw artifacts, but the K-point/subset criterion, ribbon K-lift prediction, and `Z/p^2` K-smoothness prediction apply **only** where an actual K-point exists. Raw artifacts must not be used to falsify C-2 or smoothness.
6. B2's split-zero identity must say which set it counts: split raw polynomial multisets equal B1 raw split multisets; split semantic relations equal B1 semantic relations. Do not mix the two.

Without this correction, valid code will be halted and the ribbon/no-go conclusions can be falsely rejected.

### F2. The C-2 consequence about a single rational 2-torsion point is false

Draft line 84 says that a single 2-torsion `P_i` is singular for `S3` but smooth for `S_{k>=4}`. The second half does not follow from the subset criterion, and the first half is false in general. A double root in the last variable is not the same as vanishing of the full multivariate gradient.

A concrete algebraic check is the curve `y^2=x^3-x`, with `x1=0`, so `P1=(0,0)` is 2-torsion. Then

`S3(0,x2,X)=(x2*X+1)^2`.

At its root `X=-1/x2`, the partial derivative with respect to `x1` is generically `-4*x2*X*(x2+X)`, not zero. Thus the hypersurface point can be smooth despite the double root in `X`.

This also shows that L9 (`B^2-AC=4f(x1)f(x2)`) is only a univariate discriminant/double-root lemma; it does not prove the full-gradient assertion in C-2 `[pcc:unverified]`.

**Required correction:**

- Delete the single-2-torsion consequence entirely. Singularity requires the stated nontrivial residual-2-torsion partial sum (or an independently proved equivalent condition).
- Keep “trivial `(P,-P,...)` subrelations are singular” only when the sign flip produces a K-point different from the original and its global negative; this excludes flips consisting solely of 2-torsion coordinates.
- Retain the `mixed-T` prediction `[pcc:unverified]` only for semantic mixed-T K-points, where Frobenius supplies the required distinct K-point.
- Replace the claimed L9 underpinning of C-2 with the correct statement: L9 tests a double root in `X`, not singularity of `V(S3)`. Add a separate proof obligation for the K-fiber/full-gradient equivalence if C-2 is to be theorem-backed.

### F3. The displayed “explicit K-lift” need not lie in K

Draft line 90 lifts each curve point independently by

`y_epsilon=y+epsilon*(alpha*x+beta)/(2*y)` (`y!=0`), or by the displayed `x_epsilon` formula at 2-torsion.

These are lifts to `E_epsilon`, but their sum need not be `O_epsilon`. The missing condition is precisely the linear tangent condition from C3. Consequently, failure of this independently lifted tuple to satisfy the relation is **not** evidence against smoothness of K.

**Required correction:** construct a relation-preserving lift, not merely separate curve lifts. Two acceptable constructions are:

1. choose tangent vectors on all points with `sum omega(v_i)=0`, then evaluate the group law (including the fixed target and its ribbon lift); or
2. lift all but one point, define the last point by the group law so the total is `O_epsilon`, and verify that it lies on `E_epsilon` and reduces to the required base point.

Then project the resulting K-lift to coordinates and test `S_epsilon=0`. Only failure of this relation-preserving construction, after independent recomputation, can challenge the smoothness argument.

### F4. C0's exact finite-difference assertion is false

Draft line 86 asserts

`partial_i S(x) = (S(x+h e_i)-S(x))/h`

exactly for a polynomial. For degree greater than one, the right side contains higher-order terms in `h`.

**Required correction:** use symbolic derivatives versus dual-number evaluation as the exact T-check. A finite difference may be used only with its exact Taylor remainder, or as a numerical/asymptotic diagnostic. A central difference is exact for a quadratic univariate restriction such as `S3`, but not for general `S4/S5`; state that limited case separately if used.

### F5. L7's general Artinian-local “fibre is the tangent space” statement is too strong

The existence statement in draft line 82 is correct: augmentation maps an A-point to an `F_p`-point, and the section lifts an `F_p`-point to A. But for an arbitrary Artinian local algebra, the fibre need not be a tangent space; higher-order obstructions and truncated coordinates can constrain it. The tangent-space description is correct for the dual-number/square-zero first-order fibre.

**Required correction:** state L7 as an existence no-go for every split augmented algebra, and reserve “the fibre is the tangent space” for `F_p[epsilon]/epsilon^2` (or a specified square-zero first-order truncation). Keep the Lean L7 statement, which already captures the correct existence equivalence, and remove the unsupported general fibre claim from the prose.

### F6. C3 is not implementable over the stated input set with only the affine jet law

Draft line 92 says degenerate relations “use the doubling branch.” Doubling handles equal inputs, but not `P+(-P)=O`, `2T=O`, or the image of `T` under the 2-isogeny. The Rust `add_jets` correctly returns `None` for these vertical cases (lines 417–463); it is not a complete group-law jet implementation.

**Required correction:** either implement projective/extended point jets including infinity and isogeny jets at `T`, or explicitly exclude vertical/isogeny-at-infinity samples from C3 and report that restricted scope. Do not classify `None` as a failed theorem check. Sampling must also record which denominators reduce to zero.

For the displayed isogeny, normalized invariant differentials actually give the convenient exact check

`phi^*(dX'/(2Y)) = -du/(2y)`,

so the constant in C3 should be `c=-1` (unless a different normalization is deliberately chosen).

## 2. Panel A and `F_{p^2}` projections

### Correct items

- The fiber count, including `f(x)=0`, and `n+n'=2p+2` are correct.
- With `N=n*n'=#E(F_{p^2})` odd in I1, `u=(N+1)/2` is the inverse of 2 modulo `N`. Therefore the definitions
  `P+=u(P+pi(P))`, `P-=u(P-pi(P))`
  satisfy the displayed fixed/anti-fixed and sum identities. Requiring `N*P=O` is the correct order check.
- In I2, `E(F_p)` and the embedded twist intersect in `{O,T}` because their orders have gcd 2 and the only shared rational nonzero 2-torsion point is `T`.
- The Rust `semaev_s3` coefficients (lines 465–487) agree with the draft's `A,B,C` formula and with the standard symmetric `S3` expression.

### Required clarifications/corrections

1. **Fix the twist model and `d`.** The embedding `(x,y')->(x,s*y')` is specifically the shared-`x` model `-y'^2=f(x)`, i.e. `d=-1`. Set `d=-1` explicitly (valid because `p=3 mod 4`) or replace `s` by a square root of the chosen nonresidue `d` in `F_{p^2}`.
2. The Rust `quadratic_twist` (lines 393–406) returns the isomorphic model `Y^2=X^3+a*d^2*X+b*d^3`, not the shared-`x` model. For `d=-1`, these models have different `x` coordinates. Add explicit conversion maps and tests; do not feed its `x` values directly into shared-`x` tables. In general, `(X,Y)=(d*x,d^2*y)` maps the draft's `d*y^2=f(x)` model to the Rust model.
3. For I2, add direct T-checks that `P+pi(P)` is fixed and `P-pi(P)` is anti-fixed, and record that their sum is `2P`, not `P`. Do not import the I1 halving scalar: 2 is not invertible, and the two projections have the `T` ambiguity.
4. In A2's mixed decomposition, **include the target on the QR/Frobenius-plus side**. For a target relation, the two partial sums are `R+sum_QR epsilon_i P_i` and `sum_NR epsilon_i P_i`. Omitting `R` makes the stated 2-torsion T-check false.
5. Reject a planted target equal to infinity and specify deterministic square-root/sign conventions before sign enumeration.

## 3. `S3/S4/S5` and symmetrization

### Correct formulas

- The draft's `S3` coefficients and `B^2-AC=4f(x1)f(x2)` are correct.
- The quadratic resultant formula is correct when interpreted with the degree-drop caveat in F1.
- The recursive shapes of `S4` and `S5` are the standard resultant construction, subject to that same caveat.
- The displayed `m=2` symmetric identity in B2 is correct:
  `S3=(e1^2-4e2)*x_R^2-2*(e1*(e2+a)+2b)*x_R+(e2-a)^2-4*b*e1`.
- Generic degree bounds `2^(k-2)` per variable and total `(k-1)*2^(k-2)` are correct as upper/generic degrees; actual restricted/resultant polynomials can drop degree.

### H_B1's per-variable expectation is wrong

For the displayed symmetric `S3`, the ordinary degrees in both `e1` and `e2` are 2, exactly `2^(m-1)` for `m=2`, not strictly smaller. The total degree does fall from 4 to 2. Thus H_B1 cannot have its stated expected SUPPORT on all per-variable degrees.

**Required correction:** separate the hypotheses:

- `H_B1_total`: ordinary total degree strictly decreases;
- `H_B1_variable`: ordinary degree in each `e_i` strictly decreases, with no expectation of support (and already false at `m=2`);
- optionally report weighted degree with `wt(e_i)=i`, which is the natural invariant for symmetric reduction.

Use symbolic coefficient degrees as the primary T-check. If line restriction is retained, use generic random lines for total degree and coordinate-axis lines for each per-variable degree; a single random line cannot establish all per-variable degrees.

### B2 exhaustive e-space enumeration is not implementable at the stated sizes

Enumerating `e in F_p^m` costs up to roughly `1021^4` evaluations for I1s stretch settings, before I1m is even considered.

**Required correction:** for the split-zero identity, enumerate multisets of `V_E`, construct their elementary symmetric tuples, evaluate the symmetric polynomial, and compare with B1. Do not enumerate all `F_p^m` for this check. Exhaustive `split-outside/non-split` classification must either be limited to a pre-registered `p^m` cap or replaced by a sampled, explicitly non-exhaustive diagnostic. The polynomial identity itself should be proved symbolically `[pcc:unverified]`, not by exhaustive e-space enumeration.

## 4. Isogeny panel and target accounting

The shifted curve, 2-isogeny, image curve, short-form coefficients, and

`x(phi(P))=x+2*x0+(3*x0^2+a)/(x-x0)`

are correct. `phi(T)=O` must be implemented by extension, not by evaluating `0/0`.

Required corrections:

1. In the order-`q` quotient, `T` is already zero. A resolved candidate relation can be projected directly; an additional “relations doubled by multiplication-by-2” step is unnecessary. If integral representatives are doubled instead, specify that the factor-base columns become `[2]P_i` and charge that conversion. Do not mix the two relation matrices.
2. Charge isogeny-map setup, factor-base conversion/collision handling, target conversion, and candidate resolution to R2. R0/R2 cost gates must use the same relation-validity and non-degeneracy rules.
3. B4's D-table must retain at least one decomposition witness per stored `x`, not just the `x` value, if B5/R3 is to construct relation rows.
4. H_A3′ claims to measure solving both curves, but the target section creates only E targets and homogeneous twist relations. Add matched twist ECDLP targets (with their own twist generator and scalar stream), evaluate both target polynomials over the shared tuples, and compare against the **sum of the E-only and twist-only filtered baselines**. Alternatively, narrow the claim to homogeneous relation production and remove “solving both curves.”
5. A3's “ratio exactly 2 by partition” is not generally valid for target-dependent E relations mixed with target-independent homogeneous twist relations. State the exact common workload or demote it to a purely homogeneous accounting observation.

## 5. Targets, controls, and statistical gates

### Required target definitions

- For random targets, sample `k` uniformly from `[1,n-1]` in I1 and `[1,q-1]` in I2, so `R!=O`; use unbiased rejection sampling.
- For I2, specify whether arbitrary CLI points outside `<G>` are rejected or handled in the full group. B5's order-`q` equations require subgroup targets.
- For planted targets, resample witnesses whose sum is infinity. Store the ordered point witness as well as the sorted `x` tuple.
- To match a random control on planted `k mod 2`, recover the planted scalar with BSGS in evaluator-only code and never expose it to a solver. At present the draft requires this parity match but supplies no planted `k`.
- Matching `chi(f(x_R))` is nearly vacuous for on-curve E targets: it is normally 1 and is 0 only at 2-torsion. Retain it as a degeneracy stratum, but do not describe it as a rich independent control.

### H_B3 is not a valid rate/equivalence test as written

One “actual arbitrary Q” per instance gives no decomposability rate, and `p>0.05` is failure to reject a difference, not evidence of equivalence.

**Required correction:** freeze a set of independent arbitrary coordinate-only targets and matched randomized targets, with sample sizes and pairing defined in advance. For a KILL/equivalence conclusion, use a pre-registered equivalence margin and a confidence-interval/equivalence test (or a paired exact test if the claim is only a specified difference). If only one arbitrary Q is supplied, report it as a case study and make no rate claim.

## 6. Rank and cost gates

Draft line 76 makes failure to reach full rank after `>=3*|F_E|` relations an implementation failure. There is no theorem guaranteeing full rank by that count; genuine relation matrices can remain rank-deficient because of duplicates or unlucky sampling.

**Required correction:**

- Verify every relation row by the group law and verify recovered `k` by `k*G=Q`.
- Treat rank deficiency at the cap as `RANK_CAP`/`INCONCLUSIVE` (or `TIMEOUT` under the existing resource policy), not implementation failure.
- Use known-log synthetic unit tests outside the official target workload to test matrix assembly independently.
- Pre-register maximum relations, duplicate handling, degenerate-row handling, and whether rank is computed after each row or in batches.

For B5, write the row convention explicitly, for example

`sum_i c_i log_G(P_i) - b_j*k = a_j (mod n)`,

with unknown vector `(log_G(P_i), k)`. Include all relation collection, symmetric conversion/witness recovery, dense elimination, and verification in cold cost. Report additions/squarings/multiplications/inversions separately. The Rust harness counts squarings separately and includes exponentiation work inside inversion, so a single “multiplications” field is insufficient unless a derived combined metric is defined.

The stretch enumeration also needs a feasibility amendment: for B=64, m=4 there are `C(67,4)=766,745` sorted tuples per target, hence about 883 million tuple/target evaluations for 1,152 planted, matched, and random targets, before arbitrary targets and witness lifting. Naively recomputing a 6x6 resultant for each is not credible under the resource cap. Cache/evaluate precomputed coefficients, reduce the stretch target count, or mark the stretch run `BLOCKED/TIMEOUT` without turning that into a scientific negative result.

## 7. Ribbon and `Z/p^2` checks after the above fixes

- The smooth-point first-order lift formula and the singular-point condition `o(z)=0` are correct.
- The displayed individual curve-point ribbon formulas, including the 2-torsion formula with `f'(x0)!=0`, are correct; F3 concerns assembling them into a K-lift.
- For an actual K-point, the prediction `o(z)=0` is justified by smoothness of K over the nonsingular `(a,b)`-moduli. It is not justified at a resultant artifact.
- C4's one-coordinate Hensel correction for a smooth point is correct. At a singular point, the mod-`p^2` value is independent of the `p*delta` coordinate lift. Given an actual K-point and a smooth K-lift, the stated congruence prediction is reasonable; again, it does not apply to raw artifacts.
- “Canonical lift” and “all 8 stream lifts” must be distinguished. Freeze whether the eight cases vary `(alpha,beta)` mod `p`, the coordinate representatives, or both, and give their exact stream/context and canonical reduction rules.

The existence no-go itself remains valid and is not rescued or defeated by tangent computations at non-zeros: augmentation preserves a nonzero base value, so a non-zero of Z cannot become a zero after a split-augmented lift.

## 8. Seed and replay policy

The master-seed/KDF approach is suitable, but the manifest is incomplete for deterministic replay.

**Required corrections before freeze:**

1. Add logical contexts for at least: A1 `F_{p^2}` samples; B3 homomorphism pairs; B4 randomized `Q+kG`; B5 `(a_j,b_j)`; C0 dual and `Z/p^2` samples; C4 lifts; random-matched controls; and any arbitrary-target sample set. Use disjoint purpose strings rather than reusing a stream implicitly.
2. Freeze exact sampling algorithms: byte order, integer width, rejection sampling, ranges, resampling rules, point/sign ordering, sorted-tuple ordering, and how rejected planted witnesses consume the stream.
3. “Bytes consumed” must be obtained from a defined ChaCha word/byte position or an instrumented reader. Record rejected draws as consumed.
4. The official runner must use the specified BLAKE3/ChaCha20 streams. The Rust module currently supplies `SplitMix64`, not the protocol RNG. That is acceptable for isolated low-level tests but not for frozen protocol samples.
5. `SplitMix64::field_element` (lines 757–761) reduces a 128-bit sample modulo `p` and is biased. Do not use it for matched random targets or statistical controls; use rejection sampling. `below` already demonstrates the appropriate rejection pattern.
6. Complete deterministic ordering for all serialized sets/maps and include the new stream contexts and counters in `replay.json`.

## 9. Rust harness readiness

The reviewed low-level routines are sound within their stated scope: affine exceptional-case addition, exact scalar multiplication, square roots, point enumeration, jets on the non-vertical affine chart, polynomial arithmetic, and `S3`. The tests are useful unit tests but do not implement the protocol.

Major missing components are `F_{p^2}`, the shared-`x` twist conversion, multivariate/resultant arithmetic, `S4/S5`, symmetric rewriting, semantic-artifact classification, complete projective jets, `Z/p^2`, isogeny maps, target/control generation, rank/cost runners, and protocol-compliant RNG/replay. These are implementation gaps, not negative mathematical results.

In particular, do not “repair” `add_jets` by treating vertical sums as ordinary affine additions; either add a projective representation or propagate the documented exceptional case. Preserve the existing diagonal-jet handling, which correctly combines both input directions.

## 10. Minimum freeze checklist

Freeze only after all of the following are reflected in the protocol and, where relevant, the Lean obligations:

- [ ] Raw resultant artifacts are separated from semantic relations throughout; no global `S=0`/`is_rel` disagreement HALT remains.
- [ ] The false single-2-torsion C-2 consequence and the L9-as-singularity claim are removed.
- [ ] C2 uses relation-preserving K-lifts.
- [ ] C0 no longer asserts exact forward finite differences.
- [ ] L7's general fibre language is restricted to the correct first-order case.
- [ ] C3 handles or explicitly excludes vertical/infinity jets and checks `c=-1` for the displayed isogeny normalization.
- [ ] `d=-1` and shared-`x`/Rust twist conversions are explicit.
- [ ] I2 mixed partial sums include the target; no I1 halving formula is used for I2.
- [ ] H_B1 is split into total-degree and per-variable-degree claims; exhaustive e-space enumeration is capped or removed.
- [ ] H_A3′ has actual matched twist targets and a both-curves filtered baseline, or is narrowed to homogeneous relations.
- [ ] Arbitrary-target sampling and an actual equivalence/rate test are specified.
- [ ] Rank-cap failure is inconclusive, not implementation failure; row and cold-cost conventions are fixed.
- [ ] All RNG contexts, unbiased samplers, and replay counters are frozen.
- [ ] The m=4 workload is made feasible or explicitly classified as a resource-limited stretch with no negative verdict on timeout.

Until these changes are made, the draft's T/H separation is not reliable: mathematically expected artifacts and exceptional cases can be mislabeled as implementation failures, while genuine implementation errors could be hidden among them.
