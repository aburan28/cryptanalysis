# Protocol Review — High-Risk Relation Oracles

**Verdict: BLOCKED.** The mathematical fixture data are largely sound, and the exact-certification principle is sound, but the draft is not yet an unambiguous experiment specification and the Rust file is only a small collection of helpers, not an implementation of the panel. The items below must be corrected before treating a run as SUPPORT, EQUIV, or Cost-KILL under this protocol. No performance experiments were run for this review.

References below use draft line numbers from `PROTOCOL_DRAFT.md` and Rust line numbers from `suite/src/cryptanalysis/high_risk_relation_oracles.rs`.

## B1. The three Q fixtures are valid, but their basis provenance and model representation must be corrected

Draft lines 35–43; Rust lines 260–425.

The equations and ranks are correct. LMFDB also reports trivial rational torsion for all three curves. However, the draft presents the listed points as though they were the table's displayed generators. That is true for 37.a1, but not for the displayed LMFDB bases of 389.a1 and 5077.a1. The draft's points are nevertheless valid **alternative bases**, via unimodular transformations:

- **37.a1**, invariants `[0,0,1,-1,0]`, rank 1: LMFDB generator `(0,0)`, as drafted.
- **389.a1**, invariants `[0,1,1,-2,0]`, rank 2: LMFDB displays `B0=(0,0)`, `B1=(1,0)`. The drafted points satisfy
  `(-1,1) = -B0+B1` and `(0,0) = B0`. The transformation matrix is `[[-1,1],[1,0]]`, determinant `-1`.
- **5077.a1**, invariants `[0,0,1,-7,6]`, rank 3: LMFDB displays `B0=(1,0)`, `B1=(2,0)`, `B2=(0,2)`. The drafted points satisfy
  `(-2,3) = -B0+B1`, `(-1,3) = -B1-B2`, and `(0,2) = B2`. The transformation matrix is `[[-1,1,0],[0,-1,-1],[0,0,1]]`, determinant `1`.

**Exact correction.** Keep the drafted bases, but add these transformations and cite them as alternative Mordell–Weil bases, not as LMFDB's displayed generator tuples. Alternatively, replace them with the displayed LMFDB tuples. Record the `[a1,a2,a3,a4,a6]` invariants, rank, torsion order, source label, and source retrieval date in the fixture metadata; on-curve checks alone do not establish rank or basis status.

There is also a direct representation mismatch: `RationalCurve` implements only `y²=x³+ax+b`, while every drafted fixture has a nonzero `a3` term and 389.a1 also has a nonzero `a2` term. The fixtures cannot currently be loaded.

**Exact correction.** Either implement generalized Weierstrass arithmetic, or specify and apply these rational short-model transformations consistently to both equations and points:

- 37.a1: `X=4x`, `Y=4(2y+1)`, giving `Y²=X³-16X+16`.
- 389.a1: `X=12(x+1)`, `Y=108(2y+1)`, giving `Y²=X³-3024X+46224`.
- 5077.a1: `X=4x`, `Y=4(2y+1)`, giving `Y²=X³-112X+400`.

For reductions, require `p>3`, good reduction, and the identical verified transformation on every lifted point. A `lift_hint` must contain the model and transformation, not merely an unspecified “global equation + basis.”

Provenance checked: LMFDB `ec_q` labels `37.a1`, `389.a1`, and `5077.a1`; local mirror extraction completed 2026-10-19, and the corresponding LMFDB curve pages were checked 2026-12-18.

## B2. The Rust numeric path cannot implement the specified precision ladder or relation lattice

Draft lines 57–63; Rust lines 803–951.

The draft requires 64–4096-bit values, scales `2^B`, a period row (or a defined height lattice), `delta=0.99`, coefficient bounds, three-rung stability, residual contraction, and planted-HNF comparison. The code instead has:

- `f64` logs and pairings (at most 53-bit significand), with `precision_bits` merely stored metadata;
- an `i64` scale and `i64` lattice entries, so `2^B` is not representable for the ladder;
- rows `[I | round(scale*u)]` but **no period row**, so relations whose log sum is a nonzero period multiple are missed;
- no disconnected-real-component datum or `2P` handling;
- `exact_lll_reduce`, hence `delta=3/4`, in `run_height_pairing_experiment`, not `0.99`;
- one scale per experiment, with no ladder, stability test, residual definition, `A_max` filter, sign-normalized matching, or HNF comparison.

Exact certification makes accepted relations sound, but it does not repair candidate-generation incompleteness or make the helper an implementation of QREL.

**Exact correction.** Before QREL can run:

1. Use arbitrary-precision integers/rationals for lattice entries and a fixed-rounding arbitrary-precision floating/interval type for logs and heights. Reject a claimed precision exceeding the actual stored precision.
2. Use scale `2^B` as a big integer. Define rounding, period normalization, and certified input error bounds. In particular, compute each log at rung `B` with absolute error strictly below `2^(-B-g)` for a preregistered guard `g`, and report the corresponding height-pairing error bound.
3. Add the correctly scaled period row. For disconnected `E(R)`, either use the specified `2P` construction or carry the second real component and its period; a single unrestricted `f64` coordinate is insufficient.
4. Call LLL with `delta=99/100`, enforce `||a||_infinity <= A_max`, deduplicate up to sign, and compare the final relation-lattice HNF with the planted HNF.
5. Define the residual `rho_k` explicitly as distance to the period lattice (or the height quadratic residual), and replace the ambiguous contraction prose by
   `rho_k <= 2^(-(B_k-B_{k-1})+8) * rho_{k-1}`.
   Require identical sign-normalized vectors on three consecutive rungs before exact certification. Stability remains only a candidate filter, never a certificate.
6. If the Cholesky/height alternative is retained, specify the embedding, scale, symmetry/positive-definiteness handling, and error bounds. The current `HeightPairingData` checks neither positive-definiteness nor numerical provenance and cannot serve as that specification.

If these are intentionally only toy helpers, state prominently that QREL is unimplemented and do not use this module as panel evidence.

## B3. Checked `i128` arithmetic is sound-on-success but inadequate for the promised fixtures

Rust lines 53–258 and 364–477; draft lines 41 and 53.

The custom rational type is exact whenever it returns successfully, but numerator/denominator growth from planted linear combinations, scalar multiplication by 2520, and large-height points will routinely exceed `i128`. Some intermediate products can overflow even when the reduced result would fit. Returning an overflow error is fail-safe, but it makes the required experiments unimplementable; it is not merely a performance limitation.

**Exact correction.** Replace the exact arithmetic backend with `BigInt`/`BigRational` (or an equivalent arbitrary-precision backend) for curve operations, certificates, LLL transforms, and HNF. Keep checked dimensions and malformed-input errors. Do not “fix” overflows by wrapping or by converting exact coordinates to floats. Until then, bound the fixture size explicitly and do not claim support for the draft's `k=8,...,16` planted sets or general torsion certification.

## B4. The 2520 torsion test is mathematically correct, but the corresponding verifier and height diagnostic need correction

Draft lines 51–54 and 121–128; Rust lines 460–503.

Mazur's possible torsion orders are `1,...,10` and `12`, all dividing 2520. Therefore, for a point on an elliptic curve over Q, `[2520]T=O` exactly is a valid torsion certificate; a nontorsion point cannot be killed by 2520. No change to that number is needed.

The implementation has no torsion-aware relation certificate and no `[2520]T` check. `certify_relation` handles only `T=O`, while `certify_target_decomposition` is a different equality. For the three current torsion-free fixtures, requiring `T=O` is sufficient once B1 is fixed, but it does not implement the draft's general Q verifier.

**Exact correction.** Add `certify_relation_mod_torsion(points, coefficients)` that computes `T=sum(a_i P_i)` exactly and accepts only when `[2520]T=O`; return `T` in the certificate. For the three present fixtures, simplify acceptance to `T=O` using their certified trivial torsion. Implement L2 against that exact API.

The phrase “canonical height ... must be consistent with 0” is not a decision rule. Remove it as a gate, or define an interval/arbitrary-precision threshold and error budget. Exact torsion certification is primary; a height value is only a diagnostic and must never override it.

## B5. Finite-field verification and actual recovery are absent, and the draft omits necessary order checks

Draft lines 49–55 and 126; no finite-field implementation appears in the Rust file.

The Rust file implements only rational-curve helpers. It has no prime-field curve, primality/order verification, independent relation verifier, scalar recovery, or `decompose(inst,Q)` implementation. Thus none of XFER, DEC, BASE, or GATE is implemented.

The draft's finite-field checks also allow `P=O`: primality of `n` and `[n]P=O` do not alone prove that `P` has order `n`.

**Exact correction.** In `rel-verify-ff`, require `p>3`, curve nonsingularity, `p` and `n` prime, all points on-curve, `P != O`, and `[n]P=O`; these together establish `ord(P)=n`. Check `[n]Q=[n]F_i=O` as drafted. For every accepted target-informative relation, compute and independently verify

`x_hat = (-b) * c^(-1) mod n`,

then require `[x_hat]P=Q`. Reject if either independent implementation disagrees. Retain `c=0` relations only for IC linear algebra, never as direct recovery evidence. Add the corresponding Rust functions and Lean statement; L4 is not implemented by the current `RecoveryEvidence` booleans.

Also distinguish a **final emitted certificate** from an internal rejected candidate. Draft line 111 (“any output failing independent verification” is fatal) currently conflicts with lines 61–62, which expect stable-but-uncertified candidates. Integrity-KILL must apply to an output claimed as certified/recovery or to a verifier discrepancy; an honestly logged rejected proposal is a failed candidate, not an integrity failure.

## B6. The XFER empirical null is not implementable at the stated default box and the comparison is underspecified

Draft lines 65–71.

Exhaustively searching the identical box by meet-in-the-middle is infeasible for general `m` and the default `A_max=2^20`. “Useful-relation rate must exceed the empirical null at the prereg level” does not specify candidate exposure, sample size, test statistic, confidence level, or multiplicity control. Relation counts and per-target recovery probabilities are not interchangeable.

The analytic expectation is only a heuristic under random-point/uniform-sum assumptions; it is not generally valid for fixed or correlated points. For example, with one nonzero point and `2A<n`, there is no nonzero one-coefficient relation although the displayed formula can be positive.

**Exact correction.** Preregister feasible `(m,A)` for which the identical-box MITM actually completes; otherwise the empirical null is **not computable** and XFER is INCONCLUSIVE, not passed by the analytic formula. Bill identical setup, memory, and failed candidates. Define both:

- useful relations per attempted candidate at equal candidate budgets; and
- recoveries per uniform target at equal end-to-end budgets.

Use a preregistered one-sided exact or stratified test with confidence level and cross-size multiplicity rule. Keep the analytic expectation as a diagnostic with its assumptions stated, never as a substitute for the empirical comparison.

## B7. The DEC baseline mixes decomposition conventions and omits setup/LA/descent from its cost gate

Draft lines 73–79.

`f^m/(m! n)` corresponds approximately to distinct unordered support, while `Vec<i64>` permits ordered coefficients, repetitions, and support at most `m`. These models have different success probabilities. The `O(f)` and `O(f²)` per-target statements omit hash-table construction and memory. Comparing only `p_dec,LB/c_dec` with baseline rate/cost does not implement the five-component cost rule.

**Exact correction.** Define DEC success as either exactly `m` distinct indices with coefficients 1, or the full integer box `||a||_infinity<=A`; do not mix them. For the distinct-support version, use `C(f,m)/n` only as the small-probability heuristic and account for subset-sum collisions. Include table setup, memory, failed targets, LA, and descent in both arms. Replace the rate/per-call inequality with a comparison of conservative end-to-end cost per verified recovery on the same committed targets, with amortized and unamortized totals.

## B8. Gate precedence and cost-ratio direction are ambiguous; the recovery arithmetic itself checks out

Draft lines 101–119.

At `delta=1/4`, the stated rho model gives

`p0 = 1-exp(-pi*delta²/4) = 0.047902073216...`.

For `N=40`, the exact binomial calculation under that model gives `Pr[S>=12] = 2.31033e-7`, and the smallest `q` with `Pr[S<=q]>=0.95` is `q=4`. Thus the numerical choices `S>=12` and `S<=4` are consistent with the draft's intended model. They should remain explicitly model-dependent, not be described as distribution-free facts.

The blocker is the verdict logic. EQUIV and Cost-KILL overlap when `S<=4`; SUPPORT-constant and EQUIV overlap at ratio 4; and “cost ratio >4 against the oracle” does not define the numerator.

**Exact correction.** Define `rho_cost = C_baseline/C_oracle` using all five cost components and both currencies separately. Then use nonoverlapping conditions and explicit precedence:

1. Integrity-KILL;
2. Cost-KILL, including `rho_cost <= 1/4` at the largest size, the recovery-null failure, or the empirical-null failure;
3. SUPPORT, requiring all recovery and budget conditions, with SUPPORT-constant at `rho_cost>=4` and the exponent condition as drafted;
4. EQUIV only if no earlier gate fired and `1/4 < rho_cost < 4` with the stated exponent overlap;
5. otherwise INCONCLUSIVE.

Specify boundary ownership at exactly 4 and apply the precedence independently in wall-clock and operation-count currencies; disagreement between currencies is not a pass. State the binomial independence/model assumption and use the exact displayed `p0`, not the rounded `0.05`, in the implementation.

## B9. The ML formula is conditionally correct but is not end-to-end; the Rust function implements a different formula

Draft lines 81–99; Rust lines 1149–1235.

The draft's `pi*` algebra is correct **for its reduced expectation model**:

`pi* = (c_try+c_inf)/(c_try/p0-C_train/R)`.

However, `C_1` charges inference only for tested selected candidates. A selector ordinarily scores rejected candidates too, so those inference and candidate-generation costs disappear. Setup, LA, descent, and baseline setup are also omitted unless explicitly included elsewhere. `L*=pi*/p0` inherits the same restrictions.

`required_selection_lift` instead computes `baseline_candidates/(selected_candidates-ceil(overhead/per_candidate_ops))`. It has no `R`, `p0`, `pi`, `C_train`, Wilson bound, or draft `pi*`; it is not an implementation of section 8. `PipelineCost::total_ops` additionally sums heterogeneous group operations, LLL work, and inference calls, although the protocol requires operation types side by side and wall-clock gating.

**Exact correction.** Let `K` be all candidates scored, including rejected ones, over the committed target panel. Account at least as

`C0 = S0 + R*c_try/p0 + LA0 + D0`,

`C1 = S1 + C_train + K*c_inf + R*c_try/pi + LA1 + D1`,

with candidate generation included in `c_try` or added separately. Use `pi_LB` in `C1`; for a conservative comparison use a preregistered upper confidence bound for `p0` in `C0`. Define whether `R` is per target or across all committed targets and amortize training only over that same committed panel. Retain the current compact `pi*` only when `K*c_inf=(R/pi)*c_inf` and every omitted term is demonstrably zero or already included; otherwise numerically compare the full formulas and do not report `pi*` as sufficient.

Replace or rename `required_selection_lift` so it cannot be used as the section-8 gate, and implement the full formula using exact rational accounting where practical. Keep operation types and wall time separate; do not gate on `total_ops` as an unweighted sum.

## B10. ML labels, holdouts, shuffles, and statistics do not match the protocol

Draft lines 83–99; Rust lines 953–1128 and 1407–1468.

- `RecoveryEvidence::label` requires exact Q relation, exact target, independent finite-field relation, and independent scalar simultaneously. This is neither verified-usefulness labeling nor a usable QREL label; IC relations with `c=0` are useful for LA but do not recover `x` directly.
- `class_id: u64` enforces only one partition, not simultaneous disjointness of prime, j-invariant, lift family, and factor base.
- `relation_features` uses coefficient summaries but there is no type tying feature computation to `PublicInstance` or forbidding secret/label-derived inputs.
- `shuffled_null_control` permutes labels but performs no retraining, threshold recalibration, holdout scoring, or permutation p-value. Wilson intervals and ECE are also absent.

**Exact correction.** Separate `VerifiedUsefulRelation`, `VerifiedDecomposition`, and `Recovery` labels and use the label appropriate to each cell. Make the holdout key a structured tuple `(prime_class,j_class,lift_family,factor_base_id)` and reject any test tuple component appearing in training/calibration at the claim's required level. Define a feature API whose only instance input is `PublicInstance` plus the public candidate, with no access to planting data. For every shuffle, repeat the complete train/calibrate/select/evaluate pipeline and compute `(1+#null>=observed)/(1+#shuffles)`. Add the preregistered Wilson and calibration computations before MLSEL can return support.

## B11. Type-level dependency checks do not establish secrecy, and the seed/replay rules are incomplete

Draft lines 24–31 and 43–47; Rust lines 1237–1263.

The draft correctly removes `x` from `PublicInstance`, but `cargo tree` cannot stop access through environment variables, files, sockets, build scripts, native libraries, logs, or shared caches. The combined seed also needs domain separation: secret target generation and public oracle randomness must not share a stream. Commit–reveal needs a rule for refusal to reveal, otherwise the last revealer can abort unfavorable runs.

There is a direct RNG mismatch: the draft mandates ChaCha20, while the module implements SplitMix64 for splits and shuffles.

**Exact correction.** Specify fresh, domain-separated streams such as `SHA-256(seed || "instance")`, `..."target-x"`, and `..."oracle"`, with `target-x` generated and held only by the verifier. Publish both commitments before either reveal, set a reveal deadline, and make nonreveal/abort an invalid run rather than permitting resampling. Run oracle processes in a sandbox without secret environment/files/network access, include build scripts and native dependencies in integrity review, and keep verifier logs containing secrets inaccessible until disclosure.

Use the specified ChaCha20 implementation with a fixed stream format, or amend the preregistration consistently before any run; do not mix SplitMix64 output with a ChaCha20 replay specification. Preregister decoy equivalence statistics and tolerances; exact candidate hashes cannot “match” across different targets. Finally, success concentrated on planted targets is evidence of poor arbitrary-target performance, not by itself proof of a privileged branch. Apply Integrity-KILL only on demonstrated secret dependence or another stated integrity violation; otherwise apply the ordinary null/cost gate.

## B12. The current file must not be represented as a panel implementation

Beyond the blockers above, the file has no fixture loader, instance generator, `PublicInstance`, secret isolation, lift implementation, precision-ladder driver, HNF computation, finite-field arithmetic, MITM/PDP/rho baselines, decomposition API, sparse LA, wall-clock/RSS accounting, censoring, gate evaluator, run log, replay, or Lean linkage. Its module comments are appropriately cautious, but any example or report that treats successful helper tests as QREL/XFER/DEC evidence would exceed what is implemented.

**Exact correction.** Mark the implementation status explicitly as “exact toy helpers only; panel not implemented.” The minimum acceptance bar for a first panel run is: B1–B5 for QREL and verification, B6–B8 for XFER/DEC and verdicts, B9–B10 if MLSEL is claimed, and B11 for every cell. Until those are present, the only valid implementation-level conclusion is that exact small rational arithmetic, LLL certificates, and deterministic data helpers exist; no recovery, null, cost, secrecy, or scaling claim has been tested.
