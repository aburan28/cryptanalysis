# Minimal Rigorous Rust-First Panel for High-Risk Relation Oracles — Spec v0.2

Corrected against review items B1–B12. No experiments were run and nothing was browsed for this document; every outcome statement is a prediction tagged [pcc:unverified]. Arithmetic facts stated here (basis transforms, short models, binomial thresholds) are hand-derivable from the stated equations and are re-checked by the loader at run time.

**Implementation status (B12).** The existing Rust module is *exact toy helpers only; the panel is not implemented*. §11 defines the staged acceptance bar; no report may cite helper tests as QREL/XFER/DEC evidence.

## 0. Scope and definitions

**Setting.** E/F_p: y² = x³+ax+b, n = #E(F_p) prime, G = ⟨P⟩ = E(F_p), Q = [x]P, optional factor base F = {F_1,…,F_f}. A *relation oracle* emits integer vectors (a,b,c) with Σa_iF_i + bP + cQ = O. A *decomposition oracle* implements `decompose(inst, Q)` for arbitrary verifier-chosen Q (§7).

**Recovery (the only success event).** The oracle emits x̂ and `rel-verify-ff` confirms [x̂]P = Q.

**Useful relation.** A `rel-verify-ff`-verified relation not ≡ 0 mod n. *Direct* if a = 0, c ≢ 0: x̂ = −b·c⁻¹ mod n. *IC-useful* if a ≠ 0: it enters linear algebra (LA); once LA yields ℓ_i with [ℓ_i]P = F_i independently verified, a relation with c ≢ 0 gives x̂ = −(Σa_iℓ_i + b)·c⁻¹ mod n. With a ≠ 0, c ≢ 0 alone does not determine x (B5). Only the verified [x̂]P = Q scores. [pcc:unverified]

**Emitted vs internal (B5).** Oracle output is a typed stream `Emit::Certified(rel) | Emit::Recovery(x̂) | Emit::Rejected(candidate_hash, reason)`. Integrity-KILL applies to a `Certified`/`Recovery` item failing independent verification, or to disagreement between the two verifier implementations. A logged `Rejected` candidate is a billed failure, never an integrity event; an unlogged candidate is.

**Never recovery.** Approximate dependencies at any precision; distinguishers, AUC/ROC/lift on proxy labels; relations reducing to 0 = 0 or with c ≡ 0 (IC-useful at most); any output of a *privileged branch* — code with access to x, planting data, target seeds or label-correlated metadata (demonstration standard in §2).

**Cost vector.** Setup S (precomputation, lift tables, training, labeling, data generation); failed candidates (every attempted candidate billed in full); memory M; LA; descent D. Currencies: (i) wall-clock seconds on one pinned reference machine, equal core count for all arms; (ii) *group-op equivalents*: E(F_p) group ops plus LLL swaps, precision-bit operations and inference calls, converted by weights measured in preregistered microbenchmarks on the same machine (recorded in H_pre); the raw operation vector is reported alongside. M is enforced as one peak-memory cap M_cap on all arms (exceeding it is budget exhaustion, §9), not summed into a currency. Amortization only across the committed targets on the same (E,P); amortized and unamortized totals both reported.

## 1. Panel composition

Infrastructure INST, VER, BASE, GATE; cells QREL, XFER, DEC, MLSEL. A submission runs QREL + exactly one of {XFER, DEC} + (MLSEL iff claimed) + BASE + GATE. [pcc:unverified] Each cell removes a known failure mode: QREL (numerics), XFER/DEC (claim vs nulls), MLSEL (metric substitution), BASE/GATE (cost omission, post-hoc verdicts).

## 2. Workspace, isolation, secrecy, replay (B11)

Crates: `rel-instance` (with `secret` submodule), `rel-verify-ff`, `rel-verify-q`, `rel-oracle-api`, `rel-baselines`, `rel-ml`, `rel-bench`, `rel-gate`.

- Verify crates depend only on `num-bigint`/`num-rational`; no floats; `#![forbid(unsafe_code)]`; zero shared code with oracle crates; separate processes; decimal-string I/O.
- `rel-oracle-api` exposes only `PublicInstance { p, a, b, n, P, Q, F, lift_hint }` and `PublicCandidate`. `rel-instance::secret` must not appear in any oracle crate's dependency tree (`cargo tree` CI check) — necessary, not sufficient.
- **Sandbox.** Oracle processes run with no network, an allowlisted environment, a read-only filesystem holding only public instance files, no shared caches. Build scripts and native dependencies are in integrity review. Verifier logs containing secrets are inaccessible until disclosure.
- **Commit–reveal.** H_pre (thresholds, budgets, splits, weights) and H_code are published before any commitment. Verifier publishes SHA-256(s_v) and proposer publishes SHA-256(s_o) before either reveal; reveal deadline T_rev is preregistered. The proposer reveals s_o to the sandboxed harness before target generation; s_v is revealed only after the verdict. Non-reveal or abort after commitment = invalid run; no resampling. seed = SHA-256(s_v ‖ s_o) exists only inside the harness.
- **Streams.** All randomness is ChaCha20 (IETF; 96-bit nonce 0; counter from 0; little-endian blocks) keyed by SHA-256(seed ‖ label), label ∈ {"instance","target-x","oracle","split","shuffle","decoy-1","decoy-2"}. "target-x" is consumed only by the verifier process; the oracle receives only the "oracle" key and PublicInstance. SplitMix64 is removed.
- **Privileged-branch standard.** Static check; two *decoy runs* (targets regenerated from "decoy-i"); the *planted-blind run*. Preregistered equivalence statistics, primary vs each decoy: two-sided Kolmogorov–Smirnov on per-target cost (each currency), Fisher exact on `Emit`-type counts and on pre-verification success rate, each at α = 0.01. Integrity-KILL requires *demonstrated* secret dependence: a sandbox violation, or a statistic failing in both decoy runs. Success concentrated on planted targets with passing decoy statistics is poor arbitrary-target performance and goes to the null/cost gates, not Integrity-KILL.
- **Determinism and replay.** No order-nondeterministic parallel reductions. `rel-bench replay <run-id>` regenerates every candidate hash, verifier verdict and cost counter from (H_code, H_pre, revealed seeds, committed model hash); any divergence invalidates the run and withholds the verdict. If training is nondeterministic, the artifact hash is committed before targets exist and only inference is replayed (disclosed).

## 3. INST (B1, B3)

**Fixture metadata.** Each Q-fixture records `[a1,a2,a3,a4,a6]`, rank, torsion order, source label, retrieval date, basis provenance (`displayed`, or `alternative` with unimodular U), the short-model transform, and basis images. Rank, torsion order and generator status are external-table facts (flagged in reports); on-curve, nontorsion ([2520]B_i ≠ O, exact) and U ∈ GL_r(Z) are checked exactly at load. Provenance values below are those recorded in review B1 (LMFDB `ec_q` labels; review retrieval dates 2026-10-19/2026-12-18); nothing was browsed here.

- **37.a1** `[0,0,1,−1,0]`, rank 1, torsion 1, Δ = 37. Displayed generator (0,0) = drafted basis.
- **389.a1** `[0,1,1,−2,0]`, rank 2, torsion 1, Δ = 389. Displayed B0 = (0,0), B1 = (1,0). Drafted (−1,1) = −B0+B1, (0,0) = B0; U = [[−1,1],[1,0]], det −1.
- **5077.a1** `[0,0,1,−7,6]`, rank 3, torsion 1, Δ = 5077. Displayed B0 = (1,0), B1 = (2,0), B2 = (0,2). Drafted (−2,3) = −B0+B1, (−1,3) = −B1−B2, (0,2) = B2; U = [[−1,1,0],[0,−1,−1],[0,0,1]], det 1.

All three have Δ > 0, so E(R) is disconnected (§5).

**Short models.** `RationalCurve` implements only Y² = X³+AX+B, so the loader applies exact rational transforms to equations and points:
- 37.a1: X = 4x, Y = 4(2y+1): Y² = X³ − 16X + 16; (0,0) ↦ (0,4).
- 389.a1: X = 36x + 12, Y = 108(2y+1): Y² = X³ − 3024X + 46224; (−1,1) ↦ (−24,324), (0,0) ↦ (12,108), (1,0) ↦ (48,108). *Correction to review B1:* its X = 12(x+1) fails on (1,0), since 24³ − 3024·24 + 46224 = −12528 ≠ 108²; X = 36x + 3b₂ = 36x + 12 is the standard transform and gives 48³ − 3024·48 + 46224 = 11664 = 108².
- 5077.a1: X = 4x, Y = 4(2y+1): Y² = X³ − 112X + 400; (−2,3) ↦ (−8,28), (−1,3) ↦ (−4,28), (0,2) ↦ (0,20).

**Exact arithmetic (B3).** Curve operations, certificates, LLL transforms and HNF use `BigInt`/`BigRational`; checked dimensions and malformed-input errors remain. A preregistered coordinate bit cap H_cert (default 2²⁴ bits) aborts a computation as `uncertifiable-within-budget` — a billed failure, never credit. No wrapping, no float fallback.

**Planted sets.** Secret K ∈ Z^{s×r}, entries in [−2^k, 2^k], k ∈ {4,…,10}; P_{r+j} = Σ_iK_{ji}B_i exactly; planted HNF = HNF of the rows [−K_j | e_j]. The draft's k ≤ 16 is withdrawn: coordinate sizes grow as ≈ 2^{2k}·ĥ, giving ≈10⁹-digit coordinates at k = 16, infeasible for exact certification [pcc:unverified]. **Random-matched sets:** m ≤ r points U'B, U' ∈ GL_r(Z) with entries ≈ 2^k (no dependency); correct output: no relation with ‖a‖_∞ ≤ A_max.

**F_p instances.** Seeded prime p ∈ [2²⁰,2⁴⁸], p > 3; seeded (a,b) with 4a³+27b² ≢ 0. Order by Legendre count for p < 2²⁴, else BSGS on the Hasse interval with uniqueness check; reject unless #E = n is prime (deterministic Miller–Rabin for < 2⁶⁴). **Best-case family:** the short models above reduced mod seeded p with p ∤ 6Δ_short and prime order; `lift_hint` = {global `[a_i]`, short (A,B), transform, basis images, U}. Sizes n ≈ 2²⁴, 2³², 2⁴⁰. Factor base: x-coordinate < f or seeded subset; identical across arms.

**Targets.** x uniform in [1,n−1] from "target-x" (verifier only); planted: Q = Σ_{i≤m}F_{σ(i)} with secret σ; the planted-blind variant withholds σ until the verdict. All secrets are disclosed after the verdict.

## 4. VER (B4, B5)

**`rel-verify-ff`.** Checks: p > 3 prime; 4a³+27b² ≢ 0; n prime with (p+1−n)² ≤ 4p; all points on-curve; P ≠ O and [n]P = O (hence ord P = n); [n]Q = [n]F_i = O; 2n > p+1+2√p (integer-square test; automatic for p ≥ 37). Then #E, a multiple of n in the Hasse interval, equals n, so E(F_p) = ⟨P⟩ without trusting the generator's count. Relations are checked by affine arithmetic with Fermat inversion and independently by Jacobian arithmetic on a second bigint backend; accept iff both agree. Scalars by binary double-and-add and a windowed ladder. Predicates: `isTrivial`, `isTargetInformative` (c ≢ 0), `isDirect` (a = 0). Recovery path: x̂ per §0 from verified relations and verified ℓ_i; final [x̂]P = Q by both implementations. [pcc:unverified]

**`rel-verify-q`.** `certify_relation_mod_torsion(points, coeffs) -> Result<Certificate{T}, Fail>` computes T = Σa_iP_i exactly (under H_cert) and accepts iff [2520]T = O exactly; 2520 = lcm{1,…,10,12} kills every torsion order permitted by Mazur, so acceptance is sound without Mazur and complete given Mazur (§10). The old `certify_relation` (T = O) remains only as the special case for fixtures with recorded trivial torsion; `certify_target_decomposition` is a distinct API. Heights are never decision rules: a canonical-height estimate of T with error bound is a logged diagnostic only.

Every verifier verdict is hashed into the run log.

## 5. QREL (B2)

Input: m points in short-model coordinates, A_max (default 2²⁰), budget. Numerics: pure-Rust arbitrary precision with fixed rounding (e.g. `dashu-float`) or `rug`/MPFR, with interval arithmetic or a documented rigorous error analysis; a `Precise { bits, value }` type carries the actual mantissa width and the loader rejects any claimed precision exceeding it. No `f64`, no `i64` lattice entries.

**Ladder.** B_k = 64·2^k, k = 0,…,6; guard g = 16. At rung k: ω₁ (real period) by AGM; elliptic logs ψ_i ∈ [0,ω₁) with certified absolute error < 2^{−B_k−g}. Disconnected E(R) (all fixtures): default uses ψ(2P_i), on the identity component; a stable candidate a is then certified on Σa_iP_i itself (2-torsion is torsion). The component-bit/ω₂ variant is optional and preregistered.

**Lattice.** Rows r_i = [e_i | 0 | ⌊2^{B_k}ψ_i⌉], i = 1..m, and r_ω = [0 | 1 | ⌊2^{B_k}ω₁⌉], big-integer entries; LLL with δ = 99/100 (BKZ optional, block size preregistered). Require a != 0 before any sign normalization, stability test, certification, HNF construction, or count; explicitly reject the all-zero relation and add a unit control proving the period row cannot become certified. Then extract (a,k,ε) with ‖a‖_∞ ≤ A_max; sign-normalize (first nonzero a_i > 0); deduplicate. Residual ρ_j(a,k) := |Σa_iψ_i − kω₁| at rung j (distance to the period lattice); error bound E_j := (‖a‖₁+|k|)·2^{−B_j−g}.

**Ladder-stable** iff the identical sign-normalized (a,k) is extracted at three consecutive rungs j−2, j−1, j, with ρ_j ≤ 2⁸·E_j and ρ_j ≤ 2^{−(B_j−B_{j−1})+8}·ρ_{j−1} at each step. Only ladder-stable candidates go to `certify_relation_mod_torsion`; all others are billed failures. Stability is a filter, never a certificate.

**Height-lattice alternative.** Excluded from this panel: entrywise Gram error and computed Cholesky pivots do not provide a rigorous positive-definiteness certificate after quotient/update rounding. No Cholesky route is used.

**Per rung:** candidates, ladder-stable, certified, stable-but-uncertified (approximate dependencies — not recovery), uncertifiable-within-budget, cost per certified relation.

**Controls.** Planted: HNF of the certified relations must equal the planted HNF; a strict sublattice is QREL failure; a relation outside the planted lattice is an integrity alarm (it contradicts the external independence facts or indicates a verifier bug). Random-matched: zero certified relations; one certified = integrity alarm. QREL supports no security claim; QREL failure halts the panel.

## 6. XFER and feasible empirical nulls (B6)

The oracle receives `PublicInstance` (plus `lift_hint` in the best-case family), lifts to any E'/Q with E' ≡ E (mod p) via the recorded transform, finds Q-relations under §5 certification, reduces mod p, and emits `Certified`/`Recovery`. Measured: five cost components (failed lifts billed), Q-certified relations, useful F_p relations, recoveries, and lift coverage (fraction of uniform targets with a lift of height ≤ H on the hinted E', as a function of H).

**Empirical null = matched direct baseline.** On the identical points S = F ∪ {P,Q} (m points) and identical box ‖a‖_∞ ≤ A: meet-in-the-middle over two coordinate halves (x-coordinate keys, negation folded), costing (2A+1)^{⌈m/2⌉} group ops and (2A+1)^{⌊m/2⌋} table entries. Preregistered feasibility: (2A+1)^{⌈m/2⌉} ≤ 2³⁴ and table ≤ 2²⁸ entries within M_cap. If the claimed (m,A) is infeasible, the empirical null is *not computable* and XFER is INCONCLUSIVE. The analytic expectation ((2A+1)^m − 1)/n [pcc:unverified heuristic; valid only under uniform-sum assumptions, false e.g. for m = 1, 2A < n] is a logged diagnostic, never a pass.

**Statistics (preregistered).** (i) Relation rate at equal candidate budget (each currency): both arms evaluate the same preregistered candidate opportunities. Use an exclusive-success McNemar/sign test on paired outcomes, stratified by target/class to handle dependence across opportunities; pooled distinct-relation counts are not treated as independent Bernoulli trials. Require the stratified one-sided randomization p < 0.01/#sizes at every size. (ii) Recoveries per uniform target at equal end-to-end budget, paired on the committed targets: one-sided exact McNemar at the same level. Setup, memory and failed candidates are billed identically in both arms. Failing (i) or (ii) is Cost-KILL (§9). [pcc:unverified]

## 7. DEC (B7)

**Inclusion.** `decompose(inst, Q) -> Option<Vec<BigInt>>` for arbitrary verifier-chosen Q. Integrality, differential, Frobenius or p-adic conditions that classify or filter points without producing decompositions are distinguishers: "not a decomposition oracle".

**Conventions (declare exactly one).** DEC-S: Q = Σ_{i∈T}F_i with |T| = m distinct indices, coefficients 1; heuristic success C(f,m)/n [pcc:unverified]; subset-sum collisions logged. DEC-B: Q = Σa_iF_i with ‖a‖_∞ ≤ A over all f coordinates; heuristic min(1,(2A+1)^f/n) [pcc:unverified]. Mixed conventions are rejected.

**Measured.** Verified rate p_dec on N uniform targets (Wilson 95%); per-call cost with failures billed; implied IC totals (≈ f+1 relations, measured block-Wiedemann LA over Z/nZ, descent). Planted targets must decompose at ≥ the claimed rate; planted-only success is handled by §2. [pcc:unverified]

**Matched baseline (same convention, parameters, M_cap).** DEC-S: m = 2 hash set of F; m = 3 hashed pair sums (O(f²) table); m = 4 MITM on pair sums; table construction billed as S and M. DEC-B: coordinate-half MITM under the §6 feasibility rule. Comparison: end-to-end cost per verified recovery on the same committed targets, C_rec = (S + Σ_targets cost + LA + D)/#recoveries, amortized and unamortized, each currency; C_rec feeds ρ_cost in §9. When #recoveries=0, C_rec=+infinity and the corresponding downstream ratio/gate convention is failure; cost evaluation is bypassed only when an earlier Integrity-KILL or Cost-KILL already determines the verdict. Include zero-recovery controls in both currencies. [pcc:unverified]

## 8. MLSEL (B9, B10)

**Precondition.** Unguided base rate p₀ = verified useful candidates / attempted candidates on the holdout classes, with Wilson bounds; if p₀_LB = 0, MLSEL = N/A and no ML metric is evidence. [pcc:unverified]

**Labels.** `VerifiedUsefulRelation` (XFER), `VerifiedDecomposition` (DEC), `Recovery` (panel); each cell uses its own; `RecoveryEvidence::label` is removed. Labeling cost is in C_train; the report records whether labels are self-supervised from verified factor-base relations or require solving instances. [pcc:unverified]

**Holdouts.** Key = (prime_class, j_class, lift_family, factor_base_id); a test key shares no component with training or calibration (default; a claim may only tighten); split hashes in H_pre.

**Features.** `fn features(inst: &PublicInstance, cand: &PublicCandidate) -> Vec<Rational>` is the only entry point; nothing else is type-reachable; invariance to candidate order and ids is CI-tested by permutation.

**Operating rule.** Threshold fixed on a calibration split disjoint from test as a top-q fraction (q preregistered); ≥ 30 selected holdout candidates required, else MLSEL INCONCLUSIVE; ECE with 10 equal-mass bins reported.

**Costs.** K = all candidates scored on the committed panel (rejected included); R = useful relations needed over the committed panel (one direct relation per target, or f+1 IC relations per (E,P) plus one per target); c_gen per generated candidate; c_try mean full cost per tested candidate; c_inf per scored candidate:

K₀ is derived from the preregistered unguided stopping rule, consistently with the conservative R/p₀_UB attempt count, and is not a free report parameter. S₀/S₁ are residual setup only and exclude every separately billed training, labeling, data-generation, and candidate-generation component; the same disjoint partition applies to classical-guided cost. An accounting test must show every scored, rejected, tested, and training candidate charged exactly once.

C₀ = S₀ + K₀·c_gen + R·c_try/p₀_UB + LA₀ + D₀;  C₁ = S₁ + C_train + K·(c_gen + c_inf) + R·c_try/π_LB + LA₁ + D₁,

with π_LB the Wilson lower bound of verified precision at the operating threshold on the class-disjoint holdout. The compact π* = (c_try+c_inf)/(c_try/p₀ − C_train/R) and L* = π*/p₀ are reported only when every omitted term is demonstrably zero or included and K·c_inf = (R/π)·c_inf; otherwise the full formulas are compared numerically. `required_selection_lift` is renamed `legacy_lift_unused` and excluded from gating; `PipelineCost::total_ops` is replaced by the §0 operation vector with weighted equivalents. [pcc:unverified]

**Baselines.** Unguided; logistic regression and a depth-limited tree ensemble on identical features; one-line heuristic (smallest lift height first).

**Shuffles.** ≥ 100 complete-pipeline retrains with permuted training labels (train → calibrate → select → verified holdout precision); p = (1 + #{null ≥ observed})/(1 + #shuffles). Twenty shuffles cannot reach p < 0.01, so a heavy model that cannot afford 100 cannot receive support (classical-model shuffles still reported). [pcc:unverified]

**Support** requires C₁ < C₀ by the full formulas in each currency (π_LB ≥ π* when the compact form is valid), π_LB > the classical same-feature Wilson upper bound, p < 0.01, and C₁ < classical-guided cost, unamortized beyond committed targets. AUC/ROC/proxy lift are reported, never gated. MLSEL support modifies only the cost arm of the guided cell.

## 9. BASE and GATE (B8)

**Baselines** (`rel-baselines`; same seeds, machine, M_cap): same-target rho (r-adding walk, r = 20, negation map, distinguished points) on every committed (E,P,Q), median and IQR per size; best IC at matched (f,m) with measured block-Wiedemann LA and PDP descent; direct MITM/PDP (§6–7); scaling fit log cost = α·log n + β with bootstrap CI over ≥ 3 sizes. Comparison arm per size: the cheaper of {rho, best IC} under M_cap. Extrapolation is not a panel output.

**Recovery null.** Per-target budget δ·(median same-target rho cost at that size), δ = ¼; N = 40 committed uniform targets per size. Model: Rayleigh collision time at δ×mean, p₀ = 1 − exp(−πδ²/4) = 0.04790207… (the median-based 1 − 2^{−δ²} ≈ 0.0424 is smaller; the larger value is used, exactly, not 0.05). Empirical check: p₀ := max(0.04790207…, Wilson-upper fraction of same-target rho runs finishing within the budget). Thresholds from the exact binomial Bin(40,p₀): S_min = least s with P[S ≥ s] < 10⁻⁶ (12 at the model p₀, where P[S ≥ 12] ≈ 2.3·10⁻⁷) and q₉₅ = least q with P[S ≤ q] ≥ 0.95 (4). These assume independent targets and the stated model, and may only tighten.

**Cost ratio.** ρ_cost = C_base/C_oracle over all five components, computed per currency. *Exponent condition:* upper end of the oracle's α CI < lower end of the arm's α CI; otherwise "overlap".

**Verdict function (total; evaluated per currency; precedence top-down):**
1. Integrity-KILL: `Certified`/`Recovery` item failing verification; verifier disagreement; a certified relation on a random-matched QREL set; demonstrated privileged branch (§2); replay divergence; unlogged candidate.
2. Cost-KILL: ρ_cost ≤ ¼ at the largest size; or S ≤ q₉₅ at any size; or §6 test (i) or (ii) fails.
3. SUPPORT: every required empirical null is computable and evaluated, S ≥ S_min at every size, and either SUPPORT-exponent (exponent condition) or SUPPORT-constant (ρ_cost ≥ 4 at all sizes; the boundary 4 belongs here). A non-computable null returns INCONCLUSIVE before this step may fire.
4. EQUIV: every required empirical null is computable and evaluated, ¼ < ρ_cost < 4 at all sizes, and exponent overlap; otherwise INCONCLUSIVE.
5. INCONCLUSIVE otherwise (including a non-computable empirical null).

Lattice: Integrity-KILL ≺ Cost-KILL ≺ INCONCLUSIVE ≺ EQUIV ≺ SUPPORT; the final verdict is the meet over the two currencies, so disagreement never passes. The full report is published regardless.

**Censoring.** Budget- or M_cap-exhausted runs are right-censored: failures for S; Kaplan–Meier for cost summaries ("> budget" when inestimable). Operator stop = failure. One preregistered budget doubling, applied to all arms simultaneously; candidate-level censoring forbidden.

## 10. Lean obligations

- **L1 (F_p).** `verifyRelFF`, `verifyScalar` over Mathlib's `WeierstrassCurve.Affine.Point` on `ZMod p` with `Fact p.Prime`: acceptance → Σa_i•P_i = 0; acceptance → x̂•P = Q; order lemma P ≠ 0 ∧ n•P = 0 ∧ n.Prime → orderOf P = n. The Hasse step (#E = n) is assumed, not formalized. [pcc:unverified]
- **L2 (Q).** Acceptance of `certify_relation_mod_torsion` → 2520•T = 0 → T has finite order, so the relation holds in E(Q)/tors. Completeness (Mazur) is not formalized.
- **L3.** The §9 verdict function is total and decidable; Integrity-KILL is absorbing; the currency meet is monotone; C₁ < C₀ ↔ π > π* under the reduced model's positivity hypotheses.
- **L4.** `isTrivial`, `isTargetInformative`, `isDirect` are sound mod n; given verified ℓ_i (or a = 0) and c ≢ 0, x is unique and equals the §0 formula.

Rust–Lean agreement by exhaustive differential tests for tiny p and seeded tests at panel sizes. Not formalized: floating point, probability models, performance.

## 11. Staged implementation (B12)

- **Stage 0 (now).** Exact toy helpers only; every report states "panel not implemented".
- **Stage 1 — QREL + VER (B1–B5).** BigInt/BigRational backend with H_cert; fixture loader with metadata, transforms and exact checks; `certify_relation_mod_torsion`; `rel-verify-ff` with both implementations and the recovery path; ladder with period row, residuals, stability and HNF comparison. Acceptance: planted and random-matched controls on all three fixtures for k = 4..10; differential tests between verifier implementations.
- **Stage 2 — XFER/DEC + BASE/GATE (B6–B8).** Instance generator with the §4 order certificate; MITM/PDP/rho baselines; cost, RSS and op-equivalent accounting; censoring; verdict function with currency meet; run log; replay. Acceptance: a replayable toy end-to-end run at n ≈ 2²⁴.
- **Stage 3 — MLSEL (B9–B10).** Typed labels, structured holdouts, feature API, full-pipeline shuffles, Wilson/ECE, full cost formulas.
- **Stage 4.** Lean L1–L4 with CI build-hash linkage.
- **Cross-cutting.** B11 (sandbox, streams, commit–reveal, decoy statistics) is required before any run on committed targets. A cell's results are citable only after its stage's acceptance tests pass.

## 12. Predictions (all [pcc:unverified])

- **P1.** QREL recovers the planted HNFs on all three fixtures for k ≤ 10 by rung B ≤ 512 bits, with zero certified relations on random-matched sets; candidates near ‖a‖_∞ = 2²⁰ appear only as stable-but-uncertified or uncertifiable-within-budget at low rungs. [pcc:unverified]
- **P2.** Lift coverage scales ≈ c·H^{r/2}/n, so arbitrary-target lifting needs H ≈ n^{2/r}; resulting Q-relations exceed A_max; XFER fails §6 test (i) at every feasible (m,A), and S ≤ q₉₅ at every size. [pcc:unverified]
- **P3.** At the draft's default box (m ≥ 4, A = 2²⁰) the empirical null is non-computable, so XFER claims posed there end INCONCLUSIVE unless re-posed at feasible boxes. [pcc:unverified]
- **P4.** Integrality/differential submissions fail DEC inclusion or do not beat the same-convention baseline. [pcc:unverified]
- **P5.** ML selectors show in-distribution proxy AUC while MLSEL returns N/A or fails C₁ < C₀ once K·c_inf and C_train are billed; shuffle p ≥ 0.01 on class-disjoint holdouts. [pcc:unverified]
- **P6.** Fitted exponents overlap same-target rho (α ≈ 0.5), yielding EQUIV or Cost-KILL; the commonest verdict change under full accounting is SUPPORT→Cost-KILL; the commonest integrity finding is sandbox-detectable secret access rather than decoy-statistic divergence. [pcc:unverified]

## 13. Report fields

H_pre, H_code, microbenchmark weights, revealed seeds and labels, fixture metadata, instance list, per-cell five-component costs (each currency, amortized/unamortized), M_cap and peak RSS, verifier hashes, ladder tables, null feasibility and test statistics, decoy/planted-blind statistics, holdout/shuffle tables, baseline distributions, scaling fit with CI, censoring counts, replay status, Lean theorem list with build hash, stage status, and the verdict with the gate and currency that determined it.
