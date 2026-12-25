# Minimal Rigorous Rust-First Panel for High-Risk Relation Oracles — Spec v0.1

No experiments were run and nothing was browsed for this document; every outcome statement is a prediction tagged [pcc:unverified].

## 0. Scope and definitions

**Setting.** G = ⟨P⟩ ⊆ E(F_p), |G| = n prime, target Q = [x]P, optional factor base F = {F_1,…,F_f} ⊂ G. A *relation oracle* emits integer vectors (a, b, c) with Σ a_i F_i + bP + cQ = O. A *decomposition oracle* emits, for an arbitrary verifier-chosen Q, a vector a with Q = Σ a_i F_i, |a| ≤ m.

**Recovery (the only success event).** The oracle process emits x̂ and the independent verifier (§4) confirms [x̂]P = Q.

**Useful relation.** [pcc:unverified] An independently verified (a, b, c), not ≡ 0 mod n, with c ≢ 0 mod n; in index-calculus (IC) mode, any verified nontrivial relation among F ∪ {P, Q} counts toward linear algebra (LA), but the panel still scores only recovery.

**Never recovery.** (i) Approximate dependencies: small |Σ a_i ψ(P_i) − ω| at any precision without exact certification. (ii) Distinguishers, AUC, ROC, or lift on proxy labels. (iii) Relations among lifts that reduce to 0 = 0, or have c ≡ 0 mod n. (iv) Any output from a *privileged branch*: a code path with access to x, planting coefficients, target-generation seeds, or label-correlated metadata.

**Cost vector (all five, always).** Setup S (precomputation, lift tables, model training, labeling, data generation); failed candidates (every attempted candidate billed in full regardless of outcome); memory M (peak RSS and algorithmic table bytes); LA (measured sparse LA over Z/nZ; lower bound w·f² for row weight w); descent D. Currency: wall-clock seconds on one pinned reference machine (same core count for all arms) *and* operation counts (E(F_p) group ops, LLL swaps, precision bits, inference calls), reported side by side. A gate passes only if it passes in both currencies. Amortization is allowed only across the panel's own committed targets on the same (E, P); amortized and unamortized totals are both reported.

## 1. Panel composition (why it is minimal)

Infrastructure: **INST** (instances, commitments), **VER** (independent verifiers), **BASE** (matched baselines), **GATE** (verdicts, censoring, replay, Lean).
Test cells: **QREL** (over-Q discovery; sanity of the lattice machinery), **XFER** (lift-and-reduce to E(F_p); the high-risk claim), **DEC** (arbitrary-target decomposition; conditional), **MLSEL** (ML-guided selection; only if ML is part of the claim).

A submission runs QREL + exactly one of {XFER, DEC} + (MLSEL iff claimed) + BASE + GATE. Each cell exists because removing it admits a known failure mode: QREL catches broken numerics `[pcc:unverified]`; XFER/DEC test the actual security claim against nulls; MLSEL prevents AUC-for-recovery substitution; BASE/GATE prevent cost omission and post-hoc verdicts.

## 2. Rust workspace and isolation rules

Crates: `rel-instance`, `rel-verify-ff`, `rel-verify-q`, `rel-oracle-api`, `rel-baselines`, `rel-ml`, `rel-bench`, `rel-gate`.

- Verify crates depend only on `num-bigint`/`num-rational`; no floats, no `unsafe`, zero shared code with any oracle crate; compiled and run as separate processes; inputs are decimal strings.
- `rel-oracle-api` exposes only `PublicInstance { p, a, b, n, P, Q, F, lift_hint }`. Secrets (x, planting matrices, target seeds) live in `rel-instance::secret`, which must not appear in any oracle crate's dependency tree (`cargo tree` check in CI; violation = Integrity-KILL).
- Floats (periods, elliptic logs, LLL/BKZ, ML) live only in oracle/ML crates, via a pure-Rust arbitrary-precision crate (e.g. `dashu-float`) or `rug`/MPFR with fixed rounding; float results are hints only.
- Determinism: all RNG is ChaCha20 seeded from the revealed commitment; no order-nondeterministic parallel reductions; replay must be bit-exact (§9). If ML training cannot be made deterministic, the trained artifact is hashed and committed before targets are revealed, and only inference is replayed; this is disclosed.

## 3. INST: exact public/toy instances without Sage

**Q-instances** (hardcoded; exactly checked on-curve at load):
- 37a1: y² + y = x³ − x, basis (0,0), rank 1.
- 389a1: y² + y = x³ + x² − 2x, basis (−1,1), (0,0), rank 2.
- 5077a1: y² + y = x³ − 7x + 6, basis (−2,3), (−1,3), (0,2), rank 3.

Ranks and basis status are external-table facts and are flagged as such in reports.
*Planted sets:* a secret integer matrix K (entries in [−2^k, 2^k], k ∈ {8,…,16}) defines P_{r+j} = Σ_i K_{ji} B_i by exact rational arithmetic; the resulting points have large height, and the planted relation lattice is known exactly (as a Hermite normal form). *Random-matched sets:* m ≤ r points of matched height obtained by unimodular transforms of the basis (no dependency); correct output is "no relation with ‖a‖_∞ ≤ A_max".

**F_p-instances.** Seeded primes p in [2^20, 2^48]; y² = x³ + ax + b with seeded (a, b); #E by Legendre-symbol count p + 1 + Σ_x χ(x³+ax+b) for p < 2^24, else BSGS order-finding on the Hasse interval with a uniqueness check (retry on ambiguity); reject unless n = #E is prime (deterministic Miller–Rabin bases for < 2^64). *Best-case family for lift-based oracles:* reductions of 37a1/389a1/5077a1 modulo seeded p with prime order, `lift_hint` = global equation + basis. At least three sizes (defaults n ≈ 2^24, 2^32, 2^40). Factor bases: x-coordinate < f (seeded f) or seeded subset; identical across arms.

**Planted/random-matched targets (XFER/DEC).** Planted: Q = Σ_{i≤m} F_{σ(i)} with secret σ (a decomposition exists). Random-matched: Q uniform in G. A *planted-blind* variant withholds σ's seed from the proposer until after the verdict.

**Seed/secrecy rules.** (1) Preregistration document hash H_pre (all thresholds, budgets, splits) and oracle code commit H_code are published before targets exist. (2) Seeds by commit–reveal: verifier commits SHA-256(s_v), proposer commits SHA-256(s_o); seed = SHA-256(s_v ‖ s_o). (3) x is drawn uniformly in [1, n−1] by the verifier process only; the oracle receives Q, never x. (4) Privileged-branch detection: static (dependency check); *decoy run* — targets regenerated through an independent seed path, with pre-verification output and cost distributions required to match the primary run; planted-blind run. (5) Full disclosure of all secrets after the verdict, for replay.

## 4. VER: independent verification

`rel-verify-ff`: checks p and n prime, points on-curve, [n]P = [n]Q = [n]F_i = O; relation Σ a_i F_i + bP + cQ = O by affine arithmetic with Fermat inversion, recomputed by a second implementation (Jacobian coordinates, different bigint backend); accept iff both agree. Scalar: [x̂]P = Q by binary double-and-add and separately by a windowed ladder. Triviality predicates: `isTrivial` (all coefficients ≡ 0 mod n) and `isTargetInformative` (c ≢ 0 mod n).

`rel-verify-q`: exact rational projective arithmetic; relation Σ a_i P_i = T; T certified torsion iff [2520]T = O exactly (Mazur: torsion orders lie in {1,…,10,12}, all dividing 2520). Cross-check: canonical height of Σ a_i P_i at the top ladder rung must be consistent with 0; a certified relation with clearly nonzero height is an integrity alarm (verifier or table bug), never credit.

Every verifier verdict is hashed into the run log.

## 5. QREL: elliptic-log / height / LLL discovery over Q

Input: m points on E/Q, A_max (default 2^20), budget. Allowed machinery: periods via AGM; elliptic logs ψ(P_i) ∈ C/Λ (use 2P_i or include ω_2 when E(R) is disconnected); canonical-height pairing matrix H; LLL (δ = 0.99) or BKZ.

**Precision ladder.** B_k = 64·2^k bits, k = 0,…,6. At each rung build the lattice rows [e_i ‖ ⌊2^{B_k} u_i⌉] plus the period row (or the Cholesky-scaled height lattice), reduce, and extract vectors with ‖a‖_∞ ≤ A_max. A candidate is *ladder-stable* iff the same integer vector (up to sign) appears at ≥ 3 consecutive rungs with residual shrinking by ≥ 2^{B_k − B_{k−1} − 8} per rung. Only ladder-stable candidates go to exact certification; everything else is billed as a failed candidate. Report per rung: candidates, ladder-stable, certified, stable-but-uncertified (approximate dependencies: not recovery), cost per certified relation.

**Controls.** Planted sets: the HNF of certified relations must equal the planted HNF. Random-matched sets: zero certified relations; a certified relation here is an integrity alarm (escalate). QREL cannot support a security claim; failing QREL kills credibility of the submission's lattice machinery and halts the panel.

## 6. XFER: lift-and-reduce to E(F_p)

The oracle receives `PublicInstance` (plus `lift_hint` in the best-case family), may lift to any E'/Q with E' ≡ E (mod p), lift points by any method (Hensel + small-height search, xedni-style, etc.), find Q-relations with QREL machinery under exact certification, reduce mod p, and emit relations and/or x̂. Every emitted F_p relation is verified by `rel-verify-ff` `[pcc:unverified]`.

Measured per target: all five cost components (failed lifts billed); Q-certified relations; relations that reduce to useful F_p relations; recoveries. Diagnostic: *lift coverage* — fraction of uniform targets admitting a lift of height ≤ H on the hinted E', reported as a function of H.

**Null model (random-matched).** For m points in a group of prime order n and box ‖a‖_∞ ≤ A, the expected number of nontrivial relations is ((2A+1)^m − 1)/n [pcc:unverified heuristic, adopted as the panel's analytic null]. The *empirical null* is mandatory: the identical coefficient box searched directly on the identical points by meet-in-the-middle (this is also the matched direct baseline for the relation-finding step). XFER's useful-relation rate must exceed the empirical null at the prereg level, and recoveries must pass §9; otherwise Cost-KILL.

## 7. DEC: integral/differential conditions → decomposition oracle (conditional)

**Inclusion rule.** The submission must implement `decompose(inst, Q) -> Option<Vec<i64>>` for arbitrary verifier-chosen Q. Integrality conditions on lifts, differential/Frobenius/p-adic conditions, or any property that classifies or filters points without producing decompositions for arbitrary targets is a distinguisher and is excluded from the panel (reported as "not a decomposition oracle").

Measured: verified decomposition rate `[pcc:unverified]` p_dec on N uniform targets (Wilson 95% interval), per-call cost c_dec (failures billed), implied IC totals (relations needed ≈ f + 1, LA, descent). Planted targets must decompose at ≥ the claimed rate (sanity); success confined to planted or proposer-chosen targets is a privileged branch (Integrity-KILL).

**Matched direct PDP baseline.** Enumeration PDP at identical (f, m): m = 2 via a hash set of F, O(f) per target; m = 3 via hashed pair sums, O(f²); success fraction ≈ f^m/(m!·n) [pcc:unverified heuristic], same LA and descent. DEC fails cost if p_dec,LB/c_dec ≤ baseline rate/cost at any tested size.

## 8. MLSEL: ML-guided relation selection

**Precondition.** [pcc:unverified] The guided pipeline (XFER or DEC) must have a measurable base rate p_0 > 0 of verified useful candidates on the holdout classes; otherwise MLSEL = N/A ("nothing to select") and no ML metric is reported as evidence.

**Holdouts.** Class-disjoint at the level of the claim: distinct primes, distinct j-invariants, distinct lift families, distinct factor bases; split hashes in H_pre; no candidate from a test class in training or calibration.

**Features/labels.** Features computed in `rel-ml::features` from `PublicInstance` only (type-enforced) and invariant to candidate ordering/ids. Labels are verified usefulness only `[pcc:unverified]`; labeling cost is part of C_train (note: at the claimed scale, labels require solving the very instances the oracle targets unless labels are self-supervised from verified factor-base relations; the panel records which).

**Baselines.** (i) Unguided; (ii) classical same-feature: logistic regression and a depth-limited tree ensemble on identical features; (iii) one-line heuristic (e.g. smallest lift height first).

**Label shuffles.** ≥ 100 retrains with permuted labels (≥ 20 for the heavy model if training exceeds a prereg budget, with the classical model's 100 shuffles also reported); permutation p-value of holdout precision.

**Calibrated, cost-derived required lift.** With R useful relations needed, c_try = mean full cost to test one candidate (failures included), c_inf = per-candidate inference cost, C_train = training + labeling + data generation:

C_0 = R·c_try/p_0;  C_1 = R·(c_try + c_inf)/π + C_train.

Required precision π* = (c_try + c_inf)/(c_try/p_0 − C_train/R), undefined (automatic fail) if C_train ≥ R·c_try/p_0; required lift L* = π*/p_0. π is the Wilson lower bound of *verified* precision `[pcc:unverified]` at the operating threshold on the class-disjoint holdout; if thresholds come from model probabilities, reliability (ECE) is reported and thresholds are set on a calibration split disjoint from test.

**MLSEL support** requires: π_LB ≥ π*; π_LB > the classical same-feature upper bound; shuffle p < 0.01; end-to-end C_1 (unamortized beyond committed targets) < C_0 and < classical-guided cost. AUC/ROC/proxy lift are reported, never gated on. MLSEL support never implies recovery; it only modifies the cost arm of the cell it guides.

## 9. BASE and GATE

**Baselines** (`rel-baselines`, same seeds, same machine):
- *Same-target rho:* [pcc:unverified] r-adding walk (r = 20), negation map, distinguished points, run on the identical (E, P, Q) for every committed target; per-target cost, median and IQR per size.
- *Best IC:* for prime-field curves, enumeration-PDP IC at matched (f, m) with measured block-Wiedemann LA over Z/nZ and descent by the same PDP; for other families, the best known decomposition at matched parameters.
- *Direct PDP:* §7.
- *Scaling:* ≥ 3 sizes; fit log cost = α·log n + β with bootstrap CI on α; rho reference α = 0.5. Extrapolation to cryptographic sizes is not a panel output.
- *Comparison arm:* the cheaper of {rho, best IC} per size; if oracle memory exceeds 2× rho's, the arm is best IC at matched memory.

**Gates** (prereg defaults; tightenable, never loosenable):
- *Integrity-KILL (fatal, dominates):* any output failing independent verification; a certified relation on a random-matched QREL set; detected privileged branch (static check, decoy run, planted-blind run); replay divergence; any attempted candidate missing from the cost log.
- *SUPPORT:* per-target budget δ·median rho cost at that size, δ = 0.25; N = 40 committed uniform targets per size; S recoveries. Null success probability for a rho-equivalent oracle ≈ 1 − exp(−πδ²/4) ≈ 0.05 [pcc:unverified model]; require S ≥ 12 at every size (binomial tail < 10⁻⁶ under the null). Label SUPPORT-exponent if the α CI lies entirely below the arm's exponent; SUPPORT-constant if the cost ratio ≥ 4 at all sizes with overlapping exponents. All five cost components included.
- *EQUIV:* α CI contains the arm's exponent and cost ratio ∈ [1/4, 4] at all sizes.
- *Cost-KILL:* cost ratio > 4 against the oracle at the largest size, or S ≤ the null's 95th percentile at any size, or an XFER/DEC rate not exceeding its empirical null.
- Otherwise *INCONCLUSIVE*; the full report is published regardless.

**Censoring.** Budget-exhausted runs are right-censored at the budget: failures for S, censored observations for cost summaries (Kaplan–Meier medians, reported as "> budget" when inestimable). Operator-stopped runs are administrative censoring = failure. One prereg budget doubling is permitted, applied to all arms simultaneously; no other raises. Candidate-level censoring (abandoning a candidate without billing) is forbidden.

**Replay.** `rel-bench replay <run-id>` regenerates every candidate hash, verifier verdict, and cost counter from (H_code, H_pre, revealed seeds, committed model hash). Any divergence invalidates the run; the verdict is withheld until a bit-exact replay exists.

## 10. Lean obligations

- **L1 Verifier soundness (F_p).** [pcc:unverified] Lean 4 definitions `verifyRelFF`, `verifyScalar` mirroring the Rust algorithms; theorems `verifyRelFF E Ps as = true → ∑ as_i • Ps_i = 0` and `verifyScalar E P Q x = true → x • P = Q` in Mathlib's `WeierstrassCurve.Affine.Point` group over `ZMod p` with `Fact p.Prime`. Rust–Lean agreement by exhaustive differential tests for tiny p and seeded tests at panel sizes; the absence of verified compilation is an acknowledged gap, mitigated by the two independent implementations.
- **L2 Q-certification soundness.** Same statement over ℚ, including the torsion clause ([2520]T = O → T torsion, and the relation holds modulo torsion).
- **L3 Gate arithmetic.** C_1 < C_0 ↔ π > π* under the positivity hypotheses; the verdict function is decidable and Integrity-KILL is absorbing in the verdict lattice.
- **L4 Triviality predicates.** Soundness of `isTrivial` and `isTargetInformative` modulo n, and that a useful relation with c ≢ 0 determines x uniquely.

Not formalized: floating-point numerics, probability models, performance claims — exactly the parts replaced by exact certification and empirical nulls.

## 11. Predictions (all [pcc:unverified])

- P1. QREL recovers planted lattices on 37a1/389a1/5077a1 with coefficient bound ≤ 2^16 by ladder rung B ≤ 512 bits, with zero certified relations on random-matched sets. [pcc:unverified]
- P2. Lift coverage on the best-case family scales ≈ c·H^{r/2}/n, so arbitrary-target lifting needs H ≈ n^{2/r}, and any resulting exact Q-relation has coefficients exceeding A_max; XFER's useful-relation rate will not exceed the empirical null, and S will fall below the null's 95th percentile at every size. [pcc:unverified]
- P3. Submissions built on integrality or differential conditions will fail the DEC inclusion rule (no arbitrary-target `decompose`) or, if included, will not beat enumeration PDP at matched (f, m). [pcc:unverified]
- P4. ML selectors will show nontrivial in-distribution AUC on proxy labels while MLSEL returns N/A (p_0 unmeasurable) or fails π_LB ≥ π* once C_train and c_inf are billed; label shuffles will not separate from the observed precision at p < 0.01 on class-disjoint holdouts. [pcc:unverified]
- P5. Fitted exponents for all tested oracles will have CIs overlapping 0.5 against same-target rho, yielding EQUIV or Cost-KILL rather than SUPPORT. [pcc:unverified]
- P6. The most common verdict change after enforcing full cost accounting (failed candidates + setup) will be SUPPORT→Cost-KILL; the most common integrity finding will be privileged-branch dependence revealed by planted-blind runs. [pcc:unverified]

## 12. Report skeleton (mandatory fields)

H_pre, H_code, revealed seeds, instance list with sizes, per-cell cost vectors (S, failed candidates, M, LA, D; both currencies; amortized and unamortized), verifier hashes, ladder tables, null comparisons (analytic and empirical), holdout/shuffle tables, baseline distributions, scaling fit with CI, censoring counts, replay status, Lean theorem list with build hash, and the verdict with the gate that determined it.
