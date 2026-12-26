# Pre-registered design: optimized prime-field PDP₃ evaluation in Rust

**Status.** Design only. Nothing below has been run, benchmarked, or looked up; every quantitative expectation carries **[pcc:unverified]**.

---

## 0. Scope and object of study

- **Curve.** E: y² = x³ + Ax + B over F_p (p > 3 prime), N = #E(F_p) **prime** (so N odd, no 2-torsion, 2 invertible mod N), N ≠ p, N ∤ pᵏ−1 for k ≤ 20.
- **Factor base.** F_n = the n smallest x ∈ [0,p) with f(x) = x³+Ax+B a nonzero square; P_i = (x_i, y_i) with canonical y_i = min(y, p−y). Nested in n.
- **PDP₃(R).** Enumerate every (index multiset, signs ε ∈ {±1}³) with R = Σ ε_j P_{i_j}. Classes: **G** generic (i₁<i₂<i₃); **D** doubling (i₁=i₂≠i₃: 2ε₁P_{i₁}+ε₃P_{i₃}); **T** trivial (x_R ∈ x(F), R = ±P_k) including target-coincident sub-relations 2P_k = ε₁P_{i₁}+ε₂P_{i₂}.
- **Arms compute the same object** (the complete relation multiset of each target); they differ only in the evaluator. Byte-exact agreement is a hard gate.
- Out of scope: extension fields, m ≥ 4, composite N, GPUs.

---

## 1. Exact formulas and operation counts

Notation: M multiply, S square, A add/sub/neg/double, I inversion (block-batched Montgomery trick, 3M amortized + 1 I per block of 256), E equality of L limbs, Ld load.

**S₃ coefficient triple.** S₃(x₁,x₂,X) = a₂X² + a₁X + a₀ with
- a₂ = (x₁−x₂)², a₁ = −2[(x₁+x₂)(x₁x₂+A) + 2B], a₀ = (x₁x₂−A)² − 4B(x₁+x₂).
- Cost: m = x₁x₂ (1M), a₂ (1S), a₁ = −2·s(m+A) − 4B (1M), a₀ = (m−A)² − (4B)s (1S+1M) ⇒ **3M+2S+7A**.
- Discriminant identity: a₁² − 4a₂a₀ = 16 f(x₁)f(x₂). Roots ρ± = (−a₁ ± 4y₁y₂)/(2a₂) = x(P₁ ± P₂).
- Group-law route (used for tables): λ± = (±y₂−y₁)/(x₂−x₁), ρ± = λ±² − x₁ − x₂; one shared inverse ⇒ **5M+2S per pair** (3M batched I + 2M + 2S).

**S₄ as a formal resultant.** With b = S₃(x₃,x_R,·) coefficients,
R_f(a,b) = (a₂b₀ − a₀b₂)² − (a₂b₁ − a₁b₂)(a₁b₀ − a₀b₁)  ⇒ **7M+1S+3A** given a, b.

**Degree-drop semantics** (all four cases are Lean obligations; §8):
- (i) a₂b₂ ≠ 0: R_f = 0 ⇔ common root.
- (ii) a₂ = 0 ≠ b₂ (x₁ = x₂): R_f = b₂·R_lin(a,b), R_lin = b₂a₀² − b₁a₁a₀ + b₀a₁² (**4M**); a₁ = −4f(x₁) ≠ 0 in scope.
- (iii) b₂ = 0 ≠ a₂ (x₃ = x_R): R_f = a₂·R_lin(b,a).
- (iv) a₂ = b₂ = 0: R_f ≡ 0 identically (false positive); common root ⇔ a₁b₀ = a₀b₁ (**2M**).

**Projective common root.** If R_f = 0 and D := a₁b₂ − a₂b₁ ≠ 0 then X = (a₂b₀ − a₀b₂ : D), inversion-free and already computed. D = 0 ∧ R_f = 0 ⇒ a ∝ b ("double match"); provably confined to i₃ ∈ {i₁,i₂} or T-class (§8, L9).

**Quotient-Horner.** For fixed (pair, target), t ↦ S₄(x₁,x₂,t,x_R) is a quartic:
- b₂(t) = t² − 2x_R t + x_R²; b₁(t) = −2x_R t² − 2(x_R²+A)t − 2(Ax_R+2B); b₀(t) = x_R² t² − (2Ax_R+4B)t + (A²−4Bx_R). Nine target constants, once per target.
- P(t) = a₂b₀(t) − a₀b₂(t), Q(t) = a₂b₁(t) − a₁b₂(t), W(t) = a₁b₀(t) − a₀b₁(t): 3 coefficients × 2M each ⇒ 18M.
- S₄(t) = P(t)² − Q(t)W(t): P² costs 3S+3M; QW costs 9M (6M Karatsuba) ⇒ **C_H = 33M (30M) per (pair, target)**; then **4M+4A per t**.
- "Quotient": in case (ii) the quartic is divided by its known spurious factor b₂(t) = (t−x_R)², leaving the quadratic R_lin(t) (12M setup, **2M+2A per t**). Case (iii) is a single t handled exactly; case (iv) uses the 2M test.

**Table 1 — per-triple generic cost**

| Evaluator | Per triple | Per pair / per target overhead |
|---|---|---|
| A0 raw | 13M+5S | none |
| A1 quotient-Horner | 4M+4A | C_H = 33M per (pair,target) |
| A2-proj | 2M+4E (τ±·V vs U±) | 4M+2S per pair, no inversion |
| A2-aff | 4E (SIMD) | pair table 5M+2S per pair, once per instance |
| A3 join | — (per pair: 2 probes ≈ 2Ld+2E) | bitset/hash build 2n per target |
| Target table (all IC arms) | — | 5M+2S per k (shared denominator x_k − x_R) |

Expected natural yield per target: μ_G = 8·C(n,3)/N, μ_D = 4n(n−1)/N. Targets needed T ≈ (n+20)/(μ_G+μ_D). Total pair-visits for A3 ≈ 3N/8 (n-independent); total triple-tests for direct arms ≈ nN/8 — direct arms prefer small n, bounded below by per-target overhead.

---

## 2. Arms

All arms share one Rust crate: `Fp<const L: usize>` Montgomery CIOS backend, fully reduced canonical form (equality = limb equality), `#![forbid(unsafe_code)]` except an audited SIMD module. Crates: `blake3`, `chacha20`.

**Stream canonicalization (all IC arms).** G-stream: pairs i₁<i₂ with suffix k>i₂ (each unordered triple visited exactly once). D-stream: pairs (i,i) with all k≠i. T-check: one hash probe of x_R into x(F). i₃ ∈ {i₁,i₂} is provably covered by D/T (§8, L8), so excluding it discards nothing.

- **A0 raw** (reference + arbitrary-target evaluator): computes a from (x₁,x₂), b from (x₃,x_R), applies the case-wise formula. Never tuned; used as fuzzing oracle on arbitrary 4-tuples (10⁷ random tuples per rung, plus 10⁵ positive tuples constructed from the group law).
- **A1 quotient-Horner** (strongest direct baseline): per-target constants; per-pair coefficient vector; 8-way interleaved Horner over the suffix; variants scalar-ILP, AVX2 (L=1), AVX-512 IFMA (L=4, optional). **Baseline-at-floor rule:** measured Horner cost must be ≤ 1.3 × (4·M_floor + 4·A_floor) where M_floor is the isolated Montgomery multiply; otherwise the comparison is labelled "vs implemented baseline", not "vs best". Equal tuning hours to A2, logged; an independent implementer gets one pre-freeze attempt to speed up either arm by ≥ 20%, and the improved version becomes the arm `[pcc:unverified]`.
- **A2 optimized direct**: shared **pair table** (ρ⁺,ρ⁻) affine via 5M+2S with block-batched inversion, built once per instance when 16L·C(n,2) ≤ memory cap (else recomputed per block, same formulas); **target table** (τ⁺,τ⁻)(k) = x(P_k ± R) per target; sentinel ⊥ = p for missing roots (P_i − P_i = O; P_k ∓ R = O). Per triple: four equality tests with early exit, 4×64-bit SIMD compare across the suffix. **A2-proj** ablation: no inversion, pair roots (U±:V) with V = 2a₂, test U± = τ±·V (2M+4E).
- **A3 best-IC** (hash/bitset join): same tables as A2 (identical bytes). Per target: 2¹⁶-bit bitset on low bits of τ± plus open-addressing map τ→k; per pair probe ρ± twice; false positives resolved by full compare. Variants: sorted-merge; chosen on dev set.
- **A4 same-target rho**: r=32 adding walk, negation map with canonical y, 2-cycle escape, distinguished-point rate 2^{−⌈b/4⌉}, 512 walks/thread with batched inversions, Jacobian formulas on the same backend, same (P,Q). Expected ≈ 0.89√N group operations.

**Singularity-aware work elimination (exhaustive list).** Skip ⊥ comparisons; exclude i₃ ∈ {i₁,i₂} from the G-stream; detect T-class by one probe; handle P_{i₃} = ±R via cases (iii)/(iv) instead of the quartic. **Never** skip D-class pairs or target-coincident configurations: non-degenerate yield (R = 2P_i ± P_k, 2R = ±P_i ± P_j) must be emitted.

**Witness recovery (natural).** [pcc:unverified] On match ρ_s(i₁,i₂) = τ_t(i₃): U = P_{i₁} + sP_{i₂}, W = P_{i₃} + tR via the reference affine law; σ = +1 if y(U) = y(W) else −1; then R = σt·P_{i₁} + σts·P_{i₂} − t·P_{i₃} (D-class: coefficient 2σt on i₁). **Independent verification**: a second implementation (reference affine Weierstrass addition, written from the formulas, separate module) recomputes Σ ε_j P_{i_j} and must equal R; any failure is a soundness fault that invalidates the arm on that instance.

**Targets, LA, descent.** [pcc:unverified] Targets walk incrementally R_{t+1} = R_t + P from seeded a₀; row a_t ≡ Σ ε·log(P_i) (mod N). LA: dense Gaussian elimination mod N (u128) for n ≤ 1024, structured elimination + block Lanczos above. **Certified rank** := #{i : ℓ_i·P = P_i verified by the independent implementation}; every arm must reach the **common certified rank r* = n** (collecting more relations if deficient, time counted). **Descent**: random c, R = Q + cP until PDP₃ succeeds; ℓ_Q = Σεℓ − c; verify ℓ_Q·P = Q. Rho's ℓ_Q verified identically.

---

## 3. Frozen instances, seeds, holdouts, ladders

- **Seeds.** Master M (32 bytes, published). key = `blake3::derive_key("experiment-seeds/v1/"‖ctx, M)`; nonce = first 12 bytes of blake3(key‖"nonce"); randomness = ChaCha20(key, nonce) stream. Contexts: `curve/b/i`, `logs/b/i`, `targets/b/i`, `rho/walk/b/i/thread`, `planted/b/i`, `dev/…`, `holdout/v1/…`. All arms on an instance consume the identical target sequence; rho attacks the identical (P,Q).
- **Primes.** Maurer-style provable primes with stored full factorization of p−1 and N−1 (Lucas–Pratt certificates). Point counting by BSGS for b ≤ 48; for L ∈ {2,4} component benchmarks only p is needed (no N).
- **Frozen files.** `instances/v1/<b>/<i>.cbor` (p, cert, A, B, N, cert, P, commitment blake3(ℓ), n-grid) with digests in `MANIFEST`. ℓ revealed only in replay certificates.
- **Dev set** 8 instances/rung for tuning (n choice, variants, thread count). **Holdout** 16 instances/rung; the holdout context string's hash is published before code freeze; the string is revealed after freezing commit hash, Lean build hash, and this document's BLAKE3. Holdouts are run once. Any post-freeze code change requires `holdout/v2`.
- **n-grid** (per arm, per rung, dev-selected): {8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512, 768, 1024, 1536, 2048, 4096}; secondary analysis at common n = 256.
- **Component ladder.** L ∈ {1,2,4} (b ≈ 62, 126, 254); suffix lengths n ∈ {2⁶, 2⁸, 2¹⁰, 2¹²}; cache regimes (tables in L2 / L3 / DRAM, forced by padding).
- **End-to-end ladder.** b ∈ {24, 28, 32, 36, 40, 44, 48}. **Toy oracle rungs** b ∈ {16, 18, 20} (§5).

---

## 4. Measurement protocol

**Cost items, each reported absolutely and as a fraction of end-to-end:** (1) **cold setup** — curve/factor-base generation and pair-table build, measured from process start after an LLC flush; (2) **probe** — relation collection, split into target generation, target-table build, triple/pair tests, witness recovery; (3) **memory** — peak RSS (VmHWM) and analytic table bytes; (4) **LA** — solve plus certification; (5) **descent**. Instrumented deterministic counts of M, S, I, E accompany every timing.

**Hardware.** One x86-64 host (AVX2 required; IFMA optional appendix) and one aarch64 host, reported separately, never pooled. Fixed frequency, pinned cores, `-C target-cpu=native` with CPU model recorded, plus a portable build. Cycle counts via rdtsc and perf_event (cycles, instructions, LLC misses). Component runs: 30 repetitions, Latin-square interleaving of arms, `black_box` on inputs/outputs. End-to-end: all arms at the same thread count (physical cores); single-thread runs at b ∈ {24, 28} for parallel efficiency.

**Censoring.** Budget B(b) = max(30 min, 100 × median dev-set rho time at b) per (arm, instance). Runs exceeding B are right-censored and recorded as T ≥ B. Rho always runs to completion. Slopes are fit only on rungs with ≥ 12/16 completions per arm; censored comparisons use paired Gehan–Wilcoxon with censored pairs scored for the completing arm; both-censored pairs are ties and the rung is marked undecidable for that arm pair.

**Statistics.** Paired log-ratios per instance (end-to-end) or per repetition (component); BCa bootstrap 95% CIs (10⁴ resamples); Holm correction across limb sizes; Kaplan–Meier curves per arm per rung; Tobit regression for censored slope fits.

---

## 5. Controls and gates

**Natural controls (holdouts).** Per rung and class, observed natural yield vs Poisson(μ_G·T) and Poisson(μ_D·T): two-sided exact test, α = 0.01 after Holm. Relation multisets of A0, A1, A2, A2-proj, A3 must be **byte-identical** per target. D-class natural yield must be > 0 at every rung where its expectation ≥ 5, and identical across arms ("singularity does not discard yield").

**Planted controls.** Per instance 64 planted targets from `planted/…`: G-class R = ε₁P_a+ε₂P_b+ε₃P_c; D-class R = 2ε₁P_a + ε₃P_c; T-class R = ±P_k. Recall must be 100% for every arm; planted targets are excluded from timing.

**Toy exhaustive oracle.** For b ∈ {16,18,20} and n ≤ 2⁸, enumerate all 8·C(n,3) + 4n(n−1) + 2n sign/index combinations with the reference law; every arm's relation multiset must equal the oracle's for 200 targets per instance. This is the completeness gate for all singular classes, including double-match and target-coincident configurations.

**Soundness.** Every emitted relation passes independent verification; every certified log passes ℓ_i·P = P_i. A single failure invalidates the arm on that instance and halts the holdout; the fix spawns `holdout/v2`.

**Decision gates** (ratio r = cost_X / cost_Y, CI = 95% BCa):

| Gate | Component (cpt) | End-to-end (T to r* = n + descent) |
|---|---|---|
| Support | CI_upper(r) ≤ 0.5 at every L | CI_upper(r) ≤ 0.67 at every uncensored rung |
| Kill | CI_lower(r) ≥ 0.9 at any L | CI_lower(r) ≥ 0.95 at ≥ 2 rungs |
| Equivalence | CI ⊂ [1/1.1, 1.1] | CI ⊂ [1/1.15, 1.15] |
| Else | Inconclusive | Inconclusive |

Pre-registered comparisons: A2-aff vs A1; A2-proj vs A1; A3 vs A2-aff; min(IC arms) vs A4; A0 vs A1 (sanity). Component gates additionally require byte-identical outputs.

---

## 6. Claim taxonomy and predictions

**Taxonomy (applied mechanically).**
- **Component (C):** microbenchmark gate outcomes on cpt, setup cost, memory, with identical outputs.
- **End-to-end (E):** holdout time to common certified rank plus descent.
- **Dominated mechanism (D):** C passes but either (a) the phase hosting the component is < 10% of E time for the best arm at every rung, or (b) the arm is ≥ 10× slower than another arm at every rung (CI_lower ≥ 10).
- **Score (S):** S1 cpt per (arm, L, n, cache regime); S2 cycles/pair for A3; S3 end-to-end T; S4 deterministic M/S/I/E counts; S5 peak memory; S6 fitted log T–log N slopes. Numbers with CIs, no adjectives.
- **Scoped negative (N):** any Kill or Equivalence outcome, stated with the explicit scope string {prime field, m = 3, prime N, b ∈ ladder, n ∈ grid, hardware H}; no extrapolation beyond it.

**Predictions** — all **[pcc:unverified]**:

| Quantity | Prediction |
|---|---|
| S1, L=1 / L=4 cycles per triple: A0 | 150–220 / 900–1300 |
| A1 (at floor) | 35–50 / 170–260 |
| A2-proj | 20–30 / 90–130 |
| A2-aff (in-cache) | 2–6 / 4–12 |
| S2, A3 cycles per pair | 10–30, cache-regime dependent |
| C: A2-aff vs A1 | Support (r ≈ 0.05–0.15) |
| C: A2-proj vs A1 | Support at L=4 (r ≈ 0.5–0.6); Inconclusive at L=1 |
| Per-arm optimal n at b=32 | A1 ≈ 48–96; A2-aff ≈ 24–48; A3 ≈ 256–2048 |
| E at b=32, 8 threads | A4 ≈ 5–20 ms; A3 ≈ 1–5 s; A2-aff ≈ 3–15 s; A1 ≈ 1–3 min; A0 ≈ 5–20 min |
| E: A3 vs A2-aff | r ≈ 0.2–0.8; D-criterion (b) not met |
| E: min(IC) vs A4 | r ≥ 10³ at b = 32, growing as ≈ √N/30 ⇒ D (b) met; scoped negative for IC |
| S6 slopes | A4 0.50 ± 0.03; all IC arms 1.00 ± 0.07 at per-arm-optimal n |
| Censoring | A0 censored from b ≥ 36; A1 from b ≥ 40; A2/A3 from b ≥ 44–48; A4 never |
| Natural D-class yield | ≈ 3 relations per instance, Poisson-consistent, identical across arms |

The expected headline is therefore: a real **component** win for A2-aff over the best quotient-Horner, a genuine **E** contest between A2-aff and A3, and a **scoped negative** for every IC arm against same-target rho. The classification is determined by the gates, not by this table.

---

## 7. Replay certificates

Each (instance, arm) run emits a canonical CBOR certificate: instance digest; code commit, build flags, CPU model; all seed contexts; per-arm n and variant; relation list (target index, indices, signs, class); certified logs; ℓ_Q; rho distinguished-point collision witness (two (a,b) pairs with equal points); LA transcript digest; per-phase timings and operation counts; censoring flag; `prev` digest (hash-chained per rung). The `replay` subcommand `[pcc:unverified]` (1) re-derives the instance from its context and checks the manifest digest; (2) verifies every relation and every log with the independent implementation; (3) re-runs the deterministic PDP₃ on a 10% sample of targets and checks the relation-set digest; (4) checks the rho witness; (5) prints PASS with the certificate's BLAKE3. Published results cite certificate digests.

---

## 8. Lean 4 obligations (discharged, no `sorry`, before holdout reveal; statement hashes recorded)

- **L1** S₃ vanishing: for affine points with P₁+P₂+P₃ = O under Mathlib's `WeierstrassCurve.Affine` addition (char ≠ 2,3), S₃(x₁,x₂,x₃) = 0.
- **L2** Disc_X S₃(x₁,x₂,X) = 16 f(x₁)f(x₂); corollary: the roots are exactly x(P₁+P₂), x(P₁−P₂) when y₁y₂ ≠ 0.
- **L3** Resultant of two quadratics equals R_f; degree-drop identities (ii) R_f = b₂·R_lin(a,b), (iii) R_f = a₂·R_lin(b,a), (iv) R_f ≡ 0 with common root ⇔ a₁b₀ = a₀b₁; in (ii) a₁ = −4f(x₁).
- **L4** Common root X satisfies X·(a₁b₂ − a₂b₁) = a₂b₀ − a₀b₂; D = 0 ∧ R_f = 0 ⇒ a ∝ b.
- **L5** Equal x on E ⇒ equal or negated points (field, char ≠ 2); hence the σ rule and the sign vector (σt, σts, −t) give Σ ε_j P_{i_j} = R.
- **L6** The independent verifier's affine formulas and rho's Jacobian formulas (X/Z², Y/Z³) agree with Mathlib's group law (ring identities).
- **L7** Sentinel soundness: canonical representatives lie in [0,p), so ⊥ = p never equals a field element; equality of canonical forms ⇔ field equality.
- **L8** Stream exhaustiveness over `Fin n`: the G/D/T streams cover every index multiset exactly once, and i₃ ∈ {i₁,i₂} configurations reduce to D or T.
- **L9** Double match ⇒ x_a = x_c or x_R = x_a (from L4 and the group law).
- **L10** Lucas–Pratt primality of every frozen p and N via Mathlib's Lucas criterion, from the stored factorizations.

Runtime (non-Lean) checks complement these: Montgomery arithmetic cross-checked against `num-bigint` on 10⁷ random inputs per L; A0 oracle fuzzing; toy exhaustive oracle.
