# Pre-registered design v2: optimized prime-field PDP₃ evaluation in Rust

**Status.** Design only. Nothing below has been run, benchmarked, or looked up; every quantitative expectation carries **[pcc:unverified]**. This revision integrates review items B1–B9; each is tagged where it lands.

---

## 0. Scope and object of study

- **Curve.** E: y² = x³+Ax+B over F_p, p>3 prime; N = #E(F_p) prime (hence no 2-torsion, every affine point has y ≠ 0, and 2, 3 are invertible mod N); N ≠ p; N ∤ pᵏ−1 for k ≤ 20.
- **Factor base.** F_n: the n smallest x ∈ [0,p) with f(x)=x³+Ax+B a nonzero square; P_i=(x_i,y_i), y_i=min(y,p−y). Nested in n; abscissae distinct by construction.
- **PDP₃(R), canonical form (B1).** A *relation* is a coefficient vector c ∈ Zⁿ with Σc_iP_i = R that is the canonicalization of some (index multiset of size 3, signs ε∈{±1}³), c = ε₁e_{i₁}+ε₂e_{i₂}+ε₃e_{i₃}. The raw enumeration has **8·C(n,3) + 8n(n−1) + 8n** sign/index combinations (distinct, two-equal, all-equal multisets). Cancellation (ε₁=−ε₂ on a repeated index) and all-equal reductions make distinct raw combinations represent the same c. PDP₃(R) outputs the **set of distinct c**, partitioned by pattern:

| Class | Vector | Count | Raw representations |
|---|---|---|---|
| G | ε₁e_i+ε₂e_j+ε₃e_k, i<j<k | 8·C(n,3) | 1 |
| D | 2εe_i+δe_k, i≠k | 4n(n−1) | 1 |
| H | 3εe_i | 2n | 1 |
| T | εe_k | 2n | 2n+1 (2(n−1) cancellations; 3 mixed all-equal) |

Duplicate representations carry no linear-algebra information. The Rust reference oracle is modified to canonicalize identically (B9), so every arm's output is a byte-comparable sorted set; byte-exact agreement is a hard gate.
- Out of scope: extension fields, m ≥ 4, composite N, GPUs.

---

## 1. Algebra and operation ledger

**Units (B5).** M multiply, S square, A add/sub/neg/double (1A each), I inversion, E equality of L limbs, Ld load. Montgomery trick over blocks of 256: 3M per element + I/256. "M-eq" := M+S appears only where labelled; gates compare cycles and raw counts, never mixed units.

**S₃.** S₃(x₁,x₂,X)=a₂X²+a₁X+a₀ with a₂=(x₁−x₂)², a₁=−2[(x₁+x₂)(x₁x₂+A)+2B], a₀=(x₁x₂−A)²−4B(x₁+x₂). Cost **3M+2S+8A** (m=x₁x₂, s(m+A), 4B·s; squares a₂, (m−A)²; adds: d, s, m+A, +2B, neg, double, m−A, final sub). Disc_X = a₁²−4a₂a₀ = 16f(x₁)f(x₂).

**Root labels (B4).** With λ_s=(s·y₂−y₁)/(x₂−x₁):

ρ_s := x(P₁+sP₂) = λ_s²−x₁−x₂ = **(−a₁ − 4s·y₁y₂)/(2a₂)**.

(λ₊²−λ₋² = −4y₁y₂/a₂ and ρ₊+ρ₋ = −a₁/a₂.) The s=+1 root carries the minus sign. This labelling is used in all tables, projective U_s, fuzz vectors, and certificates. Check on y²=x³+1, P₁=(2,3), P₂=(0,1): a=(4,−4,−8); x(P₁+P₂)=−1=(4−12)/8.

**Resultant.** b := S₃(x₃,x_R,·). R_f(a,b) = (a₂b₀−a₀b₂)² − (a₂b₁−a₁b₂)(a₁b₀−a₀b₁): **7M+1S+4A**.

**Degree drop with explicit hypotheses (B6).**
- (i) a₂b₂≠0: R_f=0 ⇔ common root in F̄_p.
- (ii) a₂=0≠b₂ (x₁=x₂): a is linear, a₁=−4f(x₁)≠0; R_f=b₂·R_lin(a,b), R_lin(a,b):=b₂a₀²−b₁a₁a₀+b₀a₁² (**4M+2S+2A** from unfactored inputs); R_lin=0 ⇔ x(2P₁)=−a₀/a₁ is a root of b.
- (iii) b₂=0≠a₂ (x₃=x_R): b₁=−4f(x₃)≠0; R_f=a₂·R_lin(b,a).
- (iv) a₂=b₂=0: R_f≡0; under a₁b₁≠0 (true in scope) common root ⇔ a₁b₀=a₀b₁ (**2M+1E**).

**Projective common root.** D:=a₁b₂−a₂b₁. If R_f=0 and D≠0 the unique common root is X=(a₂b₀−a₀b₂)/D ∈ F_p, available as (U:D) without inversion. If R_f=0, D=0, a₂b₂≠0, then a∝b, so the root multisets {x(P₁±P₂)}, {x(P₃±R)} coincide; adding/subtracting the resulting point equations and dividing by 2 (N odd) gives **{x₃,x_R} = {x₁,x₂}** (L9; it implies the review's disjunction). This is impossible in the G-stream (x₃∉{x₁,x₂}), so every in-stream zero has D≠0.

**Quartic in t (A1).** Per target: b₂(t)=(t−x_R)² (monic), b₁(t)=−2x_Rt²−2(x_R²+A)t−2(Ax_R+2B), b₀(t)=x_R²t²−(2Ax_R+4B)t+(A²−4Bx_R): 2M+1S+12A. Per (pair,target): P=a₂b₀−a₀b₂ (5M), Q=a₂b₁−a₁b₂ (5M), W=a₁b₀−a₀b₁ (6M) as quadratics in t, 16M exploiting the monic b₂ (18M otherwise); S₄(t)=P²−QW: P² 3M+3S, QW 9M (6M Karatsuba). Setup **28M+3S** (25M+3S Karatsuba); 30M+3S / 27M+3S if the monic saving is not taken. Horner **4M+4A+1E per t**. By L3 the same polynomial is correct at t=x_R (value a₂·R_lin(b,a), zero iff x(2R)∈{x(P_i±P_j)}), so coincident k needs no special path in the G-stream.
**Quotient for D pairs** (a₂=0): S₄(t)=(t−x_R)²·R_lin(a,b(t)); divide out the known factor and evaluate the quadratic R_lin(a,b(t))=b₂(t)a₀²−b₁(t)a₁a₀+b₀(t)a₁²: setup **9M+2S+6A** (a₀², a₁², a₁a₀; 2+3+3 coefficient products; 10M+2S without the monic saving), **2M+2A+1E per t**, valid at t=x_R too (then R_lin=a₁(a₁b₀−a₀b₁)).

**Table 1 — ledger (raw units)**

| Item | M | S | A | other |
|---|---|---|---|---|
| S₃ triple | 3 | 2 | 8 | |
| R_f from a,b | 7 | 1 | 4 | |
| A0 raw per triple | 13 | 5 | 20 | 1E |
| A1 quartic setup per (pair,target) | 28 (25) | 3 | 22 | |
| A1 per t | 4 | 0 | 4 | 1E |
| A1 D-pair quadratic setup | 9 | 2 | 6 | |
| A1 D-pair per t | 2 | 0 | 2 | 1E |
| Pair table, generic pair | 5 | 2 | 8 | +I/256 |
| Pair table, diagonal | 4 | 2 | 6 | +I/256 |
| Target table, generic k | 5 | 2 | 8 | +I/256 |
| Target table, coincident k | 1 | 2 | 6 | 1I; alternatively 4M+2S+6A with an explicitly scheduled batched inversion |
| A2-proj pair | 4 | 2 | 14 | |
| A2-proj per triple | 2 | 0 | 0 | 4E |
| A2-aff per triple | 0 | 0 | 0 | 4E (SIMD) |
| A3 per pair | 0 | 0 | 0 | 2 probes (bitset + multimap) |

Per uniform target: μ_G=8C(n,3)/(N−1), μ_D=4n(n−1)/(N−1), μ_H=μ_T=2n/(N−1). Targets to n+20 relations: T≈(n+20)/(μ_G+μ_D) — an expectation heuristic, not a rank guarantee (B7). Leading order: A3 pair-visits ≈3N/8 (n-independent); direct-arm triple tests ≈nN/8.

---

## 2. Tables with singular entries

**Pair table (B2)** (A2-aff, A3; A1 stores (a₂,a₁,a₀) per pair instead). Off-diagonal: shared denominator x_j−x_i, batched inversion, ρ_s(i,j)=λ_s²−x_i−x_j. **Diagonal:** ρ₋(i,i)=⊥ (P_i−P_i=O); ρ₊(i,i)=x(2P_i)=λ_i²−2x_i with λ_i=(3x_i²+A)/(2y_i), equal to −a₀/a₁ of S₃(x_i,x_i,·). Built once per instance when 16L·C(n,2) bytes ≤ memory cap, else per block with identical formulas (digest-checked).

**Target table (B2).** τ_t(k)=x(P_k+tR), t∈{±1}: generic shared denominator x_R−x_k. **Coincident k** (x_k=x_R): η:=+1 if y_k=y_R else −1, so P_k=ηR; τ_η(k)=x(2R) (computed once per target), τ_{−η}(k)=⊥ (P_k−ηR=O); the T relation ηe_k is emitted.

**Projective tables (A2-proj, B2).** Generic (U_s:V)=(−a₁−4s·y_iy_j : 2a₂), V≠0 since x_i≠x_j. Diagonal: (U₊:V)=(a₀ : −a₁)=(a₀ : 4f(x_i)), V≠0; U₋ flagged ⊥ (infinity, never an affine root). The test U_s=τ_t·V runs only for finite τ_t and unflagged U_s; (0:0) cannot arise.

**Sentinel.** ⊥=p lies outside canonical [0,p) (L7); comparisons involving ⊥ on either side are skipped. Off-diagonal ρ and non-coincident τ are never ⊥ (P_i=∓P_j forces x_i=x_j).

**A3 multimap (B3).** Per target: a 2¹⁶-bit bitset on the low bits of all finite τ values, plus an open-addressing **multimap** τ → list(k,t) with chaining (capacity 4n). Key collisions τ_t(k)=τ_{t'}(l), k≠l, are genuine (e.g., 2R=±P_k±P_l, or P_l=±3R) and every entry must be returned. Each pair probes ρ₊ and ρ₋ once (2 probes); a bitset hit is resolved by full τ equality, then **every** list entry is processed. Toy rungs have Θ(n²/N) key collisions per target, so the exhaustive gate exercises this path at curve level; synthetic unit tests cover it directly.

**In-cell uniqueness (L11).** For a fixed (pair,k) at most one (s,t) can match: two matches would give a relation among ≤3 distinct factor-base points with coefficients in {±2,±4} or force R=O, both excluded in scope. Hence early exit *within* a cell is sound; across cells every hit is emitted.

---

## 3. Streams and arms

**Streams (B1; L8), identical for every IC arm.**
- **G-stream:** pairs i<j, suffix k>j — G vectors, each unordered triple once.
- **D-stream:** diagonal pairs (i,i) against all k≠i (ρ₊ only) — D vectors.
- **H-stream:** one probe of x_R in a per-instance hash of {x(3P_i)} (y(3P_i) stored); on hit, η from y, emit 3ηe_i.
- **T-stream:** one probe of x_R in {x_i}; on hit, emit ηe_k and switch k's target entries as in §2.

Nothing yielding is skipped: D pairs and coincident configurations are processed. Raw combinations with i₃∈{i₁,i₂} are excluded only because their canonical vectors are D/T/H vectors produced by the other streams. Hits whose k lies in another stream's cell (k∈{i,j} for a G pair; k=i for a diagonal) are filtered, not lost.

**Shared code.** One crate: `Fp<const L: usize>` Montgomery CIOS, canonical fully reduced form (equality = limb equality); `#![forbid(unsafe_code)]` except an audited SIMD module; `blake3`, `chacha20`; `Ops{M,S,A,I,E,Ld}` counters in the instrumented build (B9).

- **A0 raw** (reference and fuzz oracle for arbitrary 4-tuples): a from (x_i,x_j), b from (x_k,x_R), case-wise formula; 10⁷ random plus 10⁵ group-law-constructed positive tuples per rung. Never tuned.
- **A1 quotient-Horner** (direct baseline): per-target constants; G pairs run the quartic over the suffix with 8-way interleaved Horner; D pairs run the quadratic over all k≠i. Variants: scalar-ILP, AVX2 (L=1), AVX-512 IFMA (L=4, optional). **Floor rule:** measured per-t cost ≤ 1.3×(4M_floor+4A_floor), else the comparison is labelled "vs implemented baseline". Equal logged tuning hours with A2; one pre-freeze independent speed-up attempt (≥20%) is adopted if achieved [pcc:unverified].
- **A2-aff:** pair and target tables; 4E per G triple with ⊥-skip, 4×64-bit SIMD compares over the suffix; 2E per D cell.
- **A2-proj:** projective pair table; 2M+4E per triple; no inversions.
- **A3:** same tables as A2 (identical bytes); bitset+multimap join; G pairs accept hits with k>j, diagonals accept k≠i. Sorted-merge variant chosen on the dev set.
- **A4 same-target rho:** r=32 adding walk, negation map with canonical y, 2-cycle escape, distinguished-point rate 2^{−⌈b/4⌉}, 512 walks/thread with batched inversion, Jacobian formulas on the same backend, same (P,Q); expected ≈0.89√N group operations [pcc:unverified].

**Witness recovery (B4).** On a hit ρ_s(i,j)=τ_t(k) — or an A1 zero at t=x_k, where (s,t) is found by computing both P_i±P_j and both P_k±R with the reference law and matching abscissae (a t with P_k+tR=O is skipped) — set U=P_i+sP_j (2P_i on the diagonal), W=P_k+tR, σ=+1 if y(U)=y(W) else −1 (L5), and

c = σt·e_i + σts·e_j − t·e_k (D: 2σt·e_i − t·e_k).

Check: σt(P_i+sP_j)−tP_k = σt·σ(P_k+tR)−tP_k = R. An **independent verifier** (separate module, affine law written from the formulas) recomputes ΣcP=R for every emitted c; any failure is a soundness fault invalidating the arm on that instance.

---

## 4. Targets, linear algebra, descent

**Targets (B8).** Scalars a_t are i.i.d. uniform on [1,N−1] from the frozen stream `targets/b/i`; R_t=a_tP by windowed scalar multiplication on the shared backend, charged to "target generation". All arms consume the identical sequence. The incremental walk R_{t+1}=R_t+P is demoted to an optional, separately reported collector, with Poisson used only heuristically there.

**Rows.** A verified relation (t,c) gives Σc_iℓ_i ≡ a_t (mod N); H rows carry coefficient 3, T rows determine a log directly. [pcc:unverified]

**Rank and certificate (B7).** r := rank_{F_N}(A) of the matrix of group-law-verified rows, by dense Gauss–Jordan mod N (u128 accumulators for b≤48; n≤4096). The **common gate** is r=n **and** independent verification ℓ_i·P=P_i for all i. Certificate: the pivot row set Π (n row ids, all collected within the timed window) and ℓ; replay re-eliminates A_Π, checks invertibility, and re-verifies ℓ. If r<n, collection continues (time counted). The number of verified coordinates is reported but is not a rank. [pcc:unverified]

**Descent.** Random c, R=Q+cP until PDP₃(R)≠∅; ℓ_Q=Σc_iℓ_i−c; verify ℓ_Q·P=Q. Rho's ℓ_Q is verified identically. [pcc:unverified]

---

## 5. Frozen instances, seeds, holdouts, ladders

- **Seeds.** Master M (32 bytes, published). key=`blake3::derive_key("experiment-seeds/v2/"‖ctx, M)`; nonce = first 12 bytes of blake3(key‖"nonce"); randomness = ChaCha20(key,nonce). Contexts: `curve/b/i`, `logs/b/i`, `targets/b/i`, `rho/walk/b/i/thread`, `planted/b/i`, `dev/…`, `holdout/v2/…`.
- **Primes.** Maurer-style provable p; N by BSGS point counting for b≤48; Lucas–Pratt certificates for p and N from stored factorizations. Component benchmarks at L∈{2,4} need only p.
- **Files.** `instances/v2/<b>/<i>.cbor` (p, A, B, N, certificates, P, commitment blake3(ℓ), n-grid); digests in `MANIFEST`; ℓ revealed only in replay certificates.
- **Dev set** 8 instances/rung for tuning; **holdout** 16/rung. The holdout context string's hash is published before freeze; the string is revealed after freezing the commit hash, Lean build hash, and this document's BLAKE3. Holdouts run once; any post-freeze change spawns `holdout/v3`.
- **n-grid** {8,12,16,24,32,48,64,96,128,192,256,384,512,768,1024,1536,2048,4096}; secondary analysis at n=256.
- **Component ladder.** L∈{1,2,4} (b≈62,126,254); suffix lengths {2⁶,2⁸,2¹⁰,2¹²}; cache regimes L2/L3/DRAM forced by padding.
- **End-to-end ladder.** b∈{24,28,32,36,40,44,48}; **toy oracle rungs** b∈{16,18,20}.

---

## 6. Measurement protocol

**Cost items**, each absolute and as a fraction of end-to-end: (1) cold setup (curve, factor base, pair table, {x(3P_i)} table) from process start after an LLC flush; (2) probe (target generation, target-table build, pair/triple tests, witness recovery); (3) memory (VmHWM and analytic bytes); (4) LA including certification; (5) descent. Deterministic `Ops` counts (M,S,A,I,E,Ld) accompany every timing and must reproduce Table 1 exactly on synthetic streams.

**Hardware.** One x86-64 host (AVX2 required; IFMA optional appendix) and one aarch64 host, reported separately, never pooled. Fixed frequency, pinned cores, `-C target-cpu=native` with CPU model recorded, plus a portable build. rdtsc and perf_event (cycles, instructions, LLC misses). Component runs: 30 repetitions, Latin-square interleaving, `black_box` on inputs/outputs. End-to-end: all arms at the same thread count (physical cores); single-thread runs at b∈{24,28}.

**Censoring.** B(b)=max(30 min, 100×median dev-set rho time at b) per (arm,instance); exceedances right-censored as T≥B. Rho always completes. Slopes fit only on rungs with ≥12/16 completions per arm; censored comparisons use paired Gehan–Wilcoxon with censored pairs scored for the completing arm; both-censored pairs are ties and the rung is undecidable for that pair.

**Statistics.** Paired log-ratios per instance (end-to-end) or repetition (component); BCa bootstrap 95% CIs (10⁴ resamples); Holm across limb sizes; Kaplan–Meier per arm per rung; Tobit regression for censored slopes.

---

## 7. Controls and gates

**Natural controls (B8).** T is fixed independently of observed relations and is never the adaptive rank-stopping time; a separate prefixed target sample is used for this control. For each instance and class, first compute an injectivity/multiplicity certificate. If every class-c coefficient vector has a distinct image and at most one relation per target, then q_c=m_c/(N−1) and the incidence count over the fixed T i.i.d. uniform nonzero targets is exactly Binomial(T,q_c), tested two-sided at α=0.01 after Holm where the expectation is ≥5. Otherwise compute q_c=|{Σ_i c_iP_i:c in class c}|/(N−1) for target incidence, or report only the i.i.d. multiplicities/per-target mean and the Poisson approximation without calling a binomial test exact. Relation sets of A0, A1, A2-aff, A2-proj, A3 must be byte-identical per target. D-class yield must be >0 where its expectation is ≥5 and identical across arms.

**Planted controls (B1, B2).** 64 planted targets per instance: 24 G (R=ε₁P_a+ε₂P_b+ε₃P_c), 16 D (R=2εP_a+δP_c), 8 H (R=±3P_a), 16 T (R=±P_k; these also exercise coincident target entries, the 2R=±P_i±P_j G-vectors, and case (iv) on every diagonal pair). Recall must be 100% for every arm; planted targets are excluded from timing. **Unit tests (B2–B4, B9):** diagonal projective entry, ⊥ skipping on both sides, multimap key collision with multiple hits, cancellation/all-equal canonicalization, root-label sign against the group law.

**Toy exhaustive oracle (B1).** For b∈{16,18,20}, n≤2⁸: enumerate all 8C(n,3)+8n(n−1)+8n raw combinations with the reference law, canonicalize to coefficient vectors, and require set equality with every arm for 200 targets per instance. This is the completeness gate for singular classes, including coincident targets, diagonal doubling, and multimap collisions.

**Soundness.** Every emitted relation passes independent verification; every certified log passes ℓ_i·P=P_i; the pivot set Π is invertible. One failure invalidates the arm on that instance and halts the holdout.

**Decision gates** (r=cost_X/cost_Y, 95% BCa CI):

| Gate | Component | End-to-end (time to r=n + verification + descent) |
|---|---|---|
| Support | CI_upper(r)≤0.5 at every L | CI_upper(r)≤0.67 at every uncensored rung |
| Kill | CI_lower(r)≥0.9 at any L | CI_lower(r)≥0.95 at ≥2 rungs |
| Equivalence | CI⊂[1/1.1,1.1] | CI⊂[1/1.15,1.15] |
| Else | Inconclusive | Inconclusive |

Pre-registered comparisons: A2-aff vs A1; A2-proj vs A1; A3 vs A2-aff; min(IC arms) vs A4; A0 vs A1 (sanity). Component gates additionally require byte-identical outputs and use cycles plus raw counts, never M-eq.

---

## 8. Claim taxonomy and predictions

**Taxonomy (mechanical).** **C** component outcomes with identical outputs; **E** holdout time to the common gate plus descent; **D** dominated mechanism: C passes but (a) the hosting phase is <10% of E for the best arm at every rung, or (b) the arm is ≥10× slower than another arm at every rung (CI_lower≥10); **S** scores S1 cycles/triple per (arm,L,n,cache regime), S2 cycles/pair for A3, S3 end-to-end T, S4 deterministic counts, S5 peak memory, S6 fitted log T–log N slopes, all with CIs and no adjectives; **N** scoped negative for any Kill/Equivalence, stated with the scope string {prime field, m=3, prime N, b∈ladder, n∈grid, hardware H}, no extrapolation.

**Predictions.**

| Quantity | Prediction |
|---|---|
| S1 cycles/triple L=1 / L=4: A0 | 150–220 / 900–1300 [pcc:unverified] |
| A1 at floor | 35–50 / 170–260 [pcc:unverified] |
| A2-proj | 20–30 / 90–130 [pcc:unverified] |
| A2-aff in-cache | 2–6 / 4–12 [pcc:unverified] |
| S2 A3 cycles/pair | 10–30, cache-regime dependent [pcc:unverified] |
| C: A2-aff vs A1 | Support, r≈0.05–0.15 [pcc:unverified] |
| C: A2-proj vs A1 | Support at L=4 (r≈0.5–0.6); Inconclusive at L=1 [pcc:unverified] |
| Optimal n at b=32 | A1≈48–96; A2-aff≈24–48; A3≈256–2048 [pcc:unverified] |
| E at b=32, 8 threads | A4≈5–20 ms; A3≈1–5 s; A2-aff≈3–15 s; A1≈1–3 min; A0≈5–20 min [pcc:unverified] |
| E: A3 vs A2-aff | r≈0.2–0.8; D(b) not met [pcc:unverified] |
| E: min(IC) vs A4 | r≥10³ at b=32, growing ≈√N/30 ⇒ D(b) met; scoped negative for IC [pcc:unverified] |
| S6 slopes | A4 0.50±0.03; IC arms 1.00±0.07 at per-arm-optimal n [pcc:unverified] |
| Censoring | A0 from b≥36; A1 from b≥40; A2/A3 from b≥44–48; A4 never [pcc:unverified] |
| Natural D yield | ≈3 per instance (μ_D·T→3), Binomial-consistent, identical across arms [pcc:unverified] |
| Natural H/T yield | ≈1.5/n per instance, typically 0 [pcc:unverified] |
| Target generation share of A3 probe time | 5–30%, decreasing in n [pcc:unverified] |

Expected headline: a **component** win for A2-aff over quotient-Horner at floor, a genuine **E** contest between A2-aff and A3, and a **scoped negative** for every IC arm against same-target rho. Classification is determined by the gates, not by this table.

---

## 9. Replay certificates

Each (instance,arm) run emits canonical CBOR: instance digest; commit, build flags, CPU model; seed contexts; n and variant; relation list (target index, class, coefficient vector); pivot set Π; certified logs; ℓ_Q; rho collision witness (two (a,b) pairs with equal points); LA transcript digest; per-phase timings and `Ops` counts; censoring flag; `prev` digest (hash-chained per rung). `replay` [pcc:unverified]: (1) re-derive the instance and check the manifest digest; (2) verify every relation and log with the independent implementation; (3) re-eliminate A_Π and check invertibility; (4) re-run deterministic PDP₃ on 10% of targets and check the set digest; (5) check the rho witness; (6) print PASS with the certificate's BLAKE3.

---

## 10. Lean 4 obligations (no `sorry`, before holdout reveal; statement hashes recorded)

- **L1** S₃ vanishing: affine P₁+P₂+P₃=O under Mathlib's `WeierstrassCurve.Affine` addition (char≠2,3) ⇒ S₃(x₁,x₂,x₃)=0.
- **L2** Disc_X S₃=16f(x₁)f(x₂). Corollary under **x₁≠x₂, y₁y₂≠0**: the roots are exactly ρ_s=x(P₁+sP₂)=(−a₁−4s·y₁y₂)/(2a₂). For x₁=x₂: a₂=0, a₁=−4f(x₁), the unique affine root is x(2P₁)=−a₀/a₁=λ₁²−2x₁ (the second root is at infinity).
- **L3** Res of two quadratics = R_f; (ii) R_f=b₂·R_lin(a,b); (iii) R_f=a₂·R_lin(b,a); (iv) R_f≡0 and, **given a₁b₁≠0**, common root ⇔ a₁b₀=a₀b₁.
- **L4** X·(a₁b₂−a₂b₁)=a₂b₀−a₀b₂ for any common root; R_f=0 ∧ D=0 ∧ a₂b₂≠0 ⇒ a∝b.
- **L5** Equal x ⇒ equal or negated points; the σ rule and c=(σt,σts,−t) give ΣcP=R.
- **L6** Verifier affine formulas, rho Jacobian formulas (X/Z²,Y/Z³), and all table formulas (generic, diagonal doubling, coincident τ, projective (a₀:−a₁)) agree with Mathlib's law.
- **L7** Sentinel: canonical forms lie in [0,p), so ⊥=p equals no field element; canonical equality ⇔ field equality.
- **L8** Canonical classification over `Fin n`: every raw (multiset, signs) canonicalizes to exactly one G/D/H/T vector; cardinalities as in §0; the four streams visit each class cell exactly once.
- **L9** In scope with a₂b₂≠0: R_f=0 ∧ D=0 ⇒ {x₃,x_R}={x₁,x₂} (odd order, distinct abscissae); hence D≠0 for every in-stream zero.
- **L10** Lucas–Pratt primality of every frozen p and N via Mathlib's Lucas criterion.
- **L11** In-cell uniqueness: at most one (s,t) matches per (pair,k) (§2).

Runtime checks: Montgomery arithmetic vs `num-bigint` on 10⁷ inputs per L; A0 fuzzing; toy oracle.

---

## 11. Staged implementation and feasibility gate (B9)

- **Stage 0 — oracle.** Relabel the existing `u64 % p` module as `oracle_u64` (toy rungs and A0 fuzz only); add canonicalization to coefficient vectors; add tests mirroring B1–B4 (±3P_i, cancellations, all-equal, diagonal doubling, coincident targets, multimap collision, root-label sign); keep its exact-root fallback on resultant zeros. [pcc:unverified]
- **Stage 1 — backend.** `Fp<const L>` Montgomery CIOS for L∈{1,2,4}; batched inversion; canonical equality; cross-check vs `num-bigint`.
- **Stage 2 — arms.** Root tables with singular entries (§2), four streams (§3), A0, A1 (true S₄ quartic plus D-pair quadratic quotient, 28M+3S / 9M+2S setups replacing the 36M naive construction), A2-aff, A2-proj, A3 multimap; `Ops` counters for M,S,A,I,E,Ld separately.
- **Stage 3 — LA.** Dense elimination mod N, pivot-set certificate, descent, independent verifier module.
- **Stage 4 — rho.** A4 on the shared backend.
- **Stage 5 — Lean.** L1–L11.
- **Stage 6 — dev tuning.** n per arm and rung, variants, thread counts; floor rule; the independent speed-up attempt.
- **Stage 7 — freeze and holdout.** Publish hashes, reveal `holdout/v2`, run once, publish certificates.

**Pre-freeze feasibility gate (all required):** toy-oracle set equality on all toy instances; 100% planted recall; fuzz pass; `Ops` counts reproducing Table 1 exactly on synthetic streams; byte-identical outputs across all IC arms on the dev set; A1 floor rule satisfied or the "implemented baseline" label applied; Lean build with no `sorry`. Failure of any item blocks the holdout reveal.
