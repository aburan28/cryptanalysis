# FA-track report (Revision 2, bounded): functional-analytic mechanisms for prime-field ECDLP

**Plan.** Three ideas, each an exact finite-dimensional statement whose only deep input is one Lang–Weil/Deligne-type mixed character-sum bound (isolated as a single named hypothesis): **FA-1** an exact additive-energy / Cayley-spectral certificate for coordinate-defined factor bases (audit + rigorous large-|F| theorem + certified-IC floor); **FA-2** a field-side/group-side spectral uncertainty principle on E(F_p) (rigorous barrier for sparse-harmonic, kernel-spectral and compressed-sensing attacks); **FA-3** the moment/Hankel correspondence between Krylov methods on the Cayley walk operator and decomposition counts (in-model floor for "spectral relation extraction"). Honest summary: in this category FA delivers rigorous barriers and exact audits, not speedups; the only "positive-surprise" doors are the explicit kill/keep criteria below. [pcc:unverified]

**Provenance.** Knowledge cutoff: early 2025. Assessment date 2026-12-17; no post-cutoff literature is cited or assumed. No new PCC claim. All unexecuted predictions are **[pcc:unverified]**. Toy/synthetic instances only.

**Conventions.** p > 3 prime, E/F_p : y² = x³ + ax + b, G = E(F_p) of prime order r (cofactor 1; cofactor > 1 is a listed exception), base point P, target Q = [ℓ]P. Group characters χ_k(R) = e(k·log_P R / r), e(z) = exp(2πiz). Field-side modes e_{a,b}(R) = e((a·x(R) + b·y(R))/p) for R ≠ O, e_{a,b}(O) := 0. Group-side transform f̂(χ) = Σ_R f(R)χ̄(R); Parseval Σ_χ |f̂(χ)|² = r‖f‖². Costs in F_p multiplications (M); affine addition with Montgomery-batched inversion ≈ 5–6 M. Matched rho baseline: ≈ √(πr/2) ≈ 1.25√r additions (≈ 0.89√r with negation map), O(1) memory with distinguished points.

**Hypothesis W (mixed Weil bound).** For (a,b,k) ≠ (0,0,0): |Σ_{R≠O} χ_k(R)·e_{a,b}(R)| ≤ 4√p (3√p if b = 0). Derivation sketch: the Lang torsor Frob−id : E → E makes χ_k the trace function of a lisse rank-1 sheaf L_χ; tensoring with the Artin–Schreier sheaf of f = ax+by (pole of order 3 at O when b ≠ 0, order 2 when b = 0) gives a geometrically nontrivial wild sheaf on E∖{O} with χ_c = −1 − Swan_O ∈ {−4, −3}; Deligne Weil II bounds the sum by h¹_c·√p. Elementary alternatives: Kohel–Shparlinski (2000), Lange–Shparlinski (2005). **Constants [pcc:unverified] pending the verification query below; every theorem is stated "modulo W".**

## 0. State-of-the-art map (math.FA ∩ prime-field ECDLP)

- **Character sums on E(F_p).** Kohel–Shparlinski 2000 (sums of additive characters of rational functions over subgroups/generators), Lange–Shparlinski 2005 (random walks on curves), Banks–Friedlander–Garaev–Shparlinski 2006 (double sums). These give equidistribution of coordinates of multiples; nobody (to my knowledge) packages the *joint* field/group harmonic structure as an attack-model barrier (FA-2) or as an exact second-moment audit of IC decomposition probability (FA-1). [pcc:unverified]
- **Spectral/mixing analysis of generic algorithms.** Kim–Montenegro–Tetali 2007 and Kim–Montenegro–Peres–Tetali 2010 (rho collision time via spectral gap of r-adding walks), Montenegro–Tetali 2009 (kangaroo). FA here *explains* the √r constant; it does not lower it.
- **Index calculus.** Semaev 2004 (summation polynomials), Gaudry 2009, Diem 2011 (extension fields); prime-field algebraic routes Petit–Kosters–Messeng 2016 (PKM), Amadori–Pintore–Sala 2018 (APS); Coppersmith small roots. Known floor: with a *free* m-decomposition oracle and Wiedemann linear algebra, cost = max(r/|F|^{m−1}, |F|²·m) ⇒ r^{2/(m+1)}·…; m = 2 never beats rho, m = 3 ties, m ≥ 4 would win — the oracle cost is the whole game.
- **Lower bounds.** Shoup 1997 generic model Ω(√r). Uncertainty principles: Donoho–Stark 1989 (single group), Tao 2005 (Z/p). The two-sided (field × group) principle on a curve appears to be new; novelty check is an open query.
- **Gap this report fills.** Exact, executable FA objects per stage (factor base → FA-1; decomposition/relation extraction → FA-3; whole "harmonic-model" attack class → FA-2), with the Weil input isolated for Lean.

---

## 1. FA-1 — Exact additive-energy / Cayley-spectral certificate for coordinate factor bases

**Object.** Factor base F = {R ∈ G∖{O} : x(R) ∈ I}, I ⊂ F_p an interval of length H (|F| ≈ H). Representation function N_m(Q) = #{(R_1,…,R_m) ∈ F^m : ΣR_i = Q}; Cayley walk operator (M_F f)(R) = |F|^{-1}Σ_{S∈F} f(R−S) on ℓ²(G) with eigenpairs (χ, λ_χ = 1̂_F(χ)/|F|); 2m-energy E_m(F) = Σ_Q N_m(Q)²; decomposable-target count D_m(F) = #{Q : N_m(Q) > 0}; uniformity Λ(F) = max_{χ≠1}|1̂_F(χ)|.

**Exact identities (finite, no hypothesis).** (i) Σ_Q N_m(Q) = |F|^m. (ii) N_m(Q) = r^{-1}Σ_χ 1̂_F(χ)^m χ(Q). (iii) E_m(F) = r^{-1}Σ_χ |1̂_F(χ)|^{2m}. (iv) D_m ≥ |F|^{2m}/E_m (Cauchy–Schwarz). (v) For m ≥ 2: |N_m(Q) − |F|^m/r| ≤ Λ^{m−2}|F| (Parseval). **Modulo W:** (vi) Λ(F) ≤ 3√p(2 + log p) + 1, by completing 1_I with Σ_{a≠0}|1̂_I(a)| ≤ p(2 + log p).

**Consequences.** Certified uniform decomposability (every Q decomposes, by (v)+(vi)) needs |F|^{m−1} > rΛ^{m−2}, i.e. |F| ≳ p^{1/2 + 1/(2(m−1))}·polylog; linear algebra then costs ≥ |F|² ≫ √r. So *Weil-certifiable* factor bases are exactly those too large to beat rho ("certified-IC floor"). Below that regime the exact certificate is (iii)/(iv): the heuristic decomposition probability |F|^m/(m!·r) is the truth iff E_m ≈ m!|F|^m + |F|^{2m}/r (random-like energy). [pcc:unverified]

**Construction / pseudocode.**
```
setup:   F ← {(x,±y): x∈I, x³+ax+b a square}         // H sqrt, memory H
audit_m: for each m-subset/tuple of F (m∈{2,3}):      // |F|^m additions (batched)
             S ← R_1+…+R_m; push (x(S),y(S))
         sort; multiplicities n_S → E_m = Σ n_S², D_m = #{S}
         report ρ_m := E_m / (m!|F|^m + |F|^{2m}/r), D_m vs |F|^{2m}/E_m
target:  Q enters only via coordinates (x(Q),y(Q)) in Q−R_1−…−R_{m−1} ∈ F tests;
         a decomposition + IC logs gives ℓ = Σ log R_i mod r; accept iff [ℓ]P == Q.
```

**Prior-art boundary.** Additive energy/Fourier uniformity are textbook (Tao–Vu); the elliptic mixed sums are Kohel–Shparlinski. New here: the exact functional ρ_m as a *certificate* for the "decomposition-probability audit" atlas record (replaces sampled frequencies by an exact second moment with the tight CS lower bound (iv)), plus the certified-IC floor tying the Weil-regime threshold to the rho baseline. Distinct from naive Semaev (no polynomial solving), from PKM/APS (no algebraic system), from generic-oracle bounds (coordinate-aware).

**Hypothesis H1 / Null H0.** H1: for interval F, ρ_m(F) = 1 + O(|F|^{−1/2}) and D_m = |F|^{2m}/E_m·(1 + o(1)); coordinate factor bases are energy-random (no exploitable additive structure, no hidden deficit) [pcc:unverified]. H0: ρ_m(interval) differs from ρ_m(random-matched) by ≥ 5σ systematically. Mind-changer: a reproducible deficit ρ_m < 1 − 5σ (more distinct decompositions than random) would be a genuine positive lead; a surplus kills structure-exploiting factor-base design permanently.

**Charged cost model.** Audit: |F|^m additions (≈ 5M each) + sort, memory |F|^m; setup-only. At IC scale |F| = r^{1/(m+1)} this is r^{m/(m+1)} ≥ √r, so it is a research instrument, not a production stage. Online cost: none. End-to-end: no speedup claimed; classification = **rigorous bound + exact constant-factor audit**. Rho comparison: audit cost already exceeds 1.25√r for m ≥ 2 at scale; its value is information, not ops. [pcc:unverified]

**Smallest discriminating experiment (Rust crate `fa1-energy`).** Frozen: seed 20261217; p = nextprime(2^k + 977·s), k ∈ {16,18,20}, s = 0..33 (≈100 curves); a = 1, b scanned upward until #E prime by naive O(p) counting; I = [1,H], H ∈ {⌊r^{1/3}⌋, ⌊r^{1/2}⌋, ⌊r^{0.6}⌋}; m ∈ {2,3}. Controls: C1 random-matched F′ (|F′| = |F| random scalars, logs known); C2 adversarial F″ = {[j]P : 1 ≤ j ≤ |F|} (group AP, E_2 ≈ (2/3)|F|³, ρ_2 ≈ |F|/3); C3 shifted interval I + c. Support gate: all 100 curves × 3 H × 2 m complete. Kill (for "structured factor-base selection" hopes): |mean ρ_m(interval) − mean ρ_m(C1)| < 2σ everywhere. Keep: ≥ 10% instances with ρ_m(interval) < 1 − 5σ. Cap: 2 CPU-h, 4 GB. Artifacts: per-instance JSON (p,a,b,r,H,E_m,D_m,N_m histogram, ρ_m), seeds, commit hash, control tables.

**Lean 4 plan.** Model G as `ZMod r`-indexed finite type with `AddChar (ZMod r) ℂ`; prove (i)–(v) from character orthogonality and `inner_mul_le_norm_mul_norm` (Cauchy–Schwarz); (vi) from `W` stated as an explicit axiom `weil_mixed : ∀ a b k, …`. Exceptions carried as hypotheses: p > 3, r prime, cofactor 1, y = 0 points, O excluded. Hardest missing lemma: `weil_mixed` (Deligne Weil II / Bombieri–Stepanov; not in Mathlib). [pcc:unverified]

---

## 2. FA-2 — Field/group spectral uncertainty principle on E(F_p)

**Object.** Coupling constants c(a,b;k) = ⟨χ_k, e_{a,b}⟩ = Σ_{R≠O} χ_k(R)e(−(a x(R)+b y(R))/p). Two harmonic structures on the same finite set: the 2-D Fourier basis of F_p² (functions on the curve viewed as supported on F_p²) and the group characters of G. W says they are **maximally incoherent**: |c| ≤ 4√p while ‖χ_k‖ = ‖e_{a,b}‖|_{curve} ≈ √r.

**Theorem (modulo W; exact finite algebra otherwise).** Let g : G∖{O} → ℂ be mean-zero, viewed as a function on F_p² supported on the curve, with 2-D Fourier support S, |S| = K. Then for every χ ≠ 1:
|ĝ(χ)| = |p^{−2}Σ_{s∈S} ĝ(s)⟨e_s,χ⟩| ≤ 4√p·p^{−2}·√K·‖ĝ‖_{ℓ²(F_p²)} = 4√(K/p)·‖g‖₂.
With Σ_{χ≠1}|ĝ(χ)|² = r‖g‖₂², the number T of group characters carrying a fraction θ of ĝ's mass satisfies
**(UP) K·T ≥ θ·p·r/16.**
Corollaries. (A′) A single group character χ_k has K ≥ p r/16 ≈ p²/16, i.e. occupies ≥ 1/16 of *all* field modes: the elliptic discrete-log functional is Fourier-incompressible over F_p. (A) On-curve sparse surrogate: for any K-term model φ = Σ_{s∈S}c_s e_s with K ≤ √p/8, Gershgorin on the Gram matrix (diagonal r−1, off-diagonal ≤ 4√p by W with k = 0) gives ‖φ‖² ≥ ½(r−1)‖c‖², hence cos²∠(χ_k, φ) ≤ 32pK/(r−1)² ≈ 32K/r ≤ 4/√p. (A″) [conjecture, pcc:unverified] on-curve restricted isometry: λ_min(Gram_S) ≥ r/2 for all |S| ≤ r/64, which would extend (A) to K ≤ r/64. The same machinery with multiplicative characters and rational functions of degree ≤ d gives constants O(d).

**Construction (verification pipeline; the theorem itself is the mechanism).**
```
logs  ← BSGS table of G (toy only)                       // √r memory, √r ops
for k in K_sample:  g_k(x,y) ← χ_k(R) on curve points, 0 elsewhere
   for b in B:  h_b(x) ← Σ_{y} g_k(x,y) e(−by/p);  ĉ(·,b;k) ← FFT_p(h_b) (Bluestein)
   record max|c|/√p, histogram
Gram test: for S of size K (random / adversarial): λ_min(Gram_S), ‖Π_S χ_k‖²/(r−1)
Q enters only via (x(Q),y(Q)) as one row of the table; every sampled log ℓ is
re-checked by [ℓ]P == Q before use.
```

**Prior-art boundary.** Donoho–Stark/Tao uncertainty principles concern one group; W-type sums are Kohel–Shparlinski/Lange–Shparlinski. The coupling of *two* harmonic structures through the curve, and its reading as a lower bound for a non-generic (coordinate-aware) attack model, is the advance over the atlas "generic-oracle bounds" record: the adversary sees coordinates, is restricted only to sparse harmonic representations, and is still provably blind.

**Hypothesis H2 / Null H0.** H2: (UP) holds with constant 16 on every prime-order curve, including CM/anomalous/low-embedding-degree curves (the known weaknesses MOV/Smart are not harmonic-sparse), and (A″) holds for random S [pcc:unverified]. H0: some structured S (e.g. frequency intervals {(a,0): a ∈ [1,K]}, lines {(ja,jb)}) with |S| ≤ r/64 has ‖Π_S χ_k‖²/(r−1) ≥ 64K/r. Mind-changer: a verified H0 instance is a *positive* lead (structured-dictionary leakage beyond Weil); a verified max|c| > 4√p + 1 retracts the constant.

**Charged cost model.** Attack class covered: fit/evaluate a K-sparse field-side surrogate of the log functional (compressed sensing, kernel-PCA with low-mode coordinate kernels, harmonic regression). Barrier: correlation ρ needs K ≥ ρ²r/32 (A, (A″)-conditional for large K), and even unconditional (A′) says exact representation needs K ≥ p r/16 > r. Writing/evaluating the model costs ≥ K field ops > 1.25√r for ρ > 6r^{−1/4}; memory ≥ K. Verification cost: p log p per (k,b). Classification = **rigorous lower bound** (in-model; unconditional part (A′) and (UP)).

**Smallest discriminating experiment (crate `fa2-uncertainty`).** Frozen: seed 20261217; p ∈ {4093, 8191, 16381}; 20 prime-order curves (a = 1, b scan); 32 random k; B = {0} ∪ 255 random b (full (a,b) grid at p = 4093). Controls: random-bijection null (replace log_P by a random permutation of Z/r — expected max ≈ 4.4√p, so the Weil constant is *below* random extremes: a sharp discriminator); Gram sets S random vs adversarial, K ∈ {16, 64, 256, ⌊r/64⌋}. Support gate: all 20 curves × 32 k complete; Gram tests ≥ 200 sets per class. Kill: any |c| > 4√p + 1 (retract W constant) **or** (A″) violated by random S (retract conjecture). Keep/positive: adversarial S violating 64K/r. Cap: 1 CPU-h, 2 GB. Artifacts: spectra maxima, histograms, Gram minima, seeds, commit hash.

**Lean 4 plan.** Curve as `Finset (ZMod p × ZMod p)`; `W` as hypothesis; (UP) is Cauchy–Schwarz + Parseval on `ZMod p × ZMod p` and on `AddChar (ZMod r) ℂ` (both finite, elementary); (A) via a Gershgorin lemma for Hermitian matrices (`Matrix.PosDef` route or direct quadratic-form bound). Exceptions: O's coordinates, b = 0 constant 3, mean-zero assumption, r prime so χ_k ≠ 1 for k ≠ 0. Hardest missing lemma: `W` itself; second hardest: (A″) (no proof route known — treat as an open conjecture, not formalized).

---

## 3. FA-3 — Moment/Hankel correspondence: Krylov spectral extraction = decomposition counting

**Object.** Moments μ_t(Q) := ⟨M_F^t δ_O, δ_Q⟩ = N_t(Q)/|F|^t (exact: M_F^tδ_O(R) = N_t(R)/|F|^t). Spectral identity N_t(Q) = (|F|^t/r)Σ_k λ_k^t e(kℓ/r), λ_k = |F|^{−1}Σ_{S∈F} e(−k log S/r). Hankel matrices 𝓗_T(Q) = [μ_{i+j}(Q)]_{0≤i,j<T}; Lanczos on (M_F, δ_O) computes the Jacobi matrix of the target-independent spectral measure ν = r^{−1}Σ_k δ_{λ_k}, whose moments are *relation counts* N_t(O)/|F|^t; the target-dependent data are the mixed moments μ_t(Q) = *decomposition counts*. Filter functional: Φ_ε(F) := min{deg q : q(λ_{k*}) = 1, |q(λ_j)| ≤ ε ∀j ≠ k*} over the best-isolated node k*.

**Exact statements.** (1) Any eigenvector of any translation-invariant operator on ℓ²(G) with simple eigenvalue is a scalar multiple of some χ_k; hence an "eigenvector oracle" (values at O, P, Q) yields k from χ_k(P), then ℓ from χ_k(Q)^{1/k}: 3 evaluations + check [ℓ]P == Q. Spectral oracles are DLP-equivalent, not DLP-helpful. (2) rank 𝓗_T(Q) = min(T, r′), r′ = #{distinct λ_k with nonzero residue}; generically r′ = r (symmetry λ_{−k} = λ̄_k; F = −F ⇒ λ real) [pcc:unverified that r′ = r typically]. (3) Residue extraction: with nodes unknown Prony needs ≥ 2r′ moments; with nodes known (they require log F = the IC output) a degree-d filter q gives e(k*ℓ/r)·(1 ± ε√r/…) from moments t ≤ d, and d ≥ Φ_ε(F) ≳ c·√(spread/gap)·log(1/ε) by Chebyshev/Remez extremality; with r nodes in an interval of width ≤ 2Λ/|F|, typical gap ≈ Λ/(|F|r) ⇒ Φ_ε ≳ c√r [pcc:unverified sharpness]. (4) Moment cost (in the enumeration/DP or Monte-Carlo model): computing μ_t(Q) to the needed absolute accuracy ≈ 1/r costs ≥ |F|·min(|F|^{t−1}, r) exactly, or ≥ r·t samples by Monte-Carlo (μ_t ≈ 1/r once |F|^t ≳ r). Hence the spectral-extraction route costs ≥ Φ_ε·r·|F| ≳ r^{3/2}|F|, and even a miraculously isolated node (Φ_ε = O(log r)) leaves ≥ r·|F|·log r.

**Pseudocode (toy verification).**
```
spectrum: λ_k for all k via FFT of 1_F in log coordinates (r log r; toy logs)
stats:    spread, min gap, best-isolated gap g*, Φ_ε by LP over degrees 2^j
moments:  N_t(Q) for t ≤ T via sumset DP (r·|F| per step)      // Q via coordinates
extract:  ê ← Σ_{t≤d} q_t μ_t(Q); ℓ̂ ← arg(ê)·r/(2π k*); accept iff [ℓ̂]P == Q
```

**Prior-art boundary.** Lanczos/Wiedemann appear in IC only as *linear-algebra solvers*; Cayley-graph spectral gaps appear in rho analysis (KMT 2007). The identification "Krylov data of the walk operator ≡ relation/decomposition count sequence" and the resulting Chebyshev-filter floor are not in the atlas; this advances the "decomposition-probability audit" record (depth-t counts as spectral moments) and gives the generic-oracle record a concrete, non-generic negative result for spectral methods.

**Hypothesis H3 / Null H0.** H3: Φ_ε(F) = Θ(√r) for interval F and random-matched F; recovery of ℓ fails for T ≤ r/8 moments unless the filter degree is reached; no node isolation beyond random-matrix-like gaps [pcc:unverified]. H0: coordinate factor bases produce anomalously isolated nodes (Φ_ε ≤ C log r) — if additionally depth-t counts could be obtained below r ops, the floor would break. Mind-changer: observed Φ_ε = O(log r) on interval F but not on random-matched F.

**Charged cost model.** In-model floor ≥ Φ_ε·r·|F| ops and ≥ r memory (dense Krylov vectors), vs rho 1.25√r / O(1). Verification experiment: r log r + T·r·|F| ops, memory r. Classification = **rigorous lower bound in an explicit moment-oracle model** (not a generic-model theorem); the equivalence (1) is unconditional.

**Smallest discriminating experiment (crate `fa3-moments`).** Frozen: seed 20261217; p ∈ {4093, 16381}; 10 prime-order curves each; |F| ∈ {⌊r^{1/3}⌋, ⌊r^{1/2}⌋}; ε = 0.1; T ∈ {2⌈√r⌉, ⌊r/8⌋, ⌊r/2⌋, 2r}; 8 random targets Q per curve. Controls: random-matched F′ (same size, random logs); adversarial AP F″ = {[j]P} (Dirichlet-kernel spectrum: structured, large gaps — expected to *reduce* Φ_ε and thus to check the filter machinery works when structure exists). Support gate: ≥ 20 curves, ≥ 160 targets. Kill (of the hope encoded in H0): Φ_ε(interval)/Φ_ε(random-matched) ∈ [0.5, 2] on all instances and no ℓ recovered with T < Φ_ε. Keep: Φ_ε(interval) ≤ C log r with C ≤ 4 on ≥ 10% of instances. Cap: 2 CPU-h, 4 GB. Artifacts: spectra, gap statistics, Φ_ε tables, recovery success/failure logs, seeds.

**Lean 4 plan.** (1) is pure finite linear algebra over `ZMod r`-indexed functions: eigenvectors of commuting translation operators are characters (`Module.End` eigenspace + character orthogonality); the moment identity by induction on t; Hankel rank via Vandermonde factorization (`Matrix.vandermonde` in Mathlib); the Chebyshev floor via a Markov-brothers/Remez inequality (missing in Mathlib — state as hypothesis). Exceptions: F = −F symmetry, repeated λ_k, k* with gcd(k*, r) = 1 (automatic, r prime). Hardest missing lemma: Remez-type extremality for discrete node sets (and r′ = r genericity, which is a conjecture, not a lemma).

---

## 4. Self-rejected candidates (not padded)

- *Compressed sensing of the IC kernel vector*: the log vector is dense; no sparsity. Rejected.
- *p-adic/formal-group operator equations (Newton–Kantorovich on E_1(Q_p))*: the lift ambiguity in the kernel of reduction kills the scalar unless r = p (Smart); FA adds nothing. Rejected.
- *Kernel-PCA/kernel regression with coordinate kernels*: killed by FA-2 (flat group-side spectrum).
- *Fourier-batched m = 2 descent across many targets*: even a free m = 2 oracle leaves cost ≥ max(r/|F|, |F|²) ≥ r^{2/3}. Rejected end-to-end.
- *Spectral tuning of r-adding walks*: ≤ 1/(2s) constant-factor headroom, already understood (Teske; KMPT). Not a new mechanism.

## 5. Ranked table (expected information per unit cost)

| Rank | ID | Type | Expected information | Cost (toy) | Why |
|---|---|---|---|---|---|
| 1 | FA-2 | rigorous barrier + conjecture (A″) | High: closes a whole attack class; adversarial Gram test can open a lead | 1 CPU-h | sharp Weil-vs-random discriminator; cheap |
| 2 | FA-1 | rigorous bound + exact audit | Medium: converts sampled audits to exact second moments; certified-IC floor | 2 CPU-h | exact, cheap, closes the audit record |
| 3 | FA-3 | in-model floor + equivalence | Low–medium: expected to confirm floor; H0 surprise unlikely | 2 CPU-h | useful chiefly to kill spectral-extraction hopes rigorously |

## 6. Sources checked (stable where known)

- Kohel, D.; Shparlinski, I. "On exponential sums and group generators for elliptic curves over finite fields." ANTS-IV, LNCS 1838 (2000).
- Lange, T.; Shparlinski, I. "Certain exponential sums and random walks on elliptic curves." Canad. J. Math. 57 (2005).
- Banks, W.; Friedlander, J.; Garaev, M.; Shparlinski, I. "Double character sums over elliptic curves and finite fields." Pure Appl. Math. Q. 2 (2006).
- Deligne, P. "La conjecture de Weil II." Publ. Math. IHÉS 52 (1980). Bombieri, E. "On exponential sums in finite fields." Amer. J. Math. 88 (1966).
- Kim, J.H.; Montenegro, R.; Tetali, P. FOCS 2007; Kim, Montenegro, Peres, Tetali, Ann. Appl. Probab. 20 (2010); Montenegro, Tetali, STOC 2009.
- Teske, E. "On random walks for Pollard's rho method." Math. Comp. 70 (2001).
- Shoup, V. "Lower bounds for discrete logarithms and related problems." EUROCRYPT 1997, LNCS 1233.
- Semaev, I. IACR ePrint 2004/031; Gaudry, P. J. Symb. Comput. 44 (2009); Diem, C. Compos. Math. 147 (2011).
- Petit, C.; Kosters, M.; Messeng, A. PKC 2016, LNCS 9615; Amadori, A.; Pintore, F.; Sala, M. Finite Fields Appl. 51 (2018).
- Donoho, D.; Stark, P. SIAM J. Appl. Math. 49 (1989); Tao, T. Math. Res. Lett. 12 (2005).
- Tao, T.; Vu, V. *Additive Combinatorics*, CUP 2006. Davis, C.; Kahan, W. SIAM J. Numer. Anal. 7 (1970).
- Galbraith, S.; Gaudry, P. "Recent progress on the elliptic curve discrete logarithm problem." Des. Codes Cryptogr. 78 (2016).

## 7. Post-cutoff verification queries (exact strings)

1. `"mixed" character sum elliptic curve "group character" "additive character" bound constant Kohel Shparlinski 4√p`
2. `uncertainty principle elliptic curve finite field "additive characters" "characters of E(F_p)" Lang torsor 2025 OR 2026`
3. `additive energy factor base "index calculus" elliptic curve prime field decomposition probability 2025`
4. `restricted isometry Fourier dictionary points of algebraic curve finite field Gram matrix`
5. `Krylov OR Lanczos "Cayley graph" elliptic curve discrete logarithm spectral moments decomposition count`
6. `Mathlib "ZMod.dft" Parseval AddChar orthogonality status 2026`
7. `Remez inequality discrete node set polynomial filter lower bound degree gap Mathlib`

**Bottom line.** All three mechanisms are exact, executable, and Lean-amenable modulo one named Weil hypothesis; none claims a speedup. The only routes to a positive surprise are the explicit keep-criteria: energy deficit in FA-1, on-curve RIP failure for structured dictionaries in FA-2, and anomalous node isolation in FA-3 — each [pcc:unverified] until the frozen experiments run.
