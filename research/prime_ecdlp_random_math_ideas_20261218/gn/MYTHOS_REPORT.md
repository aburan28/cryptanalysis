# Prime-field ECDLP × General Topology (math.GN) — Revision 2, bounded output

**Plan.** Knowledge/SOTA map (short) → three idea cards (C-1 inverse-limit access theorem; C-2 convolution-mixing/spectral-flatness audit; C-3 Zariski-dichotomy obstruction with circle-quotient reformulation) → ranked table → sources and post-cutoff verification queries. No PCC claim is made. All predictions are [pcc:unverified] until executed.

**Knowledge cutoff.** My training data ends in early 2025; nothing after 2025-01 is asserted. Assessment date is 2026-12-17; verification queries are listed at the end.

---

## 0. State-of-the-art map (honest topological reading)

| Topological notion | Exact finite-instance incarnation for E/F_p, r \| #E(F_p) | Status |
|---|---|---|
| Inverse limit, pro-p | Ẽ(Z/p^k) → E(F_p) reduction tower; formal group Ê(pZ/p^k) as kernel | Smart/Satoh–Araki/Semaev 1998–99: solved in poly time iff #E(F_p)=p; otherwise decoupled (C-1) |
| Inverse limit, ℓ-adic | Tate module T_r(E) = lim E[r^k]; level k needs F_{p^{n_k}} | Access cost grows like r^k (C-1, rigorous via LTE + Weil pairing) |
| Direct limit | E(F̄_p) = ∪ E(F_{p^n}); r-rank jumps from 1 to 2 exactly at n ≥ ord_r(p) | MOV/Frey–Rück; Balasubramanian–Koblitz: ord_r(p) is huge generically |
| Quotient/orbit | E/Aut, Frobenius orbits, torsion-translation orbits in Semaev systems | Rho √|Aut| speedup; FGHR 2014 symmetries (constant factors) |
| Product topology | {0,…,B−1}^n digit presentations; F^m in Semaev decompositions | Atlas records: digits, decomposition audits |
| Archimedean quotient R/pZ | "x in interval" = open arc pulled back along the discontinuous section F_p→[0,p) | Coppersmith small-roots record; C-3 proves this is the *only* escape from the Zariski obstruction |
| Convergence of measures | μ_F^{*m} → Haar on E(F_p); rate = spectral gap of F | C-2: rigorous only for |F| ≳ √p (Weil barrier = rho barrier) |
| Adelic | Q^× ≅ ⊕_ℓ Z (smoothness) vs. E(Q) finitely generated | Why no smoothness basis for E; Xedni failure (JKSST 2000) |

Net honest assessment: general topology mostly yields **rigorous obstructions with exact exception lists** and **executable audits** that locate where heuristics are provable. None of the three cards claims an end-to-end speedup over Θ(√r). [pcc:unverified]

---

## C-1. Completion-access theorem: p-adic decoupling and ℓ-adic / direct-limit access floors

**1. Object.** Three towers attached to the instance (E/F_p, P, Q=kP, r prime, r | N := #E(F_p), r ≠ p):
- Π_p: the projective system (Ẽ(Z/p^k), ρ_k)_{k≥1}, Ẽ a fixed Weierstrass lift y²=x³+ax+b with a,b ∈ [0,p), ρ_k reduction mod p^k; K_k := ker(Ẽ(Z/p^k)→E(F_p)) ≅ Ê(pZ/p^kZ), |K_k| = p^{k−1}.
- Π_r: E[r^k] ⊂ E(F_{p^{n_k}}) with n_k minimal.
- Ind_n: E(F_p) ⊂ E(F_{p^n}) with the r-primary part E(F_{p^n})[r^∞].

The invariant is the *level-access cost* c(level) and the *extension class* of 0→K_k→Ẽ(Z/p^k)→E(F_p)→0.

**2. Construction.**

Canonical section (p ∤ N):
```
sec_k(P):                               # P=(x0,y0) ∈ E(F_p) affine
  L ← Hensel-lift of (x0,y0) to Ẽ(Z/p^k)   # lift y by Newton on y^2 − (x^3+ax+b), x0 fixed
  T ← N·L                                # lies in K_k (reduces to N·P = O)
  u ← N^{-1} mod p^{k-1}                 # exists since p ∤ N; exp(K_k) | p^{k-1}
  return L − u·T                         # unique lift of P of order dividing N
```
Theorem A (decoupling). If p ∤ N then sec_k is a group homomorphism, Ẽ(Z/p^k) = sec_k(E(F_p)) ⊕ K_k canonically, the extension class in H²(E(F_p),K_k) is zero, and every function of lifted data (coordinates of any lift, the "carry" cocycle δ(P,P′)=L(P)+L(P′)−L(P+P′) ∈ K_k, canonical-lift/Serre–Tate data at level k) is a poly(k log p)-time function of F_p-coordinates. Proof: coprime-order abelian extension splits (Schur–Zassenhaus, abelian case); δ = ∂f with f(P) := L(P)−sec_k(P) computable; uniqueness of the order-N lift.
Consequence: ECDLP in E(F_p)[r] ≤_p ECDLP in Ẽ(Z/p^k)[r] ≤_p ECDLP in E(F_p)[r] with overhead O(log N + k log p) ring operations per point. Exception (exact): p | N. Then no section exists and P ↦ p·L(P) ∈ K_2 ≅ F_p is a well-defined homomorphism (Smart/Semaev), which is the *only* way Π_p carries DLP information. (For p=2 use K_k with 4Z_2 in the formal-log step; irrelevant for crypto sizes.)

Theorem B (ℓ-adic floor). n_k ≥ ord_{r^k}(p) = ord_r(p)·r^{max(0,k−1−v)}, v := v_r(p^{ord_r(p)}−1)−1 (lifting-the-exponent). Proof: Weil pairing e_{r^k} is surjective onto μ_{r^k}, so μ_{r^k} ⊂ F_{p^{n_k}}, i.e. r^k | p^{n_k}−1. Hence the field at level k has size ≥ p^{r^{k−1−v}}: exponential in r^k.

Theorem C (direct-limit floor). E(F_{p^n})[r] = E(F_p)[r] (rank 1) for all n < ord_r(p), since det(π|E[r]) = p forces p^n ≡ 1 (mod r) once π^n = 1 on E[r]. Below the embedding degree the ind-system is constant on the r-part.

Target entry: Q enters only as (x_Q,y_Q) → L(Q) → sec_k(Q). Any scalar produced by any route is checked by Q = kP in E(F_p).

**3. Prior-art boundary.** Smart 1999, Satoh–Araki 1998, Semaev 1998 (anomalous case); Satoh's canonical lifts (point counting, not DLP); Xedni (Q-lifts, not group-compatible, covered by atlas "Xedni"). This card advances the atlas records "generic-oracle bounds" and "PKM/APS towers" by (i) stating the completion no-go with its *exact* exception set {p | N}, (ii) giving level-cost floors with explicit LTE exponents. No duplicate: the atlas has no inverse-limit access theorem.

**4. Hypothesis / null.** H1: for p ∤ N, every Π_p-, Π_r-, or Ind-based algorithm has an F_p-only equivalent within polynomial overhead unless it pays c(level) ≥ p^{r^{k−1−v}} (ℓ-adic) or p^{ord_r(p)} (direct limit). Null N1: some lift-derived quantity is not poly-time computable from F_p coordinates yet correlates with k. What changes my mind: a non-split extension for p ∤ N (impossible by coprimality — so only p | N), or a tower of fields of subexponential degree containing E[r^k] (contradicts μ_{r^k} ⊂ F_{p^{n_k}}). Type: **rigorous lower bound in the completion/re-encoding model**.

**5. Charged cost.** Setup: lift a,b — O(1). Per-point section: O(log N + k log p) additions in Ẽ(Z/p^k), each O(k² log² p) bit-ops schoolbook; memory O(k log p) per point. Online √r cost unchanged; no stage improves. Matched rho: Θ(√r) E(F_p) ops. Best IC baseline (Semaev+Coppersmith) unaffected. Stage ratio: none; the card is a floor. [pcc:unverified]

**6. Smallest experiment (Rust).** Frozen inputs: 20 random non-anomalous curves per p ∈ {2^20+7, 2^31−1} (seed 0xC1A0), k ∈ {2,3}; one positive-control anomalous toy curve (#E = p, found by search over p < 2^16). Tests: (a) sec_k homomorphism on 10^5 random pairs (gate: 100% pass; any failure = implementation bug, since Theorem A is proven); (b) δ = ∂f identity; (c) mutual information between f(Q) ∈ K_k and k over 10^4 (P,k): expected 0 bits ± sampling noise (null baseline: random labels); (d) anomalous control: p·L(Q)/p·L(P) recovers k (gate: 100%); (e) tabulate ord_{r^k}(p) for 10^3 (p,r) pairs vs. LTE formula (gate: exact equality). Kill: none for the theorem; the *card* is killed if (c) shows MI > 3σ above null for p ∤ N (would indicate a bug or a counterexample to Theorem A). Cap: 2 CPU-h, 1 GB. Artifacts: `c1_sections.csv`, `c1_lte.csv`, seeds, curve list.

**7. Lean 4 plan.** (i) Abstract decoupling: for finite abelian G with subgroup K of p-power order and gcd(|G/K|,p)=1, the unique complement is {g : |G/K|·g = 0}; Mathlib has coprime complements (`exists_right_complement'_of_coprime`) — state computability as a definitional equality of `sec`. (ii) |K_k| = p^{k−1}: Hensel lifting of smooth affine points (Mathlib `hensels_lemma` for ℤ_p; adapt to ℤ/p^k). (iii) LTE: Mathlib has an LTE lemma for `a^n − b^n` (name to verify, e.g. `Int.emultiplicity_pow_sub_pow`). **Hardest missing lemma:** group law on Ẽ(ℤ/p^k) (projective points over a local ring; Mathlib's `WeierstrassCurve.Affine.Point` group law is over fields) and Weil-pairing surjectivity for Theorem B (absent from Mathlib). Hypotheses preserved: p ∤ N, p > 2, r ≠ p.

---

## C-2. Convolution-mixing audit: spectral profile of coordinate-definable factor bases and the Weil barrier

**1. Object.** For G = E(F_p) (or its r-part), Ĝ its characters, and a factor base F ⊂ G define the *spectral profile* σ_F(χ) := Σ_{P∈F} χ(P) and *spectral gap* Λ(F) := max_{χ≠1}|σ_F(χ)|. The m-fold convolution μ_F^{*m} of the uniform measure on F converges to Haar measure at rate Λ/|F|; the representation counts r_m(R) := #{(P_1,…,P_m) ∈ F^m : ΣP_i = R} are its exact finite form.

**2. Construction.** Exact identities (Fourier inversion, Parseval):
- r_m(R) = |G|^{-1} Σ_χ σ_F(χ)^m \bar χ(R); mean over R is |F|^m/|G| exactly.
- |r_m(R) − |F|^m/|G|| ≤ Λ^{m−2}·|F| for every R.
- Σ_R (r_m(R) − |F|^m/|G|)² = |G|^{-1} Σ_{χ≠1}|σ_F(χ)|^{2m} ≤ Λ^{2m−2}·|F|.

Rigorous input for coordinate-definable F_A := {P : x(P) ∈ A}, A ⊂ F_p: completing with additive characters, σ_{F_A}(χ) = p^{-1} Σ_a \hat 1_A(a) T_χ(a), T_χ(a) := Σ_{P≠O} e_p(a·x(P)) χ(P). Hypothesis W (Weil-type mixed bound): |T_χ(a)| ≤ c√p for a ≠ 0, χ ≠ 1, c absolute (Bombieri 1966 for χ=1; twisted form used by Kohel–Shparlinski 2000; exact constant to verify). Then
- general A: Λ(F_A) ≤ 1 + c√(p|A|) (Cauchy–Schwarz on Σ_a|\hat 1_A(a)|);
- interval A = I, |I| = H: Λ(F_I) ≤ 1 + c√p(1+log p).

Regime theorem (under W): typical-R concentration of r_m (Chebyshev) requires |F|^{2m−1} ≫ Λ^{2m−2}p, i.e. |F| ≫ √p·polylog(p) for interval bases, for every m ≥ 2. Below √p the spectral method is vacuous: the sparse regime |F| = p^{1/m} used by index calculus is exactly where decomposition statistics are *unprovable by harmonic analysis*, and also exactly where IC linear algebra (|F|² ≥ p) already exceeds rho. "Weil barrier = rho barrier."

Pipeline role: this is an audit of the relation-search stage; the IC pipeline is unchanged (R_j = a_jP + b_jQ; Q enters by coordinates; the final k is checked by Q = kP). Characters of G are computed in toy instances via a full log table.

**3. Prior-art boundary.** Kohel–Shparlinski 2000 and Lange–Shparlinski 2005 bound sums over *subgroups* and random walks; the Fourier identities are standard. New here: (a) the exact second-moment formula for decomposition counts as the 2m-th power sum of the spectrum, (b) the regime statement tying provable mixing to |F| ≳ √p, (c) the open *short-interval* question below. Advances atlas "decomposition-probability audits" (empirical) with an exact spectral decomposition of the variance.

**4. Hypothesis / null.** H2 (Burgess-type analogue) [pcc:unverified]: for intervals with H ≥ p^{1/4+ε}, Λ(F_I) ≤ H^{1−δ(ε)} — i.e. interval bases are "spectrally flat" even in the sparse regime, so r_m(R) is Poisson-like with mean H^m/|G| and no target coset is enriched. Null N2: Λ(F_I) ≈ H for some χ (a "spike": the x-interval correlates with a log-interval). N2 true would be a structural leak: targets R with χ(R) aligned to the spike would decompose with inflated probability — a quotient-orbit effect exploitable only if the spike's χ is identifiable cheaply. What changes my mind: measured Λ(F_I)/H not decaying with H for H ∈ [p^{1/4}, p^{1/2}].

**5. Charged cost.** Audit (setup, toy only): full log table O(|G|) group ops + O(|G| log |G|) FFT over cyclic G; memory O(|G|). Not part of any attack; no online cost. Comparison: matched rho Θ(√r); Semaev+Coppersmith IC unchanged. Type: **rigorous (dense regime) + heuristic audit (sparse regime)**; no speedup claimed. [pcc:unverified]

**6. Smallest experiment (Rust).** Frozen inputs: 10 curves with prime N for p ∈ {2^16+1, 2^20+7, 2^24+43} (seed 0xC2A0); generator g; log table via BSGS; factor bases: intervals I = [0,H) with H = ⌊p^{θ}⌋, θ ∈ {1/4, 1/3, 1/2, 2/3}; controls: (i) 50 random subsets of G of size H (null: Λ ≈ √(H log|G|)), (ii) adversarial "log-intervals" {g, 2g, …, Hg} (known spike Λ ≈ H), (iii) dilates c·I. Measurements: Λ(F)/H, full |σ_F(χ)| histogram, exact r_3, r_4 second moments vs. formula and vs. Poisson(H^m/|G|) (χ² on counts). Support gate: identities (exact) must hold to rounding; interval Λ must lie between random-null and the bound 1+c√p log p with c ≤ 4 (else the mixed-sum hypothesis W needs a different constant). Kill for H2: Λ(F_I)/H ≥ 0.1 at θ = 1/2 on ≥ 3 of 10 curves. Cap: 6 CPU-h, 4 GB. Artifacts: `c2_spectra.parquet`, `c2_moments.csv`, seeds.

**7. Lean 4 plan.** Fourier inversion and Parseval on finite abelian groups exist in Mathlib (`ZMod` DFT / `AddChar`); the three exact identities are formalizable now with hypotheses "G finite abelian, F ⊆ G". Regime theorem: formalize conditionally on Hypothesis W as an explicit assumption. **Hardest missing lemma:** the Weil-type mixed bound |T_χ(a)| ≤ c√p (Riemann hypothesis for curves twisted by Artin–Schreier and isogeny characters) — far from Mathlib. Exceptions preserved: χ ≠ 1, a ≠ 0, O excluded from x-sums.

---

## C-3. Zariski-dichotomy obstruction to sparse relation families, with the circle-quotient reformulation of interval bases

**1. Object.** The Zariski topology on E over F̄_p restricted to E(F_p): its F_p-closed subsets V(F_p) are cofinite-or-tiny. Invariant: the *definition degree* deg(F) := min{d : F = {P : g(P)=0 on E}, deg g ≤ d} and the *parametrization degree* par(F) := min{e : F = φ(S), φ ∈ F_p(x) ∘ (x-coordinate), deg φ ≤ e, S ⊆ F_p}. Topological reformulation: an interval base F_I is the pullback of an open arc of the circle R/pZ along the *discontinuous* section F_p → [0,p) ⊂ R; digit bases are pullbacks of open boxes in the product topology on {0,…,B−1}^n. Neither is F_p-Zariski-constructible of intermediate size.

**2. Construction (theorems with exact finite meaning).**
- (D1) Closed dichotomy: if V ⊂ E is closed, F_p-defined, V ≠ E, then |V(F_p)| ≤ 3·deg g for any defining plane curve g (Bézout: cubic ∩ degree-d curve ≤ 3d points); if V = E then V(F_p) = E(F_p). Constructible F from ≤ t closed sets of degree ≤ d: |F| ≤ 3td or |E(F_p) \ F| ≤ 3td.
- (D2) Univariate degree bound: any g ∈ F_p[x] vanishing exactly on x(F) has deg g ≥ |x(F)| ≥ |F|/2.
- (D3) Parametrization bound: a degree-e rational map has fibers of size ≤ e, so |φ(S)| ≥ |S|/e; an intermediate-size base x(F) with |x(F)| = p^{1/m} parametrized by S = F_p needs e ≥ p^{1−1/m}; multiplicative-subgroup bases {u^d} are the extreme case (e = d).
- Cost consequence (model: relation search by resultant/elimination with membership encoded as g_i(x_i)=0, Semaev S_{m+1} of degree 2^{m−1} per variable): the elimination chain produces univariate polynomials of degree ≥ |F|^{m−1}·2^{O(m)}, i.e. per-trial cost ≥ |F|^{m−1} — no better than enumerating m−1 factor-base points and testing the m-th. Total relation collection ≥ |F|·(m!·p/|F|^m)·|F|^{m−1} = m!·p for any m. Hence **F_p-algebraic relation search is Ω(p) in this model, strictly worse than rho's √p**; the only escape is a non-F_p topology (archimedean: Coppersmith; product/digits), which is precisely what the atlas records do.

Pipeline role: factor-base construction and relation search; Q enters as coordinates of R_j = a_jP + b_jQ; recovered k checked by Q = kP.

**3. Prior-art boundary.** Folklore that prime-field Semaev needs Coppersmith (Semaev 2004; Petit–Kosters–Messeng 2016; Galbraith–Gaudry 2016 survey). New: the three exact bounds (D1–D3) as a *necessary* degree blow-up for every F_p-definable intermediate-size base, the derived Ω(p) model bound, and the identification of interval/digit bases as pullbacks of open sets in R/pZ and product spaces — i.e. a proof that prime-field IC is forced through a non-Zariski topology. Advances atlas "Coppersmith small roots" and "digit presentations" (explains their necessity) and "naive Semaev" (why it is Ω(p) over F_p alone).

**4. Hypothesis / null.** H3: every relation-search solver whose only non-group inputs are F_p-polynomial membership conditions of a base of size p^{1/m} costs ≥ p^{1−o(1)} per p^{1/m} relations. Null N3: a Gröbner/F4-type solver exploits structure in degree-|F| membership polynomials (e.g. g(x) = x^{|F|}−1 for subgroup bases, or sparse g) to run in |F|^{o(m−1)} per trial. What changes my mind: an F_p-definable base with par(F) ≪ p^{1−1/m} (contradicts D3), or empirical sub-enumeration scaling in the experiment below. Type: **rigorous (D1–D3) + model-restricted lower bound (cost)**.

**5. Charged cost.** Setup: membership polynomial of degree |F|: O(|F| log |F|) to build; memory O(|F| log p). Relation search in-model: ≥ |F|^{m−1} field ops per trial, success probability ≈ |F|^m/(m!p); linear algebra O(|F|^2) (Wiedemann, weight m); descent: same per-trial cost per target. Matched rho: Θ(√r) ≈ p^{1/2}. Best IC baseline (Coppersmith route): Petit–Kosters–Messeng report no advantage over rho for prime fields; this card explains the structural reason. Stage ratio: none claimed.

**6. Smallest experiment (Rust).** Frozen inputs: 5 curves per p ∈ {2^16+1, 2^20+7} (seed 0xC3A0), m ∈ {2,3}, interval bases H ∈ {2^4, 2^6, 2^8, 2^10}, membership g_I(x) = ∏_{t∈I}(x−t). Solver A (in-model): subresultant elimination of S_{m+1} against g_I, then root finding (degree ≤ 2^{m−1}H per step); Solver B (control): direct enumeration of (m−1)-tuples; Solver C (control): Coppersmith/LLL lattice with the same I (existing route); adversarial null: random bases of size H with g_rand. Measure field-op counts vs. H; fit exponent α in cost ∝ H^α. Support gate: Solver A relation yield equals B's on identical inputs. Kill for the model bound: α ≤ (m−1)−0.3 for Solver A over the H range on ≥ 3 curves, or Solver C beating B by a factor growing with H (that would be the Coppersmith record's territory, not a kill of D1–D3). Cap: 8 CPU-h, 2 GB. Artifacts: `c3_scaling.csv`, solver logs, seeds.

**7. Lean 4 plan.** (D2) is immediate from `Polynomial.card_roots'`; (D3) from fiber counting of a polynomial map (`Polynomial.card_roots'` applied to φ − c). (D1) needs Bézout for plane curves — absent from Mathlib; a weaker formalizable route: project F to x-coordinates and bound by the resultant Res_y(g, y²−x³−ax−b) of degree ≤ 3·deg g (Mathlib has `Polynomial.resultant` only partially; verify). The cost consequence is stated as a model definition (resultant-chain solver) plus a degree lemma; no claim about arbitrary solvers is formalized. **Hardest missing lemma:** Bézout/resultant degree bound on E. Exceptions preserved: F_p-definability (existential quantifiers over F_p allowed only via D3), O excluded.

---

## Ranked table (expected information gained per unit cost)

| Rank | Card | Type | Cost (toy) | Information gained | Why |
|---|---|---|---|---|---|
| 1 | C-2 spectral audit | rigorous + audit | 6 CPU-h | High: decides H2 (short-interval flatness) empirically; exact variance formula replaces heuristic audits | Only card with a genuinely open quantitative question at the IC scale |
| 2 | C-3 Zariski dichotomy | rigorous + model bound | 8 CPU-h | Medium: confirms/refutes in-model Ω(p); explains necessity of Coppersmith/digit routes | Cheap Lean targets (D2, D3) |
| 3 | C-1 completion access | rigorous floor | 2 CPU-h | Low–medium: closes p-adic/ℓ-adic/direct-limit routes with exact exceptions; experiment is a correctness check | Theorem content known in spirit; value is the exact exception list and Lean form |

All three are non-speedups; no end-to-end ratio versus Θ(√r) is claimed. [pcc:unverified]

---

## Sources checked (stable citations where known)

- Semaev, I., "Summation polynomials and the discrete logarithm problem on elliptic curves", IACR ePrint 2004/031.
- Gaudry, P., "Index calculus for abelian varieties of small dimension and the elliptic curve discrete logarithm problem", J. Symb. Comput. 44 (2009) 1690–1702.
- Diem, C., "On the discrete logarithm problem in elliptic curves", Compositio Math. 147 (2011) 75–104.
- Smart, N., "The discrete logarithm problem on elliptic curves of trace one", J. Cryptology 12 (1999) 193–196; Satoh, T., Araki, K., Comment. Math. Univ. St. Pauli 47 (1998) 81–92; Semaev, I., Math. Comp. 67 (1998) 353–356.
- Silverman, J., "The xedni calculus and the ECDLP", Des. Codes Cryptogr. 20 (2000) 5–40; Jacobson, Koblitz, Silverman, Stein, Teske, "Analysis of the xedni calculus attack", DCC 20 (2000) 41–64.
- Shoup, V., "Lower bounds for discrete logarithms and related problems", EUROCRYPT 1997, LNCS 1233.
- Kohel, D., Shparlinski, I., "On exponential sums and group generators for elliptic curves over finite fields", ANTS-IV 2000, LNCS 1838, 395–404 [constant in mixed bound: verify].
- Lange, T., Shparlinski, I., "Certain exponential sums and random walks on elliptic curves", Canad. J. Math. 57 (2005) 338–350.
- Bombieri, E., "On exponential sums in finite fields", Amer. J. Math. 88 (1966) 71–105.
- Balasubramanian, R., Koblitz, N., J. Cryptology 11 (1998) 141–145.
- Faugère, Gaudry, Huot, Renault, "Using symmetries in the index calculus for elliptic curves discrete logarithm", J. Cryptology 27 (2014) 595–635.
- Petit, C., Kosters, M., Messeng, A., "Algebraic approaches for the ECDLP over prime fields", PKC 2016, LNCS 9615.
- Galbraith, S., Gaudry, P., "Recent progress on the ECDLP", Des. Codes Cryptogr. 78 (2016) 51–72.
- Silverman, J., *The Arithmetic of Elliptic Curves*, GTM 106, Ch. IV (formal groups), VII (reduction, E_1 filtration).

**Post-cutoff verification queries (run before relying on any card):**
1. "elliptic curve character sum short interval x-coordinate Burgess bound" (2025–2026) — would settle H2 theoretically.
2. "summation polynomial prime field Coppersmith index calculus 2025 OR 2026 arXiv" — new Coppersmith-route results change C-3's baseline column.
3. "anomalous OR p-adic lift ECDLP generalization non-anomalous 2025" — any claimed Π_p attack would have to violate Theorem A; check for errors or an exception outside {p | N}.
4. "Kohel Shparlinski exponential sum elliptic curve twisted character constant" — pin the constant c in Hypothesis W.
5. "Mathlib WeierstrassCurve group law commutative ring OR local ring" and "Mathlib lifting the exponent lemma name" — for the C-1 Lean plan.
6. "Mathlib Polynomial.resultant degree bound Bezout plane curves" — for the C-3 Lean plan.

Status: no new PCC claim; all unexecuted predictions in C-1(c), C-2(H2), C-3(H3) are [pcc:unverified]; bounded failures in the experiments are not impossibility proofs outside the stated models.
