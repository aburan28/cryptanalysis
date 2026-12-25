# Prime-field ECDLP × Differential Geometry — Revision 2 (bounded: 3 ideas)

**Plan.** (1) Cutoff + post-cutoff verification queries. (2) SOTA dictionary: DG notion ⇝ exact F_p counterpart ⇝ existing attack/record. (3) Three cards: **DG-1** arithmetic-jet/Witt lift transport (canonical torsion section + characteristic-class obstruction); **DG-2** moduli transport on X_1(r) (diamond-orbit formulation, toy success, genus barrier); **DG-3** projective-DG relation search (osculating/polar/jet divisors) with a rigorous Weil-equidistributed yield theorem. (4) Ranked table. (5) Sources. Candid summary up front: in this category the executable mechanisms are the known windows (anomalous p-adic log, pairings, automorphism classes); the new value is two sharp obstruction records and one rigorous yield theorem with cheap discriminating experiments.

**Knowledge cutoff:** ≈ early 2025. Assessment date 2026-12-17; nothing after the cutoff is asserted. Exact verification queries to run before acting: `"arithmetic jet space" OR "differential character" "discrete logarithm" elliptic 2025..2026`; `"Buium" delta-character ECDLP`; `"X_1(N)" "diamond operator" "discrete logarithm"`; `Kohel Shparlinski twisted character sum elliptic "uniform" decomposition 2025`; `"prime field" ECDLP "index calculus" survey 2025 2026`; `Mathlib WeierstrassCurve Point group law local ring 2025`.

---

## 1. State-of-the-art map (DG ⇝ exact finite-field object ⇝ known result)

| DG notion | Exact F_p / p-adic counterpart | Existing result / atlas record |
|---|---|---|
| Connection, parallel transport, Coleman integral | Formal-group logarithm log_Ê: E_1(Q_p) → pZ_p; Buium p-derivation δx = (φ(x)−x^p)/p, δ-characters ψ: E(Z_p^ur) → Z_p^ur | Anomalous attack (Semaev 1998; Satoh–Araki 1998; Smart 1999) — works iff #E(F_p) = p; Buium 1995 δ-characters (no crypto use known) |
| Holonomy of a line bundle with values in a circle group | Weil/Tate pairing e_r: E[r] × E[r] → μ_r ⊂ F_{p^e}^* | MOV 1993; Frey–Rück 1994 — works iff embedding degree e small |
| Jet bundles, Taylor expansions | E(F_p[t]/t^k) (Lie-algebra extensions), Witt vectors W_k(F_p) = Z/p^k, Hasse derivatives | Canonical lifts (Satoh 2000) — point counting only; closed for DLP by DG-1 below |
| Moving frames, cross-sections (Fels–Olver) | Canonical representatives under Aut(E) ⋉ E_tors | Automorphism-class rho (Wiener–Zuccherato 1998; Duursma–Gaudry–Morain 1999; negation map); symmetrized Semaev polynomials (FGHR 2014; FHJRV 2014) |
| Moduli, deformation, degeneration, singular fibres | X_1(r), diamond operators ⟨d⟩, Tate normal form, Néron models, Kodaira types, component groups | Sutherland 2012 models of X_1(N); isogeny/volcano transport (atlas); DG-2 below |
| Projective DG: Gauss map, dual curve, Hessian, osculating/polar conics | Intersection divisors E·D ∈ |3d·O|, Riemann–Roch spaces L(nO), Hasse-derivative contact conditions | Summation polynomials (Semaev 2004; Gaudry 2009; Diem 2011); Hessian-form arithmetic (Joye–Quisquater 2001; Bernstein et al. 2015); DG-3 below |
| Curvature/mixing (Ricci, spectral gap) | Random-walk collision analysis on Z/r | Teske 2001; Bernstein–Lange 2012; only constants; √r floor (Shoup 1997) |
| Riemannian optimization / geodesics | Lattice reduction (Coppersmith), addition chains | Coppersmith small-roots (atlas); no new reduction |

Two structural facts organize the whole category: (a) every "lift" DG transfer produces a group extension of E(F_p) by a p-group or Z_p-module, which splits (DG-1); (b) every "deformation/degeneration" transfer is a morphism into X_1(r), whose genus is quadratic in r (DG-2). The remaining DG transfers (projective divisor geometry) reduce to divisor-based relation search, whose yield is rigorously equidistributed above a √p·log p threshold (DG-3).

---

## 2. Idea cards

### DG-1 — Arithmetic-jet (Witt/dual-number/p-adic) lift transport: canonical torsion section and the characteristic-class obstruction

**Object.** Let A be any Artinian or complete local ring with residue field F_p and maximal ideal 𝔪 (A ∈ {Z/p^k, W_k(F_p), F_p[t]/t^k, O_K/𝔪^k for K/Q_p finite}); E_A any Weierstrass lift of E/F_p; ρ: E(A) → E(F_p) reduction (surjective by Hensel); K = Ê(𝔪) the formal-group kernel, a finite p-group (|K| = p^{k−1} for Z/p^k). N = #E(F_p), r | N prime, r ≠ p, gcd(N,p) = 1. New objects: the **canonical N'-torsion section** s: E(F_p) → E(A) and the **extension class** [E(A)] ∈ H²(E(F_p), K).

**Construction (CanonSec).** [pcc:unverified]
```
CanonSec(P=(x,y), A=Z/p^k):
  P~ ← Hensel lift: x~ = x (integer rep), y~ solves y~² = x~³+a x~+b mod p^k   // O(k) F_p ops
  R  ← [N]P~                          // ∈ K, since ρ(R) = [N]P = O
  u  ← N^{-1} mod p^k
  return s(P) := P~ − [u]R
```
Claims (proved in the Lean plan): [N]s(P) = R − [uN]R = O (uN ≡ 1 mod exp K); ρ(s(P)) = P; s is a homomorphism (s(P)+s(P')−s(P+P') ∈ K is killed by N, hence 0); s is the unique homomorphic section. Hence **E(A) = s(E(F_p)) ⊕ K**. Q enters only via (x_Q, y_Q) → s(Q); if Q = kP then s(Q) = [k]s(P) exactly in E(A). Any claimed k is checked by [k]P = Q over F_p (O(log r) ops).

**Theorem (no-information).** For every abelian group M with M[r] = 0 and every homomorphism f: E(A) → M, f∘s vanishes on ⟨P⟩; for arbitrary (non-canonical) lifts P̃, Q̃: f(Q̃) − k·f(P̃) ∈ f(K) and f(P̃) ∈ f(K), so the congruence constrains k vacuously. Proof: f(s(P)) has order dividing r. Instances covered: formal logarithm to pZ/p^k ≅ Z/p^{k−1} (Smart's window is exactly r = p, where K has r-torsion); Buium's order-1 and order-2 δ-characters ψ: E(R) → R, R = Z_p^ur (R[r] = 0); Coleman/abelian logarithms; Lie-algebra-valued jets E(F_p[t]/t^k) → F_p^{k−1}; Witt-coordinate functionals; ramified O_K (K pro-p). Multiplicative M = F_{p^j}^*: M[r] ≠ 0 iff r | p^j − 1 — this recovers MOV/Frey–Rück as the unique multiplicative window. The characteristic-class statement is sharper: H²(Z/r, M) = M/rM = 0 for every uniquely r-divisible M, so no non-split "arithmetic-jet" extension of ⟨P⟩ exists at all.

**Prior-art boundary.** Not an oracle bound (Shoup 1997): it is a structural classification of *all* lift-to-group-extension transfers (jets, Witt vectors, dual numbers, ramified base change, Buium δ-characters, Coleman integration), none of which is an atlas record. Xedni (subgroup lift to E(Q)) and PKM/APS towers are not group extensions of E(F_p) and are untouched. The anomalous attack appears as the unique additive exception, with the proof explaining why (K acquires r-torsion only when r = p).

**Hypothesis / null / mind-changer.** H1 (theorem): every homomorphic lift invariant is trivial on s(⟨P⟩). H0: some computable additive invariant of Z/p²-lifts correlates with k. H0 is refuted by proof; what would change my mind is a *non-homomorphic* but low-complexity functional g on E(Z/p²) with g(s(kP)) of provably low algebraic degree in k — the theorem is silent on these; the experiment includes linearity/quadraticity tests to document their absence on toy data [pcc:unverified beyond the tested range].

**Charged cost model (even though yield is zero).** Setup: Hensel lift O(k) M_p; two scalar multiplications in E(Z/p^k): ≈ 2·log₂N·12 multiplications in Z/p^k ≈ 24k²·log p M_p (schoolbook); memory O(k) words; online per target identical; verification O(log r) ops. Information yield: 0 bits for r ≠ p. Classification: **unconditional lower bound/obstruction**. Comparison to rho/IC: not applicable (route closed).

**Smallest discriminating experiment (Rust).** Inputs frozen: seed 20261217; p₀ = 65537 (anomalous control found by brute-force counting over random (a,b) until N = p₀), p₁ = 1048583, p₂ = 2³¹−1, random curves with prime N ≠ p (order by BSGS). Steps: (i) 10⁴ samples: verify [N]s(P) = O, ρ(s(P)) = P, s(P)+s(P') = s(P+P') in Z/p² and Z/p³ (gate: 100%); (ii) digit functional φ(P) := (−x/y of [N]P̃)/p ∈ F_p with the fixed lift rule; for 10⁴ random k test φ(kP) ≡ kφ(P) and quadratic variants φ(kP) ≡ αk² + βk; predicted pass rate 1/p on non-anomalous curves, 100% on the anomalous control (Smart); (iii) adversarial null: replace φ by a seeded random function — same 1/p. Kill: pass rate > 10/p on any non-anomalous curve ⇒ bug audit (theorem is unconditional). Resource cap: 1 CPU-minute, 10 MB. Artifacts: CSV of rates, curve parameters, code hash.

**Lean 4 plan.** Abstract statement in Mathlib terms: `π : G̃ →+ G` surjective, `K = π.ker`, `Fintype K`, `Fintype G`, `Nat.Coprime (card G) (card K)`; define `s P := P̃ − u • (N • P̃)`; prove section/hom/uniqueness and the corollary `∀ f : G̃ →+ M, (∀ x, r • x = 0 → x = 0) → f (s P) = 0` for `r ∣ card G`, `r.Coprime (card K)`. Alternative: `Subgroup.exists_right_complement'_of_coprime` (Schur–Zassenhaus, in Mathlib). ≈300 lines, no deep lemma. Hypotheses preserved explicitly: r ≠ p, gcd(N,p) = 1. **Hardest missing lemma:** the group law on `WeierstrassCurve.Point` over the local ring Z/p^k and the exact sequence 0 → Ê(𝔪) → E(A) → E(F_p) → 0 (Mathlib has the group law over fields only). [pcc:unverified]

### DG-2 — Moduli transport: ECDLP as the diamond-orbit problem on X_1(r)(F_p); toy mechanism and the genus barrier

**Object.** For prime r ≥ 5, p ∤ r, the modular curve X_1(r)/F_p (fine moduli of (E,P) with P of exact order r), the forgetful map X_1(r) → X_0(r), and the diamond operators ⟨d⟩: (E,P) ↦ (E,dP), d ∈ (Z/r)^*/±1, acting simply transitively on each fibre. **Correspondence:** for Q = kP, the points x = [(E,P)], y = [(E,Q)] ∈ X_1(r)(F_p) lie in one X_0(r)-fibre and y = ⟨k⟩x; the ECDLP is exactly "find d with ⟨d⟩x = y" (k ≡ ±d). Exact counterpart of the DG picture "deform (E,P) along the moduli space to a singular fibre": the section S of order r of the universal curve specialises at an I_n cusp into the Néron component group Z/n, where d·S specialises to d·(generator) — a trivial DLP.

**Toy construction (genus 0 and small genus).** [pcc:unverified]
```
TNF(E,P): move P to (0,0), tangent at P to y=0, normalise to E(b,c): y²+(1−c)xy−by = x³−bx²  // O(1) F_p ops
r=5: X_1(5) ≅ P¹ with c=b;  r=7: (b,c)=(t³−t², t²−t);  r=11,13: Sutherland (2012) models
DiamondSolve(E,P,Q): x←TNF(E,P), y←TNF(E,Q); enumerate ⟨d⟩x for d ∈ (Z/r)^*/±1 until = y; output ±d
Check: [d]P = Q or [−d]P = Q over F_p.
```
Q enters only through its coordinates (TNF of (E,Q)); recovered d is independently verified by scalar multiplication. For genus-0 r the diamond action is a Möbius map of order (r−1)/2 on P¹ (formula to be derived in the experiment, not asserted here) and the orbit search costs ≤ (r−1)/2 steps — never better than Pohlig–Hellman brute force for these tiny r. The toy's role is to validate the correspondence, not to compete.

**Barrier theorem (rigorous).** Let B/F_{p^j} be a smooth projective curve, 𝓔 → B an elliptic family with a section S of exact order r, and (𝓔_{b₀}, S(b₀)) ≅ (E,P).
(i) *Non-isotrivial:* the classifying morphism B → X_1(r) is non-constant, hence (Riemann–Hurwitz) g(B) ≥ g(X_1(r)) = (r−5)(r−7)/24 (r ≥ 7 prime; 0 for r = 5). By Castelnuovo's bound, any dense projective model of B has degree ≥ c√(g) ≈ r/√12 and Ω(r²) coefficients. Therefore any algorithm exploiting *global* geometry (cusp specialisation, automorphisms, Jacobian) must handle an object of size Ω(r²) ≫ √r.
(ii) *Isotrivial:* torsion sections of a constant family over F̄_p(B) are constant (a morphism B → E with image in the finite set E[r] is constant); a non-trivial twist by Aut(E) acts on ⟨P⟩ by −1 (generic j) so P does not extend to a rational section of the twist. Hence the only isotrivial family carrying P as an order-r section is constant on ⟨P⟩: no degenerate fibre meets the section, no transport.
(iii) *Formal/jet transport is impossible:* ⟨k⟩x ≠ x for k ≠ ±1 (distinct closed points), so no formal neighbourhood of x contains y — consistent with DG-1.

**Prior-art boundary.** Isogeny/volcano transport (atlas) moves along X_0-type correspondences; this record concerns X_1(r)-sections and degeneration, not in the atlas. Katz–Mazur/Diamond–Shurman supply the genus formula; the DLP reformulation and the barrier (i)–(iii) are the new content. The sparse-model loophole is stated explicitly: implicit models (ψ_r(0,0; b,c) = 0, membership testable in O(log r) group ops) exist but only support the model-free, circular computation.

**Hypothesis / null / mind-changer.** H2: every realisation of degeneration/moduli transport for ⟨P⟩ costs Ω(r²) (dense model) or is circular (model-free). Null H0: an explicit model of X_1(r) with poly(log r) description supporting cusp specialisation and the diamond action. Evidence for H0 — e.g., a sparse superelliptic-type model of X_1(r) with computable component-group specialisation — would change my mind [pcc:unverified; known explicit models grow ~r²].

**Charged cost.** Toy: TNF O(1) F_p ops (3–4 inversions), diamond step O(log r) group ops, orbit ≤ (r−1)/2 steps, verification O(log r); memory O(1). Barrier: computing a dense model Ω(r²) F_p-ops and Ω(r²) memory before any target work, versus matched rho Θ(√r) and O(1) memory — the route is dominated for every r > 1. Classification: **lower bound** (unconditional for the genus statement; conditional on dense models for the cost statement).

**Experiment (Rust).** Frozen: seed 20261217; p = 1048583; for r ∈ {5,7,11,13} sample 10³ curves with r | N (search over (a,b), order by BSGS), random k. Steps: (i) compute TNF(E,P), TNF(E,kP); verify both satisfy the X_1(r) model (c = b; the (t) parametrisation; Sutherland's r = 11, 13 equations); (ii) verify the diamond action matches the model automorphism for all d; (iii) DiamondSolve vs brute force (gate: 100% agreement); (iv) for r = 5,7 compute the specialisation of S and dS at the I_r cusp (b → 0 / t → cusp) and check the component index equals ±d mod r; (v) scaling: time and coefficient count to generate the TNF-division-polynomial model for r ∈ {11,13,17,19,23} by resultants; record the exponent. Controls: random pairs (E,P),(E',P') in different fibres (must have no d). Kill: any inconsistency in (i)–(iv), or model-size exponent < 1.5 in r (would signal sparse structure contradicting H2). Cap: 10 CPU-min, 512 MB. Artifacts: model files, orbit tables, timing CSV.

**Lean 4 plan.** Formalisable now: the diamond torsor structure model-free (pairs (E,P) up to iso as a type; (Z/r)^*/±1 acting freely and transitively on fibres) and lemma (ii)-core "a morphism from a connected scheme to a finite discrete subset is constant" via `ConnectedSpace` + `IsLocallyConstant`. Preserve hypotheses: r ≥ 5 prime, p ∤ r, exact order r, non-isotriviality. **Hardest missing lemma:** existence of X_1(r) as a fine moduli scheme over F_p with g(X_1(r)) = (r−5)(r−7)/24, and Riemann–Hurwitz g(B) ≥ g(C) — both require Riemann–Roch for curves, absent from Mathlib.

### DG-3 — Projective-DG relation search (Gauss map, polar/osculating conics, jet contact) and a rigorous Weil-equidistributed yield theorem

**Object.** E: y² = x³+ax+b ⊂ P², O the flex at infinity. Projective DG supplies relation devices: the Gauss map γ: P ↦ T_P E (dual curve E^∨ of degree 6, cusps at E[3]); the polar conic C_A of A ∈ P² (E ∩ C_A = the 6 contact points of tangents from A, summing to O); osculating conics (5P + R = O); and generally any plane curve D of degree d with E·D ∈ |3d·O|, including prescribed contact orders m_i (jet conditions, Hasse derivatives in F_p). **Exact counterpart:** f ∈ L(nO), n = 3d, div f = Σ m_iP_i − nO, with dim L(nO) = n; a contact profile Σ m_iP_i of degree n−1 on factor-base points determines f uniquely and one residual point R_f = −Σ m_iP_i.

**Construction (OsculationRelationSearch).**
```
Input: F = {P : x(P) ∈ I}, |I| = L; profile (m_1..m_j), Σ m_i = n−1; target handled identically with R_f := Q + Σ m_iP_i.
loop: sample P_i ∈ F; build f ∈ L(nO) via n−1 Hasse-derivative conditions (O(n³) F_p ops, or O(n²) by interpolation);
      compute R_f (residual root, O(n log n) ops); if R_f ∈ F record relation Σ m_iP_i + R_f = O.
Linear algebra over Z/r on the |F| × |F| sparse matrix; target descent: same trial with Q inserted; check [k]P = Q.
```
Q enters only via x(Q), y(Q) in the descent trial.

**Yield theorem (rigorous).** Let S_χ = Σ_{P∈F} χ(P) for χ a character of E(F_p). Completing the interval indicator with additive characters and applying the Kohel–Shparlinski twisted bound |Σ_{P∈E(F_p)} χ(P)ψ(a·x(P))| ≤ c₀√p (nontrivial (a,χ); constant to be verified [pcc:unverified constant]), one gets |S_χ| ≤ c√p·log p for χ ≠ 1, and |F| = L + O(√p log p). Orthogonality then gives, for any weights m_i and any target R, uniformly: [pcc:unverified]
#{(P_1..P_j) ∈ F^j : Σ m_iP_i = R} = |F|^j/N + E, |E| ≤ (c√p log p)^j.
Consequently, for |F| ≥ C√p·log p, the residual-smoothness probability of *every* profile — tangent, osculating, polar, dual-curve, generic — equals |F|/N·(1+o(1)): jet/contact structure cannot change the yield. With residual degree 1 the relation collection needs ≈ |F|·N/|F| = N trials, i.e. Θ(p) group operations, before linear algebra (≥ |F|² ≥ p log²p ops, memory ≥ p log p words); residual degree j ≥ 2 is worse by (|F|/N)^{j−1}. Below the threshold (|F| < √p) nothing is rigorous; batch-solving all trials at once is the Semaev/Coppersmith regime (atlas).

**Prior-art boundary.** Advances the atlas "decomposition-probability audits" record by (a) a *uniform-in-target* rigorous threshold, (b) coverage of all divisor/osculation/polar/jet enumeration devices in one statement, and (c) a matched interval-vs-random audit below threshold. Distinct from Semaev's algebraic decomposition (which is the batch version) and from sum–product results, which bound rather than compute the main term.

**Hypothesis / null / mind-changer.** H3: projective-DG relation search is rigorously ≥ Θ(p) above threshold and (heuristically) equal to the random-set null below it. Null H0 (the interesting one): interval factor bases show a reproducible excess of relations over random sets of equal size for |F| ≤ p^{0.5}, exploitable by some profile. A 10% excess at 5σ, stable over three curve seeds, would change my mind and reopen the audit record [pcc:unverified].

**Charged cost model.** Per trial: O(n³) + O(n log n) F_p ops; failed trials dominate: N/|F| per relation; total ≈ N·n³ + |F|²·n (Wiedemann) + descent N/|F| trials + verification O(log r). Memory |F|·n. Matched rho: ≈ 10√r F_p-mults, O(1) memory. Ratio ≥ p/√r·n³ ≫ 1 for all parameters above threshold. Classification: **asymptotic lower bound** (conditional on the Weil-type bound) for the divisor-based route; heuristic below threshold.

**Experiment (Rust).** Frozen: seed 20261217; p = 1048583; three curves with prime N; L ∈ {2⁸,…,2¹³} (threshold √p·log p ≈ 2^{13.8}); exact counts: (i) #{(P_1,P_2) ∈ F² : P_1+P_2 ∈ F} (predicted |F|³/N); (ii) tangent profile #{P ∈ F : −2P ∈ F}; (iii) osculating-conic profile #{P : −5P ∈ F}; (iv) polar-conic/5-prescribed profile over 10⁶ sampled 5-tuples. Controls: random F′ ⊂ E(F_p), |F′| = |F| (3 seeds); adversarial structured F″ = {P : x(P) ∈ g·I} (dilated interval). Metrics: observed/predicted with Poisson error. Support gate: all ratios within 3σ for L ≥ 2¹²; kill for a positive lead as above; otherwise record the null and the measured deviation curve. Cap: 30 CPU-min, 256 MB. Artifacts: count CSVs, seeds, curve parameters, code hash.

**Lean 4 plan.** Formalise the counting identity for finite abelian groups with `AddChar` orthogonality (in Mathlib): statement `(∀ χ ≠ 1, ‖S χ‖ ≤ B) → |count − |F|^j/N| ≤ B^j`; ≈200 lines. Hypotheses preserved: p ≥ 5, N prime ≠ p, interval indicator completion with the log p factor. **Hardest missing lemma:** the Kohel–Shparlinski/Bombieri bound (Weil's theorem/étale cohomology), kept as an explicit hypothesis.

---

## 3. Ranked table (expected information gained per unit cost)

| Rank | ID | Pipeline stage | Type | Expected gain | Cost | Status |
|---|---|---|---|---|---|---|
| 1 | DG-1 | lift/transport, group representation | unconditional obstruction | closes jets/Witt/dual-number/Buium/Coleman routes; explains anomalous + MOV as the only windows | 1 CPU-min; Lean ≈300 lines | ready |
| 2 | DG-3 | relation search, decomposition audit | rigorous yield bound + empirical audit below threshold | kills all projective-DG relation devices above √p·log p; produces interval-vs-random data | 30 CPU-min; Lean ≈200 lines + 1 axiom | ready |
| 3 | DG-2 | target descent via moduli | rigorous genus barrier + toy validation | closes degeneration/moduli transport; documents the sparse-model loophole | 10 CPU-min; Lean partial | ready |

Rejected in-category candidates (self-rejected, not padded): torsion-translation moving frames for rho (⟨P⟩ ∩ ⟨T⟩ = 0 ⇒ class size 1); Tate-curve transport over F_p((t)) (prime-to-p torsion of E_q over the base is μ_{gcd(r,p−1)} — MOV again); Ricci-curvature walk tuning (constants only, √r floor); Riemannian optimisation (no exact F_p reduction beyond Coppersmith/Hensel).

---

## 4. Sources checked (stable citations where known)

- Semaev, Math. Comp. 67 (1998) 353–356; Satoh–Araki, Comment. Math. Univ. St. Pauli 47 (1998) 81–92; Smart, J. Cryptology 12 (1999) 193–196. [pcc:unverified]
- Buium, "Differential characters of abelian varieties over p-adic fields", Invent. Math. 122 (1995) 309–340; *Arithmetic Differential Equations*, AMS Surveys 118 (2005).
- Menezes–Okamoto–Vanstone, IEEE Trans. IT 39 (1993) 1639–1646; Frey–Rück, Math. Comp. 62 (1994) 865–874.
- Silverman, Des. Codes Cryptogr. 20 (2000) 5–40 (Xedni); Jacobson–Koblitz–Silverman–Stein–Teske, DCC 20 (2000) 41–64.
- Kohel–Shparlinski, ANTS-IV, LNCS 1838 (2000) 395–404.
- Semaev, IACR ePrint 2004/031; Gaudry, J. Symb. Comput. 44 (2009) 1690–1702; Diem, Compos. Math. 147 (2011) 75–104.
- Faugère–Gaudry–Huot–Renault, J. Cryptology 27 (2014) 595–635; Faugère–Huot–Joux–Renault–Vitse, EUROCRYPT 2014, LNCS 8441.
- Wiener–Zuccherato, SAC 1998, LNCS 1556; Duursma–Gaudry–Morain, ASIACRYPT 1999, LNCS 1716.
- Sutherland, Math. Comp. 81 (2012) 1131–1147 (X_1(N) models); Katz–Mazur, *Arithmetic Moduli of Elliptic Curves* (1985); Diamond–Shurman, *A First Course in Modular Forms*, Ch. 3 (genus formulas).
- Silverman, *AEC* (GTM 106) Ch. IV, VII; *Advanced Topics* (GTM 151) Ch. IV (Néron models, component groups).
- Shoup, EUROCRYPT 1997, LNCS 1233, 256–266.
- Fels–Olver, Acta Appl. Math. 55 (1999) 127–208 (moving frames).
- Mathlib: `Subgroup.exists_right_complement'_of_coprime` (Schur–Zassenhaus); `WeierstrassCurve.Point` group law (Angdinata); `AddChar` orthogonality — exact names/versions to be re-verified on the assessment date.

No new PCC claim is made; all unexecuted predictions above are [pcc:unverified].
