# ECDLP over F_p — Structure-First Batch (Revision 2, bounded: 4 cards)

**Plan.** Notation throughout: E/F_p Weierstrass y²=x³+ax+b, n=#E(F_p) prime (n≈p), target Q=kP, c_add≈ cost of one affine group addition with batched inversion (≈10 F_p-mults). Baselines: negation-map rho ≈ √(πn/4)·c_add ≈ 0.886√n·c_add; best prime-field index calculus (IC) is super-rho. The four cards attack the pipeline bottlenecks in the order the pipeline runs: (A) how many targets can decompose at all; (D) whether interval factor bases are exactly as good as counting predicts; (C) whether rho classes beyond Aut(E) can exist; (B) whether lifting to a function-field surface can certify a log. Two cards are rigorous bounds, one is a rigorous obstruction with a quantified kill of its own constructive variant, one is a certification mechanism with an open gap and a concrete experiment. All predictions [pcc:unverified] unless marked as proved inline.

---

## Card A — Sumset-Counting Bound (SCB) for Decomposition Index Calculus

**1. Object/algorithm.** A *decomposition IC* is any algorithm with: a factor base F⊂E(F_p), |F|=B, s≤1 elements of known log (P itself); targets R_j = a_jP + b_jQ (a_j,b_j known); relation form R_j = Σ_{i≤m} ε_i P_i, ε_i∈{±1}, P_i∈F (coefficients |c_i|≤c generalize trivially); a *decomposition oracle* 𝒪 costing c_o group-ops per target returning such a representation if one exists; any linear algebra. Define F' = F ∪ −F and the m-fold sumset mF' = {Σ_{i≤m} X_i : X_i ∈ F'} (multisets, so |mF'| ≤ C(2B+m−1, m) ≤ (2B)^m/m!).

```
SCB_bound(n, B, m, c_o):            # exact lower bound on expected cost
  pmax = min(1, (2B)^m / (m! * n))  # Pr[random target decomposes] <= pmax
  relations_needed = B - s          # rank condition (s = known logs)
  trials = relations_needed / pmax
  return max(B, trials * max(1, c_o))   # 1 op to form each target
```

**2. What it carries / bottleneck.** It separates the three IC costs (target formation, oracle, LA) and shows exactly which one must be sub-polynomial for any exponent gain. Theorem A1 (proved): for uniform R∈E(F_p), Pr[R∈mF'] = |mF'|/n ≤ (2B)^m/(m!n). Theorem A2 (proved, expectation): T ≥ max(B, (B−s)·m!·n·max(1,c_o)/(2B)^m). Consequences: [pcc:unverified]
- m=2, free oracle, free LA: T ≥ min_B max(B, n/(2B)) = √(n/2) ≈ 0.71√n. Versus negation-rho 0.886√n: at most a 1.25× window exists for *any* 2-decomposition method, and it closes once c_o ≥ 0.4 group ops (then T ≥ √(2c_o n) ≥ rho). Known 2-decomposition methods cost c_o ≥ B. [proved given the model]
- m≥3: T ≥ (m!·n·c_o/2^m)^{1/m}. To reach n^{1/2−δ} with m=3 one needs B ≤ n^{1/2−δ} **and** an oracle with c_o ≤ (4/3)n^{1/2−3δ} ≈ √B — i.e. a 3-decomposition into an interval-type factor base that runs in the square root of pair-enumeration time. This is the exact numerical target any proposed oracle must hit.
- Representation-independent: if F sits in an ambient group G⊃E(F_p) (Jacobian covers, F_{p²}, products), sums landing in E(F_p) are a fraction ≤ n/|G| of |mF'|, so the bound only tightens.

**3. Evaluator & verification.** Evaluator: for a toy instance, compute |2F'| exactly by hashing all pair sums; `decomp_frac = |mF'|/n`. Independent verification: sample 10⁴ random targets, decompose by brute force, compare the empirical fraction to |mF'|/n (must agree within binomial error) and to the bound (2B)^m/(m!n); every returned relation is re-checked by direct group-law summation and every final k by k·P == Q.

**4. Hypothesis vs null.** H_A: the bound is tight to within a factor (1+o(1)) for interval factor bases, i.e. |2F'| ≈ 2B² whenever 2B² ≤ n/log n (the sumset is "generic"). Null: some coordinate-defined F of size B has |mF'| ≫ (2B)^m/m!·(1−ε) violated downward (many coincidences) — which would only *hurt* IC — or |mF'| smaller than expected, which makes IC worse. No null can help an attacker: the theorem is an upper bound. Prior-art (checked after construction): the heuristic "1/m! success probability" is standard in Semaev/Gaudry/Diem-style analyses; the sharp m=2 statement "≤1.25× window, closed by c_o≥0.4" and the explicit c_o ≤ √B target for m=3 I have not seen stated; not a PKM/Coppersmith/PDP lead (it bounds all of them).

**5. Cost model.** Setup: none. Online: the theorem is a lower bound; for the test instance, |2F'| costs 2B²·c_add and memory 2B² entries. Compared to rho: m=2 IC ≥ 0.71√n (free oracle) vs rho 0.886√n·c_add; with any realistic oracle ≥ √(2n). Exponent-level: possible only through oracles with c_o ≤ n^{(m−2)/2−mδ}·2^m/m!, which no known construction achieves; the card itself is a clean obstruction plus target, not a sub-rho claim.

**6. Experiment (Rust).** Frozen inputs: p = 2²⁵−39 = 33554393 (prime); curve y² = x³ − 3x + 7 (if its order is not prime, increment b until prime; log the final b); P = point with minimal x>0; k = 12345671 mod n; Q = kP. F = {x(P) < B} for B ∈ {2¹⁰, 2¹², 2¹³}, m ∈ {2,3}. Measure |mF'| exactly (hash set) and the empirical decomposable fraction from 10⁴ random targets. Controls: random F of size B (expect same fraction); planted: F = {iP : i<B} (an arithmetic progression in logs; |2F'| ≈ 4B — the "bad" extreme). Support gate: empirical fraction within 3σ of |mF'|/n. Kill criterion for H_A: any interval F with |2F'| < 0.9·2B² when 2B² < n/log n. Resource cap: < 1 GB RAM, < 10 min on one core.

**7. Lean 4 map.** `Finset.card_image_le` + multiset counting gives |mF'| ≤ C(2B+m−1,m) (`Sym` / `Finset.sym`). Pr bound is `card_div_card`. Expected-cost theorem: model an algorithm as a sequence of Bernoulli trials with success ≤ pmax; Wald's identity for the expected number of trials (Mathlib has `ProbabilityTheory` martingale tooling; Wald needs assembling). Hardest missing lemma: the *tightness* direction (|2F'| ≈ 2B² for intervals) — this is Card D's open Weil-type estimate, not provable in Mathlib today.

---

## Card B — Elliptic-Surface Lifting Height Barrier (function-field "Xedni")

**1. Object/algorithm.** An elliptic surface 𝓢→P¹ over F_p with non-isotrivial generic fiber E_t: y² = x³ + a(t)x + b(t), deg a ≤ 4χ, deg b ≤ 6χ (χ = χ(O_𝓢)), smooth fiber E_{t₀} = E at t₀∈F_p. Sections S(t)=(x_S(t), y_S(t)) with x_S = u/v², Deg(S) := max(deg u, 2deg v). MW := E(F_p(t)), finitely generated (Lang–Néron), with Shioda height ⟨·,·⟩ positive definite on MW/tors, values in (1/N_𝓢)ℤ, and h(S) ≤ Deg(S) + 2χ + 2 [standard formula, proved in Shioda]. Specialization sp: MW → E(F_p) is a homomorphism with ker ⊇ tors (torsion orders are prime to n). A *lifting algorithm* builds 𝓢 and sections S_1..S_r of Deg ≤ D with sp(S_1)=P, sp(S_2)=Q, computes the Gram matrix G = (⟨S_i,S_j⟩), and tries to read k from G. [pcc:unverified]

```
lift_attempt(E, P, Q, chi, D):
  choose a(t), b(t) with a(t0)=a, b(t0)=b and sections S_1,S_2 of Deg<=D
      specializing to P,Q  (bilinear system; solvable for chi>=1, r small)
  G = gram(S_1..S_r)                        # via intersection numbers, poly(D)
  K = ker(sp) ∩ span(S_i)                   # index <= n sublattice  <-- the obstruction
  return k from a short vector of K
```

**2. What it carries / bottleneck.** It makes exact what information a lift can contribute. Lemma B1 (specialization-independence, proved): G depends only on 𝓢 and the S_i, not on t₀; distinct smooth fibers t₀, t₁ give distinct kernels ker(sp_{t₀}) ≠ ker(sp_{t₁}) in general with identical G. Hence G carries zero information about ker(sp_{t₀}); the kernel must be found from E(F_p)-data, i.e. by solving the multi-DLP Σc_i·sp(S_i)=O. Lemma B2 (rank-2 certificate height, proved): if r=2 and K=c_1S_1+c_2S_2∈ker(sp), then (c_1,c_2)∈L_k:={c_1+c_2k≡0 mod n} and h(K) ≥ λ_min(G)·‖c‖², so Deg(K) ≥ λ_min‖c‖²−2χ−2. A kernel vector with ‖c‖≤M also yields k directly by 2-D collision search (Gaudry–Schost) in O(M) — so the certificate section is never cheaper than the search that ignores the surface. Lemma B3 (rank r): Minkowski gives kernel vectors with ‖c‖ ≈ n^{1/r}, hence certificate sections of Deg ≈ n^{2/r}·λ_min — *writable* for r≥3 — but locating them is an r-dimensional multi-DLP with meet-in-the-middle cost ≈ (n^{1/r})^{r/2} = √n. Bottleneck removed: none; the card removes a *hope* (that MW lattice structure constrains ker sp) with a deterministic argument, unlike the probabilistic Q-Xedni failure. [pcc:unverified]

**3. Evaluator & verification.** Evaluator: for a toy surface, compute sp(S_i) at t₀, Gram G exactly, and the true kernel by brute-force DLP (n small). Verify B1 by recomputing G at a second fiber t₁ and the kernel there; verify B2 by computing h(c_1S_1+c_2S_2) for the shortest true kernel vector and comparing with λ_min‖c‖². Any k produced is checked by k·P==Q.

**4. Hypothesis vs null.** H_B (obstruction): for every non-isotrivial 𝓢 and sections of Deg ≤ D, the ratio (cost to find a kernel vector)/(generic multi-DLP cost at that lattice size) ≥ 1 − o(1). Competing null (the attacker's hope): for special surfaces (e.g. rational, E₈-lattice) the specialization kernel is detectably correlated with G (say, short kernel vectors align with short lattice vectors with probability ≫ n^{−1/r}). Prior-art (after construction): Silverman's Xedni and the Jao–Silverman–Venkatesan / Koblitz heuristic failure over Q; Silverman–Suzuki on Mordell–Weil IC; Huang–Kueh–Tan lift to p-adic/dual numbers. The function-field version with Shioda's explicit height and Lemma B1 appears unstated; it is an obstruction, not a Xedni variant.

**5. Cost model.** Setup: constructing 𝓢 with two Deg≤2 sections (χ=1) is a bilinear system with ~20 unknowns/14 equations: O(1) Gröbner, trivial. Gram: O(D²) F_p-ops. Online: kernel search ≥ √n group ops (r=2: 2√(n) with kangaroo-2D; r≥3: √n MITM, memory n^{1/2}). Compared to rho: never better; equal exponent, worse constant. Exponent-level possibility: none unless the null holds (kernel–Gram correlation), which Lemma B1 shows is impossible uniformly over fibers — only a t₀-specific coincidence could exist.

**6. Experiment (Rust).** Frozen: p = 10007; rational surface a(t)=−3+(t−5)(t+1), b(t)=7+(t−5)t²; t₀=5. Sections: solve for two Deg≤2 sections through planted points P,Q∈E_{t₀}(F_p) with Q=kP, k=4321 (check n prime; else re-pick b). Compute G via intersection numbers; compute ker(sp) by brute force; test: (i) B1 — G equal at t₁=6, kernels different; (ii) B2 — h(K) ≥ λ_min‖c‖² for the shortest kernel vector, with equality pattern recorded; (iii) null test — over 200 random (P,Q,k) plantings, measure whether the shortest kernel vector is the shortest Gram-lattice vector more often than 1/n. Random control: random lattice of the same index. Support gate for the null: correlation ≥ 5× baseline. Kill criterion for the obstruction: a reproducible correlation would falsify H_B. Cap: 1 core, 5 min.

**7. Lean 4 map.** Abstract lattice part (B2/B3): positive-definite form on ℤ^r, index-n sublattice, Minkowski (Mathlib: `ZLattice`, `Zspan`, Minkowski's convex body theorem exists), Cauchy–Schwarz; fully formalizable. Lemma B1 as "a homomorphism not determined by an invariant": trivial. Hardest missing lemma: Shioda's height formula and Lang–Néron finiteness (no elliptic-surface theory in Mathlib; the Néron–Tate pairing on function fields is far out).

---

## Card C — Root-of-Unity Endomorphism Class Maps: an Exact Degree Bound and Kill

**1. Object/algorithm.** Rho with equivalence classes of size r needs a cheap map ρ with known log action; algebraic (rational-map) representatives are endomorphisms by rigidity (every morphism E→E is isogeny ∘ translation; translations give useless cosets since n is prime). So classes = orbits of a finite group ⟨α⟩, α∈End_{F_p}(E)=O an imaginary-quadratic order, acting on E(F_p)≅ℤ/n as a scalar λ_α with λ_α^r = 1. Known case: units (Aut(E), r≤6). New question: non-unit α of degree d acting with multiplicative order r≥3.

```
class_rho(E, P, Q, alpha, r):
  rep(X) = argmin_x { x(alpha^i X) : 0 <= i < r }      # cost (r-1)*c_alpha
  walk on reps with r-adding steps; on collision, solve
  (a1 + b1 k) * lambda^i = (a2 + b2 k) * lambda^j  mod n
degree_bound(d, r): return (sqrt(d)+1)^(2*phi(r)) >= n   # necessary condition
```

**2. Exact structure / bottleneck.** Lemma C1 (proved): let α∈O have degree d=N(α), trace T (T² ≤ 4d), and act on E(F_p) as λ of exact order r≥3. Then either d=1 (α a root of unity, r∈{3,4,6}, D∈{−3,−4}) or n | Res(x²−Tx+d, Φ_r) = N_{ℚ(ζ_r)/ℚ}(ζ_r²−Tζ_r+d) ≠ 0, whence **n ≤ (√d+1)^{2φ(r)}**, i.e. d ≥ (n^{1/(2φ(r))}−1)². Proof: λ is a common root mod n of f=x²−Tx+d and Φ_r, so n divides the resultant; |f(ζ)| ≤ 1+|T|+d ≤ (√d+1)²; the resultant vanishes over ℂ only if a root of f (=α or ᾱ) is a primitive r-th root of unity in an imaginary quadratic field, forcing r≤6 and d=1. Corollary (proved): for r=3,4,6 and d>1, d ≥ (n^{1/4}−1)² ≈ √n. Bottleneck addressed: the "class-size" lever of rho; the lemma shows exactly how expensive any class map beyond Aut must be. [pcc:unverified]

Cost kill (proved modulo cost constants): class-rho cost ratio vs negation-rho is √(2/r)·(1+(r−1)c_α/c_add). Evaluating a degree-d endomorphism costs c_α ≥ (number of prime-degree steps)·(√élu cost) ≥ log₂d · 5 F_p-mults ≈ 0.5·log₂d·c_add. With d ≥ n^{1/φ(r)}: c_α ≥ (log₂n/(2φ(r)))·c_add. For n≈2²⁵⁶ the ratio is ≥ √(2/r)(1+(r−1)·128/φ(r)) ≥ √(2/r)(1+128(r−1)/(r−1)) > 1 for all r ≥ 3. Hence **no algebraic class speedup beyond Aut(E) can be net-positive for any r** — regardless of whether the required endomorphism exists. [pcc:unverified]

**3. Evaluator & verification.** Evaluator: for a curve with an explicit small-degree endomorphism α (e.g. D=−7, α=(1+√−7)/2, d=2, rational formula from the 2-isogeny cycle), compute λ_α by one brute-force log on a toy n, its order r, and check (√d+1)^{2φ(r)} ≥ n. Independent verification: α's action is confirmed by α(P)==λ_α·P for 100 random P; any k from a class collision is verified by k·P==Q. [pcc:unverified]

**4. Hypothesis vs null.** H_C: Lemma C1 holds on all toy CM curves, with equality cases only at j∈{0,1728}; constructive variant never net-positive. Competing null (attacker's hope): there exist curve families where λ_α has small order r with c_α < c_add/√r — Lemma C1 forbids r≤36 outright for n≥2¹²⁸ (needs d ≥ n^{1/28} ≥ 2⁴, c_α ≥ 2c_add) and the ratio formula forbids larger r. Prior-art (after): Duursma–Gaudry–Morain, Wiener–Zuccherato, Bernstein–Lange–Schwabe (automorphism/negation classes); Galbraith–Ruprai (classes in intervals). The resultant degree bound for non-unit endomorphisms of finite order on E(F_p) appears unstated. Not an isogeny-walk lead (no isogeny graph is traversed).

**5. Cost model.** Setup: finding α of small degree: CM method, poly(|D|). Online: per step c_add + (r−1)c_α; expected steps √(πn/(2r)). Memory: as rho (distinguished points). Comparison: ratio > 1 for every r (above); constant-factor possibility: none; exponent-level: none. Honest status: a clean obstruction.

**6. Experiment (Rust).** Frozen: p = 2²⁰−3 = 1048573; enumerate curves y²=x³+ax+b with a,b<64 and prime n; for each, compute the Frobenius discriminant and, when D∈{−7,−8,−11,−3,−4}, the explicit degree-2/3 endomorphism (Vélu over the rational 2- or 3-isogeny cycle), its λ and order r. Check Lemma C1 on all; planted controls: j=0 (expect r∈{3,6}, d=1) and j=1728 (r=4, d=1); random control: random λ∈(ℤ/n)^* (order typically ~n). Support gate: zero violations of C1 over ≥10³ curves. Kill criterion (for H_C): any curve with d≥2, r≥3 and (√d+1)^{2φ(r)} < n. Cap: 1 core, 10 min.

**7. Lean 4 map.** Resultant divisibility: Mathlib has `Polynomial.resultant` (recent) and `Polynomial.cyclotomic`, `Polynomial.cyclotomic.irreducible`; norm bound via `Algebra.norm` on `CyclotomicField`; roots of unity in quadratic fields ≤6 via `IsPrimitiveRoot` + degree of Φ_r. Hardest missing lemma: "deg α = N(α) and α acts on E(F_p) as a scalar satisfying its characteristic polynomial" — Mathlib's `WeierstrassCurve` has no endomorphism ring; formalize abstractly as a ring hom O→ℤ/n with the norm/degree identity as an axiom.

---

## Card D — Additive-Energy Certification of Interval Factor Bases

**1. Object/algorithm.** F_I = {P∈E(F_p): x(P)∈I}, I an interval of length B (so |F_I|≈B). Additive energy 𝓔(F) = #{(P₁,P₂,P₃,P₄)∈F⁴ : P₁+P₂=P₃+P₄}. Cauchy–Schwarz: |2F| ≥ |F|⁴/𝓔(F). Certification: an *upper* bound on 𝓔 proves the 2-sumset is as large as counting predicts (no hidden coincidences), completing Card A's tightness. [pcc:unverified]

```
energy_bound(B, p):                      # rigorous for intervals
  main  = B^4 / p + 2*B^2
  error = 6 * B^2 * sqrt(p) * (log p)^2    # Bombieri-Weil + Fourier L1 of 1_I
  return main + error                    # |2F| >= B^4/(main+error)
```

**2. Exact structure / bottleneck.** Theorem D1 (proof sketch, rigorous modulo the cited bound): write 1_I(x) = (1/p)Σ_c \hat1_I(c)e_p(cx). For fixed P₁,P₂ with R=P₁+P₂, #{P₃∈F: R−P₃∈F} = (1/p²)Σ_{c,c'}\hat1_I(c)\hat1_I(c')·Σ_{P∈E(F_p)} e_p(c·x(P)+c'·x(R−P)). For (c,c')≠(0,0) the inner sum is an additive-character sum of the function g=c·x+c'·x∘τ_{−R} on E, a fixed curve, g nonconstant with polar divisor of degree 4 supported on 2 points; the Bombieri–Weil bound gives |Σ| ≤ (2g−2+4+2)√p = 6√p for R≠O. Since Σ_c|\hat1_I(c)| ≤ p(1+log p), summing over P₁,P₂ gives 𝓔(F) ≤ B⁴/p + 2B² + 6B²√p(1+log p)². No characters of E(F_p) are needed — that is the point: the sum is over *all* of E(F_p). Consequence: |2F| ≥ (1−o(1))·min(B²/4, p/6)·... precisely, main term dominates iff B ≥ 2.5·p^{3/4}log p; so interval factor bases are rigorously generic for B ≳ p^{3/4}log p. The gap p^{1/2} ≤ B ≤ p^{3/4} is exactly the regime where m=2 IC would have to live — and where any "biased factor base" hope must hide. Bottleneck: factor-base design; the card certifies that the only parameter that matters is |F|, above the gap, and isolates the gap as the sole open territory.

**3. Evaluator & verification.** Evaluator: exact 𝓔(F) by hashing all pair sums and summing multiplicity² (cost B², memory B²). Verify Theorem D1's inequality numerically; verify |2F| ≥ B⁴/𝓔 trivially; cross-check with the direct |2F| count of Card A.

**4. Hypothesis vs null.** H_D (expected): 𝓔(F_I) = B⁴/p + 2B² + O(B²·p^{1/4}) for B ∈ [p^{1/2}, p^{3/4}] (square-root cancellation in the Fourier error, far below the proven 6B²√p log²). Competing null (the only thing an attacker could use): some interval, or union of r=O(1) intervals, has 𝓔 ≥ (1+ε)(B⁴/p + 2B²) with ε bounded away from 0 at B≈√p — i.e. structured coincidences P₁+P₂=P₃+P₄ inside the box, which would be a genuine new arithmetic phenomenon (and still not an attack by Card A, but a crack). Prior-art (after): Kohel–Shparlinski exponential sums over *subgroups* of E(F_p); Shparlinski's distribution results for x-coordinates; PKM/digit factor bases chosen for Gröbner structure, not energy. The energy formulation with the single-curve Bombieri–Weil sum and the explicit p^{3/4} threshold appears unstated.

**5. Cost model.** Setup: none for the theorem. Experiment: B² group ops, B² memory. Relevance to attack cost: none directly (certification). Constant-factor/exponent possibilities: none; it closes the "factor-base shape" lever above p^{3/4} and makes the gap the one place to look.

**6. Experiment (Rust).** Frozen: p ∈ {2²⁰−3, 2²⁴−3}, curve as in Card A; intervals I=[0,B) and I=[⌊p/3⌋, ⌊p/3⌋+B) for B = p^{1/2}, p^{5/8}, p^{3/4}; also unions of 4 random intervals of total length B. Compute 𝓔 exactly; report ε := 𝓔/(B⁴/p+2B²) − 1 with 20 random interval offsets. Random control: random F of size B (ε≈0 with binomial noise). Planted control: F = {iP: i<B} (ε ≈ B/… huge, progression). Support gate for the null: ε ≥ 0.05 in ≥ 15/20 offsets at B=p^{1/2} for both p. Kill criterion for the null (i.e. confirmation of H_D): |ε| ≤ 3× the random-control spread at every B. Cap: 4 GB RAM, 30 min.

**7. Lean 4 map.** Cauchy–Schwarz |A+A| ≥ |A|⁴/𝓔(A): Mathlib has `Finset.card_add_mul_card_le_additiveEnergy`-style lemmas (additive energy exists in `Combinatorics.Additive.Energy`). Fourier expansion of 1_I on ℤ/p: `AddChar`, `DFT` infrastructure partial. Hardest missing lemma: Bombieri–Weil (Weil's bound for additive character sums of functions on curves) — not in Mathlib; even the Hasse bound for E(F_p) is absent.

---

## Information-gain ranking

1. **Card A (SCB)** — highest: exact, representation-independent, gives the precise oracle target c_o ≤ √B for m=3 and proves the m=2 window is ≤1.25× and closes at c_o ≥ 0.4. Cheapest experiment, fully Lean-able core. [pcc:unverified]
2. **Card C (degree bound)** — exact new-looking lemma with a complete constructive-variant kill; experiment is cheap and decisive; Lean-able modulo the endomorphism/degree axiom.
3. **Card D (energy certification)** — rigorous above p^{3/4}; its experiment is the only one in this batch that could reveal a *positive* surprise (nonzero ε in the gap), hence real information gain despite the expected null.
4. **Card B (surface lifting)** — clean deterministic obstruction, but it mostly confirms what the Q-Xedni heuristics already suggested; lowest marginal information.

## Strongest rejected ideas (exact reasons)

- **Collinear-triple slope sieve** (λ² ≡ x₁+x₂+x₃ small; 4s(e₃+b) ≡ (a−e₂)² mod p): enumeration over e₂ costs 9B³ > B² pair enumeration; symmetric reduction loses the integrality constraint (27B⁷/p spurious vs B³/6p true solutions). Cost-dominated.
- **Internal-relation precomputation tradeoff** (factor base p^{2/3}, online 2p^{1/3}): precomputation ≈ p pair-enumerations vs Bernstein–Lange p^{2/3}. Dominated.
- **Multiplicative walks** (P ↦ λ_{h(P)}P, λ∈{2,3}): collision analysis gives L·i ≈ √(2n) again; path-ratio set has only i² elements. No gain.
- **Wagner 4-sum relation finding among walk points**: 4-term relations exist at N≈n^{1/4} samples but need a partial-match key κ(P+Q)=g(κ(P),κ(Q)); any exact such κ is a group congruence, trivial for prime n; approximate keys require the log. Reduces to generic bound.
- **Dual-number / p-adic lift with canonical lifts**: nQ̃ − k·nP̃ = n·c̃ with c̃ unknown; one equation, two unknowns unless p|n (Smart). Classical dead end.
- **Jacobian-of-2-cover factor base restricted to small x on E**: Card A applies in the ambient group; polynomial-time Jacobian decomposition does not raise the decomposable fraction. Dominated, and a higher-genus duplicate.
- **Multiplicative-subgroup factor base x∈H**: scaling symmetry of S_3 only yields automorphisms (j=0 case); otherwise no degree reduction. Duplicate of DGM/known obstruction.

Everything above the proofs explicitly marked "proved" is [pcc:unverified].
