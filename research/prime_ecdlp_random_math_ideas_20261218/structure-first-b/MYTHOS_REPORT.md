# Prime-field ECDLP — structure-first batch (bounded revision: 4 cards)

**Plan.** Four exact mechanisms, each attacking a different stage of the pipeline: (1) factor-base design — a quantitative "tiny-or-total" dichotomy for coordinate-definable factor bases; (2) a rigorous decomposition-cost barrier (generic group + membership oracle, and its algebraic eliminant counterpart); (3) the only algebraic escape from (1) — multiplicative-subgroup factor bases — with exact relation counts and the search-cost hypothesis; (4) group representation — the canonical homomorphic p-adic lift and the torsor theorem that kills every p-adic transfer when p ∤ n. Then ranking, rejections, exhaustion note. All unexecuted predictions are [pcc:unverified].

**Common notation.** E/F_p: y² = x³+ax+b, #E = h·n, n prime ≈ p, P of order n, Q = [k]P. M = one F_p multiplication, S ≈ 0.8M, inversion I ≈ 50M standalone, ≈ 3M in Montgomery batches ≥ 2⁷. **Same-target rho baseline:** negation-map r-adding walk, ≈ 0.886·(1+1/2r)·√n steps × (5M+1S+≈0.5M hash/DP) ≈ 5.3√n M ≈ 2^130.4 M at p ≈ 2^256, memory 2^30–2^40 distinguished points. No prime-field index calculus (IC) beats this; the honest IC baseline is the Model-A/B algorithms of Card 2 at Θ(p). [pcc:unverified]

---

## Card 1 — Coordinate-definable factor bases are tiny or total (Bézout dichotomy with explicit constants)

**1. Object.** Fix coordinate functions φ_j ∈ {x∘[i] : i ≤ A} ∪ {x∘τ_{R_j} : j ≤ r} (τ_R = translation by a fixed point R), Φ = (φ_1,…,φ_s): E → A^s. For f ∈ F_p[X_1..X_s] of total degree D define the factor base
F_f := {P ∈ E(F_p) : f(Φ(P)) = 0}.

*Theorem 1.1 (dichotomy).* Either f∘Φ = 0 in the function field F_p(E) (then F_f = E(F_p)), or
|F_f| ≤ 2·D·Σ_j deg φ_j ≤ 2D·(⅔A³ + 2r + A²) ≤ 2D(A³ + 2r).
*Proof.* C = Φ(E) is an irreducible curve; deg C·deg(E→C) ≤ pole degree of a generic linear form Σa_jφ_j ≤ Σ_j deg φ_j (sub-additivity of pole divisors). deg(x∘[i]) = 2i² (double poles on E[i]), deg(x∘τ_R) = 2. If f ∉ I(C), Bézout in P^s gives |{f=0}∩C| ≤ D·deg C; Φ-fibers have ≤ 2 points since x(P)=x(P′) ⇒ P′=±P. ∎
For the multiples-only family a self-contained univariate proof exists: F(x) := f(Φ_1/ψ_1²,…,Φ_A/ψ_A²)·Π_iψ_i^{2D} ∈ F_p[x] has degree ≤ D·Σi² ≤ DA³/3, so ≤ 2·deg F + Σi² points of E(F_p) unless F ≡ 0.

*Theorem 1.2 (general definable sets; prior art, see §4).* For any fixed first-order ring formula ψ(x; b), |ψ(F_p; b)| is ≤ C_ψ or ≥ μ_ψ p − C_ψ p^{1/2}. Intermediate sizes require formula complexity growing with p.

Pseudocode `dichotomy_check(f, Φ)`: evaluate f∘Φ at B+1 := 2D(A³+2r)+1 points; if all vanish, return TOTAL (exact, since a nonzero F has ≤ B roots); else return |F_f| ≤ B.

**2. Why / bottleneck removed.** Every Semaev/Weil-descent factor base is "a polynomial condition on coordinates of small multiples or translates". Over F_{p^k} the condition x ∈ F_p is x^p − x = 0 — degree p is affordable because the group has p^k elements. Over F_p, Theorem 1.1 shows the design space is empty at rho scale: a factor base of size p^{1/2} needs D·A³ ≥ p^{1/2}/2, i.e. either an explicit root list (degree-N polynomial ⇒ Card 2's eliminant cost) or an unbounded-degree structured set (x^{(p−1)/d} = 1 ⇒ Card 3). It removes the factor-base-design search space rather than a cost term.

**3. Evaluator / verification.** For a target P: x([i]P) = Φ_i(x)/ψ_i(x)² via division polynomials (O(i²) M, or ladder), x(P+R_j) by one affine addition; membership = f(Φ(P)) == 0 in F_p. "TOTAL" is verified exactly by B+1 evaluations (no probabilistic step). Any claimed intermediate F_f is refuted by exhibiting > B members and one non-member. [pcc:unverified]

**4. Hypothesis / null / prior art.** H1: for all f, Φ with D(A³+2r) < p^{1/2}/2, F_f is total or has < p^{1/2} points. Null N1: some f of moderate degree with cheap membership and cheap decomposition defines an intermediate F_f. The subgroup family refutes "moderate degree" only (degree ≈ p/d). Prior art checked after construction: Chatzidakis–van den Dries–Macintyre (1992) gives Thm 1.2 qualitatively; Lang–Weil; the extension-field escape is Semaev/Gaudry/Diem. Not a Coppersmith/digit/PDP duplicate (those use non-algebraic size conditions or assume a factor base).

**5. Cost model.** The theorem is free. Consequences: (a) |F_f| ≤ 2D(A³+2r): to reach rho scale, membership alone costs ≥ A² M per candidate with D·A³ ≥ p^{1/2}, i.e. ≥ p^{1/6} M per test — and relation search is then governed by Card 2 (≥ p). (b) F_f total: LA ≥ n². Both exponent-level worse than 5.3√n M. Obstruction, not constant-factor.

**6. Experiment (Rust, frozen).** p = 1000003; curve b* = least b ≥ 1 with #E prime (a = −3; count by brute force at setup). A ∈ {2,3,4}, r ∈ {0,2} (R_j = [j]P), D ∈ {1,2,3}. Draw 10⁴ random f per setting (ChaCha20 seed 0x5EC1D01); count |F_f| exactly over all x ∈ F_p. Controls: random f (expected mean ≈ 1 point, Poisson); planted f = S_3(X_1,X_2,X_3) with Φ = (x, x∘[2], x∘[3]) ⇒ TOTAL (3P = P+2P); adversarial f = Π_{i≤D}(X_1 − x(P_i)) ⇒ exactly 2D points (tightness). Support gate: all random/adversarial f obey |F_f| ≤ 2D(A³+2r); planted returns TOTAL. Kill: any f with |F_f| strictly between the bound and p−1 (proof error). Cap: 1 core-hour, 1 GB.

**7. Lean 4 map.** (i) `x_mul_eq_div` : x([i]P) = Φ_i(x)/ψ_i(x)² on affine points with ψ_i(x) ≠ 0 — Mathlib has `WeierstrassCurve.DivisionPolynomial` (Ψ, Φ, ψ); the coordinate identity for scalar multiplication is the **hardest missing lemma**. (ii) Univariate reduction + `Polynomial.card_roots'` gives Thm 1.1 for multiples (no Bézout needed). (iii) Translates: x(P+R) via ±-symmetrization (norm and trace of x∘τ_R over F_p(x)), degree 2 each. (iv) Thm 1.2 is out of scope (model theory).

---

## Card 2 — The Θ(p) decomposition barrier (rigorous in generic+oracle model; eliminant counterpart)

**1. Object / models.** [pcc:unverified]
*Model A.* Generic group G ≅ Z/n (random encodings, Shoup), factor base F ⊂ G uniformly random, |F| = N, membership oracle O_F. A *verified hit* is a computed element proven to lie in F (oracle answer 1, or equality with a known F-element). A *decomposition* of R is R = Σ_{j≤m} P_j with all P_j verified.
*Model B.* Real E(F_p); factor base F_g = {P : g(x(P)) = 0}, deg g = N (explicit list, the only intermediate-size algebraic family by Card 1); decompositions found by elimination on {S_{m+1}(x_1..x_m, x_R) = 0, g(x_i) = 0}.

*Theorem 2.1 (hit cost, Model A).* Each new group element computed by the algorithm lies in F \ (known) with probability ≤ N/p over the randomness of F and encodings; hence a verified hit on a fresh element costs ≥ (1−o(1))·p/N expected operations. *Proof sketch:* Shoup's technique — before equality/oracle evidence, the log of a freshly formed element is a fresh affine combination; F is a uniformly random set; condition on the transcript. [pcc:unverified]

*Theorem 2.2 (hits needed).* Let L ⊂ F be the set of elements hit so far, |L| = ℓ. The relations obtained are linear equations in (k; logs of L). k is determined only if the relation matrix eliminates every L-unknown. Each hit introduces a new unknown unless it coincides with an element of L (prob ≤ ℓ/N ≤ … counted via birthday); hence ≥ c√ℓ hits are required before the first coincidence, and ≥ ℓ+1 hits if no coincidence occurs.

*Corollary 2.3.* Model-A cost ≥ c·√ℓ·p/ℓ = c·p/√ℓ ≥ c√p, with equality only when ℓ ≈ p — i.e. the factor base is the whole group and "hit" = rho collision. Any factor base of size ℓ ≤ p^{1−ε} costs ≥ p^{1/2+ε/2}: strictly worse than rho.

*Proposition 2.4 (Model B, assumption: the candidate x_1-set is materialized).* Eliminating x_2..x_m gives an x_1-eliminant of degree 2^{m−1}N^{m−1}; per-target cost E ≥ 2^{m−1}N^{m−1}; a random target decomposes with prob q = min(1, N^m/(m!p)); N decompositions are needed when q ≤ 1 (no choice) and LA costs ≥ N²·m. Minimizing N·E/q + N² gives ≥ 4p (m=2), ≥ 24p (m=3), ≥ 2^{m−1}m!·p in general.

Pseudocode (Model A optimum, "reuse-and-coincide"): pick random targets R_t = [a_t]P + [b_t]Q; test R_t − P_1 for a fixed known P_1 ∈ L until hits Y_t ∈ F; stop at the first Y_t = Y_{t′}; then (a_t − a_{t′}) + (b_t − b_{t′})k ≡ 0.

**2. Why / bottleneck.** It converts the vague "index calculus fails over prime fields" into a quantified statement: *without coordinate structure, decomposition is a p/N filter and the system needs √N coincidences*, so IC collapses to rho exactly when N → p. It tells where any future attack must get its advantage: a membership/decomposition test with success probability ≫ N/p per group operation, which by Card 1 must come from a non-definable or unbounded-degree set.

**3. Evaluator / verification.** Real-curve instantiation: targets R_t computed in affine; hits verified by exact (x,y) equality against L; final k verified by [k]P = Q (one scalar multiplication, ≈ 1.5·log n additions). In the toy generic simulation, logs are known to the harness only and used solely for post-hoc verification. [pcc:unverified]

**4. Hypothesis / null / prior art.** H2: Corollary 2.3 is tight (upper bound by the reuse-and-coincide algorithm) and Prop 2.4 holds for all elimination orders. Null N2: an elimination strategy that never materializes the N^{m−1}-candidate set and tests "x_1 ∈ roots(g)" in o(N^{m−1}) total time (would need structure in g — Card 3 is the candidate). Prior art (post-hoc): Shoup 1997 (generic bound); Semaev 2004/Gaudry 2009/Diem 2011 (decomposition in extension fields); the per-hit N/p argument is implicit in folklore but I have not seen the p/√ℓ refinement stated. Not PDP (which assumes a factor base and studies the system), not Coppersmith (non-algebraic lists).

**5. Cost model.** Model A optimum: p/√ℓ group ops ≈ 6M each, memory ℓ points; failed trials dominate (≈ p/ℓ per hit). Model B: ≥ 4p F_p-ops, memory N² for LA. Rho: 2^130.4 M. Exponent-level obstruction; the only constant-factor content is the explicit constant c ≈ √(π/2) in Thm 2.2.

**6. Experiment (Rust, frozen).** Generic simulation on Z/n, n = 16777213 (prime), encodings = AES-permuted labels; F uniformly random with ℓ ∈ {2⁸, 2¹⁰, 2¹², 2¹⁴} (seed 0x5EC1D02); run reuse-and-coincide 200× per ℓ; record ops. Random control: unstructured F (prediction mean ≈ √(π/2)·p/√ℓ). Planted control: F = {[i]P : i ≤ ℓ} with logs *given* to a BSGS solver (cost p/ℓ + ℓ) to show the bound is specific to unstructured F. Rho control on the same n. Support gate: measured mean within [0.5, 4]× p/√ℓ for all ℓ. Kill: any oracle-only strategy (no labels) averaging < 0.1·p/√ℓ at two sizes. Cap: 2 core-hours, 512 MB.

**7. Lean 4 map.** Thm 2.1: formalize as a counting lemma over uniformly random N-subsets with adaptive queries; exchangeability ⇒ each fresh query hits with probability N/p (Mathlib `PMF`, `Finset.powersetCard`). Thm 2.2: rank argument (`Module.finrank`) + a birthday bound (`Finset.card`). **Hardest missing lemma:** the generic-group transcript indistinguishability ("fresh combination has uniform log") — Shoup's argument has no Mathlib formalization. Prop 2.4: resultant degree bounds (`Polynomial.resultant` exists; degree lemma partially).

---

## Card 3 — Multiplicative-subgroup factor bases: exact relation counts and the Θ(d)-per-trial escape cost

**1. Object.** d | p−1, H = (F_p^*)^d (index d), F_H := {P ∈ E(F_p) : x(P) ∈ H}, |F_H| ≈ |H| = (p−1)/d. Decomposition of R into m points of F_H: find u ∈ H^m with S_{m+1}(u_1,…,u_m, x(R)) = 0 (Semaev), then lift signs.

*Proposition 3.1 (exact mean, no Weil bounds).* Let N_m(R) = number of unordered m-multisets of F_H summing to R. Then
(1/#E)·Σ_{R∈E(F_p)} N_m(R) = C(|F_H|+m−1, m)/#E ≈ p^{m−1}/(m!·d^m)   (double counting).
*Proposition 3.2 (concentration; conditional on Deligne–Katz bounds).* Writing 1_H = (1/d)Σ_{χ^d=1}χ, N_m(R) = p^{m−1}/(m!d^m) + O(C_m p^{(m−1)/2}), so N_m(R) ≥ 1 is guaranteed for all R only when d ≪ p^{(m−1)/(2m)}/C_m, i.e. |F_H| ≫ p^{(m+1)/(2m)} > p^{1/2}.

Pseudocode `H_decompose(R, m)`:
```
repeat:
  draw t_2..t_m ∈ F_p; u_i := t_i^d                 # m−1 random H-elements
  solve S_{m+1}(u_1, u_2..u_m, x(R)) = 0 for u_1    # degree 2^{m−1} univariate
  for each root u_1 ∈ F_p: if u_1^{(p−1)/d} == 1: lift (u_i) to points, fix signs, return
```
Per trial: root-finding of degree 2^{m−1} (≈ 2^{m−1}·log p M via x^p mod f, or one sqrt for m=2) + one exponentiation (≈ log p M). Success per trial ≤ 2^{m−1}/d.

**2. Why / bottleneck.** This is the unique algebraic escape from Card 1 (definable, but degree ≈ p/d). It has what no definable bounded-degree set has: a size-p/d set with O(log p) membership and a *parametrization* H = {t^d}, which turns the decomposition into a point-finding problem on the Kummer cover K_d: S_{m+1}(t_1^d,…,t_m^d, c) = 0. The card pins the whole prime-field IC question to one concrete problem: *find F_p-points on K_d faster than Θ(d) random trials.* [pcc:unverified]

**3. Evaluator / verification.** Decomposition certificate: points P_i with x(P_i)^{(p−1)/d} = 1 and Σ P_i = R by m−1 affine additions; independent of the summation polynomial. Relation [a]P + [b]Q = Σ P_i verified the same way; final k by [k]P = Q. [pcc:unverified]

**4. Hypothesis / null / prior art.** H3 (barrier): any algorithm finding a point of K_d over F_p (or an H-decomposition of a random R) needs Ω(d) F_p-ops on average for d ≥ p^{1/4}; hence total IC cost ≥ |F_H|·d·log p = p·log p for every d. Null N3: K_d has genus Θ(d²) for m=2 but a *special* fibration (it is a quotient of E×E by a d-cyclic cover) that admits o(d) point-finding — e.g. via the Jacobian of the Kummer cover or via descending t ↦ t^d through the CM structure. Prior art (post-hoc): subgroup-of-F_p^* factor bases appear in folklore and in Petit–Kosters–Messeng-type analyses for extension fields; I found no exact mean/concentration statement for prime fields. Distinct from digit/Coppersmith (not a size condition) and from PDP (which fixes the factor base and studies Gröbner cost).

**5. Cost model (fully charged).** Choose m=3, d = p^{1/2} so |F_H| = p^{1/2} and the mean N_3(R) = p^{1/2}/6 ≫ 1. Per trial: quartic root-finding ≈ 4·log p M + exponentiation ≈ log p M ≈ 5·256 M; success ≈ 4/d ⇒ per relation ≈ 320·p^{1/2} M; relations needed p^{1/2} ⇒ 320·p M ≈ 2^264 M. LA: p^{1/2} unknowns, weight 3, ≈ 3p M (negligible vs search). Memory: p^{1/2} relations ≈ 2^128 — itself fatal. Versus rho 2^130.4 M. Exponent-level loss unless N3 holds; if a sub-d (say d^{1/2}) point-finder existed, total ≈ p^{3/4}: still above rho but would be a conceptual breakthrough. [pcc:unverified]

**6. Experiment (Rust, frozen).** p = 1048583 (= 2^20+7, prime, p−1 = 2·524291, so d ∈ {2, 524291} only) is too rigid; use p = 1000003 (p−1 = 2·3·166667) and p = 1000033 (p−1 = 2⁵·3·11·947) for d ∈ {32, 96, 352, 1056, 11364}; curves b* as in Card 1 (seed 0x5EC1D03). (i) Exact N_2(R), N_3(R) for all R: check Prop 3.1 to ±1e−6 relative (exact identity) and measure Var_R N_m(R) vs the Deligne-scale error p^{(m−1)/2}·d^{−m}… Support gate: fraction of R with N_2(R) ≥ 1 ≈ 1 − exp(−mean) within 3σ when d ≤ p^{1/4}; collapses for d ≥ p^{1/2}. (ii) Per-relation cost of `H_decompose` vs d: fit exponent β in cost ∝ d^β. Support: β ∈ [0.9, 1.1]. Kill (of H3): any implemented point-finder on K_d with β ≤ 0.8 at three d-values on two primes. Planted control: d = 1 (F_H = E(F_p), every trial succeeds; β = 0). Cap: 4 core-hours, 2 GB.

**7. Lean 4 map.** Prop 3.1: `Finset.sum_comm` double counting over multisets (`Sym`) — straightforward. Membership x^{(p−1)/d} = 1 ⟺ x ∈ (F_p^*)^d: `ZMod.pow_card_sub_one_eq_one`, cyclicity of `ZMod p`ˣ (`ZMod.isCyclic_units`). **Hardest missing lemma:** Prop 3.2 — Weil/Deligne bounds for multiplicative character sums on the genus-1 curve S_3(u_1,u_2,c)=0; Mathlib has no Hasse–Weil bound.

---

## Card 4 — Canonical homomorphic p-adic lift and the torsor theorem (all p-adic transfers are information-free when p ∤ n)

**1. Object.** G := E(Z/p^k Z) (projective Weierstrass points over the local ring), π: G → E(F_p) reduction, K := ker π = E_1 ≅ (Z/p^{k−1}, +) via the formal logarithm λ(T) = −x(T)/y(T)·p^{−1} mod p^{k−1} (k=2: λ: K ≅ Z/p). Let p ∤ n.

*Theorem 4.1 (canonical section).* Let G_n := π^{−1}(E(F_p)[n]), |G_n| = n·p^{k−1}. There is a unique subgroup H ≤ G_n of order n, and π|_H : H ≅ E(F_p)[n]. For any lift X of P, the homomorphic lift is
P^♯ := [p^{k−1}·(p^{−(k−1)} mod n)]·X = [c]X, c ≡ 0 mod p^{k−1}, c ≡ 1 mod n,
computable with O(log p) group operations over Z/p^k. Q^♯ = [k]P^♯ exactly, and [n]P^♯ = [n]Q^♯ = 0.
*Theorem 4.2 (torsor).* Every lift decomposes uniquely as X = X^♯ + T, T ∈ K. The map (lifts of P, lifts of Q) → K² , (X,Y) ↦ (T_P, T_Q) is a bijection onto K², independent of k. Consequently for any lifts, λ([n]Y) − k·λ([n]X) = n·λ(T_Q − [k]T_P) ranges uniformly over K as T_Q ranges over K, for every k.
*Proof.* Abelian group of order n·p^{k−1} with gcd = 1 splits canonically as H × K (H = elements killed by n, K = elements killed by p^{k−1}); [c] projects onto H. ∎ The same holds for E(Z_p)/E(Q_p) (K = E_1(Q_p), uniquely n-divisible pro-p group, H = E(Q_p)[n]).

**2. Why / bottleneck.** It closes the "group representation" stage for p-adic lifts: Smart's anomalous attack works because, for n = p, H does not exist (G_n is a nontrivial extension) and [n] maps lifts into K homomorphically. Theorem 4.2 says that for p ∤ n *every* p-adic quantity computable from lifts is a function of (P^♯, Q^♯) — an isomorphic copy of the original DLP instance — and of (T_P, T_Q), free coordinates carrying zero information about k. This covers multi-lift averaging, higher precision, lifting through isogenies (the isogeny commutes with the splitting), and lifting the twist.

**3. Evaluator / verification.** Arbitrary target: compute X by Hensel-lifting y with x fixed (1 inversion mod p^k), P^♯ = [c]X (≈ 2·log p projective additions over Z/p^k, each ≈ 12M×(cost factor ≈ 4 for 2-limb arithmetic)); verify π(P^♯) = P and [n]P^♯ = O. Verify Theorem 4.2 numerically: λ([n]Y) − k·λ([n]X) computed for many random lifts; independent check of k by [k]P = Q over F_p.

**4. Hypothesis / null / prior art.** H4: for p ∤ n no function of any finite family of lifts (any precision, any lifting rule, any isogeny-transported curve) has nonzero mutual information with k beyond the DLP instance (P^♯, Q^♯) itself. Null N4: some *non-homomorphic* but canonical lifting rule (e.g. Hensel on x, or lifting via Deuring's CM lift) makes T_Q − [k]T_P a computable function of k — refuted by Theorem 4.2 for any rule that is a function of (P, Q) separately, since then T_P, T_Q are fixed values not involving k, and the statistic equals nλ(T_Q) − k·nλ(T_P): one linear equation in two unknowns λ(T_Q), λ(T_P) ∈ Z/p; the unknown λ(T_P) is uniform over the rule's design and cannot be computed without a DLP in K-relative-to-H, which is the original problem. Prior art (post-hoc): Smart 1999, Satoh–Araki 1998, Semaev 1998 (anomalous attacks); the necessity of n = p is remarked there; the explicit canonical section [c]X and the torsor formulation I did not find stated. Xedni (lifting to Q) is excluded by instruction; this card is p-adic only.

**5. Cost model.** Obstruction. Any lift-based attack pays ≥ the cost of P^♯ (≈ 2^13 M per lift) and gains 0 bits; residual cost is rho, 2^130.4 M. Constant-factor content: none; this is a clean exact no-go with a 20-line proof.

**6. Experiment (Rust, frozen).** Two toy curves over p = 1000003 (seed 0x5EC1D04): (a) non-anomalous prime-order b*; (b) planted anomalous curve (#E = p) found by CM method with discriminant −3 or −4 if available at this p, else p = 1000003 replaced by the smallest p ≥ 10⁶ admitting an anomalous curve. Implement E(Z/p²) in Jacobian coordinates; for 10⁴ random lift pairs compute r = λ([n]Y) − k·λ([n]X) ∈ Z/p with k known to the harness. Support gate: on (a) chi-square uniformity test of r over 100 bins, p-value > 10⁻³, and λ([n]P^♯) = 0 exactly; on (b) r ≡ 0 always and Smart's recovery returns k. Kill: on (a) any bias with chi-square p < 10⁻⁶, or any computable statistic of lifts (we test 20 candidate functionals: Hensel-x, Hensel-y, twist, 2-isogenous curve, precision k = 3) predicting k above chance on 10³ fresh instances. Cap: 1 core-hour, 256 MB.

**7. Lean 4 map.** Theorem 4.1/4.2 abstractly: finite abelian group `G`, subgroup `K` with `Nat.Coprime (Fintype.card K) n`, `π : G →+ E'` with `π.ker = K`; unique complement via `[c]` with `c ≡ 0 mod |K|, c ≡ 1 mod n` (`Nat.chineseRemainder`, `ZMod`), and uniform fibers (`Finset.card_eq`). Fully feasible in Mathlib today. **Hardest missing lemma:** that E(Z/p²) is a group with K ≅ Z/p via the formal logarithm — Mathlib has Weierstrass points only over fields; projective points over a local ring and the formal group law are absent.

---

## Information-gain ranking

1. **Card 2 (Θ(p) barrier / p/√ℓ)** — the most decisive statement: in any model without coordinate structure, factor-base IC is ≥ p/√ℓ, collapsing to rho only at ℓ ≈ p. Cheap toy experiment, high falsifiability.
2. **Card 1 (tiny-or-total dichotomy)** — explicit constants 2D(A³+2r); kills the entire bounded-degree algebraic factor-base design space; Lean-feasible for multiples via division polynomials.
3. **Card 3 (subgroup escape)** — isolates the single open algorithmic problem (sub-d point-finding on the Kummer cover K_d) and has a measurable exponent β; most likely place for a surprise, most likely to fail.
4. **Card 4 (p-adic torsor)** — exact and Lean-ready, but closest to folklore; information gain is mainly in formally closing a transfer route and the explicit canonical section.

## Strongest rejected ideas (exact reasons)

- **Projective rho with Legendre-symbol hashing** (avoid affine conversion by hashing χ(X), χ(X − a_iZ²)): each symbol ≈ 30M vs ≈ 3M batched inversion; need ≥ 4 symbols/step ⇒ ≥ 40× per-step loss. Cost-dominated.
- **Two-track x-only Montgomery walk** (state (x(P), x(P+R)), steps P→2P or P→P+R): ≈ 10 ops/step vs ≈ 6, and only 2 branches ⇒ Teske-type rho-length inflation. Dominated on both axes.
- **Isogeny-cycle "free scalars"** via the explicit eigenvalue map End(E)→Z/n (π ↦ 1, √D ↦ 2−t): exact and cute, but rho/kangaroo/BSGS need additions, not scalar multiplications; no stage benefits.
- **Small-multiple equivalence classes** {[m]P : m ≤ M}: canonicalization costs M additions, gain √(2M); net loss for M > 1 (M = 1 is the negation map).
- **E(F_p) ⊂ E(F_{p²}) Gaudry–Diem decomposition**: factor base {x ∈ F_p} is *total* on E(F_p) (Card 1), cost p² ≫ p^{1/2}; embedding into any E(F_{p^k}) is a Card 1 corollary.
- **Montgomery-form identity χ(x(P+R))·χ(x(P−R)) = 1**: exact, but it is the 2-isogeny descent character, trivial on the odd-order subgroup; zero bits about k.
- **Tag tracing for EC**: no cheap partial proxy for x(P+R) because the slope needs a full inversion; the F_p^* trick does not transfer.
- **Curve-hopping rho on the volcano**: state space multiplies by #curves; weakness invariants (order, embedding degree, CM field) are isogeny-invariant.
- **Algebraic transfer maps E → G_a, G_m**: zero by completeness of E (folded into Card 4's narrative).

## Exhaustion note (why no rho constant-factor cards)

Every rho-side mechanism generated here (projective hashing, two-track x-only, block-step tables, run-length addends, Legendre canonicalization) reduces to "one affine addition with batched inversion per step" or is strictly worse; that floor (≈ 5M+1S) and the step count √(πn/4)(1+1/2r) with fruitless-cycle handling are prior art (Bos–Kleinjung–Lenstra; Bernstein–Lange–Schwabe; Blackburn–Murphy), within ≈ 1.25× of the generic bound. The remaining room is implementation, not structure, so these were not spent as cards. Cards 1–3 form a closed triangle: definable ⇒ tiny/total (1); unstructured ⇒ ≥ p/√ℓ (2); the only structured intermediate family ⇒ Θ(d) per trial unless N3 (3). [pcc:unverified] applies to all numerical predictions above.
