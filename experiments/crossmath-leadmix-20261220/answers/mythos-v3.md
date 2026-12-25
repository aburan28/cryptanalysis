**Plan.** Six leads, not ten: four are structural audits that each decide several live lanes with a near-free experiment (yield, local lifts, global lifts, function-field xedni), two are the only places I can see a non-zero chance of moving the exponent (slope barrier via symmetry/monodromy; slope barrier as a proof-complexity question). Every lead imports a specific theorem from ≥2 branches and ends in a toy-curve experiment that fits on this machine. Honesty flags separate theorem candidates from heuristics.

---

## Lead 1 — Sidon ceiling on factor-base yield

**Name**: SIDON-CEILING.

**Fields mixed**:
- *Additive combinatorics*: B_m (Sidon-type) sets; the exact identity Σ_R D_m(R)² = N⁻¹ Σ_χ |V̂(χ)|^{2m} and Hölder-flatness of the Fourier spectrum.
- *Analytic number theory / ℓ-adic sheaves*: Kohel–Shparlinski bound |Σ_{x∈I} χ(P_x)| ≪ √p·log p for every nontrivial character χ of E(F_p) and every interval I, proved with the lisse rank-1 sheaf L_χ attached to the Lang isogeny torsor Q ↦ φ(Q) − Q.
- *Complexity*: Goldreich–Levin / Akavia–Goldwasser–Safra list decoding: a poly-time predicate with correlation δ to a character of prime order on E(F_p) yields a poly(1/δ, log N)-time ECDLP solver.

**Mechanism**: Attacks the *factor-base yield* barrier by proving it is not a barrier worth exponent-level effort. Let G = E(F_p), |G| = N, V ⊂ G, v = |V|, and D_m(R) = #{(P_1..P_m) ∈ V^m : ΣP_i = R}. The number of unordered m-multisets is M = C(v+m−1, m), so #{R : D_m(R) > 0} ≤ M for *any* V, while a uniformly random V of the same size decomposes N(1−e^{−λ})(1+o(1)) targets, λ = M/N (Poisson heuristic, exact for m = 2 in expectation). Hence the yield beat of any factor base over a random one is ≤ λ/(1−e^{−λ}) ≤ e/(e−1) ≈ 1.58 in the balanced regime λ ≤ 1, with equality iff V is a B_m set in G. This is a theorem, independent of how V is defined, and it subsumes the refuted "algebraic locus" class and anything MOON-8 could learn. The second-moment identity sharpens it: given Parseval Σ_χ|V̂(χ)|² = Nv, the 2m-th moment is minimized at a flat spectrum, which intervals already achieve up to (1+o(1)) by Kohel–Shparlinski. The only way to deviate from flatness is correlation of 1_V with some χ ≠ 1; for N prime that is a hardcore predicate, so any coordinate-decidable V with non-flat spectrum is already an ECDLP break. For smooth N the computable characters are exactly the Kummer/isogeny-descent maps (e.g. P ↦ ((x−e_1)/p)·((x−e_2)/p) when E[2] is rational), i.e. Pohlig–Hellman — nothing more. Corollary for Gowers: U² structure of the log image is exactly the PH part; the U³ (quadratic-phase) residual is a sum over the 4-dimensional eight-fold fibre product of E over the cube {x+ε·h}, so Deligne-type cancellation predicts ‖e(a·log/N)‖_{U³}^8 = 3/p·(1+o(1)) + O(C·p^{−2}) — indistinguishable from a random function.

**First experiment**: ecdb curve with p ≈ 2²⁰, N prime; full log table (16 MB). Bases of size v ≈ √N: V_rand, V_int = {x < v}, V_sidon = {aP : a ∈ Bose–Chowla B_2 set} (needs the log table, fine for a toy), and on a second curve with rational E[2], V_desc = 2E(F_p). For m = 2 compute the decomposable fraction exactly and Σ_χ|V̂(χ)|⁴ by a length-N FFT in log-space. Cost: < 1 minute. Expected signal: V_rand ≈ V_int to within 1% (both near-flat), V_sidon at the ceiling λ/(1−e^{−λ}), V_desc exactly the PH gain and nothing else. One-off U³ check: exact ‖·‖_{U³}^8 via p FFTs at p ≈ 2¹⁸ (≈ 2³⁷·18 ops, hours on 64 threads), compared against a random-function control.

**Pre-registered falsifier**: Any coordinate-decidable base from the lab catalogue whose measured beat exceeds λ/(1−e^{−λ}) at two primes (would contradict the theorem → implementation bug), or MOON-8 recovering on a prime-N curve a character correlation > 4/√N (would be a hardcore-bit break; publish immediately).

**Merge map**: Subsumes *Gowers U3 of the log image*, *F1 unsupervised U2 character learning (MOON-8)*, *torsor/deck period* (the deck group of the Lang torsor is E(F_p) and the period of a fibre point over R is ord(R), i.e. the DLP), and *Lange–Winterhof interpolation* (their degree lower bounds are the same Weil-bound family; with the ceiling, interpolating log on a structured base has no target). Independent of all slope lanes.

**Honesty flags**: Ceiling and flatness identity: theorems (two-line counting + Fourier). Interval near-flatness: theorem (Kohel–Shparlinski). "Non-flat spectrum ⇒ ECDLP break": conditional, i.e. equivalent to ECDLP hardness. U³ main-term formula and the constant C: heuristic until the Betti numbers of the fibre product are computed.

---

## Lead 2 — Serre–Tate splitting audit of local lifts

**Name**: SPLIT-AUDIT.

**Fields mixed**:
- *Formal groups / p-adic Hodge theory*: for p ∤ N, E_0(Z_p) = E_1(Z_p) ⊕ T with E_1 ≅ Z_p the formal group and T = E_0(Z_p)_tors ≅ E(F_p) (Ext¹(Z/N, Z_p) = 0); for the Serre–Tate canonical lift E^can this is the splitting of the p-divisible group into étale and multiplicative parts.
- *Class field theory*: T ⊂ E^can[N] generates the ray class field of conductor N over the CM field K = Q(π); by Shimura reciprocity Frob_𝔮 acts on E^can[N] as multiplication by a generator of 𝔮, so "DLP on T" is the Artin-symbol search in (O_K/N)^× — exponential, and the only computable Frobenius (at p) acts trivially on T.
- *Elliptic divisibility sequences*: Ward/Stange nets compute the local p-adic height λ_p and formal log; the audit is phrased in their terms.

**Mechanism**: Attacks the *setup/relation-source* question for all p-adic lift lanes by proving what information a local lift can carry. The projection onto T is computable: T(P̂) = [M]P̂ with M = N·(N⁻¹ mod pⁿ), and T(kP̂) = k·T(P̂) exactly (prime-to-p torsion reduces injectively). Every lane-relevant local invariant factors through the E_1-component: (i) Coleman's extended elliptic log (the unique locally analytic homomorphism E_0(Q_p) → Q_p) kills T, so ∫_{P̂}^{R̂} ω = log(c_R) − log(c_P) depends only on the formal components c; (ii) the Bernardi/MTT local height, extended by λ_p(Q) := N⁻² λ_p([N]Q), satisfies λ_p((c,t)) = λ_p(c) because [N](c,t) = (Nc,0) and λ_p is quadratic on E_1; (iii) Serre–Tate coordinates are invariants of the *curve*, not the point. For an arbitrary lift the formal component is a free choice; for the torsion lift it is 0. Hence no local lift invariant depends on k unless p | N (Smart's attack). Positive content: the only p-adic loophole is a_p ≡ 1 mod p, and the Hasse invariant (Cartier operator on H⁰(Ω)) only detects a_p ≡ 0 — so "Cartier defect" is the wrong instrument for the wrong exception.

**First experiment**: Toy ordinary curve, p ≈ 2²⁰, N prime ≠ p; naive Weierstrass lift and the canonical lift (Satoh iteration to precision p⁸). For 10³ random (P, k): compute T(P̂), check T(R̂) = [k]T(P̂) mod p⁸; evaluate the lab's EDS height, Coleman integral and "E^nat coordinates" on (a) P̂, (b) P̂ + c for random c ∈ E_1, (c) T(P̂). Regress each against k. Cost: minutes, zero new code beyond glue. Expected signal: (a)−(b) differences depend only on c; (c) identically 0 (heights, logs) to precision p⁻⁸; regression coefficient on k = 0.

**Pre-registered falsifier**: A nonzero k-coefficient (above p⁻⁸ noise) for any of the three invariants on a non-anomalous toy curve. If none appears, the three lanes close; the anomalous subfamily is already Smart.

**Merge map**: Subsumes *quasi-quadratic p-adic height (EDS)*, *Coleman = E^nat coordinates*, *Cartier defect vs zeta*. Independent of global-lift lanes (Lead 3) and xedni (Lead 4), which are not local.

**Honesty flags**: Splitting, projection formula, Coleman homomorphism and λ_p factorization: theorems (odd p, p ∤ N). Shimura-reciprocity obstruction to "DLP on T": theorem for E^can with End = O_K, heuristic for non-maximal orders. "No lane can route around this": a claim about the lane list, not a theorem.

---

## Lead 3 — Global-lift audit: root numbers and Sha phantoms versus hardcore bits

**Name**: EPSILON-PARITY.

**Fields mixed**:
- *Analytic number theory*: root number w(E_0) = Π_v w_v (Tate's algorithm); Helfgott's theorem/conjecture that root numbers equidistribute in non-isotrivial rational families; w_p = +1 whenever E_0 has good reduction at p.
- *Galois cohomology / arithmetic statistics*: 2-descent, Sel²(E_0/Q), Cassels–Tate; Delaunay–Poonen–Rains distribution of Sha[2].
- *Complexity*: Blum–Micali halving (N odd) and Goldreich–Levin: a predictor of LSB(k) or of any Z/2-linear function of the bits of k with advantage δ gives an ECDLP algorithm in Õ(δ⁻²·log N) oracle calls; to beat ρ one needs δ > p^{−1/4}.

**Mechanism**: Attacks the claim that a *global* lift E_0/Q through integer lifts (x̂_P, ŷ_P, x̂_R, ŷ_R) (a_4, a_6 solved linearly) carries k in its root number or 2-Selmer/Sha structure. Two obstructions: (1) decoupling — w_p = +1 because E_0 reduces to E at p, and for ℓ ≠ p, w_ℓ depends on the ℓ-adic data of a_4, a_6 ∈ Q, i.e. on residues of the *integer lifts* mod ℓ^j, which are a free lifting choice independent of k once x_R mod p is fixed; (2) any correlation that survives is an efficiently computable predicate of (P, kP) with advantage δ, hence a bit-security break. Same for dim Sel² and the Sha[2] indicator: DPR heuristics give lift-independent distributions. The lane is a hardcore-bit conjecture in disguise; it deserves one empirical number, not a program.

**First experiment**: p ≈ 2²⁰, N prime; 10⁴ random (P,k); two lifting rules (minimal lifts in [0,p); randomized lifts). Compute w(E_0) with PARI `ellrootno` (Δ ≈ p⁶ ≈ 2¹²⁰ factors in ~1 s; Tate's algorithm is 200 lines of Rust if PARI is absent). Correlate w with LSB(k), MSB(k), (k/N), and 16 random Z/2-linear functions of the bits of k. On a 10³ subsample at p ≈ 2¹² run `ellrank` for Sel² and correlate dim Sel² and the Sha[2] indicator the same way. Cost: ≤ 3 core-hours. Expected signal: all |ρ| ≤ 0.03 (3σ), and no dependence on lifting rule.

**Pre-registered falsifier**: |ρ| > 0.05 for any fixed predicate, reproduced on a second curve with the randomized lifting rule. Pass → both lanes close; fail → a bit-security break of ECDLP, the most valuable outcome in this document.

**Merge map**: Subsumes *root number of a lift as a bit of k*, *phantom points of Sha[2]*. Independent of Lead 2 (local) and Lead 4 (function-field).

**Honesty flags**: w_p = +1 and the decoupling of w_ℓ from k given the lift residues: theorems. Helfgott equidistribution: conditional (Chowla + square-free sieve) and about averages, not about correlation with k — the null expectation is heuristic. Bit-security reduction: theorem (generic). DPR distribution for Sha[2] of lifts: heuristic.

---

## Lead 4 — Cubic-pencil theorem for function-field xedni

**Name**: PENCIL-NOGO.

**Fields mixed**:
- *Algebraic geometry of elliptic surfaces*: Shioda–Tate; every rational elliptic surface is the blow-up of P² at the nine base points of a pencil of cubics ⟨F, G⟩, with MW ≅ NS/(trivial lattice) ≅ E_8 generated by E_i − E_9 for distinct base points; Oguiso–Shioda: the stratum of MW rank r has exactly r moduli, rank drops come from reducible fibres.
- *Height theory / Diophantine geometry*: Silverman's specialization sp_{t_0}: 𝓔(F_q(t)) → E_{t_0}(F_q) is a group homomorphism; Shioda's height pairing ⟨σ,τ⟩ = χ + σ·O + τ·O − σ·τ − Σ_v contr_v(σ,τ) bounds coefficients of any lattice relation.
- *Generic-group lower bounds*: Shoup / Gaudry–Schost: finding Σ n_i P_i = 0 with |n_i| ≤ B among r points of a prime-order group costs Ω((2B+1)^{r/2}) generically.

**Mechanism**: Attacks the *relation source* of all xedni lanes. Because sp_{t_0} is a homomorphism, Σ n_i σ_i = 0 in 𝓔(F_q(t)) forces Σ n_i P_i = O in E(F_q): lifting cannot create relations, it can only certify pre-existing ones with |n_i| ≤ B(heights). For random points in a prime-order group such a relation exists with probability ≤ (2B+1)^r/N, so success requires (2B+1)^r ≳ N, i.e. a candidate space of size ≥ N — ρ cost or worse unless the lift does non-generic work. For fibre degree d = 1 the statement is exact and geometric: the interpolation family (surfaces with fibre E at t = 0 and r integral sections through P_1..P_r) is the (8 − r)-dimensional family of cubics G through P_1..P_r modulo F; the sections are the exceptional curves over the base points; they are dependent iff a reducible fibre passes through the P_i, i.e. iff a line (r ≥ 3) or conic (r ≥ 6) through a subset of the P_i is a fibre component — which is exactly the chord relation P_i + P_j + P_k = O or the coconic relation Σ_6 P_i = O, already visible on E, each with probability 1/N. The Noether–Lefschetz count agrees: expected dimension (8 − r) − (9 − r) = −1, i.e. q⁻¹ expected surfaces, which is the probability of one specific relation. For d ≥ 2 (K3 via quartic or (2,2) pencils) the same mechanism reads: dependent sections ⟺ a low-degree hypersurface through the points in a fixed embedding of E ⟺ a relation with coefficients in {0,±1,±2}. "Growing rank" (CH-L4) only enlarges B polynomially while the success bound stays (2B+1)^r/N.

**First experiment**: q ∈ {31, 61, 127}, E with prime N. For r ∈ {3, 5, 7}, sample 10⁴ random r-tuples; enumerate cubics G through them (projective (9 − r)-dimensional space, ≤ q⁶ members at r = 3; subsample 10³ at random if larger); for each pencil compute Δ(t) (degree 12), factor it, run Tate's algorithm per bad fibre, get the MW rank by Shioda–Tate and the Gram matrix of the r exceptional sections via intersection numbers. Cost: ≈ 10⁶ pencils × 10⁴ ops ≈ 10¹⁰, minutes on 64 threads. Expected signal: det Gram = 0 exactly when three of the points are collinear or six coconic in the Weierstrass plane; dependent fraction ≈ C(r,3)/N (+ C(r,6)/N), matching the predicted relation-count. Second run: instrument CH-L4 on the same instances, record B from section heights, compare its hit rate to (2B+1)^r/N.

**Pre-registered falsifier**: A dependent configuration with no line/conic (d = 1) through a subset of the points, or CH-L4 hit rate > 10×(2B+1)^r/N at two primes. Either would mean the lift does non-generic work — then, and only then, fund the lane.

**Merge map**: Subsumes *xedni function-field sections*, *function-field xedni lift (alpha=3 linear)*, *lifting with growing rank (CH-L4)*. Independent of Leads 2–3.

**Honesty flags**: Homomorphism obstruction and the success bound (2B+1)^r/N: theorems. Pencil/exceptional-curve dictionary for d = 1 and "dependence ⟺ reducible fibre through the points": theorem for distinct base points (degenerate base loci need a case check). Oguiso–Shioda moduli count: theorem over F̄_q; the F_q-rank can only be smaller, which does not help. Extension to d ≥ 2: heuristic (sketched via NL loci), to be made precise if CH-L4 survives.

---

## Lead 5 — Symmetry/monodromy-reduced Semaev slope spectroscopy

**Name**: MOLIEN-SLOPE.

**Fields mixed**:
- *Invariant theory*: the group Γ = S_m ⋉ (E(F_p)[2]^m)_{Σ=0} acts on the fibre of the summation map (translation by T = (e,0) is the Möbius involution x ↦ e + f′(e)/(x−e); for j ∈ {0,1728}, Aut(E) ∋ ζ acts by x ↦ ζx on the whole problem); Molien series of the invariant ring give the degree-by-degree size of the quotient system (FGHR did the binary case).
- *Commutative algebra*: Bardet–Faugère–Salvy degree of regularity from Hilbert series of (semi-)regular systems; Lazard: F4 cost is governed by the Castelnuovo–Mumford regularity of the Macaulay matrices.
- *Galois/monodromy theory*: the decomposition cover E^m → A^m, (P_i) ↦ (x(P_i), x(ΣP_i)) has monodromy a subgroup of the wreath product (Z/2)^m ⋊ S_m modulo the group law; extra automorphisms or rational 2-torsion shrink it, and the first fall degree is the smallest degree with a nontrivial Γ-invariant syzygy.

**Mechanism**: Attacks the *slope barrier* (0.125/bit) directly, in the only direction where something could move: whether the slope is intrinsic or partly symmetry waste. Prediction from the Molien/BFS calculation: dividing by |Γ| lowers the *intercept* of fall degree versus bits by ≈ log|Γ| but leaves the slope unchanged, because the slope is carried by the number of bit variables, which Γ does not touch. If that prediction holds for generic j, j = 0, j = 1728, and full rational E[2] (with Γ-invariant factor bases built from I ∪ τ(I)), the lanes *Semaev special-j IC*, *isogenous model with cheapest IC* (cheapest = maximal Γ), *chained x-doubling base* (the [2]-quotient is the Γ-quotient by the 2-torsion part) and *rho on E/Aut* collapse to one known constant factor √|Aut| / |Γ|. The non-zero chance: special-j curves where the monodromy drops by a factor growing with m, which would show up as a slope change, i.e. a genuine weak class.

**First experiment**: ecdb curves with p from 2⁸ to 2²⁴, four families (generic; j=0 with p ≡ 1 mod 3; j=1728 with p ≡ 1 mod 4; full E[2]), m = 3 and m = 4, bit-encoded interval base, Γ-invariant encoding in the Rust F4 tower with the existing fall-degree slope tracker; also compute the Molien-predicted Hilbert series of the invariant quotient in Macaulay2/Singular for m = 3 and compare predicted vs observed first fall degree. Cost: ≈ 10–20 core-hours total. Expected signal: intercept shift ≈ log₂|Γ| bits-equivalent, slope within 5% across families.

**Pre-registered falsifier**: Slope difference < 5% between special and generic families at m = 3 and m = 4 kills the exponent hope and closes the five lanes to a constant-factor engineering note. (Slope drop > 15% for any family: switch all compute here.)

**Merge map**: Subsumes *Semaev special-j IC*, *isogenous model with cheapest IC*, *chained x-doubling base*, *rho on E/Aut*, and provides the instrument for *weak-class instrument calibration* and *construction normal forms / instruments*. Feeds Lead 6 (same harness).

**Honesty flags**: Γ-action and invariance of S_{m+1}: theorem. Molien/BFS prediction of intercept-only effect: heuristic (semi-regularity is not proved for Semaev systems, which is the whole point of measuring). Monodromy ↔ first fall degree: conjecture, stated to be falsified. Probability of a slope change: a few percent.

---

## Lead 6 — Proof-complexity floor for the bit-encoded Semaev system

**Name**: PSEUDO-SLOPE.

**Fields mixed**:
- *Proof complexity*: Sherali–Adams / Sum-of-Squares / Polynomial Calculus degree lower bounds via pseudo-expectations (Grigoriev's Ω(n) bound for knapsack; Buss–Grigoriev–Impagliazzo–Pitassi for modular counting); Lasserre hierarchies as the algorithmic side (level ℓ ⇒ LP/SDP of size n^{O(ℓ)}).
- *Commutative algebra*: Castelnuovo–Mumford regularity of the Semaev ideal with Boolean bit axioms b² = b; Macaulay matrices as the shared object of F4, SA and CDCL learning.
- *Analytic number theory*: Weil-type equidistribution of low-degree moments of the bits of x(P) over random P ∈ E(F_p) — the natural source of a pseudo-expectation that fools low-degree tests.

**Mechanism**: Attacks the *slope barrier* from the other side: is 0.125/bit a property of F4 or of the problem? Encode x_i = Σ_j 2^j b_{ij}, b_{ij}² = b_{ij}, S_{m+1}(x, x_R) = 0 over F_p (or the lab's Kummer-tower/MILP-with-carry encoding, where the modular equation becomes S(x) = p·w with bounded integer w; the *S3 no-wrap* condition is a linear SA constraint). Two outcomes, both decisive. Positive: if the SA level (or SoS degree) at which the relaxation becomes integral/refuting stays O(1) or O(log p) as p grows for m ≥ 3, then decomposition costs quasi-polynomial time, and with m = 5 (|V| = p^{1/5}, sparse LA p^{2/5}) the pipeline beats p^{1/2} — this is the only route in this document to an actual L-exponent change. Negative: if the tightness level grows linearly in bits (predicted ≈ 0.125/bit, matching F4 by Lazard's regularity correspondence), the slope barrier becomes a proof-complexity statement and the MILP/CDCL/SA/equation-budget lanes die together; the theorem candidate is then a degree lower bound c·bits built from a pseudo-expectation whose degree-d moments are the uniform-on-V^m moments corrected by the Fourier expansion of 1[ΣP_i = R], with the nontrivial-character terms controlled by Lead 1's character sums.

**First experiment**: m = 3 (S_4, degree 4 per variable), bit length per variable b ∈ {4,5,6,7,8} (p ≈ 2^{12..24}), 100 random targets per b, half decomposable. Run SA levels 1–5 with HiGHS and SoS degrees 2–6 with SCS (degree 6 on 24 bit variables: moment matrix ≈ C(27,3) ≈ 3·10³, trivial; on 40 variables ≈ 1.2·10⁴ rows, ≈ 1.2 GB, feasible). Record the minimal level that certifies infeasibility or yields an integral point; fit level vs b; compare with the F4 slope on the same instances via Lead 5's harness. Cost: ≈ 50–200 core-hours, well under the 44 GB cap. Expected signal: level slope ≥ 0.1/bit (kill).

**Pre-registered falsifier**: Level slope ≤ 0.03/bit across b = 4..8 with the same trend at m = 4 would falsify the barrier hypothesis and justify a dedicated program; level slope ≥ 0.1/bit kills the six lanes below and promotes the lower bound to the Lean frontier as a theorem target.

**Merge map**: Subsumes *Sherali-Adams level / MILP nodes*, *Macaulay span as CDCL propagator*, *A7 equation-budget attempt*, *shared-coefficient membership circuits*, *S3 no-wrap closedness screen*, *bilinear section presentation* (the chord determinant det(P_1, P_2, −R) = 0 is the bidegree-(1,1) presentation of the m = 2 fibre; chaining through auxiliary points gives an all-bilinear system whose SA/SoS behaviour is exactly what this lead measures). Independent of *correlated targets for sub-quadratic linear algebra* (LA is not the binding barrier for prime fields; leave it as engineering).

**Honesty flags**: SA/SoS ⇒ algorithm if level bounded: theorem. F4-degree ≈ regularity: theorem (Lazard) for the zero-dimensional case; the Boolean-axiom variant is standard. Degree lower bound via Weil-equidistributed pseudo-expectation: speculation — the trivial-character pseudo-expectation does not satisfy Ẽ[S·g] = 0 exactly, so the construction needs the Fourier correction to be made rigorous. Probability of the positive outcome: 1–2%.

---

## Ranking, cheapest test, one-month bet

**1. Ranking by (probability of a genuine exponent improvement) × (cheapness of first test)**, with both factors stated because the audits score zero on the first factor by design:

| Rank | Lead | P(exponent gain) | Cheapness (0–1) | Product | Note |
|---|---|---|---|---|---|
| 1 | MOLIEN-SLOPE (5) | ≈ 0.03 | 0.8 | 0.024 | only weak-class hunt with a measurable signal |
| 2 | PSEUDO-SLOPE (6) | ≈ 0.02 | 0.4 | 0.008 | only route to an L-exponent change for general p |
| 3 | EPSILON-PARITY (3) | ≈ 0.002 | 0.9 | 0.002 | "gain" = a bit-security break if the null fails |
| 4 | SPLIT-AUDIT (2) | ≈ 0.001 | 1.0 | 0.001 | theorem-level; experiment is a sanity check |
| 5 | SIDON-CEILING (1) | 0 (proved ceiling 1.58) | 1.0 | 0 | highest lane-closing value, zero upside |
| 6 | PENCIL-NOGO (4) | 0 | 0.9 | 0 | closes three lanes, zero upside |

Execution order by information per core-hour is the reverse of the upside order: 2 → 1 → 4 → 3 → 5 → 6, because the first four cost under a day combined and retire 16 of the 24 live labels, leaving the compute budget for 5 and 6. If the lab insists on the metric literally, run 5 first; it is cheap and shares a harness with 6.

**2. The single cheapest discriminating experiment**: Lead 2's splitting identity check — compute T(P̂) = [M]P̂, verify T(kP̂) = k·T(P̂), and regress the lab's EDS height, Coleman integral and E^nat coordinates against k on 10³ toy instances at precision p⁸. Minutes of compute, no new mathematics to implement, and it decides three live lanes (plus the anomalous-only loophole) with a yes/no at p⁻⁸ precision. Lead 1 is even cheaper in the sense that its conclusion needs no experiment at all, but the FFT run is worth doing once to calibrate MOON-8 and the yield instrument against the proved ceiling.

**3. One month of compute**: PSEUDO-SLOPE (Lead 6), with MOLIEN-SLOPE as its one-day warm-up on the shared F4/bit-encoding harness. Reasons: (a) it is the only lead whose positive outcome is an L-exponent change for *generic* prime-field curves rather than a weak class; (b) its negative outcome is not a dead end but a theorem target — a proof-complexity lower bound explaining the 0.125/bit slope — which would close six lanes at once and is publishable in its own right; (c) the SDP/LP workloads (degree-6 moment matrices ≈ 10⁴ rows, ≈ 1 GB each, embarrassingly parallel over targets and bit lengths) match the machine's 64 threads and 44 GB compute cap, and the checkpointed job system handles the long SoS runs. Everything else in this list either closes in a day or is a constant-factor story the lab already knows how to price.
