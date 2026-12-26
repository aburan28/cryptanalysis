# Metric Geometry → Prime-Field ECDLP: Bounded Report (Revision 2)

**Plan.** Shared notation and a category finding → three idea cards (M1 walk stage; M2 descent/decomposition certificate; M3 metric-leakage lower bound) → state-of-the-art map → ranked table → sources and post-cutoff verification queries. Knowledge cutoff: training data to about early 2025; nothing later is assumed. All unexecuted predictions are [pcc:unverified]. No new PCC claim is made.

**Shared notation.** p prime; E/F_p short Weierstrass; G=⟨P⟩≤E(F_p), |G|=r prime, h=#E(F_p)/r; Q=λP. x̃(R)∈[0,p) is the integer lift of x(R); note x̃(−R)=x̃(R). e_p(z)=exp(2πiz/p); χ ranges over characters of G≅Z/r. Weil input (cited, not reproved): for u≠0 and any χ, W(u,χ):=Σ_{R∈G} e_p(u·x̃(R))χ(R) satisfies |W|≤c_W√p (Bombieri 1966 via Kohel–Shparlinski 2000; absolute c_W, expected ≤4 — verification query Q6). Two-point version W₂(u,v;T,χ)=Σ_R e_p(u·x̃(R)+v·x̃(R+T))χ(R) obeys the same bound with c_W scaled by the degree of the rational function. Interval indicators on F_p have Fourier ℓ¹-norm ≤ log p+2 (completion loss).

**Category finding, stated up front.** Finite cyclic groups have trivial coarse geometry: Gromov hyperbolicity, coarse embeddings, and Ollivier curvature (≥0 for every abelian Cayley graph, Klartag–Kozma–Ralli–Tetali 2016) cannot separate step sets or beat Shoup's Ω(√r). The non-decorative metric content is (i) rigorous analysis of walks whose partition/DP predicates are *coordinate-defined* (M1), (ii) spectral certification of *coordinate-defined* generating sets (M2), (iii) lower bounds charging *metric leakage* from coordinates (M3). All three share one hard lemma family (Weil-type mixed sums) and one open obstruction (adaptive-path quasi-randomness), isolated explicitly rather than hidden. [pcc:unverified]

---

## M1 — Affine-hashed partitions with Cayley-box discrepancy (walk stage; rigorous Θ̃(√r) target)

**1. Object.** Step set S={s_i=a_iP+b_iQ}_{i<k}, Γ=Cay(G,S). *Cayley box* Box(A;N)={A+Σ_i n_i s_i : 0≤n_i<N} as a multiset (image of the ℓ∞-ball of the free cover Z^k). *Affine partition* ι_{a,b}(R)=⌊k·((a·x̃(R)+b) mod p)/p⌋, (a,b)∈F_p^*×F_p; *affine DP predicate* δ_{a',b'}(R)=[((a'·x̃(R)+b') mod p)<θp]. Invariant: box discrepancy D(Box,c)=|#{n: ι(A+n·s)=c}−N^k/k|. Functional: collision time τ.

**2. Construction.** van Oorschot–Wiener parallel rho with negation map; only the hash changes.
```
setup : draw (a,b,a',b') once per run; draw (a_i,b_i) for i<k; s_i = a_i P + b_i Q
walk  : R = αP+βQ; loop { c = ι(R); R = |R + s_c| (canonical ±); α += a_c; β += b_c (sign-tracked);
        if δ(R): emit (x̃(R),α,β); on table match (α,β),(α',β') with β≠β': λ = (α−α')(β'−β)^{-1} mod r }
check : accept λ iff λP = Q (one scalar multiplication); otherwise keep walking
```
Q enters only through b_iQ inside the steps and through x̃(R) inside ι, δ. Fruitless 2-cycles are handled exactly as in Bernstein–Lange–Schwabe (step-index memory), unchanged.

**3. Prior art / atlas.** Teske (2001) r-adding walks; Miller–Venkatesan (2006) O(√r log³r) and Kim–Montenegro–Peres–Tetali (2010) Θ(√r) — both assume the partition is a random oracle; implementations use ι=x̃ mod k with no proof. New content: the affine family yields *exact* pairwise independence of labels on distinct ±-classes (F1, no Weil input), and box discrepancy becomes provable (F2). Advances the atlas record "generic-oracle bounds" toward coordinate-defined partitions; it is not an index-calculus object and not a Semaev variant.

**4. Hypotheses.** H1 (theorem target): for r≥p^{1/2+ε}, E_{a,b,a',b',S}[τ]≤C√r(log p)^c unconditionally. Provable now: (F1) for x̃(U)≠x̃(V), (ι(U),ι(V)) is uniform on [k]² up to O(1/p) (the map (a,b)↦(ax̃(U)+b, ax̃(V)+b) is a bijection minus the diagonal). (F2) For the random step set, E_S[D(Box,c)]≤c₁√p(log p)^{k+1}: write the box's multiplicity function μ on G, expand μ in characters (μ̂(χ_τ) is a product of k geometric sums in τσ_i, σ=log vector of S), so Σ_box e_p(u·x̃(A+·))=Σ_χ μ̂(χ)χ̄(A)W(u,χ), and E_σ[Σ_χ|μ̂(χ)|]≤(c log N)^k — a Diophantine condition on the step logs that holds on average because the a_i,b_i are random. Open: the path-level version (adaptive paths of length √r are not boxes). Null N1: at p∈{2^40,2^48}, E[τ]/√(πr/4) agrees within 1% among ι=x̃ mod k, affine ι, and a keyed-PRF ι — the mechanism buys no speed and the value is rigor only. What changes my mind: (a) the path lemma provably needs boxes ≫√r·polylog ⇒ H1 downgraded to "box theorem only", mechanism dropped; (b) a >3σ gap between deterministic and PRF partitions ⇒ genuine coordinate bias, a finding in either direction.

**5. Costs.** Per step: batched affine EC addition ≈6M+1S amortized (Montgomery trick, 3M/element + 1I/batch); the affine hash adds 1M+1A+1 comparison ⇒ ≈+15% wall. Shift variant (a=2^e, random b): ≈+2% but loses (F1). Memory: DP table of θ·√(πr/4) entries, unchanged. Setup: O(k) point operations. Online: unchanged √r. Classification: rigorous-bound target (asymptotic up to polylog); the mechanism itself is constant-factor *negative* (−15%). Matched baseline: identical walk with ι=x̃ mod k. IC baseline: none competitive over prime fields (Petit–Kosters–Messeng 2016), so rho is the comparator.

**6. Experiment (Rust, frozen).** Curves y²=x³−3x+b over p₄₀=largest prime <2^40 (expected 2^40−87) and p₄₈ (expected 2^48−59), both recomputed and frozen; b=smallest positive value with #E prime (BSGS/Mestre counting); P=smallest-x point. Seeds: ChaCha20, key 0x4D310001+family index. Families: (A) ι=x̃ mod 20; (B) affine, k=20; (C) keyed PRF, k=20; (D) adversarial positive control: Pollard's 3-class partition (known ≈20% slower). θ=2^{−12}; 10⁴ trials each at p₄₀, 2·10³ at p₄₈; record τ, DP count, cycle escapes, λ-verification result. Box discrepancy: toy r≈2^24, k=3, N=2^8 (M=2^24, full tabulation): exact D for all classes against (F2) and against the random-subset scale √(M/k). Support gate: Welch test p<0.01 and |effect|≥3% to assert any difference. Kill: |effect|<1% across A/B/C and no path lemma within budget ⇒ close M1 as "box theorem + evidence", no mechanism adoption. Cap: 64 core-h, 16 GB. Artifacts: curve parameters, seeds, per-trial CSV, discrepancy tables, SHA-256 manifest.

**7. Lean 4.** `ZMod p`; `WeierstrassCurve.Affine.Point` with its Mathlib group law (Angdinata–Xu). Prove (F1) as a bijection lemma. Define Box as `Fin k → Fin N`; multiplicity function and its character expansion on `ZMod r` via `ZMod.dft`; factorization through the hom `(Fin k → ZMod r) →+ G`. State the Weil bound as an explicit hypothesis `hW : ∀ u χ, u ≠ 0 → ‖W u χ‖ ≤ c_W * Real.sqrt p` and derive (F2) with the Diophantine average as a separate lemma. Hardest missing lemma: Bombieri/Kohel–Shparlinski mixed sums (no Weil machinery in Mathlib); second: the adaptive-path lemma, which has no informal proof yet. [pcc:unverified]

---

## M2 — Fourier–Weil Waring covering of coordinate Cayley graphs (descent certificate; rigorous bound; √p barrier)

**1. Object.** Coordinate factor base S_B={R∈G∖{O}: 1≤x̃(R)≤B} (symmetric); Γ_B=Cay(G,S_B); ball growth γ_B(m)=|mS_B|; representation function R_m(Q)=#{(R₁,…,R_m)∈S_B^m: ΣR_i=Q}; Fourier coefficients Ŝ(χ)=Σ_{R∈S_B}χ(R); spectral invariant Δ_B=max_{χ≠1}|Ŝ(χ)|.

**2. Construction.** Exact identity R_m(Q)=(1/r)Σ_χ Ŝ(χ)^m χ̄(Q). With Parseval Σ_χ|Ŝ(χ)|²=r|S_B|, for every Q:

  |R_m(Q)−|S_B|^m/r| ≤ Δ_B^{m−2}|S_B|.  (★)

Weil step: for χ≠1, Ŝ(χ)=Σ_{u≠0}ĉ_B(u)W(u,χ), so Δ_B≤Δ_W:=c_W√p(log p+2); likewise |S_B|=Br/p+O(Δ_W). Theorem target T1: if

  B ≥ B_m := C·p^{m/(2(m−1))}·(h log p)^{(m−2)/(m−1)}  (m≥3),

then R_m(Q)=(1+o(1))|S_B|^m/r>0 for *every* Q∈G — every point is a sum of m points with x̃≤B (Waring-type), so a descent stage with this factor base needs no re-randomization. Exponents: m=3: p^{3/4}; m=4: p^{2/3}; m→∞: h√p·log p. Certificate algorithm (toy r): tabulate n↦x̃(nP); f=1_{S_B} on Z/r; FFT ⇒ Ŝ; m-fold convolution ⇒ exact γ_B(m), min_Q R_m(Q), Δ_B. Q enters only through x̃ when testing membership; any decomposition exhibited is checked by point addition; no scalar is recovered by this card.

**3. Prior art / atlas.** Semaev 2004, Gaudry 2009, Diem 2011; prime-field small-x factor bases: Petit–Kosters–Messeng 2016 (no gain over generic). Coordinate equidistribution on subgroups: Kohel–Shparlinski 2000, Lange–Shparlinski 2007. A Waring-type theorem for E(F_p) with small-x summands is not known to me (query Q2). Advances the atlas record "decomposition-probability audits": the heuristic 1/m! becomes a uniform rigorous statement in the supercritical regime, and the *certification barrier* is recorded: for B<h√p·log p, Δ_W≥|S_B| and (★) is vacuous, so every rigorous claim at IC-relevant B=p^{1/m}, m≥3, must come from non-spectral tools (small-box counts on the Semaev hypersurface S_{2m}=0 in [1,B]^{2m}, where current bounds save far less than the needed B^{m−1}).

**4. Hypotheses.** H2a: T1 holds with C≤8c_W. H2b [pcc:unverified]: Δ_B≤3√(|S_B|·log r) for all B (coordinate sets are spectrally random; Weil is far from tight for small B). Null N2: Δ_B tracks the Weil bound (structured) — would be striking. What changes my mind: γ_B(m) exceeding the random model |S|^m/m!·(1−O(|S|^m/r)) by >5σ at sub-threshold B ⇒ additive structure in coordinate sets ⇒ escalate to an attack lead — the only way this card becomes algorithmic.

**5. Costs.** Certificate: O(m·r·log r) time, O(r) memory (toy r≤2^28 only); at cryptographic size it is a theorem with zero runtime. Algorithmic value: none — at B≥B_m, |S_B|≥p^{1/2}/h, so linear algebra alone costs ≥|S_B|²≫√r, and finding a decomposition still requires solving S_{m+1} or a meet-in-the-middle of cost ≥|S_B|. Class: rigorous bound (asymptotic) plus boundary marker. Baselines: rho √r; IC not competitive (PKM 2016).

**6. Experiment (Rust, frozen).** Toy prime-order curves at p≈2^22 and 2^26 (y²=x³−3x+b, smallest b with #E prime, recomputed); full tabulation of G. B∈{p^{1/4},p^{1/3},p^{1/2},p^{2/3},p^{3/4}}·2^{j/4}, j=0..3. Compute Δ_B, γ_B(m) for m≤4, min_Q R_m(Q), histogram of R_m. Controls: 20 seeded random subsets of equal size (null distribution of Δ and γ); adversarial structured control: an arithmetic progression in logs of equal size (maximal Fourier mass) to show the pipeline detects structure. Support gate: Δ_B∈[0.5,3]·√(|S_B|log r) at all B, and min_Q R_m(Q)>0 for all B≥B_m. Kill/escalate: T1 failing at B≥B_m ⇒ bug or wrong constant; Δ_B>10√(|S_B|log r) ⇒ structure ⇒ escalate. Cap: 8 core-h, 8 GB. Artifacts: tables, Fourier spectra, manifests.

**7. Lean 4.** Finite-abelian Fourier on `ZMod r` (`ZMod.dft`; prove orthogonality/Parseval directly if absent — elementary); representation identity and (★): fully provable now (~300 lines). Define S_B via `WeierstrassCurve.Affine.Point` and `ZMod.val`. Weil bound as an explicit hypothesis on W; derive T1 with explicit constants. Hardest missing lemma: the mixed Weil bound; |S_B|=Br/p·(1+o(1)) needs it too. [pcc:unverified]

---

## M3 — Metric-leakage generic model: distortion-charged lower bound and unconditional smallness of coordinate-proximity bias

**1. Object.** Cyclic metric d_G(g,g')=min(|log(g−g')|, r−|·|) (word metric of Cay(G,{±P})); archimedean pullback metric d_x(g,g')=min(|x̃(g)−x̃(g')|, p−|·|). Test class 𝒯: indicators of boxes I×J⊂F_p² applied to (x̃(g),x̃(g')), including d_x≤κ. *Proximity bias* β(ℓ): maximum over T∈𝒯, hidden distances 1≤t≤ℓ, and Q-multipliers |b|,|b'|≤D of |Pr_λ[T(x̃(aP+bQ),x̃(a'P+b'Q))]−Pr_ref[T]|, where Pr_ref is the law for uniformly random unknown point(s) conditioned on the adversary's view. Model MLG(ℓ,β): Shoup's generic oracle for Z/r plus a free side oracle L on unordered label pairs returning a bit whose law depends only on [d_G≤ℓ], with |Pr[L=1|close]−Pr[L=1|far]|≤β (independent coins per pair); group operations cost 1, L-queries cost 0.

**2. Construction.** (a) Attack in MLG (upper bound): grid spacing δ=ℓ/κ with κ=C²/β², n=⌈√(r/δ)⌉, baby {iδP}_{i<n}, giant {Q−jnδP}_{j<n}; the differences λ−δm, m<r/δ, tile Z/r, so each window of ℓ consecutive m-values contains ≈κ close pairs only for the correct window; summing the free L-outputs per window gives aggregate bias βκ=C²/β against noise √κ=C/β — detectable with C≥4. Group ops 2n≈2C√(r/ℓ)/β; the correct window localizes λ to an interval of length ℓ, finished by a kangaroo at ≈√ℓ (Galbraith–Pollard–Ruprai). Optimizing ℓ≈C√r/β: T_att≈c·r^{1/4}β^{−1/2}, a gain iff β≫r^{−1/2}. λ is checked by λP=Q. (b) Lower-bound target: any MLG algorithm with T group ops has KL(real‖unbiased)≤β²·#(close pairs)≈β²T²ℓ/r, and Fano over ≈r/ℓ cells plus the generic √ℓ finish give T≥c·min_ℓ max(√(r/ℓ)/β(ℓ), √ℓ) — matching (a) up to constants. Provable-now weaker form (TV hybrid): success≤O(T²/r)(1+βℓ). (c) Unconditional instantiation: for T∈𝒯 and multipliers ≤D, Fourier-expand the box and apply W₂ to the rational function R↦u·x̃(aP+bR)+v·x̃(a'P+b'R) (degree ≤2(b²+b'²)); this yields β(ℓ)≤β_W:=c_W(2D²+1)√p(log p)²/r for every ℓ. Plugging into (b): T≥√r/(c·h^{1/4}(2D²+1)^{1/2}·log p). Hence every proximity/nearest-neighbour attack with small Q-multipliers is Θ̃(√r), unconditionally modulo the cited Weil bound.

**3. Prior art / atlas.** Shoup 1997/Nechaev 1994 (pure generic); Corrigan-Gibbs–Kogan 2018 (preprocessing); Lange–Shparlinski 2007 (one-dimensional equidistribution of x̃(nP)). Pairing a *leakage-parametrized* generic model with an *unconditional* Weil bound on the leakage parameter is, to my knowledge, new; it advances the atlas record "generic-oracle bounds" by charging metric leakage explicitly and closes the "archimedean nearest-neighbour" family of the category brief. Boundary: tests with large Fourier ℓ¹-norm (e.g. x̃ mod 2^t=0), algebraic tests (Semaev), and adversaries with large Q-multipliers (walks, where the degree 2b² kills the Weil bound) are *not* covered.

**4. Hypotheses.** H3a: (b) holds in KL/Fano form. H3b: (c) holds with c_W as in M1/M2. Null N3 (empirical): measured β(ℓ,κ) on toy curves is ≤β_W and within 3× of the random-relabelling scale, and the proximity attack performs exactly like BSGS of equal memory. What changes my mind: measured β>β_W (contradicts Weil — bug) or a sub-√r proximity attack in the model with β≤r^{−1/2} (proof error). An attack outside 𝒯 does not refute M3; it marks the boundary.

**5. Costs.** Zero algorithmic cost (lower bound). Verification: exact β(ℓ,κ) on toy curves is O(r) per (ℓ,κ); the attack prototype is O(√r) group ops with memory n labels. Class: rigorous lower bound (restricted model) plus unconditional parameter bound. Baselines: tight against BSGS/kangaroo; says nothing about IC routes.

**6. Experiment (Rust, frozen).** Toy curves as in M2 (p≈2^22, 2^26) and p₄₀ for the attack. (i) Exact β(ℓ,κ) for ℓ∈{2^i}, κ∈{p/2^j}, D=1, over tests d_x≤κ and 8 seeded random boxes; compare with β_W and with 20 random relabellings of G (null). (ii) Attack prototype vs matched BSGS at p₄₀, same memory n=2^20, 200 targets each, seed 0x4D330001; expect identical success/cost. (iii) Adversarial positive control: synthetic coordinate map c(nP)=(⌊np/r⌋+η_n) mod p with η_n uniform in ±p·2^{−s}, s∈{4,8,12}, giving β≈2^{−s}-scale leakage; the attack must reach the predicted r^{1/4}β^{−1/2} within factor 2, otherwise the attack analysis is wrong. Support gate: (i) within bounds and (iii) within 2×. Kill: (ii) shows a >3σ advantage for real coordinates (then (c) is false or buggy — escalate), or (iii) fails. Cap: 16 core-h, 8 GB. Artifacts: β tables, attack logs, manifests.

**7. Lean 4.** Finite-probability transcript model; the TV hybrid is elementary; the KL/Fano form needs Pinsker/Fano for finite distributions (check Mathlib `InformationTheory`; otherwise prove via Hellinger). Shoup's theorem is not in Mathlib — formalizing it (polynomial-identity simulation) is a large, known-method task. Bias bound (c): Fourier expansion of box indicators on `ZMod p × ZMod p` plus the two-point Weil hypothesis. Hardest missing lemma: Weil for the two-point rational function, and for walk adversaries the adaptive-path lemma shared with M1. [pcc:unverified]

---

## State-of-the-art map (math.MG lens)

- **Actual cyclic metric.** Cay(Z/r,S) with |S|=k has polynomial balls and diameter Θ(r^{1/k}); Alon–Roichman (1994): random S with |S|≥C log r gives expanders; abelian groups admit no bounded-degree expander families; Ollivier curvature of every abelian Cayley graph is ≥0 (KKRT 2016). Consequence: curvature, hyperbolicity, and coarse embeddings have no selection power over step sets; all gains are constant-factor or rigor.
- **Walk analyses.** Teske 2001 (k≥16–20 adding walks match the birthday constant); Miller–Venkatesan 2006; Kim–Montenegro–Tetali 2007; KMPT 2010 (Θ(√r) under random-oracle partition); negation map and fruitless cycles (Bos–Kleinjung–Lenstra 2010; Bernstein–Lange–Schwabe 2011); interval/multidimensional DLP (Galbraith–Ruprai 2010; Galbraith–Pollard–Ruprai 2013); preprocessing bound ST²=Ω̃(r) (Corrigan-Gibbs–Kogan 2018); generic bounds (Nechaev 1994; Shoup 1997).
- **Pullback/coordinate metrics.** Equidistribution: Bombieri 1966; Kohel–Shparlinski 2000 (subgroup sums O(√p)); Lange–Shparlinski 2007. Small-box point counts: Cilleruelo–Garaev 2011; Chang–Cilleruelo–Garaev–Hernández–Shparlinski–Zumalacárregui 2014. Prime-field summation-polynomial calculus: Semaev 2004; Gaudry 2009; Diem 2011; Petit–Kosters–Messeng 2016 (small-x factor bases not better than generic); survey Galbraith–Gaudry 2016.
- **Open in this category.** Rigorous collision bounds for deterministic coordinate partitions (M1); rigorous decomposition probabilities below the √p spectral barrier (M2 boundary); leakage-parametrized lower bounds with unconditional instantiation (M3). The common obstruction is quasi-randomness of coordinates along *adaptive* query paths, which Weil sums do not reach.

## Ranked table (expected information per unit cost)

| Rank | Idea | Class | Stage | Expected information | Cost | Main risk |
|---|---|---|---|---|---|---|
| 1 | M3 metric-leakage lower bound | rigorous LB + unconditional parameter bound | lower bound | Closes the nearest-neighbour/pullback-metric family; quantifies leakage needed to beat √r | 16 core-h; elementary proofs modulo Weil | Scope limited to small Q-multipliers and box tests |
| 2 | M2 Fourier–Weil Waring covering | rigorous bound + barrier | descent/decomposition | Uniform rigorous decomposition counts above B_m; documents √p certification barrier | 8 core-h; (★) provable now | Zero algorithmic value by construction |
| 3 | M1 affine partitions + box discrepancy | rigorous-bound target; mechanism −15% | walk | Box-level theorem now; path-level theorem would make rho's analysis unconditional | 64 core-h; hard open lemma | Path lemma may be out of reach; mechanism not adopted |

## Sources checked (stable citations where known)

- Shoup, "Lower bounds for discrete logarithms and related problems", EUROCRYPT 1997. Nechaev, Math. Notes 55 (1994).
- Teske, "On random walks for Pollard's rho method", Math. Comp. 70 (2001).
- Miller, Venkatesan, "Spectral analysis of Pollard rho collisions", ANTS VII (2006).
- Kim, Montenegro, Peres, Tetali, "A birthday paradox for Markov chains with an optimal bound for collision in the Pollard rho algorithm for discrete logarithm", Ann. Appl. Probab. 20 (2010).
- Bos, Kleinjung, Lenstra, "On the use of the negation map in the Pollard rho method", ANTS IX (2010). Bernstein, Lange, Schwabe, "On the correct use of the negation map in the Pollard rho method", AFRICACRYPT 2011.
- Galbraith, Ruprai, PKC 2010; Galbraith, Pollard, Ruprai, "Computing discrete logarithms in an interval", Math. Comp. 82 (2013).
- van Oorschot, Wiener, "Parallel collision search with cryptanalytic applications", J. Cryptology 12 (1999).
- Corrigan-Gibbs, Kogan, "The discrete-logarithm problem with preprocessing", EUROCRYPT 2018.
- Bombieri, "On exponential sums in finite fields", Amer. J. Math. 88 (1966). Kohel, Shparlinski, "On exponential sums and group generators for elliptic curves over finite fields", ANTS IV (2000). Lange, Shparlinski, "Distribution of some sequences of points on elliptic curves", J. Math. Cryptol. 1 (2007).
- Cilleruelo, Garaev, GAFA 21 (2011); Chang, Cilleruelo, Garaev, Hernández, Shparlinski, Zumalacárregui, Monatsh. Math. 174 (2014).
- Alon, Roichman, "Random Cayley graphs and expanders", Random Struct. Alg. 5 (1994). Klartag, Kozma, Ralli, Tetali, "Discrete curvature and abelian groups", Canad. J. Math. 68 (2016).
- Semaev, IACR ePrint 2004/031; Gaudry, J. Symb. Comput. 44 (2009); Diem, Compos. Math. 147 (2011); Petit, Kosters, Messeng, PKC 2016; Galbraith, Gaudry, Des. Codes Cryptogr. 78 (2016).
- Angdinata, Xu, "An elementary formal proof of the group law on Weierstrass elliptic curves", ITP 2023 (Mathlib group law).

**Post-cutoff verification queries (assessment date 2026-12-17).** Q1: any 2025–2026 rigorous collision bound for rho with *deterministic* coordinate partitions. Q2: any published Waring-type theorem for sums of elliptic-curve points with small x-coordinates over F_p, and its exponents versus B_m. Q3: Mathlib status of `ZMod.dft` Parseval, KL/Pinsker/Fano, and any Weil-bound formalization. Q4: new small-box point-count bounds for hypersurfaces mod p (relevant to the M2 barrier). Q5: any Lean/Isabelle formalization of Shoup's generic lower bound. Q6: exact constants in Kohel–Shparlinski mixed character sums over subgroups (value of c_W) and the two-point variant.
