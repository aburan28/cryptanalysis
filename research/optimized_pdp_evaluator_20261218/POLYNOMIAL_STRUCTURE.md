# PDP-structure-v1: a pre-registered Rust experiment on structure in prime-field point-decomposition polynomials

## 0. Scope and stance

**Setting.** E: y² = x³ + ax + b over F_p, cyclic subgroup ⟨G⟩ of prime order n, target Q = [k]G. PDP_m: given R, find P₁,…,P_m in a factor base F with ΣP_i = R. Semaev polynomials: S₂ = x₁ − x₂;

S₃ = (x₁−x₂)²x₃² − 2[(x₁+x₂)(x₁x₂+a) + 2b]x₃ + (x₁x₂−a)² − 4b(x₁+x₂);

S_{m+1} = Res_X(S_m(x₁,…,x_{m−1},X), S₃(x_m,x_{m+1},X)), deg_{x_i} S_{m+1} = 2^{m−1}, symmetric in all variables. "S3/S4/S5" ⇔ m = 2,3,4 summands.

**Membership systems.** M-A algebraic: F = {P : f(x_P)=0}, f monic of degree d; variants f_split = ∏(x−r_i) (random rational r_i) and f_bin = x^d − c with d | p−1 (x_P in a coset of the order-d subgroup). M-B bit-decomposition: x_i = Σ_{j<L} 2^j b_{ij}, b_{ij}² = b_{ij}. M-C interval x_P < d (non-algebraic; enumeration only). Symmetry modifiers: negation (implicit in x-only polynomials), S_m permutation, CM (j=0: x↦ζ₃x; j=1728: x↦−x), rational 2-torsion translation τ_T(x) = t + (3t²+a)/(x−t) for T = (t,0).

**Stance.** This is a design. Nothing was run; no sources were consulted while writing. Every quantitative expectation is tagged [pcc:unverified]. H_E: some structure lowers the effective exponent e in Cost_IC ≈ p^e at fixed m. H₀: all effects are constant-factor presentation effects. Heuristic reference exponents: direct B1 enumeration e_B1 = (m−1)/m for |F| ≈ p^{1/m}; rho e = 1/2. The generic rho/B1 cost ratio has exponent 1/2 − 1/m, which is zero at m=2 and 1/6 at m=3.

## 1. Instances, seeds, ledger

**Primes.** p_k := least prime ≥ 2^k with p_k ≡ 1 (mod 12), k ∈ {16,20,24,28,32,36,40}; ζ₃, i ∈ F_p, so all CM automorphisms are rational.

**Curve families per k** (parameters from the seed stream; retries logged): GEN random (a,b), #E prime; CM3 a=0, #E = h·n, h ≤ 12; CM4 b=0, h ≤ 12; T2 random (t,a), b = −(t³+at) so (t,0) ∈ E, h ∈ {2,4}. Discovery set A (indices 0–3); holdout set B (indices 4–7), touched only after hyperparameters are frozen (hash committed to the ledger).

**Public evaluation-only instances** (no solving): secp256k1 (j=0), NIST P-256, Curve25519 mapped to short Weierstrass. Used for coordinate evaluation of S₃/S₄/S₅ at arbitrary points, support/degree/symmetry measurement, 256-bit cost calibration.

**Factor bases.** d := ⌈λp^{1/m}⌉, λ ∈ {1,2}. M-A: f_split roots from the stream; f_bin uses the divisor of p−1 nearest d and samples r ∈ F_p^*, then sets c = r^d so x^d−c splits as the root coset r·μ_d. The actual number of curve points, not merely the polynomial degree, is the recorded factor-base size. M-B: L := ⌈log₂(λp^{1/m})⌉. Symmetry-invariant variants: F closed under a group H ≤ ⟨±1⟩ × Aut(E) × ⟨τ_T⟩; columns indexed by H-orbits.

**Targets.** N (natural): R = [α]G + [β]Q. P (planted): R = ΣP_i, P_i ∈ F. S (special): R ∈ F; R = ±2P₁; R = P₁ + T; x_R a root of f.

**Seeds.** master := BLAKE3-256("PDP-structure-experiment-v1"); ChaCha20 stream; sub-streams by domain separation (`curve/k/fam/i`, `fb/…`, `target/…`, `rho/…`, `probe/<id>`). Each probe consumes seeds from a counter; the final certificate records the counter, so omitted probes leave a detectable gap.

**Ledger.** Append-only JSONL: {probe id, input hash, output hash, cost counters, prev-hash}; published root hash; replay with the same seeds must reproduce every hash (deterministic Rust: BTreeMap only; fixed partitioning in parallel mode).

## 2. Rust architecture and cost accounting

Crates: `pdp-field` (Montgomery u64/u128; 256-bit via `crypto-bigint`, evaluation only); `pdp-curve` (two independent group laws: affine with batched inversion, Jacobian projective; toy point counting by Mestre/BSGS); `pdp-poly` (sparse multivariate BTreeMap<exponent vector, F_p>; dense univariate with Karatsuba and evaluation/interpolation); `pdp-summation` (S_m by Sylvester/Bareiss or interpolation; Bézout cofactors for Lean export); `pdp-macaulay` (Macaulay matrices, dense rank mod p, XL/F4-lite, first-fall detector); `pdp-ic` (factor bases, relation search, LA over Z/nZ by structured Gauss and, independently, Wiedemann); `pdp-rho` (r-adding walk, r = 20, distinguished points, negation/CM/torsion maps); `pdp-ledger`; `pdp-export` (Lean certificates).

**Cost unit:** 1 mul-eq := one F_p multiplication; inversion at the measured ratio I_k (frozen per k); additions 0.1; peak memory in 64-bit words; wall-clock secondary. **Charged phases:** (α) symbolic setup (S_m, invariant rewrites, Macaulay construction); (β) per-target conversion (specialization at x_R, membership equations); (γ) solving; (δ) witness recovery (root extraction, lifting from invariants, 2^{m−1} sign resolutions by group law); (ε) failed probes (misses and inconsistency proofs); (ζ) relation LA over Z/nZ; (η) descent (randomized targets, final log); (θ) verification (independent recomputation of every relation; final [d]G = Q against the hidden seed-generated k). Total = Σ phases; setup is never amortized away—per-run and per-relation views are both reported.

## 3. Comparators

**B1 direct resultant / quotient-Horner:** for each (x₁,…,x_{m−2}) ∈ F^{m−2}, propagate intermediate X-values through the S₃ chain (quadratics), solve the last S₃ for x_m given x_{m−1} ∈ F, hash-test membership; equivalently Horner-evaluate the resultant chain and divide out found roots. Θ(|F|^{m−1}) per target.

**B2 best existing prime-field IC:** M-B + XL/F4-lite (PKM-style bit decomposition); M-C by enumeration. Both in Rust under the same counters.

**B3 same-target rho:** on the identical (E,G,Q), with negation map, plus CM/torsion maps whenever the IC variant uses them (symmetry-parity rule).

**Certified rank per variant:** define the column space explicitly per variant, including any torsion bookkeeping columns and whether known torsion logs are eliminated. Certified success is full rank of that stated space plus a spanning/nullspace upper-bound certificate, not merely a pivot lower bound. Different variants need not share one numerical rank; comparisons use each variant's own full-rank certificate and target verification. **Effective exponent:** least-squares fit of log₂Cost against k, bootstrap 99% CI, per method × membership × m.

## 4. Candidate structures

Format: construction · mechanism · arbitrary-target evaluation · independent verification · simplest competing explanation · tier (E = could change exponent; P = presentation/constant factor).

### C1. Splitting presentation, associativity redundancy, Macaulay rank, first fall (tier E)

*Construction.* Replace S_{m+1}(x, x_R) by the partial-sum system Σ_split = {S₃(x₁,x₂,X₁), S₃(X₁,x₃,X₂), …, S₃(X_{m−2},x_m,x_R)} ∪ membership, optionally adding all other bracketings (S₃(x₁,x₃,Y₁), …), which cut out the same variety. Measure: first-fall degree D_ff := min D such that span{u·g : deg(ug) ≤ D} contains a polynomial of degree < D not in the degree-(D−1) span; degree of regularity D_reg := first D at which XL returns a Gröbner basis or the constant 1; rank deficiency ρ_D := 1 − rank(M_D)/rank_semireg(M_D) against the Fröberg/semi-regular prediction; syzygy ranks at each D versus Koszul (trivial) syzygies; dim F_p[x]/I (zero-dimensional since I contains f(x_i) or the b²−b relations; equals decompositions with multiplicity).

*Mechanism.* [pcc:unverified] For each D, M_D contains every u·g with deg(u·g)≤D. For a verified zero-dimensional leading-monomial ideal J = LT(I) of the **entire summation-plus-membership system, including all auxiliary variables**, in shape position, rank_semireg(M_D) is the number of monomials of total degree ≤D minus the number of standard monomials of total degree ≤D outside J. Membership-only leading ideals such as ⟨x_i²⟩ or ⟨LM(f(x_i))⟩ apply only to the membership submatrix and are not valid for M_D. If the full-system J is unavailable or shape position fails, that label is not used: the observable is simply actual dense rank, with no Fröberg prediction. For a rectangular r_i×c_i elimination stage, exact pivot-elimination work is Σ_i[(c_i−1)(r_i−1)] field multiply-subtract operations plus one inversion per pivot, with separate counters for rank testing, solution extraction, and verification. Termination requires either every S-polynomial of the returned basis to reduce to zero under the declared order, or an explicit 1∈I certificate for inconsistency; lifted solutions must still pass group-law verification. Redundant bracketings add rows at fixed degree; if associativity induces non-Koszul syzygies, D_reg may fall.

*Arbitrary target.* x_R enters only the last S₃; coefficients are Horner-evaluated in x_R.

*Verification.* Every solution is lifted to points, 2^{m−1} sign patterns resolved by the second group-law implementation; natural yield compared with N_F^m/(m!·n).

*Competing explanation.* D_ff small but D_reg ∝ #variables (first fall ≠ regularity, the Kosters–Yeo caveat); planted, consistent targets show lower D_reg than natural, mostly inconsistent targets, inflating apparent gains.

### C2. Elimination ideals, quotient/resultant chains, Frobenius statistics (tier E → P)

*Construction.* For M-A, I = (S_{m+1}(x,x_R), f(x₁),…,f(x_m)). I ∩ F_p[x₁] = (E₁) with E₁ | f: the eliminant is the factor of f whose roots are the participating x₁-values; deg E₁ = #{x₁ : ∃ x₂,…,x_m solving the system}, the number of distinct participating x₁-coordinates, not the number of decompositions. The chain R₁(x₁) := Res_{x₂}(…Res_{x_m}(S_{m+1}, f(x_m))…, f(x₂)) is univariate of degree 2^{m−1}d^{m−1}; gcd(R₁, f) recovers x₁. For f_bin, Res(·, x^d − c) is a norm in F_p[x]/(x^d − c), computable by twisted DFT when d | p−1. Frobenius: gcd with x^p − x extracts rational roots; distinct-degree-factorization patterns of R₁ on N targets versus the generic cycle-type law; Ritt decomposability (tame case) of R₁; small-factor excess.

*Mechanism (claimed).* Fast norms and multipoint evaluation make the chain Õ(d^{m−1}) and expose exploitable structure in R₁.

*Arbitrary target.* x_R is a coefficient parameter; the chain is recomputed per target.

*Verification.* Roots → points → group law; E₁ | f by exact division.

*Competing explanation (output-size barrier).* The chain must either represent an object of size Θ(d^{m−1}) or evaluate at d^{m−1} root tuples; every rearrangement is a re-indexing of B1 (equivalence gate Q1). R₁'s decomposability and factor statistics are generic; any sparsity for f_bin is inherited from f.

### C3. Monomial support, Newton polytope, degree drop (tier P unless the BKK gap scales)

*Construction.* Exact support of S_{m+1} and of its specialization at x_R; Newton polytope in R^m; total degree versus m·2^{m−1}; weighted homogeneity in (x,a,b) with weights (1,2,3) — for S₃ this gives weight 4 and 13/9/10 monomials for ab≠0 / a=0 / b=0 (identities, not predictions); mixed volume MV(Newt(S|_{x_R}), Newt(membership)) versus Bézout, exact for m ≤ 3, estimated for m = 4 by solution counts of random-coefficient same-support systems (G2).

*Mechanism.* Sparse-resultant degree is governed by mixed volume for isolated torus solutions with generic coefficients. It does not count coordinate-hyperplane solutions or determine matrix dimensions by itself. Report separately: (a) torus solution counts with multiplicity/degenerate support over an algebraic closure or sufficiently large field; (b) affine coordinate-hyperplane solutions if used; and (c) explicit Macaulay/resultant matrix dimensions from the chosen construction.

*Arbitrary target.* Specialization preserves the polytope off a measure-zero set of x_R.

*Verification.* G2 distinguishes torus and affine counts, uses generic coefficients over an algebraic closure or sufficiently large field, and checks the separately stated matrix dimension formulas.

*Competing explanation.* Membership polytopes dominate MV; the S-polytope saving is a constant depending on m only.

### C4. Permutation symmetry / Gaudry invariants (tier P)

*Construction.* Rewrite S_{m+1}(x,x_R) in elementary symmetric e₁,…,e_m of x₁,…,x_m; M-A becomes "f ≡ 0 mod (T^m − e₁T^{m−1} + …)" (m equations in e); M-B is not symmetrizable.

*Mechanism.* Solutions and Gröbner degree divided by ≈ m!.

*Arbitrary target.* Coefficients polynomial in x_R.

*Verification.* x_i recovered as roots of T^m − e₁T^{m−1} + …; group law.

*Competing explanation.* Quotient by a finite group; constant m!; equivalence gate Q2 (orbit-quotient enumeration).

### C5. Negation, CM, torsion, Frobenius (tier P)

*Construction.* F closed under H. Identities: S₃(ζx₁,ζx₂,ζx₃) = ζ·S₃ (a=0, ζ³=1); S₃(−x) = S₃(x) (b=0); (x₁−t)²(x₃−t)²·S₃(τx₁,x₂,τx₃) = c·S₃(x₁,x₂,x₃) (T2). For general m the harness determines w_m with S_m(ζx) = ζ^{w_m}S_m(x). Frobenius is trivial on F_p-points; its root-extraction role belongs to the baseline.

*Mechanism.* |H| fewer columns ⇒ |H| fewer relations, |H|² smaller LA; FGHR-style invariant rewriting lowers degree by 2 per rational 2-torsion translate.

*Arbitrary target.* One solve per target orbit {h(R)}.

*Verification.* Relations re-verified after mapping back to actual points, including torsion bookkeeping columns. [pcc:unverified]

*Competing explanation.* Rho gets √|H| from the same H (gate Q3); net relative gain √|H|, constant.

### C6. Discriminant, singular, Jacobian-rank loci; exact factorization and repeated factors (tier P)

*Construction.* Disc_{x₃}S₃ = 16(x₁³+ax₁+b)(x₂³+ax₂+b): the branch locus of S₃ → (x₁,x₂) is the 2-torsion locus. S₃(x,x,X) is linear in X with root x(2P) (degree drop on the diagonal). Repeated-variable resultants such as Res_X(S₃(x₁,x₂,X), S₃(x₁,x₃,X)) factor through (x₂−x₃)² and a doubling factor (multiplicities verified by the harness). Singular points of S_{m+1} = 0 and Jacobian-rank drops of Σ_split computed exactly for m ≤ 3, sampled for m = 4; multiplicity structure of specialized S over N, P, S targets. [pcc:unverified]

*Mechanism.* Removing spurious components shrinks Gröbner/resultant degrees; repeated roots mark degenerate decompositions that lifting must handle.

*Arbitrary target.* Evaluate Disc and Jacobian at the specialization.

*Verification.* Degenerate solutions confirmed as P_i = ±P_j or 2-torsion events by the group law.

*Competing explanation.* Singular/2-torsion loci have their own target-dependent probabilities; repeated-summand decompositions instead occur at the separate |F|^{m−1}/n scale and can occur on natural or planted targets.

### C7. Planted vs natural vs special (cross-cutting control)

Every metric above is measured on N, P and S classes; a metric differing between P and N beyond the G-controls is an artefact of consistency, not structure.

## 5. Protocol, controls, gates

**Ladder.** k as in §1; m ∈ {2,3,4} (m = 2 is a sanity rung); λ ∈ {1,2}; memberships M-A(split), M-A(bin), M-B; symmetry modifiers on/off. Budget cap 2^42 mul-eq per (instance, method); above it, sampled mode (256 N targets) with extrapolated totals labeled EXT.

**Generic same-size controls.** G1 random dense polynomials with identical per-variable degrees and planted solution count; G2 random coefficients on the exact S-support; G3 wrong-curve S from a fresh E′ solved against E's factor base (must show zero natural yield); G4 non-invariant factor bases for symmetry claims. [pcc:unverified]

**Holdouts.** Hyperparameters frozen on A; all reported statistics from B with fresh factor bases and targets.

**Support gates.** S1 effect replicates on B, 99% CI excluding 0. S2 natural yield within [½, 2]× N_F^m/(m!·n) (N_F = points in F) under the stated unordered point-decomposition convention and, after sign lifting, generic x-only solutions. Collisions, stabilizers, 2-torsion and repeated variables require lower-order corrections; the planted sampler uses the identical convention. Every relation passes independent group-law verification. S3 two independent LA implementations certify full rank of the per-variant column space defined above, including its spanning/nullspace upper bound; the legacy r* label is removed. S4 fully charged cost below B1 at ≥ 3 consecutive rungs.

**Exponent gate.** Define δ = e_B1 − e_struct; require the 99% CI for δ to lie at or above 0.05 over ≥ 5 rungs with no residual trend. Resampling is multi-stage: sample rungs k with replacement, then independently generated curve instances within each selected k with replacement, then targets within each selected instance with replacement. This preserves target clustering within instances and avoids assuming a single curve has a panel across different primes. Curve-family labels are retained as strata, never pooled silently. Extrapolated EXT totals are excluded from confirmatory fits and allowed only in a separately labeled model-dependent analysis.

**Kill gates.** K1 natural yield < ½ prediction or any unverifiable relation. K2 metric reproduced by G1/G2 (generic algebra, not PDP structure) or absent on B. K3 fully charged cost ≥ B1 at every rung ≥ 24 bits. K4 effect only on P or S targets. K5 a proven equivalence (Q1–Q3) shows the method re-indexes B1 or a symmetry quotient equally available to rho.

**Equivalence gates** (written argument obligations A1–A3): Q1 resultant/norm chains ≡ enumeration; Q2 invariant solving ≡ orbit-quotient enumeration; Q3 symmetry gains IC versus rho.

**Censored-search rules.** Probes C1–C7 × variants pre-registered with ids; every probe, including failures, is a ledger record; seed-counter accounting detects omission; Holm correction over all registered probes; unregistered exploratory probes require an untouched final holdout C or inclusion of the full adaptive search in multiplicity accounting; fresh seeds on B do not remove adaptive selection; "fewer monomials", "narrower Macaulay matrices", or lower D_ff are presentation metrics and never sufficient without S1–S4.

## 6. Lean 4 obligations (pinned Mathlib)

L1 S₃ vanishing: for affine P₁ ≠ ±P₂, S₃(x(P₁), x(P₂), x(P₁+P₂)) = 0 from `WeierstrassCurve.Affine` addition (`field_simp`, `linear_combination` with both curve equations). [pcc:unverified]
L2 Disc_{x₃}S₃ = 16f(x₁)f(x₂) (`ring`).
L3 Symmetries: permutation (`ring`); CM scaling for a=0 with ζ³=1 and evenness for b=0 (`linear_combination`/`ring`); τ_T identity (`field_simp`, `linear_combination`).
L4 S₄: exported cofactors U, V with U·S₃(x₁,x₂,X) + V·S₃(x₃,x₄,X) = S₄ (`linear_combination`), hence vanishing on four-term sums; equality with the resultant definition if the pinned Mathlib has a resultant API with the common-root lemma.
L5 Relation checker: Lean group-law evaluator over ZMod p re-verifies exported relations (`decide` on sampled relations; `native_decide` for the full set, labeled lower assurance).
L6 Rank certificate: "echelon form with r pivots obtained by invertible row operations ⇒ rank ≥ r" over ZMod n, instantiated on exported pivot data for toy sizes. For full-column-rank certification, r pivots over exactly r columns suffice; otherwise a spanning/nullspace upper-bound certificate is also exported and checked.

## 7. Predictions (all [pcc:unverified])

| Item | Prediction |
|---|---|
| C1 | D_ff ≤ 4 on every rung; D_reg grows ≈ linearly in mL for M-B; ρ_D within control noise except associativity-induced rows; redundant bracketings lower D_reg by ≤ 1; e(M-B + XL) ≥ 1; planted targets show D_reg lower by ≥ 1 than natural (K4 triggers for any "gain" measured on P). |
| C2 | deg E₁ equals the number of distinct participating x₁-coordinates, not decompositions; chain cost ≥ B1 at every rung; Q1 proven; DDF statistics generic; f_bin shows no sparsity beyond f. |
| C3 | Specialized S_{m+1} total degree < m·2^{m−1}, but MV/Bézout with membership ≥ 0.5; constant. |
| C4 | Degree reduction factor in [m!/2, m!]; charged gain ≤ m! after lifting costs; no exponent change. |
| C5 | Relations needed are reduced by the actual generated group/orbit size, including possible order-8 CM-plus-torsion actions on j=1728, not a fixed {2,4,6,12} list; LA scales by the square of that size and rho by its square root; net ≤ √|H| and is constant-factor. |
| C6 | Repeated-summand decompositions have target-class-dependent incidence scale roughly |F|^{m−1}/n, hence order p^{−1/m} at the chosen base size, not O(1/p). For m=2, R=±2P with P∈F has probability Θ(|F|/n)=Θ(p^{−1/2}). Planted targets are not automatically nondegenerate. Report separate 2-torsion/singular-locus and repeated-summand rates by N/P/S class; this is constant-factor evidence only. |
| Overall | Rho beats every IC variant at every rung by a factor with generic scale p^{1/2−1/m} (zero-exponent at m=2, p^{1/6} at m=3); H_E is killed by K2/K3/K5; surviving gains are presentation effects bounded by 2·m!·\|H\|. |
