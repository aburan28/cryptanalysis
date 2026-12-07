# Novel-mathematics ECDLP leads — 2026-12-07 02:09 UTC

Kept leads from the delphi mythos-5-1 / mythos-5-2 novel-math rounds,
novelty-judged under the operator's rubric: reward crazy-but-priced
mathematics, penalize the same old approaches. Each lead carries its
exact first experiment, measurable gates, kill threshold, and what a
proof will require. These are proposals, not results: every claim in
this file is unverified until measured or proved. No speed claim.

Total: 59 leads. Sorted by judge score (novelty + crazy - 2*same_old + solid).

---

## Pencil-of-quadrics line representation (Clifford even algebra) as a replacement group representation

*id:* `rad-quaternion-higher-structure-rad-m51-2` · *angle:* `rad-quaternion-higher-structure-rad-m51` · *from:* mythos-5-1 (wave wave2) · *judge:* 5/5-ish (novelty 3, crazy 1, same_old 0, solid 1)

(a) Mechanism. Write E as the intersection of two quadrics Q₁, Q₂ ⊂ P³ (Jacobi quartic model, obtainable since E has a rational point). The even Clifford algebra C₀(Q₁+λQ₂) over P¹ is a quaternion algebra over F_p(λ) ramified at the four roots of disc(Q₁+λQ₂), and its double cover of P¹ is E again; each point of E(F_p) corresponds to a choice (λ, ruling) of a line family on the quadric Q_λ, i.e. a maximal isotropic subspace, with the group law given by composition of rulings. This replaces the Weierstrass coordinate by a Plücker/isotropic-plane coordinate in which "P+Q lies in a fixed line class" is a bilinear condition in the Plücker coordinates rather than a rational x-coordinate identity.

(b) Cost. Affine Weierstrass add ≈ 1 inversion (batched, ≈10 mul) + 2 mul + 1 sq. Ruling composition on the pencil costs one quadric-restriction and one 2×2 isotropic-subspace normalization: ≥ 6 mul + 1 inversion, so ≥ 1.3× the arithmetic per pair emit; the membership probe (4.24 ns hash) is unchanged because the key is still one F_p element (the λ-coordinate plus a ruling bit). Build row 41–46 ms → ≥ 53 ms unless the bilinear probe removes the inversion. Constant-factor, and negative on paper.

(c) Experiment (half a day). Implement the Jacobi-quartic ↔ Weierstrass map and the ruling-composition step in the existing Fp kernel; time 10⁶ pair emits in both coordinates on one pinned core; count field ops per emit. Gate: ruling emit ≤ 0.9 × Weierstrass emit in ns AND the probe key remains 4 bytes.

(d) Kill. Op count per emit ≥ Weierstrass count (expected), or the key needs > 4 bytes. Either kills the representation.

**Experiment.** In the existing Fp kernel (p = 2^31-1, Montgomery or Solinas reduction, one pinned core): (1) implement the birational map Weierstrass <-> Jacobi quartic Y^2 = X^4 + 2aX^2 + 1 using the rational 2-torsion-free point lift (compute the model via the quartic obtained from a rational point, store the four discriminant roots of disc(Q1+lambda Q2)); (2) implement one 'ruling composition' step: given two points as (lambda, ruling bit) on the pencil, restrict Q_lambda, normalize the 2x2 isotropic subspace, output (lambda', bit'); (3) implement the bilinear 'P+Q lies in fixed line class' predicate in Plücker coordinates and check whether it can be evaluated without the inversion; (4) run 10^6 pair emits in both coordinate systems with batched inversion of batch size 256, logging per emit: mul count, sq count, inversion count, ns/emit, bytes of probe key, and a correctness check (map ruling result back to Weierstrass and compare) on 10^4 random pairs. Also log build-row projection = 1.18e6 emits x ns/emit. Budget: 4-6 h implementation, <10 min runtime.

**Measurable gates.**
- ruling emit <= 0.9 x Weierstrass affine emit in ns (Weierstrass batched affine add measured at ~ (10/256 + 3) mul-equivalents, expect 30-40 ns/emit; so ruling must be <= 27-36 ns)
- field ops per ruling emit <= 11 mul-equivalents with batched inversion amortized, i.e. strictly fewer than the 13 mul-equivalents of affine Weierstrass
- probe key remains exactly one F_p element (4 bytes) with the ruling bit packed in the top bit, so hash probe stays 4.24 ns
- projected build row 1.18e6 x ns/emit <= 41 ms (vs 41-46 ms baseline)
- correctness: 10^4/10^4 round-trip agreement with Weierstrass addition

**Kill.** Measured mul-equivalent count per ruling emit >= 13 (the Weierstrass affine count) or ns/emit >= Weierstrass ns/emit, or the key requires > 4 bytes (e.g. lambda plus a full Plücker vector), or the bilinear probe still needs an inversion per emit. Any one of these kills the representation; the expected outcome is >= 6 mul + 1 inversion per emit, i.e. >= 1.3x, which kills.

**What a proof will require.** Theorem to move forward: for E/F_p with a rational point, there is a coordinate system (lambda, epsilon) on E(F_p) coming from the even Clifford algebra C_0(Q1 + lambda Q2) of the pencil such that (i) the group law is computed by an explicit formula with at most c mul-equivalents, c < 13 after batched inversion, and (ii) the predicate 'P+Q in a fixed ruling class' is a bilinear form in Plücker coordinates evaluable in <= 3 mul with no inversion, with the class determined by a single F_p element. Obligations: (a) explicit isomorphism E ~ double cover of P^1 branched at the 4 roots of disc(Q_lambda), via the maximal isotropic subspaces (Reid's thesis, Bhargava-Ho pencils of quadrics, Clifford algebra of a quadratic form over F_p(lambda)) - provable-now, standard; (b) a closed-form composition law for rulings matching the group law, with an exact operation count - this is the Jacobi-quartic/Edwards addition literature (Hisil-Wong-Carter-Dawson, Billet-Joye), and the best known affine Jacobi quartic addition already costs >= affine Weierstrass, so the obligation is to beat known formulas; (c) show the bilinear class condition yields a one-element key: the ruling class of P+Q is a point of the double cover so it needs lambda plus a sign, but computing lambda(P+Q) from Plücker data of P and Q is a ratio of bilinear forms, hence an inversion unless the probe is made projective (which costs a second element in the key). Hardest: (c)/(b) jointly - proving that no inversion-free one-element key exists is equivalent to showing lambda(P+Q) is not a polynomial in the coordinates of P, Q, which follows from the degree of the addition map; the positive direction is almost certainly false.

**Proof status.** provable-now

---

## Ray-class-field transfer: Cl_𝔫(O) with 𝔫 = (π−1)

**Disposition:** KILLED batch 1 (E1): no Z/n quotient in Cl_(pi-1)(O) (order h*(n-1)/4, gcd with n = 1).

*id:* `rad-imaginary-quadratic-deep-rad-m51-1` · *angle:* `rad-imaginary-quadratic-deep-rad-m51` · *from:* mythos-5-1 (wave wave2) · *judge:* 5/5-ish (novelty 3, crazy 1, same_old 0, solid 1)

(a) With t = p+1−n = −3989, D = t²−4p = −8 574 022 467 = −9·952 669 163 (so 3 | conductor of Z[π]; D ≡ 5 mod 8, so 2 is inert). Lenstra's isomorphism E(F_p) ≅ O/(π−1) identifies E(F_p) with the 𝔫-torsion of the Deuring lift, 𝔫 = (π−1), N𝔫 = n. The ray class group fits 1 → (O/𝔫)^×/±1 ≅ F_n^×/±1 → Cl_𝔫(O) → Cl(O) → 1, and Shimura reciprocity says the Artin symbol of a principal ideal (a+bπ) acts on Ẽ[𝔫] ≅ E(F_p) as the scalar a+b mod n. The candidate transfer: P = kG ↦ the class σ_k ∈ F_n^×/±1 ⊂ Cl_𝔫(O), whose index calculus (Buchmann/Hafner–McCurley over O-ideals of norm ≤ L_{|D|}(1/2)) is subexponential.

(b) Exponent-level if a computable Artin-symbol oracle existed. Stage rows: (i) class group Cl(O): h ≈ √|D|/π·L(1,χ) ≈ 3·10⁴·L, PARI `quadclassunit` ≈ 1–5 s once; (ii) relation collection among O-primes of norm ≤ 10³: ~10⁴ ideals, 10⁵ reductions ≈ 50 ms; (iii) the transfer itself: to evaluate σ_𝔞 on a point one must compose the ℓ-isogenies φ_𝔭 (Vélu, ≈ 6ℓ field mults ≈ 10ℓ ns each) for 𝔞 = ∏𝔭ᵢ; this realises only scalars a+b mod n, i.e. σ_𝔞(G) = [a+b]G, never the inverse map P ↦ σ_k. The map we need *is* the DLP; the group law in F_n^× is multiplication of already-known scalars.

(c) Experiment (≤ 2 h, PARI + the existing affine kernel): for every split prime ℓ ≤ 200, build 𝔭 = (ℓ, π−λ), find e_ℓ with 𝔭^{e_ℓ} = (α_ℓ) principal, compute the isogeny chain on G and verify it equals [a+b]G with α_ℓ = a+bπ. Measurement: ns per realised scalar vs. direct scalar multiplication (≈ 46 affine ops ≈ 1.5–3 µs in the frontier kernel). Gate: some chain realises a scalar |k| > 2²⁰ in < 1 µs.

(d) Kill: norm floor. N(a+bπ) = a²+abt+b²p ≥ b²|D_End|/4; with D_End ∈ {D, D/9} that is ≥ 2.4·10⁸ for b ≠ 0, so every non-trivial chain has ∏ℓᵢ^{eᵢ} ≥ 2.4·10⁸ and Vélu cost ≥ Σeᵢ·10ℓᵢ ns ≥ 400 ns while producing only a scalar. If the measured chain cost exceeds scalar-multiplication cost (expected ~3–10×), the transfer is dead.

**Experiment.** PARI/GP plus the affine kernel, <= 2 h: (1) compute D = t^2 - 4p = -8574022467, factor, set K = Q(sqrt(D)), O_K and Z[pi] with pi^2 + 3989 pi + p = 0; (2) for every prime 5 <= l <= 200 with (D/l) = 1, build the prime ideal p_l = (l, pi - lambda_l) with lambda_l a root of X^2 - tX + p mod l, use bnfisprincipal to find the least e_l with p_l^{e_l} = (alpha_l), alpha_l = a_l + b_l pi; (3) realise the chain on G: e_l consecutive l-isogenies E -> E_1 -> ... -> E_{e_l} = E via Vélu with kernel the lambda_l-eigenspace of Frobenius on E[l] (points over F_p since lambda_l in F_l), composed with the isomorphism back to E; (4) verify the image equals [a_l + b_l mod n] G in the kernel (3 independent points); (5) time ns per chain and ns for direct scalar multiplication by the same |k| = |a_l + b_l mod n| (46-op ladder, expected 1.5-3 µs). Log per l: e_l, N(alpha_l) = l^{e_l}, a_l + b_l mod n, chain ns, scalar-mult ns, ratio.

**Measurable gates.**
- at least one chain realises a scalar |k| > 2^20 in < 1 µs
- median chain cost / direct scalar-mult cost < 1.0 over all l <= 200
- all chains verify: isogeny composition equals [a_l + b_l] G on 3 independent test points (correctness of the Lenstra/Shimura identification, 100% required)
- a chain with total Vélu degree prod l^{e_l} < 2.4e8 realising a non-trivial scalar (would contradict the norm floor and be the only opening)

**Kill.** Measured median chain cost >= 1.0 x direct scalar-multiplication cost (expected 3-10x), or no chain below 1 µs produces |k| > 2^20. Independently: the norm floor N(alpha) >= b^2 |D_End|/4 >= 2.4e8 for b != 0 is verified in the data (every realised non-scalar-free alpha has prod l^{e_l} >= 2.4e8), confirming >= 400 ns Vélu cost per scalar.

**What a proof will require.** Statement needed to move forward: there exists an efficiently computable map sigma: E(F_p) -> Cl_n(O) (n = (pi-1)) compatible with the Artin action, i.e. sigma(kG) = class of (a + b pi) with a + b = k mod n, computable in o(generic DLP cost). What is actually provable: Theorem (closure): any oracle sigma as above solves the DLP on E(F_p) with O(1) oracle calls plus O(log n) group operations, hence sigma is at least as hard as the DLP; and every endomorphism alpha = a + b pi acts on E(F_p) ~ O/(pi-1) as the scalar a + b. Obligations: (1) Lenstra's isomorphism E(F_p) ~ O/(pi - 1) as O-modules (Lenstra 1996, provable-now); (2) Shimura reciprocity for the Deuring lift: Artin symbol of (alpha) acts on E~[n] as alpha mod n (Shimura, Deuring lifting - standard); (3) the exact sequence 1 -> (O/n)^x/O^x -> Cl_n(O) -> Cl(O) -> 1 (standard ray class theory); (4) norm floor lemma N(a + b pi) >= b^2 |D|/4 via the quadratic form - elementary; (5) Vélu cost lower bound c l per l-isogeny step - elementary counting. Hardest obligation (for the positive direction, which is what the lead needs): constructing sigma without the discrete log - this is exactly a DLP oracle by (1)+(2), so the positive direction reduces to the problem itself; no tool evades this.

**Proof status.** provable-now

---

## Mersenne–cyclotomic representation of F_p: shift-orbit smoothness

*id:* `rad-novel-smoothness-rad-m51-2` · *angle:* `rad-novel-smoothness-rad-m51` · *from:* mythos-5-1 (wave wave2) · *judge:* 5/5-ish (novelty 3, crazy 1, same_old 0, solid 1)

(a) p = Φ₃₁(2), so F_p = Z[ζ₃₁]/(2 − ζ₃₁): x is the image of its 0/1 digit polynomial, and the Galois generator ζ ↦ ζ² acts as the cyclic bit-rotation x ↦ 2x (order 31, fixed-point-free on F_p^*). Smoothness: x(R) lies in the rotation orbit of a stored pair-sum key; store keys by canonical rotation, so one table entry covers 31 x-values.

(b) Density 31 × (1/900) ≈ 1/29 per trial; test = min-rotation (31 rotations ≈ 15 ns) + one probe 4.24 ns. Descent would fall from ~65 µs to ~3 µs per target (~64 ms of the 67 ms descent) — exponent unchanged, constant-factor 2.4× on the total — *if* a witness exists. It does not: since 2 is a QR (p ≡ 7 mod 8), (x,y) ↦ (2^j x, 2^{3j/2} y) is an isomorphism E → E_j : y² = x³ − 3·4^j x + 21·8^j, and E_j = E only for j ≡ 0 mod 31 (needs u² = 1). A rotation-orbit hit relates R ∈ E to a point of a *different* model, carrying no log relation on E.

(c) Experiment (≤ 1 h, C/PARI): sample 10⁴ pairs (R, S) ∈ E(F_p)² with x(R) = 2^j x(S), all logs known; measure the distribution of log R − c·log S over small c. Gate: any c with excess ≥ 5σ over uniform would reopen.

(d) Kill: isomorphism argument above predicts exact uniformity; the sample confirms and closes the "novel representation of the prime field" request for this p.

**Experiment.** C/PARI <= 1 h: (1) generate 10^4 pairs (R, S) in E(F_p)^2 with known logs by: sample S = sG with random s, pick j in 1..30, set x = 2^j x(S) mod p, if x^3 - 3x + 21 is a square set R = (x, y) with y a chosen root, compute log R by the existing solver (or sample R = rG first and search for S with x(S) = 2^{-j} x(R), whichever is cheaper), log (j, r, s); (2) for each c in [-2^12, 2^12] compute the histogram of (r - c s) mod n over the sample and, for each (j, c), the count of pairs with r - c s in a window of width n/2^16 around 0 and around each small multiple; (3) chi-square test of uniformity of r - c s mod n for each c and each j, report the max excess in sigma over all (j, c); (4) also test the curve-level prediction: count pairs (R, S) with R = cS for |c| <= 2^12 and compare with the Bezout bound.

**Measurable gates.**
- any (j, c) with |c| <= 2^12 whose count of pairs with r = c s (or r - c s in a window of width n/2^16) exceeds the uniform expectation by >= 5 sigma
- chi-square p-value < 1e-6 for the distribution of r - c s mod n for some c (would reopen)
- number of exact hits R = cS summed over |c| <= 2^12 exceeds 10 x the Bezout-predicted count

**Kill.** Max excess over all (j, c) < 5 sigma and chi-square consistent with uniform (expected), confirming that rotation-orbit hits carry no log relation on E. Threshold: no (j, c) with excess >= 5 sigma among 30 x 2^13 cells (after Bonferroni, >= 5 sigma is the reopening level).

**What a proof will require.** Theorem (closure): for p = 2^31-1 and j not congruent to 0 mod 31, the curve C_j = {(R, S) in E x E : x(R) = 2^j x(S)} is the fiber product of the double covers x: E -> P^1 and x o phi_j^{-1}: E_j -> P^1 whose branch loci (roots of x^3 - 3x + 21 and of x^3 - 3 x 4^j... after scaling, i.e. 2^j times the roots) are disjoint, so C_j is a geometrically irreducible curve of genus 5; for every integer c the graph Gamma_c of [c] in E x E meets C_j in at most deg(Gamma_c . C_j) = O(c^2) points by the intersection pairing on E x E, hence #{(R, S) in C_j(F_p) : R = cS} = O(c^2) while #C_j(F_p) = p + O(sqrt p) (Weil); therefore any log relation log R = c log S holding on a positive proportion of orbit hits forces |c| >> sqrt p, i.e. no better than BSGS. Obligations: (1) the scaling isomorphism (x, y) -> (2^j x, 2^{3j/2} y): E -> E_j over F_p, using 2 a QR (p = 7 mod 8) - elementary; (2) E_j = E as subsets of A^2 only when 4^j = 1 and 8^j = 1, i.e. j = 0 mod 31 - elementary; (3) irreducibility and genus of the fiber product of two hyperelliptic covers with disjoint branch loci (Riemann-Hurwitz) - standard; (4) intersection number Gamma_c . C_j on E x E via the Néron-Severi group of E x E (Gamma_c has class with self-intersection 0 and degree growing like c^2 against the horizontal/vertical fibers) - standard surface theory; (5) Weil bound for #C_j(F_p). Hardest: (4) requires computing the class of C_j in NS(E x E) (it is numerically equivalent to 2 x (horizontal) + 2 x (vertical) type classes since both projections have degree 2), which is routine. The experiment only confirms; the theorem is independent of it.

**Proof status.** provable-now

---

## Ideal smoothness in the CM order Z[π] and in Z[ζ₃₁]

*id:* `rad-novel-smoothness-rad-m51-3` · *angle:* `rad-novel-smoothness-rad-m51` · *from:* mythos-5-1 (wave wave2) · *judge:* 5/5-ish (novelty 3, crazy 1, same_old 0, solid 1)

(a) π² + 3989π + p = 0 (t = −3989). The residue field O/(π) ≅ F_p, so x(R) lifts to α ∈ O with α ≡ x mod π; declare R smooth if N(α) is B-smooth (classical ideal smoothness, as in NFS; same for the cyclotomic lift x̃(ζ) ∈ Z[ζ₃₁], the SNFS polynomial for Mersenne p).

(b) Density: λ₁(πO) ≈ (p√|D|)^{1/2} ≈ 10⁷, so reduced lifts have 47-bit norms; ρ(47/12) ≈ 5·10⁻³ — ten times denser than 1/900. Test: trial division/ECM on a 47-bit norm ≈ 2–10 µs, i.e. 500–2000× the 4.24 ns probe. Witness: ideal factorisations are relations in (O/π)^* = F_p^*, and E(F_p) admits no homomorphism to F_{p^k}^* at the certified embedding degree; the density is bought in the wrong group. Not constant-factor; not admissible.

(c) Experiment (≤ 2 h): compute λ₁(πO) and the 47-bit norm histogram on 10⁵ random x; record ρ and test cost. Gate: a witness channel E(F_p) → (O/π)^* — none exists by the embedding-degree certificate.

(d) Kill: witness obstruction is a theorem; the run only prices the density/test pair for the ledger.

## Why there is no fourth or fifth lead

Every smoothness notion is either (i) a *predicate set* — defined by a cheap function of x(R): Hamming weight, 2-adic valuation of the non-split-torus log (P¹(F_p) ≅ T₂ of order p+1 = 2³¹), QR profile, small norm — or (ii) a *known-structure set* — a coefficient box over unknown-log anchors, tested by table. Type (i) has no witness: the only algebraic maps out of E(F_p) are isogenies (same DLP), Aut(E) = ±1 (already spent), and pairings at the certified embedding degree; pulling S₃ back along a torus/coset predicate multiplies its degree by the index (the closed multiplicative-coset slope). Type (ii) is the closed anchor-box family, as lead 1 shows for the global-height version. Lattice smoothness in the kernel lattice {(a,b): aG + bQ = 0} (det n, λ₁ ≈ 4.6·10⁴) is BSGS. Hence no new notion can satisfy the angle's winner condition (denser *and* cheaper than the 1.18 M-entry pair table at 4.24 ns with witness); the angle is exhausted at this p, and the three leads above are its closure certificates.

**Experiment.** <= 2 h, PARI + C: (1) write the ideal (pi) of O = Z[pi] as a rank-2 Z-lattice with basis {p, pi - lambda_0} where lambda_0 = 1 is the root of X^2 - tX + p mod p corresponding to the residue map O -> F_p (pi -> 1), LLL-reduce, record lambda_1 and lambda_2 (predict ~1e7); (2) for 10^5 random x in F_p compute the minimal-norm lift alpha = a + b pi with alpha = x mod (pi) by Babai rounding, record N(alpha) bit length histogram (predict ~47 bits); (3) trial-divide N(alpha) up to B = 1536 and test smoothness, record the smooth fraction rho_obs and the ns per test (trial division by 243 primes plus a final primality check), repeat with the cyclotomic lift x~(zeta) in Z[zeta_31] (digit polynomial, norm via resultant with Phi_31) and record its norm bits and smooth fraction; (4) compute the embedding degree k = ord_n(p) by direct computation of p^i mod n for i up to a bound (certify k > 10^4 or exact value), and verify Hom(E(F_p), F_{p^k}^x) = 0 for all k below that bound. Log rho_obs, test ns, lambda_1, k.

**Measurable gates.**
- a homomorphism E(F_p) -> (O/pi)^x = F_p^x or into F_{p^k}^x for small k, i.e. n | p^k - 1 for some k <= 10^4 (none exists by the embedding-degree certificate; this is the only opening)
- ledger only: smooth fraction rho_obs >= 5e-3 at B = 1536 on 47-bit norms, test cost 2-10 µs (recorded, cannot open the lead because density x witness = 0)

**Kill.** Embedding degree k = ord_n(p) certified > 10^4 (or exact large value), so Hom(E(F_p), F_{p^k}^x) = 0 for every usable k; witness channel absent, lead closed regardless of the measured rho and test cost. Secondary: even if a channel existed, test cost >= 500 x 4.24 ns kills the constant factor unless rho_obs >= 500/900, which is impossible at 47-bit norms (rho(47/12) ~ 5e-3).

**What a proof will require.** Theorem (closure): let n = #E(F_p) prime and k = ord_n(p); then Hom(E(F_p), F_{p^m}^x) = 0 for all m < k, and in particular no relation among ideal factorisations in Z[pi]/(pi) = F_p or in Z[zeta_31]/(2 - zeta_31) = F_p (which are relations in F_p^x) induces a non-trivial relation among logs in E(F_p); furthermore any smoothness predicate on x(R) defined through a lift to O or Z[zeta_31] factors through the map x: E(F_p) -> F_p, which is not a homomorphism, so a smooth set carries a witness only through a homomorphic structure on F_p compatible with E, which does not exist. Obligations: (1) Hom(Z/n, Z/(p^m - 1)) = 0 iff n does not divide p^m - 1 - trivial; (2) computation/certification of ord_n(p) (direct modular exponentiation; provable by computation); (3) the residue isomorphisms O/(pi) = F_p and Z[zeta_31]/(2 - zeta_31) = F_p (pi -> 1 since pi = 1 on E(F_p) with n = N(pi - 1); and p = Phi_31(2)) - elementary; (4) Dickman density estimate rho(u) for 47-bit norms with B = 1536 - standard (Hildebrand) for the ledger only; (5) lambda_1 of the lattice (pi): Minkowski bound sqrt(p sqrt|D|) and LLL output - elementary. Hardest: none; the whole closure is (1)+(2). The positive direction would require a non-trivial homomorphism from E(F_p) to a multiplicative group, excluded by (1) at the certified k.

**Proof status.** provable-now

---

## Fixed-field density certificate (Chatzidakis–Hrushovski / CDM)

*id:* `rad-difference-algebra-models-rad-m51-1` · *angle:* `rad-difference-algebra-models-rad-m51` · *from:* mythos-5-1 (wave wave2) · *judge:* 5/5-ish (novelty 3, crazy 1, same_old 0, solid 1)

(a) In the difference field (F̄_p, σ = Frobenius), the group we walk in is E^σ = E(F_p), the σ-fixed set. Every set definable from the walk's data (anchor points, stride scalars, translation correspondences, iterate words) inside the fixed structure is pseudofinite: its cardinality is c·p^d + O(p^{d−1/2}) with d ∈ {0,1} and c ∈ Q read off the formula. The hit predicate H = {Q : x(Q) ∈ x(FB)} has d = 0, c = 2B; a "relation that arrives without probes" would be a d = 1 definable family of coincidences inside a d = 0 set, which the theorem forbids.

(b) No new stage row; it is a certificate on the existing Relations row (72,704 trials, ~30 ns/trial). Experiment cost ≈ 3 rungs × 2²² trials × 30 ns ≈ 0.4 s. Exponent-level in the negative direction: it fixes the per-probe density at exactly 2B/p for every definable source, so no difference-algebraic source can move α.

(c) Run the frozen relation-walk predicate on same-shape proxy curves at p = 2²⁷−1, 2²⁹−1 and on M31 with N = 2²² trials each; record hits/trial. Gate: |hits/trial − 2B/p| ≤ 3·√((2B/p)/N) at all three rungs and no rung-to-rung drift beyond the p^{−1/2} band.

(d) Kill: if the gate holds, the angle's relation-source half is closed by theorem, not by tuning — any future "free relation" claim must exhibit a non-definable (hash-dependent) mechanism, and the hash is not in the field language.

**Experiment.** Freeze the exact relation-walk predicate (anchor points, stride scalars, iterate word, hash step) and run it unchanged on same-shape curves y^2 = x^3 - 3x + c with prime group order at p = 2^27-1, 2^29-1 and on M31 itself, each with a factor base of B = 1536 built by the same rule. Use N = 2^28 trials per rung (not 2^22: at M31 2B/p = 1.43e-6 gives only ~6 expected hits at 2^22, too few for a usable band; 2^28 gives ~384 expected hits at M31, ~1536 at 2^29-1, ~6144 at 2^27-1). Log per rung: hits, hits/trial, 2B/p, the standard error sqrt((2B/p)/N), a cumulative hits-vs-step curve in 64 blocks to detect drift or burstiness, and the multiplicity histogram of which FB elements were hit. Also compute exactly |{Q in E(F_p): x(Q) in x(FB)}| = 2B - #{P in FB: y(P)=0}. Budget: 3 x 2^28 x 30 ns ~ 25 s compute plus ~1 h scripting.

**Measurable gates.**
- |hits/trial - 2B/p| <= 3*sqrt((2B/p)/N) at all three rungs (M31: 384 +/- 59 hits; 2^29-1: 1536 +/- 118; 2^27-1: 6144 +/- 235)
- block-wise chi-square over the 64 cumulative blocks per rung has p-value > 0.01 (no drift, no bursts)
- ratio (hits/trial)/(2B/p) across rungs varies by less than p^(-1/2) relative band, i.e. < 1.1e-4 beyond statistical error
- hit multiplicity histogram consistent with Poisson at mean N*2/p per FB element (chi-square p > 0.01)

**Kill.** The lead's positive content is zero by design (it is a certificate), so the measurement that kills it as a certificate is hits/trial exceeding 2B/p by more than 5 sigma at any rung with the same sign at the other rungs, or a block-wise chi-square p-value below 1e-4 (burst structure); either would mean the walk is not behaving as a field-definable source and the pseudofinite bound does not describe it. If the gate holds, the relation-source half is closed: per-probe density is exactly 2B/p for every field-definable source and alpha cannot move by any difference-algebraic mechanism.

**What a proof will require.** Theorem to prove: let S be any subset of E(F_p) definable (with parameters) in the language of rings in the difference field (F_p-bar, Frobenius) and contained in the fixed set E(F_p); then |S intersect H| = (2B/p)|S| + O(p^(1/2)) where H = {Q : x(Q) in x(FB)}, and any definable family of coincidences inside H has dimension 0. Obligations: (1) H is definable of dimension 0 with exact count 2B - #{y=0}; carried by counting points above x(FB) (elementary). (2) Lang-Weil / Chatzidakis-Hrushovski: definable sets in the fixed field have cardinality c*p^d + O(p^(d-1/2)); carried by CDM (Chatzidakis-van den Dries-Macintyre, 1992) and Hrushovski's twisted Lang-Weil. (3) Independence of H from S: the fibre count of the projection is bounded by degree, giving the product formula; carried by the same theorem applied to S x H with the diagonal correspondence. Hardest and unprovable as stated: the actual walk uses a hash on integer bit-strings, which is not definable in the field language, so the theorem covers only the field-definable part; the gap is closed only empirically (the experiment above) or by a separate equidistribution statement for the hashed walk, which is a mixing-time claim, not a definability claim.

**Proof status.** provable-now

---

## Auxiliary-prime Tate circle (quantitative height kill)

*id:* `rad-tropical-nonarchimedean-rad-m51-2` · *angle:* `rad-tropical-nonarchimedean-rad-m51` · *from:* mythos-5-1 (wave wave2) · *judge:* 5/5-ish (novelty 3, crazy 1, same_old 0, solid 1)

(a) Choose a lift Ẽ/Q with Ẽ mod p = E and split multiplicative reduction at a small ℓ (e.g. ℓ=2 or 3, by adjusting a_6 by multiples of p). Then Ẽ(Q_ℓ) ≅ Q_ℓ^*/q^Z and the invariant τ(P)=v_ℓ(u_P) mod v_ℓ(q) ∈ Z/v(q) is a genuine tropical coset invariant, additive under the group law (tropical group law on the circle). Matching τ would replace the x-probe by a residue comparison on a circle of length v_ℓ(q) ≈ −v_ℓ(j).
(b) The invariant is only defined on points of Ẽ(Q); to use it we need rational points reducing mod p to the 1024 targets. With Mordell–Weil rank r, the number of points with canonical height ≤ H is ~c·H^{r/2}; covering p residue classes needs H ≳ p^{2/r} = 2^{62/r}, i.e. integer coordinates of ≈ 2^{62/r} bits. For any constructible r ≤ 28 this exceeds any one-day budget; the lift-and-search row would cost ≥ 2^{30} ellheight-sized operations per target, versus 66.27 ms total online. Exponent-level in principle, but the lift cost is super-polynomial in the gain.
(c) Experiment (≤ 2 h, mwrank/PARI): construct Ẽ with a_6 = 21 + k·p, k ∈ [1,200], select k giving v_ℓ(Δ)>0, v_ℓ(j)<0 at ℓ=2; compute rank bound r (2-descent) and the set of rational points of naive height ≤ 10^8 on the best Ẽ; reduce mod p; count collisions with the 1024-target x-set. Gate to proceed: ≥ 1 collision and r ≥ 12 (the height-count break-even). Expected: 0 collisions, r ≤ 4.
(d) Kill: r < 12 or zero collisions. This kill is independent of the lattice/height mechanism already recorded under xedni; it certifies that the *tropical* invariant is unreachable for the same reason.

**Experiment.** PARI/GP plus mwrank or ellrank, <= 2 h: for k in [1,200] form E_k/Q: y^2 = x^3 - 3x + (21 + k*p); compute Delta, c4, c6, and the reduction type at l = 2 and l = 3 (ellglobalred / elllocalred); keep k with v_l(Delta) > 0, v_l(c4) = 0 and split multiplicative (Tate's criterion: -c6 a square in Q_l). For each kept k record v_l(q) = -v_l(j) (the circle length). On the 5 kept curves with largest v_l(q), run ellrank (2-descent, effort 2) to get rank lower/upper bounds r_lo, r_hi, then ellratpoints with naive height bound 10^6 (and 10^8 on the single best curve if time permits), reduce all found points mod p and count x-coordinate collisions with the 1024 corpus targets and separately with x(FB). Log per curve: k, v_2(q), v_3(q), r_lo, r_hi, number of rational points found, number of distinct residues mod p, collisions. Also compute the generator heights to estimate the regulator and the count of points with canonical height <= H. Budget: ~2 h.

**Measurable gates.**
- at least one curve with split multiplicative reduction at l = 2 or 3 and v_l(q) >= 2
- r_lo >= 12 on some constructed lift (height-count break-even p^(2/r) <= 2^31/6)
- >= 1 collision between residues of found rational points and the 1024 targets
- number of distinct residues mod p among found points >= 10^(-3) * p (coverage proxy)

**Kill.** r_hi < 12 on every constructed lift, or zero collisions with the 1024 targets after the 10^8 height search; expected r_hi <= 4 and 0 collisions (coverage fraction expected below 10^-6).

**What a proof will require.** Theorem to prove (negative direction): for any lift E~/Q of E with split multiplicative reduction at l and Mordell-Weil rank r, the number of rational points of canonical height <= H is <= c_1 H^{r/2} + c_2 with c_1 = vol of the height-lattice ball / Reg, so hitting a prescribed residue class mod p in each of p classes requires H >= c p^{2/r}, i.e. integer coordinates of >= 2^{62/r} bits, and the search cost dominates the 66.27 ms online budget for every r <= 28. Obligations: (1) Neron-Tate height is a positive-definite quadratic form on E~(Q)/tors and lattice-point counting in a ball (standard, Silverman AEC VIII). (2) A lower bound for the minimal nonzero canonical height in terms of the conductor (Hindry-Silverman, proven unconditionally for elliptic curves with a dependence on Szpiro ratio; unconditional weaker bounds exist). (3) Reduction mod p is at most p-to-one on height balls, giving the covering lower bound. (4) The tropical invariant v_l(u_P) is well defined and additive only on E~(Q_l), and E~(Q_l) carries no map from E(F_p) except through E~(Q) (needs: no map E~(F_p) -> E~(Q_l) compatible with group laws other than lifting, which follows since E~(Q_l) is torsion-free away from l up to finite index and E(F_p) is cyclic of prime order n not dividing #E~(Q_l)_tors). Hardest: an unconditional, explicit, instance-specific lower bound on canonical heights good enough to make the cost bound rigorous; the equidistribution of lattice reductions mod p (needed for the positive direction) is not available and would be heuristic.

**Proof status.** provable-with-effort

---

## Deuring shadow: supersingular image of the canonical lift at an auxiliary prime q

*id:* `rad-quaternion-higher-structure-rad-m52-2` · *angle:* `rad-quaternion-higher-structure-rad-m52` · *from:* mythos-5-2 (wave wave2) · *judge:* 5/5-ish (novelty 3, crazy 1, same_old 0, solid 1)

**(a)** E lifts (Deuring) to Ẽ over the ring class field H_D of Z[π]; at a prime 𝔮 | q with q inert in K, Ẽ mod 𝔮 is supersingular over F_{q²} with Z[π] optimally embedded in a maximal order of B_{q,∞}, so E acquires a finite quaternionic avatar (a vertex of the Brandt graph, counted by the Eichler embedding number h(Z[π])·(1−(D/q))/… ). The question priced here is whether any point-level structure transfers: choosing q ≡ −1 (mod n) makes E_q(F_{q²}) ⊇ Z/n, and Z[π] acts on E_q[n] with two Frobenius eigenlines, one of which could mirror E(F_p).

**(b)** Setup row "class polynomial": h(D) ≈ √|D|·L(1,χ)/π ≈ 3·10⁴ (exact via `qfbclassno`, <1 s); H_D by CRT (Enge's `cm`) ≈ 1–4 h locally; one root mod a prime above q: seconds. Transfer row: there is no geometric map E(F_p) → E_q — a point of E(F_p) lifts to Ẽ(H_D) only if it is in the image of the Mordell–Weil group, the xedni obstruction already measured. So the per-target transfer cost is undefined (∞ group operations) unless the first experiment finds a hom induced by the Z[π]-module structure alone. Exponent-level if it existed; the honest expectation is closure.

**(c)** One day: compute h(D), the conductor of Z[π] in O_K, the embedding number into B_{q,∞} for the least inert q ≡ −1 (mod n); compute j(E_q) mod 𝔮 from H_D; compute the two Z[π]-eigenvalues on E_q[n] (Frobenius of E_q acts as −q ≡ 1 on this n-torsion, so both lines are F_{q²}-rational). Measurement: whether the eigenline with π ↦ 1 admits any computable map from E(F_p) other than via a lift; gate: a map costing ≤ 10⁶ group ops per target, verified on 16 corpus targets by log comparison.

**(d)** Kill if the only maps found factor through Ẽ(H_D) (lifting), which the xedni negative already prices as FAIL; then the Deuring correspondence is certified curve-level only for this instance.

**Experiment.** One day, PARI/GP plus Sutherland-style CRT class polynomial code (classpoly or Enge cm). (1) D = -8574022467: factor, conductor f of Z[pi] in O_K, h(D) via qfbclassno (and h(D_K)); determine End(E) among the orders between Z[pi] and O_K (Kohel/Bisson-Sutherland style check via small-degree isogeny walks; cheap since f is small or 1). (2) Find the least prime q with q = -1 mod n and kronecker(D, q) = -1 (so q is inert in K and q = 1 mod n fails, i.e. supersingular reduction with E_q[n] fully F_{q^2}-rational). (3) Compute H_D mod q by CRT over ~h(D)*log|D| small split primes, or directly mod q; if the projected time exceeds 12 h, fall back to a single supersingular j over F_{q^2} with a verified Z[pi]-embedding found via the Deuring correspondence from any CM curve of discriminant D over a small split prime lifted to Z[j] and reduced mod q is not available, so record the fallback as a cost measurement only. (4) From a root j_q in F_{q^2}, build E_q, verify #E_q(F_{q^2}) = (q+1)^2, compute the n-torsion basis and the action of a generator of Z[pi] (an explicit endomorphism of degree p of E_q, found as the kernel-p isogeny whose image is E_q itself) on E_q[n]; record the two eigenvalues, confirm one is 1. (5) For 16 corpus targets with known logs, attempt every candidate map E(F_p) -> E_q[n]^{pi=1} constructible from Z[pi]-module data alone (scalar maps indexed by the chosen basis) and test log-compatibility; log group operations per target. Budget: class polynomial 2-8 h, rest minutes.

**Measurable gates.**
- h(D) and f computed; embedding number of Z[pi] into B_{q,inf} nonzero for the chosen q
- j(E_q) mod q obtained with Z[pi] acting on E_q[n] with eigenvalue 1 on one line
- a map E(F_p) -> E_q[n]^{pi=1} costing <= 10^6 group ops per target whose composite with a pairing-then-F_{q^2} index-calculus log agrees with the known logs on all 16 targets

**Kill.** Every map found that passes the 16-target check is a scalar multiple of one fixed isomorphism Z/n -> Z/n whose scalar is itself the unknown log (torsor under (Z/n)^*), or factors through lifting to E~(H_D) (already priced FAIL under xedni); then the Deuring shadow is certified curve-level only for this instance. Also kill if the class polynomial mod q cannot be finished in 12 h of local compute, which prices the setup row beyond the one-day budget.

**What a proof will require.** Theorem to prove: for E ordinary over F_p with End(E) = O and q inert in K with q = -1 mod n, the set of O-module isomorphisms E(F_p) -> E_q[n]^{pi=1} (E_q the reduction of the Deuring lift at a prime above q) is a torsor under (O/(pi-1))^* = (Z/n)^*, and any algorithm that outputs one such isomorphism together with a point image, in time T, yields a DLP algorithm on E(F_p) in time T + O(time to compute discrete logs in mu_n inside F_{q^2}^*) via the Weil pairing on E_q[n]. Obligations: (1) Deuring lifting theorem and reduction of the CM lift at inert primes being supersingular with O optimally embedded (Deuring 1941, Lang Elliptic Functions Ch. 13). (2) E(F_p) = O/(pi-1) as O-modules (Lenstra 1996). (3) The torsor statement (elementary module theory: Hom of cyclic modules of prime order). (4) Pairing transfer to mu_n in F_{q^2} and the L(1/3) index calculus there (Joux-Lercier / function-field sieve, known). Hardest: the obligations are all standard; what cannot be proven is the nonexistence of a cheap non-homomorphic computable transfer, which is exactly a DLP hardness statement and is left to the experiment and the torsor heuristic.

**Proof status.** provable-with-effort

---

## Ray-class-field transfer of E(F_p) ≅ Ẽ[π−1] to a supersingular, pairing-friendly reduction

*id:* `rad-imaginary-quadratic-deep-rad-m52-2` · *angle:* `rad-imaginary-quadratic-deep-rad-m52` · *from:* mythos-5-2 (wave wave2) · *judge:* 5/5-ish (novelty 3, crazy 1, same_old 0, solid 1)

(a) Let I = (π−1)O, N(I) = n, and let Ẽ/H_O be the CM lift of E. By Lenstra, E(F_p) = E[π−1] ≅ O/I, and Ẽ[I] reduces O-isomorphically both to E(F_p) at 𝔓 | p and to Ẽ_q[I] ⊂ Ẽ_q(F_{q²}) at 𝔔 | q for any inert q ≡ −1 (mod n), where Ẽ_q is supersingular and Ẽ_q[I] pairs into μ_n ⊂ F_{q²}^* (a 62-bit field, L(1/3) index calculus). The composite is the first non-homomorphic, canonical-looking transfer out of E(F_p) built from the curve's own order; its x-coordinates generate the ray class field K_I of conductor I over H_O.
(b) The transfer is well defined only after choosing a prime of K_I above 𝔓. Gal(K_I/H_O) ≅ (O/I)^*/O^* ≅ (Z/n)^*/{±1}, of order (n−1)/2 = 1 073 743 818, acts simply transitively on those primes and on the O-module isomorphisms: the set of transfers is a torsor under exactly the DLP-scaling group. Making the choice is the DLP; avoiding it by computing K_I explicitly costs ≥ [K_I:Q] = h(O)(n−1) ≈ 10¹³–10¹⁴ ring operations, exponent-level worse than the 2³¹ generic floor. Would replace the whole group representation; priced out.
(c) Small analogue in PARI (p ≈ 2¹², ordinary E with End = O_K to keep `bnrinit` maximal-order): compute `bnrinit(bnfinit(K), (π−1))`, verify |Cl_I| = h·(n−1)/2, that a degree-1 prime 𝔓 of H over p has trivial Frobenius in K_I, and that it splits into exactly (n−1)/2 primes. Runtime: minutes. Gate: the prime count equals (n−1)/2 with Gal acting transitively.
(d) Gate holds ⇒ no canonical transfer exists; closed. Reopens only if a distinguished prime above 𝔓 is exhibited (it cannot be, by the torsor structure).

**Experiment.** PARI/GP, minutes. Small analogue: pick p ~ 2^12 (e.g. p = 4093 or the first prime near 2^12 that splits in K) and an ordinary curve E/F_p with End(E) = O_K maximal for K of small class number (D_K = -7, -11, -19, -43) by CM construction, such that #E(F_p) = n is prime; compute pi in O_K with pi*pi-bar = p and N(pi - 1) = n. Then: bnf = bnfinit(K); bnr = bnrinit(bnf, idealhnf(bnf, pi - 1), 1); record bnr.cyc and |Cl_I|; verify |Cl_I| = h(K)*(n-1)/|O_K^*| (= h*(n-1)/2 for D_K < -4); check bnrisprincipal(bnr, (pi)) is the zero vector (trivial Frobenius of the degree-1 prime above p in K_I/K); count via the Galois correspondence the number of primes of K_I above (pi): equals |Cl_I| = h*(n-1)/2, hence (n-1)/2 above each prime of H above p; optionally bnrclassfield(bnr) for the smallest instance (degree h*(n-1)/2 ~ 2000) to confirm the splitting by direct factorization of the defining polynomial mod p. Repeat for 3 values of (p, K). Log: n, h, bnr.cyc, principality vector of (pi), predicted vs computed prime counts, time. Also compute for the real instance (p = 2^31 - 1) the exact degree [K_I : Q] = 2*h(O)*(n-1)/2 with h(O) from qfbclassno(D) to record the explicit-computation cost.

**Measurable gates.**
- |Cl_I| = h(K)*(n-1)/2 exactly for all 3 analogues
- bnrisprincipal(bnr, (pi)) = 0 (trivial Frobenius) for all 3
- number of primes of K_I above each degree-1 prime of H above p equals (n-1)/2, with Gal(K_I/H) acting simply transitively (regular action confirmed by the cyclic structure of (O/I)^*/{+-1})
- for M31: [K_I : Q] >= 10^13 recorded

**Kill.** The gate holding is the kill: the set of transfers is a torsor under (Z/n)^*/{+-1} with no distinguished point, so no canonical transfer exists and explicit construction of K_I costs >= [K_I : Q] ~ 10^13-10^14 ring operations, exponent-level worse than the 2^31 generic floor. The lead reopens only if a distinguished prime above a fixed prime of H over p is exhibited, which the torsor structure forbids.

**What a proof will require.** Theorem to prove: let E/F_p be ordinary with End(E) = O (an order of conductor f in K), I = (pi - 1)O with N(I) = n prime, E~/H_O the CM lift; then (i) E(F_p) = O/I as O-modules; (ii) the x-coordinates of E~[I] generate the ray class field K_I of conductor I over H_O (ring class field version for f > 1), with Gal(K_I/H_O) = (O/I)^*/O^*; (iii) for any inert q = -1 mod n and primes P | p, Q | q of K_I, the composite E(F_p) = E~[I] = E~_q[I] depends on (P, Q) exactly through the action of (O/I)^*/O^*, which acts by scalars on the cyclic module; hence no choice is distinguished by any Galois-equivariant datum and any procedure selecting one is equivalent to selecting an element of (Z/n)^*/{+-1}. Obligations: (1) Lenstra's structure theorem for E(F_p) (proven). (2) Main theorem of complex multiplication for ray class fields (Shimura, Thm 5.4/5.6) in the maximal-order case; for non-maximal End the ring-class-field analogue with conductor (Sohngen 1935, Stevenhagen). (3) Galois action on torsion of the CM lift is through O-module automorphisms (Shimura reciprocity). (4) Degree bound [K_I:Q] = 2 h(O) phi(I)/|O^*| as the trivial lower bound on explicit construction. Hardest: obligation (2) in the non-maximal-order case if End(E) != O_K for this instance (requires computing End(E) first, cheap), and making the torsor statement precise for the reduction map at the second prime Q (needs the Deuring reduction at inert q, standard).

**Proof status.** provable-with-effort

---

## Circle-coordinate representation of F_p (torus of order p+1 = 2³¹)

*id:* `rad-novel-smoothness-rad-m52-2` · *angle:* `rad-novel-smoothness-rad-m52` · *from:* mythos-5-2 (wave wave2) · *judge:* 5/5-ish (novelty 3, crazy 1, same_old 0, solid 1)

(a) p ≡ 3 mod 4, so F_{p²} = F_p(i) and the Cayley map κ(x) = (x+i)/(x−i) is a bijection F_p ∪ {∞} → T₂(F_p), the norm-1 circle of order p+1 = 2³¹. Every field element gets a cheap circle-angle θ(x) ∈ Z/2³¹ (Pohlig–Hellman in a 2-group: 31 squarings), a representation of F_p that is not the residue-class picture. Smoothness: P is k-circle-smooth if 2^k | θ(x(P)), i.e. x(P) lies in the index-2^k subgroup of the circle.

(b) Density 2^{−k}; k = 9 gives 1/512, denser than 1/855. Test: one F_{p²} inversion (batched: 3 F_p mults) + (31−k) F_{p²} squarings ≈ 3·22 = 66 F_p mults ≈ 130 ns, i.e. 30× the 4.24 ns pair probe. But I(S) = 1 unless the circle multiplication x ⊕ y = (xy−1)/(x+y) intertwines with the curve's x-coordinate addition correspondence. Priced: row ≈ (n/512)·1.73·512·200 ns ≈ 740 s. Exponent-level loss unless intertwining exists.

(c) Experiment (3 h): compute θ for x(P), x(Q), x(P+Q), x(P−Q) on 10⁵ random pairs; test for any affine relation θ(P±Q) ≡ a·θ(P)+b·θ(Q)+c mod 2^k for k ≤ 8 (exhaustive over a,b ∈ Z/2^k), and the weaker statistical test: mutual information between (θ(P) mod 2^k, θ(Q) mod 2^k) and θ(P+Q) mod 2^k. Gate: MI > 0.1 bit at k = 8.

(d) Kill: MI < 0.01 bit (circle structure independent of the group law) → I(S) = 1, closed by #1.

**Experiment.** Implement F_{p^2} = F_p(i) (i^2 = -1, p = 3 mod 4), the Cayley map kappa(x) = (x+i)/(x-i), and the 2-adic log theta: T_2 -> Z/2^31 by Pohlig-Hellman in the cyclic 2-group of order p+1 = 2^31 (31 levels, ~500 F_{p^2} squarings, ~3 us per element; fix a generator g of T_2 by checking g^(2^30) = -1). Sample 10^6 uniform pairs (P,Q) in E(F_p) via random scalars, compute theta of x(P), x(Q), x(P+Q), x(P-Q) (4e6 logs, ~15 s) and log the 4-tuples mod 2^8 to a binary file. Test A (affine, k = 8): for every (a,b) in (Z/256)^2 (65536 pairs) histogram c = theta(P+Q) - a*theta(P) - b*theta(Q) mod 256 over the first 10^5 samples and record the global max cell count M (uniform expectation 390.6, sd 19.7); repeat for P-Q (~6.5e9 cheap ops, < 5 min). Test B (MI): Miller-Madow bias-corrected mutual information between (theta(P) mod 2^k, theta(Q) mod 2^k) and theta(P+Q) mod 2^k for k = 2,3,4,5 on all 10^6 samples (at k = 4: 4096 joint cells, bias < 0.005 bit; k >= 6 is not estimable at this sample size). Test C (control): same MI with theta(P+Q) replaced by theta of an independent random point. Total runtime < 1 h on one core.

**Measurable gates.**
- Test A: some (a,b,c) with M >= 530 (7 sd above 390.6, i.e. above the Bonferroni-corrected max over 2^24 hypotheses) for P+Q or for P-Q
- Test B: MI >= 0.1 bit at k = 4 and non-decreasing from k = 2 to k = 5
- Test C: control MI <= 0.01 bit (estimator sanity)
- If A or B passes: conditional density of theta(P+Q) in 2^9 Z/2^31 given theta(P), theta(Q) in 2^9 Z/2^31, measured on >= 10^5 conditioned pairs, must exceed 2^-9 by a factor >= 100, since with I(S) = 1 the priced row (~740 s vs 5.2 ms) loses by ~5e4

**Kill.** MI < 0.01 bit at k = 4 (within 2 sd of the control) and max affine cell count M < 470 (4 sd) for both P+Q and P-Q: the circle-subgroup filtration is independent of the group law, I(S) = 1, the relation row costs ~740 s against the 5.2 ms frontier walk; closed as an exponent-level loss.

**What a proof will require.** Theorem (independence of the circle filtration from the group law): for 1 <= k <= 12 and all a,b,c in Z/2^k, #{(P,Q) in E(F_p)^2 : theta(x(P+Q)) = a*theta(x(P)) + b*theta(x(Q)) + c mod 2^k} = p^2/2^k + O(p^{3/2}) with an absolute constant (<= 8 + lower order), uniformly in k,a,b,c; and the triple count #{(P,Q): P, Q, P+Q all in S_k} = p^2/2^{3k} + O(p^{3/2}). Obligations: (1) theta mod 2^k is the character chi_k of order 2^k on T_2 composed with kappa∘x, so each indicator expands as (1/2^k) sum over powers of chi_k; (2) for fixed Q the inner sum over P of chi^w(f_Q) with f_Q = kappa(x(P+Q))*kappa(x(P))^{-a} is a multiplicative character sum on E whose Weil-Bombieri bound is (2g_E - 2 + #supp div f_Q) sqrt(p) <= 8 sqrt(p), valid unless f_Q is a nontrivial power in F_p^bar(E), which is excluded because div(kappa∘x) = (P_{-i}) + (-P_{-i}) - (P_i) - (-P_i) has simple multiplicities and the translate by -Q has disjoint support for all but finitely many Q; (3) sum over Q and over the <= 2^k characters, giving error 8 p^{3/2} after normalization. Tools: Weil bound for multiplicative character sums on curves (Bombieri 1966; Kohel-Shparlinski form for E), divisor arithmetic on E, Riemann-Hurwitz only if one prefers the Kummer-cover formulation. Hardest obligation: none conceptually; the bookkeeping must make the constant explicit so that at p = 2^31 - 1 the affine statement is nontrivial for k <= 12 (2^k < sqrt(p)/8) while the triple-conditioned density 2^{-k}(1 + o(1)) is only unconditional for 3k < log2(sqrt(p)/8), i.e. k <= 4; the k = 9 density claim therefore rests on the experiment, not the theorem.

**Proof status.** provable-with-effort

---

## Cyclotomic 0/1-lift ideal smoothness in Z[ζ₃₁]

**Disposition:** KILLED batch 1 (E6): Z[zeta_31] 0/1-lift norms less smooth than random controls.

*id:* `rad-novel-smoothness-rad-m52-4` · *angle:* `rad-novel-smoothness-rad-m52` · *from:* mythos-5-2 (wave wave2) · *judge:* 5/5-ish (novelty 3, crazy 1, same_old 0, solid 1)

(a) p ≡ 1 mod 31 splits completely in Q(ζ₃₁); the prime 𝔭 = (p, ζ−2) gives Z[ζ₃₁]/𝔭 ≅ F_p with ζ ↦ 2, and each x ∈ F_p has a canonical lift x̃ = Σ b_i ζ^i with b_i its binary digits (multiplication by 2 is a cyclic rotation of the word). Smoothness: P is ideal-smooth if the principal ideal (x̃(P)) factors into prime ideals of norm ≤ B' in Z[ζ₃₁] — an ideal-class notion attached to the Mersenne structure, replacing the integer-smoothness notion of x.

(b) N(x̃) ≤ 31^{15}·… ≈ 2^{150}; with u = log N/log B' ≈ 150/20 = 7.5, Dickman ρ(7.5) ≈ 10⁻⁷: density ≈ 10⁻⁷ versus 1/855. Test: norm computation (31×31 resultant, ~5 µs) + ECM-style trial on a 150-bit integer (~1 ms). Relations live in Z[ζ₃₁]^*/𝔭 = F_p^*, not in E; embedding-degree and torus transfers are certified closed, so no homomorphism carries them to E(F_p). Constant-factor-irrelevant; exponent-level dead.

(c) Experiment (4 h): compute N(x̃) for 10⁴ random x; fit the smoothness density at B' = 2²⁰ by trial division on norms; record density and ms/test. Gate: density > 1/855 and test < 100 ns.

(d) Kill: measured density < 10⁻⁵ or any failed gate; additionally killed on paper by the absence of a map F_p^* → E(F_p).

No fifth lead. The remaining smoothness notions named in the brief (height-smooth lifts, Riemann–Roch function smoothness, divisor smoothness, lattice short-vector membership, Bohr/density sets, division-polynomial orbits) are owned by the in-flight p-adic-heights, Riemann–Roch/codes, additive-combinatorics, arithmetic-dynamics and summation-variety rounds, or by closed angles (xedni, Sidon, interval base, Bezout m-sum). Quaternionic coordinate algebras do not exist for this ordinary curve (End is an imaginary-quadratic order). Under the law in #1, every notion outside the sum/orbit/transfer families has I(S) = 1 and loses by a factor ≈ 5·10⁴ regardless of density or test cost; the angle is exhausted unless an additive, endomorphic, or homomorphic structure on the smooth set is exhibited, which #2–#3 test directly.

**Experiment.** In PARI: verify p = 1 mod 31, that 2 has multiplicative order 31 mod p (2^31 = 1 mod p), hence (p, zeta - 2) is a degree-1 prime of Z[zeta_31] above p, and gcd(n, p-1) = 1. For 10^4 random x in F_p form the 0/1 word xt = sum b_i zeta^i from the 31 bits of x (reject the all-ones word), compute N(xt) = Res(sum b_i T^i, Phi_31(T)) with norm() (log us per norm and the bit length, expected <= 149 bits), then factor(N, 2^20) with early abort and a 1 ms Pollard-rho cap; record the largest prime factor and the bit length of the 2^20-smooth part. Fit the empirical distribution of log(largest prime factor)/log N against the Dickman distribution with u = log N / log 2^20 and extrapolate the 2^20-smooth density; report directly the fractions with largest prime factor <= 2^20 and <= 2^30. Time the full membership test (norm + trial division to 2^20) in ns. Runtime < 30 min.

**Measurable gates.**
- 2^20-smooth density > 1/855 = 1.17e-3, i.e. >= 12 fully 2^20-smooth norms among the 10^4
- full test time < 100 ns
- an explicit nontrivial homomorphism from the relation group (S-units of Z[zeta_31] modulo (p, zeta-2), which lands in F_p^*) into E(F_p)[n], which gcd(n, p-1) = 1 forbids

**Kill.** <= 1 fully 2^20-smooth norm among 10^4 (density < 1e-4 at 95%), or the Dickman fit giving u >= 5 (density <= 1e-5), or test time > 1 us; all three are expected. Independently killed on paper: Hom(F_p^*, E(F_p)[n]) = 0 since gcd(n, p-1) = 1, which the experiment logs as a one-line certificate.

**What a proof will require.** Theorem (closure): (a) for every x in F_p, N(xt) <= 31^30 < 2^149 (|xt(zeta^j)| <= 31 at each of the 30 embeddings), so u = log N / log 2^20 >= 7.4 and the Dickman heuristic density is rho(7.4) ~ 1e-8, four orders below 1/855; (b) every multiplicative relation among lifts xt lies in the S-unit group of Q(zeta_31) modulo the prime (p, zeta - 2) and so maps into F_p^*, and Hom(F_p^*, E(F_p)) = 0 because E(F_p) is cyclic of prime order n with gcd(n, p-1) = 1; hence no relation in this notion constrains any discrete logarithm in E(F_p). Obligations: (a) elementary (Minkowski-embedding bound, provable-now); the exact density of 2^20-smooth norms over the thin set of 0/1 words has no available proof (no Dickman-type theorem for norms of thin sets in cyclotomic fields), and this is the hardest obligation; (b) provable-now (finite abelian groups, orders coprime). Tools: triangle inequality on embeddings, structure of E(F_p). The kill does not depend on the hardest obligation because (b) closes the lead by itself.

**Proof status.** provable-now

---

## Cayley–torus chart of P¹(F_p): the prime field as Z/2³¹ (p+1 = 2³¹)

*id:* `rad-difference-algebra-models-rad-m52-2` · *angle:* `rad-difference-algebra-models-rad-m52` · *from:* mythos-5-2 (wave wave2) · *judge:* 5/5-ish (novelty 3, crazy 1, same_old 0, solid 1)

**(a) Mechanism.** In (F_p^alg, Frob) the norm-one torus T₁ = {z : σ(z) = z⁻¹} ⊂ F_{p²}^* is the rank-1 definable set non-orthogonal to Fix(σ), and here |T₁| = p+1 = 2³¹ is a cyclic 2-group. The Cayley map ψ: x ↦ (x+i)/(x−i) (p ≡ 3 mod 4, i² = −1) is a bijection P¹(F_p) → T₁, so composing with the Pohlig–Hellman-trivial log on T₁ gives a bijective chart F_p ∪ {∞} ≅ Z/2³¹ — a representation of the prime field in which the non-split Cartan of PGL₂(F_p) becomes translation. It yields a table-free smoothness notion: S_m = ψ⁻¹(2³¹⁻ᵐ·Z/2³¹), |S_m| = 2ᵐ, with membership test z^{2^m} = 1 ⇔ (x+i)^{2^{m+1}} = (x²+1)^{2^m}, no inversion, no table.

**(b) Cost.** Replaces only the membership probe (hash 4.24 ns). Test at m = 11 (|S| = 2048): 12 F_{p²}-squarings (2 mulmods each) + 11 F_p-squarings ≈ 35 mulmods ≈ 50–80 ns with the Mersenne fold. Ceiling even at 0 ns/test: relation-walk probes 72,704 × 4.24 ns ≈ 0.3 ms plus descent probes ≈ 0.92 M × 4.24 ns ≈ 3.9 ms ⇒ ≤ 4.2 ms of 111.2 ms. Constant-factor only, and S_m has no anchor compression (x(tA_a) ∈ S_m is a Bernoulli(2ᵐ/p) event), so unknown count would revert from 49 to |S|. Exponent-level: no — yield is B/p, the closed rational-base verdict.

**(c) Experiment (≈ 2 h).** Microbench the test on 2²⁴ random x (ns/test, pinned core), confirm |S_11| = 2048 by enumeration, and count hits of x(tA_a) ∈ S_11 over the 1536 frontier base points (expected 1536·2048/p ≈ 0.0015). Gate: ns/test ≤ 4.24 **and** ≥ 16 base points land in S_11 (any compression at all).

**(d) Kill.** Either gate fails ⇒ dead (both are expected to fail: ~15× slower per test, ~0 compression). Record as the measured kill of "novel field representation" for this program unless a sub-Bezout 2-sum decomposer over S_m appears — which is itself a still-missing capability, not a tuning.

## Why only two: the angle is exhausted by structure

- Over F_p the Frobenius is the identity on all rational data, so F_p{τ} is the commutative ring F_p[τ]/(τ−1); ACFA-style theory (twisted Lang–Weil, fixed-field dichotomy) only has content over F_{p^k}, k ≥ 2, and every such content for this curve routes through E(F_{p²}) = Fix(π) ⊕ Fix(−π) or the trace-zero/Lang torsor (π−1)E(F_{p^k}) — the twist and trace-zero transfers already closed under algebraic-escapes.
- The algebraic walks P ↦ αP + T have constants either F_p (α ≠ 1: generic orbits are Zariski-dense, no invariants) or the Lang pullback (α = 1), both carrying zero log information; their difference-Galois group is E(F_p) itself, so the "binding group" *is* the unknown.
- E(F_p) is a cyclic Z[π]-module with π = 1, so every endomorphism acts as a scalar: the "cheap non-scalar-sign endomorphism action" cannot exist over this field (consistent with the CM-angle scalar-action closure).
- One-basedness forbids any walk-definable set of intermediate density, so a "target-conditioned selector" or "coordinate-to-witness source" must be coordinate-definable in the field structure — which is exactly the summation-variety material already mined.

Nothing else in difference algebra or the model theory of difference fields evades these four facts at k = 1; Lead 1 converts them into a logged, falsifiable certificate and Lead 2 prices the one genuinely new object (the 2³¹-torus chart) to its ceiling.

**Experiment.** Implement the S_11 membership test (x+i)^{2^12} = (x^2+1)^{2^11} in F_{p^2} = F_p(i) with the Mersenne fold (12 F_{p^2} squarings at 2 mulmods + adds each, 11 F_p squarings, ~35 mulmods, no inversion, no table). Microbench on 2^24 random x on a pinned core (median of 5 runs) in the same harness as the 4.24 ns hash probe; log ns per test for both. Enumerate S_11 exactly: pick random x, set g = kappa(x)^{2^20}, keep g if g^{2^10} = -1 (generator of the order-2^11 subgroup), list z_j = g^j for j = 0..2047, invert the Cayley map x_j = i(z_j + 1)/(z_j - 1), verify x_j in F_p, distinctness, that all 2048 pass the test and that 10^6 random x pass at a rate consistent with 2048/p (expected ~1). Count how many of the 1536 frontier base x-values x(tA_a) lie in S_11 (expected 1536*2048/p = 0.0015) and how many of the 85 hit points do. Runtime ~1 h.

**Measurable gates.**
- ns per test <= 4.24 in the same harness
- >= 16 of the 1536 base points lie in S_11 (any anchor compression at all)
- |S_11| = 2048 by enumeration with random false-positive rate consistent with 2048/p (sanity, not support)

**Kill.** ns per test > 4.24 (expected 50-80 ns, i.e. 12-20x slower) or fewer than 16 base points in S_11 (expected 0): dead. Even at 0 ns per test the ceiling is 4.2 ms of the 111.2 ms charged (<= 3.8%, constant-factor only), so the experiment records the measured kill of the 2^31-torus chart as a membership structure; revival requires a sub-Bezout 2-sum decomposer over S_m, a missing capability rather than a tuning.

**What a proof will require.** Theorem (closure form sought): for 1 <= m <= 20, the pulled-back set Sig_m = x^{-1}(S_m) in E(F_p) satisfies #(Sig_m ∩ (Sig_m + T)) = (2^{2m+1}/p)(1 + o(1)) for every T != O, i.e. S_m carries no translation structure, so no decomposer over S_m beats the Bezout bound by set structure alone; and the ledger ceiling 4.2 ms. Obligations: (1) S_m is the image of P^1(F_p) under the degree-2^{31-m} rational map x -> kappa^{-1}(kappa(x)^{2^{31-m}}), so Sig_m is the F_p-point set of a fiber product E x_{P^1} P^1 of degree 2^{31-m}; (2) the equidistribution of Sig_m and its translates requires bounding character sums over E of characters of order 2^{31-m} on T_1 composed with kappa∘x; the Weil bound carries a genus of order 2^{32-m} and is vacuous for m <= 15, and only becomes nontrivial for m >= 20 where |S_m| ~ 2^20 is useless as a factor base; Bourgain-type bounds for small multiplicative subgroups of F_{p^2}^* require size >= p^epsilon with constants far too weak at m = 11; (3) the 4.2 ms ceiling is ledger arithmetic (probe counts 72,704 + 0.92M times 4.24 ns), provable-now. Tools: Weil bound (insufficient), subgroup exponential-sum bounds (insufficient at this size), ledger arithmetic. Hardest obligation: (2); no current tool proves independence of S_11 from the group law, so closure rests on the measured kill plus the ceiling.

**Proof status.** heuristic-plus-experiment-only

---

## Additive-closure screen of non-residue-class predicates

*id:* `rad-novel-field-representation-rad-m52-1` · *angle:* `rad-novel-field-representation-rad-m52` · *from:* mythos-5-2 (wave wave2) · *judge:* 5/5-ish (novelty 3, crazy 1, same_old 0, solid 1)

**(a)** Any representation of F_p induces a predicate π on the x-line (density δ); it changes the exponent only if the induced base is statistically additive-closed, i.e. Pr[x(P_i+P_j) ∈ π | x_i, x_j ∈ π] = δ(1+ε) with ε bounded away from 0 — otherwise yield is a function of B alone (the measured a/b result is one instance). Predicates of bounded algebraic complexity have ε = O(p^{-1/2}) by Weil-type bounds on the summation surface, so the only candidates are the *non-algebraic* representations this angle names: (i) F_2-linear code membership of the 31-bit word (p = 2^31−1 makes ×2 a rotation, so the code can be cyclic), (ii) Eisenstein short lift F_p = Z[ω]/(π), p ≡ 1 mod 3, with N(x̂) y-smooth, (iii) integer-lift y-smoothness, (iv) bounded continued-fraction quotients of x/p, (v) Mersenne necklace class (Lyndon-word rank < threshold). The lead is the measurement of ε for all five at matched δ.

**(b)** Per predicate: sample N = 10^8 pairs of base points (rejection sampling on random tG, ~1/δ steps each at δ = 2^{-10}: 10^8·1024 field ops ≈ 10^11 ops — too many; instead sample 10^5 base points once (≈10^8 steps ≈ 0.4 s batched) and form 10^8 pairs among them), 10^8 batched affine adds ≈ 40 ns → 4 s, predicate evaluation 1–60 ns → ≤ 6 s. Expected in-base sums μ = 10^8·2^{-10} ≈ 9.8·10^4, σ ≈ 313. Total < 1 min per predicate, zero charge to the pipeline. Exponent-level if ε > 0 survives scaling; constant-factor otherwise (and then nothing, since the probe is not a bottleneck).

**(c)** Experiment: for each predicate, at δ ∈ {2^{-8}, 2^{-10}, 2^{-12}}, compute Z = (count − μ)/σ and ε̂ = count/μ − 1; repeat at p' = 2^27−1-class rung (any 27-bit prime with a matching curve) to get the slope of ε̂ in log p. Gate: Z ≥ 5 at all three δ and ε̂ non-decreasing from 27 to 31 bits for at least one predicate.

**(d)** Kill: |Z| < 3 for every predicate at every δ, or ε̂ decays with p. This kills the angle's exponent claim for every representation whose predicate is not already covered by the in-flight character-sum work.

**Experiment.** For each predicate pi in {(i) membership in a length-31 binary linear code (cyclic where dimension permits: cyclic codes of length 31 exist only for k in {1,5,6,10,11,15,16,20,21,25,26,30,31} since ord_31(2) = 5; use cyclic k = 21 for delta = 2^-10 and linear sub/supercodes of it for k = 23, 19), (ii) Eisenstein short-lift y-smoothness: p = pi pi-bar in Z[omega] (p = 2^31-1 = 1 mod 3), x -> reduced representative x-hat in the fundamental domain, predicate N(x-hat) is y-smooth with y tuned so delta hits 2^-8, 2^-10, 2^-12, (iii) integer lift x in [0,p) y-smooth with y tuned the same way, (iv) all partial quotients of x/p <= K with K tuned, (v) Mersenne necklace class of the 31-bit word of x, Lyndon-word rank below a threshold tuned to delta}: (a) draw N_pts = 10^5 base points by rejection on batched affine steps of a random walk (10^5/delta steps, <= 4e8 steps at delta = 2^-12, ~16 s at 40 ns), (b) form 10^8 random pairs among them, batched affine add (4 s), evaluate pi on x(P+Q) (1-60 ns), count hits c, (c) mu = 10^8 delta, eps-hat = c/mu - 1, and compute sigma by a bootstrap over the 10^5 base points (pairs sharing points are dependent; binomial sigma = 313 at delta = 2^-10 is a lower bound), Z = (c - mu)/sigma_boot, (d) measure delta itself on 10^8 random x in F_p to 0.1% so that mu is not biased, (e) repeat on a 27-bit rung p' = 2^27-39 = 134217689 (prime; 2^27-1 = 7*73*262657 is composite) with y^2 = x^3-3x+b for any b (prime group order is not needed for this statistic), and for the Mersenne-dependent predicates (i),(v) on the upper rung p'' = 2^61-1 (61-bit mulmod ~100 ns, ~15 s per predicate) to get the slope of eps-hat in log p. Log per (predicate, delta, p): c, mu, sigma_boot, Z, eps-hat, and the ratio eps-hat(2^-12)/eps-hat(2^-8). Total < 1 h for all 5 predicates x 3 densities x 2-3 rungs.

**Measurable gates.**
- Z >= 5 (bootstrap sigma) at all three delta for at least one predicate
- eps-hat non-decreasing from the 27-bit rung to 31 bits (and 31 to 61 bits for (i),(v)) for that predicate
- Exponent-level signal requires eps-hat to GROW as delta shrinks: eps-hat(2^-12)/eps-hat(2^-8) >= 2 (i.e. in-base probability scaling like delta^{1-c} with c >= 1/4); a constant eps > 0 is constant-factor only (yield x(1+eps)) and, since the probe is not a bottleneck, worthless

**Kill.** |Z| < 3 for every predicate at every delta, or eps-hat decaying with p for every predicate with Z >= 3; additionally, any predicate with constant eps-hat across delta (ratio in [0.5, 2]) is reclassified constant-factor and dropped. Note the lead's Weil-bound framing is vacuous in this regime: the character-sum error term gives relative error ~ p^{-1/2}/delta^3, which at delta = 2^-10, p = 2^31 is 2^14.5 >> 1, so even algebraic predicates are not provably flat at this density — the measurement is the only evidence either way.

**What a proof will require.** Statement (algebraic case): for a predicate pi of the form chi(f(x)) = 1 or x in a union of d intervals, N_pi := #{(P,Q) in E(F_p)^2 : x(P),x(Q),x(P+Q) in pi} = delta^3 n^2 + O(d^c n^{3/2} log^2 p), hence eps = O(d^c p^{-1/2} delta^{-3} log^2 p). Obligations: (1) correlation of multiplicative/additive characters of x(P), x(Q), x(P+Q) over E x E — Bombieri (1966) / Deligne for the character case, Fourier expansion plus Bombieri for intervals, both existing; (2) absolute irreducibility of the relevant covers of E x E — algebraic geometry, routine for these specific functions; (3) the bound is non-vacuous only for delta >> p^{-1/6}, so a proof of flatness at delta = 2^-10, p = 2^31 would need square-root cancellation beyond Weil in the delta^{-3} dependence (Burgess-type or sieve input), which does not exist in this generality. Statement (non-algebraic case, the actual lead): for pi = code membership, lift-smoothness, bounded CF quotients, necklace rank, eps(delta, p) -> 0 (or not) — there is no tool: joint smoothness of x and a rational function of x is open even for x and x+1, code membership of x(P+Q) given code membership of x(P), x(Q) mixes F_2-linear and F_p structure with no known equidistribution theorem, and CF-quotient conditions are only controlled on average (Gauss-Kuzmin), not along algebraic correlations. Hardest obligation: any bound at all for the non-algebraic predicates; the realistic target is the heuristic model (independence, eps = 0) checked by this experiment, with (1)-(2) giving a proof only in the useless delta >> p^{-1/6} range.

**Proof status.** heuristic-plus-experiment-only

---

## Cl(Z[π])-equivariant relation module with Hecke-FFT elimination

*id:* `w3-quaternion-ii-1` · *angle:* `w3-quaternion-ii` · *from:* mythos-5-1 (wave wave3) · *judge:* 5/5-ish (novelty 3, crazy 1, same_old 0, solid 1)

(a) Disc(Z[π]) = t²−4p = −8574022467 = −9·952669163 (t = −3989), so the isogeny class of E is a Cl(Z[π])-torsor of h ≈ √|D|/π·L(1,χ) ≈ 3·10⁴ curves E_𝔞; horizontal ℓ-isogenies for split ℓ act as Hecke operators T_𝔩 on the free module Z[Cl]. Collect relations on every E_𝔞 with the *same* small-x base, transported to E by ψ_𝔞; the relation matrix then lives in Z_n[Cl], and Gaussian elimination over the group ring factors through the character table of Cl (abelian FFT of length h). Replaces the descent/linear-algebra stage.
(b) Rows: isogeny transport per relation ≈ log₂h ≈ 15 Vélu steps × 3ℓ muls (ℓ ≤ 13) ≈ 600 muls ≈ 3 µs; FFT over Cl: h log h ≈ 4.5·10⁵ ops ≈ 0.5 ms once; elimination on B×B blocks, h of them but each over a 1-dim character space, i.e. cost B²·(h/h)=B² instead of (hB)². Constant-factor in LA (≈ h-fold on a matrix h-fold larger); α unchanged unless yield per curve is independent (tested below).
(c) Compute Cl(Z[π]) structure (PARI quadclassunit on D, <1 h), verify the 3-conductor question (is Z[π] maximal? order index 3), pick 64 random classes 𝔞, collect 10³ relations per E_𝔞 with the current base, transport, and measure rank growth of the stacked Z_n[Cl]-matrix. Gate: rank(stack) ≥ 0.9·64·rank(single) and FFT-eliminated solve reproduces 64/64 known logs.
(d) Kill if rank gain per added class < 0.5 (relations across curves are linearly dependent) or transport cost > 5× the per-relation sieving cost.

**Experiment.** PARI quadclassunit on D=-8574022467 and on D/9 (confirm index-3 conductor, Cl structure, exponent); check whether exp(Cl) | n-1 else record extension degree for characters. Pick 64 classes, build E_𝔞 by ℓ-isogeny paths (ℓ∈{5,7,11,13}), collect 10^3 small-x relations each, transport by ψ_𝔞, log unknown count hB vs rank of stacked matrix. Budget: 1 h class group, 6 h relations.

**Measurable gates.**
- rank(stack) ≥ 0.9·64·rank(single curve) over Z_n
- character-block solve reproduces 64/64 known logs of transported base points
- transport cost per relation ≤ 3 µs (≤5× sieving cost per relation)
- exp(Cl) | n-1 or extension degree ≤ 4

**Kill.** Rank gain per added class < 0.5·rank(single), or unknown count grows as hB with yield per curve unchanged (so total work scales exactly h-fold with no α change), or transport > 5× per-relation sieve cost. Constant-factor only.

**What a proof will require.** Statement: the stacked relation matrix is a free Z_n[Cl]-module of rank B whose character blocks are independent B×B systems. Obligations: (1) ψ_𝔞 are group isomorphisms compatible with Cl action (CM theory, Waterhouse), (2) relations on distinct E_𝔞 are Z_n[Cl]-independent (hardest; needs yield independence across curves), (3) Z_n[Cl] semisimple when gcd(h,n)=1 (Maschke). (2) is heuristic.

**Proof status.** provable-with-effort

---

## Haile–Tesser Clifford–Azumaya ideal-class representation of E(F_p)

*id:* `w3-quaternion-ii-3` · *angle:* `w3-quaternion-ii` · *from:* mythos-5-1 (wave wave3) · *judge:* 5/5-ish (novelty 3, crazy 1, same_old 0, solid 1)

(a) For a binary quartic f with Jac(y²=f) ≅ E (take f the 2-cover from x−x₀ for a rational 2-torsion-free lift), the Clifford algebra C_f is an Azumaya algebra of rank 4 over the affine coordinate ring of E minus O (Haile–Tesser), and its rank-2 F_p-representations are classified by E(F_p); the group law becomes tensor product of C_f-modules, i.e. multiplication of left-ideal classes of a quaternion-type order over F_p[E]. This replaces the whole group representation: a point is a 2×2 matrix pair (A,B) with Af-relations, and “short sums” become ideal-norm smoothness in F_p[x].
(b) Rows: module tensor product ≈ 2×2 matrix products over F_p[x]/(deg 4) ≈ 64 muls ≈ 320 ns (vs 60 ns point add); norm computation ≈ 100 ns; smoothness of the norm form (polynomial, not integer) is a degree-4 F_p[x] factorization ≈ 2 µs. Exponent-level *only if* the norm-polynomial smoothness density exceeds the x-coordinate base density B/p; a priori unknown — that is the point.
(c) Construct C_f explicitly (4 generators, Haile’s relations), realise 200 test-vector points as modules, verify tensor product matches E addition 200/200, then sample 10⁵ random modules and measure fraction whose norm polynomial splits into linear factors over F_p with roots in a 1536-set. Gate: 200/200 agreement and density ≥ 2·(B/p)·(1024/1536).
(d) Kill if the module↔point dictionary fails on any test vector, or if the measured density is ≤ 1.2·B/p (then it is the old probe in disguise).

**Experiment.** Build the quartic 2-cover f from the (irreducible, since n prime) cubic; implement C_f with Haile's 4 generators over F_p[x]/(f); map 200 test points to rank-2 modules, verify tensor product = addition 200/200. Sample 10^5 random points, factor norm polynomial over F_p (Cantor–Zassenhaus), log split type, root set, distinct smooth classes hit. Budget: 8 h coding, 1 h sampling.

**Measurable gates.**
- module↔point dictionary agrees 200/200 including inverses and 10 random triples (associativity)
- fraction with fully split norm polynomial and all roots in a fixed 1536-set ≥ 2·(B/p)·(1024/1536)
- number of distinct smooth classes hit ≤ 1536 (otherwise effective base is larger and LA cost must be recharged)

**Kill.** Any dictionary failure, or measured density ≤ 1.2·B/p after dividing by (effective base/1536)² to charge LA; a priori a random quartic fully splits with probability 1/24 and has roots in a 1536-set with probability ≈(B/p)^4, so expect kill unless structure forces root correlation.

**What a proof will require.** Statement: rank-2 C_f-modules over F_p are in bijection with E(F_p) with tensor product as group law, and norm-smoothness density exceeds B/p. Obligations: (1) Haile–Tesser Azumaya structure over F_p (theorem, char≠2 ok), (2) explicit module parametrisation (algebra, provable), (3) density bound (hardest; no tool beyond counting points on the correspondence curve, likely gives ≤ B/p).

**Proof status.** heuristic-plus-experiment-only

---

## Brandt-module theta-series relation sieve over the isogeny class

*id:* `w3-quaternion-ii-5` · *angle:* `w3-quaternion-ii` · *from:* mythos-5-1 (wave wave3) · *judge:* 5/5-ish (novelty 3, crazy 1, same_old 0, solid 1)

(a) Define the “ordinary Brandt module” M = Z[Cl(Z[π])] with Hecke operators T_𝔩 (lead 1) and attach to each class the theta-like generating series Θ_𝔞(T) = Σ_{x small on E_𝔞} T^{x}; the relation count between E_𝔞 and E_𝔟 at degree-ℓ is the coefficient of T^0 in Θ_𝔞·T_𝔩Θ_𝔟, so the full relation matrix is a convolution over Cl computed by one Cl-FFT of the vector of theta coefficients rather than by B²·h pairwise sieves. This replaces the relation-collection stage itself (not the walk) by a structured convolution.
(b) Rows: h Θ-vectors of length B (precompute, h·B·Vélu ≈ 4.6·10⁷ × 400 ns ≈ 18 s one-off); convolution h·B·log(hB) ≈ 1.2·10⁹ ops ≈ 1 s one-off; then per-target decomposition reuses the matrix (online ≈ 1 ms). The setup row (currently 103 ms in the baseline, ≈ 70 ms charged) is traded for a one-off ≈ 20 s that is *not* chargeable per target under the benchmark rule only if amortised across the 1024-corpus (≈ 20 ms/target). Constant-factor; α potentially lowered on the setup row.
(c) Implement for a Cl-subgroup of order ≤ 2¹⁰ (sub-torsor), measure amortised setup per target and verify 1024/1024. Gate: amortised setup + online ≤ 60 ms/target.
(d) Kill if amortised cost ≥ 100 ms/target or if the convolution identity (coefficient = sieve count) fails on a 10³-pair spot check.

**Experiment.** Compute h=#Cl(Z[pi]) (PARI, disc -8574022467); pick a cyclic subgroup H of order h'<=1024 and enumerate its curves by Velu chains. Build theta vectors (x<1536) per curve, convolve over H by FFT, and brute-force the pairwise sieve on 10^3 random (a,b,l) triples. Log coefficient-vs-count agreement, total nonzero relations, rank mod n, setup time, 1024-target solve time. Budget 6 h.

**Measurable gates.**
- Convolution coefficient equals brute-force relation count on 1000/1000 spot checks
- Nonzero relations >= h'*B/2 (solvability); prediction is h'*L*B^2/p ~ 10, so this gate is decisive
- 1024/1024 targets correct and amortised setup+online <= 60 ms/target

**Kill.** Any coefficient/count mismatch on the 10^3 spot check, or total relations < h'*B/10 (x-collision rate B/p makes the matrix empty), or amortised cost >= 100 ms/target.

**What a proof will require.** Statement: the T^0 coefficient of Theta_a * T_l Theta_b counts pairs (P,Q), x(P),x(Q)<B, phi(P)=Q for degree-l phi, each giving log_a(P)=lambda_phi*log_b(Q). Obligations: Hecke bookkeeping on Z[Cl] (Deuring/Waterhouse, routine); n-torsion transfer along isogenies with l not dividing n (routine); sufficient rank of the system (hardest; expected relation count ~hLB^2/p is far below unknowns hB, so no proof route).

**Proof status.** heuristic-plus-experiment-only

---

## Fourier–Deligne dual-variety concentration of the summation hypersurface

*id:* `w3-homological-sheaf-2` · *angle:* `w3-homological-sheaf` · *from:* mythos-5-2 (wave wave3) · *judge:* 5/5-ish (novelty 3, crazy 1, same_old 0, solid 1)

(a) Write the relation count over F^m × {x_R} as (1/p^{m+1})Σ_a Ŝ(a) ∏ f̂(a_i) e(−a_{m+1}x_R), where Ŝ is the additive Fourier transform of the indicator of V_m = {S_{m+1}=0} ⊂ A^{m+1} and f̂ that of the x-set of F. Deligne's weight theory for the Fourier–Deligne transform says Ŝ has weight ≤ m+1 generically but its ℓ²-mass concentrates on the F_p-points of the projective dual V_m^∨ (where the hyperplane a·x = c is tangent), a variety of dimension ≤ m. Replaces: the relation walk by a search over a ∈ V_m^∨(F_p) weighted by Ŝ(a), i.e. the search space moves to the dual.

(b) Exponent-level conditional: if ≥ 90% of Σ|Ŝ|² sits on a dual stratum with ≤ p^{m-1} points, the a-side sum has p^{m-1} terms vs p^{m-1}·B^m/p… same exponent unless the stratum is smaller; honest status: exponent-neutral unless a sub-dimensional stratum carries the mass. Stage rows at p=2^31: one Ŝ(a) costs p^m F_p-ops — infeasible; the first experiment runs on a model prime.

(c) Model curve over p' = 8191 with same equation; m=2 (S_3 surface). Compute Ŝ(a) for 2000 random a and 2000 a on V^∨(F_{p'}) (discriminant locus of S_3 in the a-hyperplane): 6.7·10^7 ops each, ~1.3·10^{11} total ≈ 2 h. Measure mass ratio ρ = mean|Ŝ|²_{dual}/mean|Ŝ|²_{random}. Gate: ρ ≥ p'^{1} (weight jump of one) and a stratum of V^∨ with ≤ p'^{m-1}/10 points carrying ≥ 50% of mass.

(d) Kill if ρ < p'^{1/2} or mass is spread over all of V^∨: dual search is no smaller than primal.

**Experiment.** Model p'=8191, same equation, m=2. For each a_3 build g(x_1,x_2)=Σ_{roots x_3 of S_3} e(a_3x_3) (≤2 roots, 6.7·10^7 entries) and 2D-FFT it: full Ŝ over F_{p'}^3, ~4 s per slice, ~9 CPU-hours on 8 threads. Mark V^∨ via gradients ∇S_3 at V points. Log |Ŝ|² histogram on/off V^∨, stratum masses, weighted term count Σ|Ŝ∏f̂|.

**Measurable gates.**
- ρ = mean|Ŝ|²_{V^∨}/mean|Ŝ|²_{off} ≥ p' (weight jump of one); Parseval Σ|Ŝ|² = p'^3·#V(F_{p'}) verified to 10^{-6}
- A stratum of V^∨ with ≤ p'/10 ≈ 819 points carries ≥ 50% of Σ|Ŝ|²
- Weighted a-support (terms with |Ŝ∏f̂| above 1% of maximum) has fewer than B'^2 points, B'=√p' — smaller than the primal search

**Kill.** ρ < p'^{1/2}, or mass spread over all ~p'^2 points of V^∨, or weighted a-support ≥ B'^2: the dual search is at least as large as the primal; exponent-neutral or negative, close.

**What a proof will require.** Statement: ℓ²-mass of Ŝ for V_m concentrates on a stratum of V_m^∨ of dimension < m−1. Obligations: (i) Weil II weight ≤ m+1 off the dual and generic bound (Deligne/Katz, provable with effort); (ii) identify V_m^∨ and its singular strata for S_{m+1} (computer algebra); (iii) stalk weights on strata via local monodromy of the fibred curve family — hardest, likely only a jump of one, no sub-dimensional mass.

**Proof status.** heuristic-plus-experiment-only

---

## Formal-group cocycle steering (importance-sampled walk)

*id:* `w3-smoothness-iii-2` · *angle:* `w3-smoothness-iii` · *from:* mythos-5-1 (wave wave3) · *judge:* 5/5-ish (novelty 3, crazy 1, same_old 0, solid 1)

**(a) Mechanism.** With the deterministic Hensel lift P̃₀ (ỹ = y + p·((x³−3x+21−y²)/p)/(2y)), write P̃₀ = s(P) + κ(P) with κ(P) in the formal group ≅ F_p; then κ(P+Q) = κ(P) + κ(Q) + c(P,Q), where c is an explicit 2-cocycle computable from the mod-p² group law. κ is a cheap F_p-valued observable on the walk. If 1_{x(P)∈I} has nontrivial Fourier bias against the additive character e(κ(P)/p) — i.e. Σ_{x(P)∈I} e(aκ(P)/p) ≫ √(|I|) for some a — the walk can be biased (choose P_j by the residue class of κ(W)+κ(P_j)) to raise the hit density above |I|/p. This replaces the relation walk by a measure-theoretically weighted one; smoothness becomes "x ∈ I conditioned on κ".

**(b) Cost.** Per step: one mod-p² add (≈56 ns) plus one 8-bit table lookup. Gain factor g = (1 + max_a |bias_a|·√(p/|I|))… realistically only if the bias is ≥ p^{-1/4}: then relation stage ×(1/g). Exponent-level only if the bias is polynomially large in p (not expected); otherwise kill.

**(c) First experiment.** Compute κ(P) for all P with x(P) ∈ [0, 2^20) (enumerate x, 2^20 sqrt mod p ≈ 0.3 s; Hensel lift ≈ 50 ns each); FFT of the indicator over κ ∈ F_p restricted to 2^20 sample points via Bluestein/direct for a ∈ {1..2^16}. Measurement: max_a |Σ e(aκ/p)| / √(2^20). Gate: ≥ 8 (vs Gaussian expectation ≈ 2–3).

**(d) Kill.** Max normalized bias ≤ 4 (consistent with random-sum behavior) ⇒ κ is equidistributed on x-intervals; no steering possible.

## Why only two

Every other notion in the brief (height-based smoothness of lifted x, rank-3 Minkowski "(u+vθ)/w" lattice smoothness, Legendre/code-pattern sets, quadratic-progression images, halving/isogeny charts, y-chart unions, reductions of small-height points of Ẽ(Q), E8-root sections of rational elliptic surfaces through E) was priced and reduces to one of two closed cases:

1. **Neutrality lemma (B-enlargement).** If the smooth set is a union of m charts each costing one extra group operation per probe, cost per relation scales as m·c_probe/(m·B/p) and relations needed as mB: identical to the closed B sweep. Only a chart whose evaluation is strictly cheaper than a group operation escapes (Lead 1 escapes via word-packing in Z/p²; the y-chart, halving chart, κ-chart escape but create new unknowns — same as raising B).
2. **Box-root problem.** Any algebraic smooth set with a sub-|S| probe reduces to finding points of the genus-1 curve S_3(x_1, x_2, x_R) = 0 in a structured box, i.e. the closed Coppersmith/Jochemsz-May family; rational-surface sections give only tautological intra-fiber relations.

Specifically, Shioda–Mordell–Weil specialization yields relations S_i + S_j = S_k that carry no information about E (per-fiber unknowns absorb them), and reductions of Ẽ(Q)_{ĥ≤H} give a known-log set with random x-coordinates, whose optimal use is exactly √p (MITM). A relation source with α < 1/2 over a prime field would require an algebraic smooth set S ⊂ E(F_p) with |S| ≈ p^{1/2+ε} and a probe for "R ∈ S + S" costing p^{o(1)} — I have no candidate not already closed, and I will not price one I cannot state.

**Experiment.** Enumerate x in [0, 2^20), keep the ~2^19 x with f(x) a square (2^20 Tonelli-Shanks, ~0.5 s), take both points (N ~ 2^20 points). For each P compute the Hensel lift P~_0 = (x, y + p*((f(x)-y^2)/p)/(2y) mod p), s(P) = [e]P~_0 (reuse Lead 1 code, ~90 ops mod p^2 each, ~2^20 * 5 us = 5 s), and kappa(P) = t(P~_0 - s(P))/p in F_p via the formal parameter t = -x/y of the formal-group difference. Then compute S(a) = sum_P e(a kappa(P)/p) directly for a = 1..2^16 (2^36 complex mult-adds, ~5 min with AVX2; float32 is sufficient). Control: the same statistic for 2^20 uniformly random residues (expected max |S|/sqrt(N) ~ 4.7 at 2^16 frequencies). Also verify the cocycle identity kappa(P+Q) = kappa(P) + kappa(Q) - c(P,Q) on 10^4 pairs with c computed as the formal-group discrepancy of P~_0 + Q~_0 and (P+Q)~_0. Log max_a |S(a)|/sqrt(N), argmax a, histogram of |S(a)|/sqrt(N), and the implied steering gain g = 1 + 2 max|S|/N. Budget: 20 min.

**Measurable gates.**
- max_a |S(a)|/sqrt(N) >= 8 over a = 1..2^16 (vs control max ~ 4.7, Rayleigh tail): structural anomaly worth a theorem
- operational relevance requires max|S| >= 0.1 N (g >= 1.2); exponent-level requires max|S| >= N^(1-eps) for a polynomially large family of a
- cocycle identity holds on all 10^4 pairs (sanity)

**Kill.** max_a |S(a)|/sqrt(N) <= 4 (or <= 1.5 x the random control's max): kappa is equidistributed on x-intervals at the square-root level, steering gain g <= 1.003, lead closed. Note even the lead's own gate of 8 gives g = 1 + 16/sqrt(2^20) = 1.016, a 1.6% constant factor on the relation stage, below the measurement noise of the 170 ms baseline.

**What a proof will require.** Statement needed for the negative: for every a != 0, sum_{x(P) in I} e(a kappa(P)/p) << sqrt(|I|) p^eps. Obligations: (O1) express kappa as an F_p-polynomial in (x,y): it is a second Witt-vector component of the mod-p^2 group law, a polynomial of degree ~p, so Weil/Bombieri/Deligne bounds are vacuous; (O2) an elliptic analogue of the Fermat-quotient equidistribution results (Heath-Brown; Ostafe-Shparlinski) which only reach intervals of length >= p^(1/2+eps), far above B = p^0.35. Statement needed for the positive: existence of a with |S(a)| >= p^(-1/4) N, which no known structure supports (kappa = psi(P~_0) for a homomorphism psi: E~(Z/p^2) -> F_p composed with a non-homomorphic section; the composite is a Witt-type carry function). Hardest: O2 at short intervals; no tool carries it.

**Proof status.** heuristic-plus-experiment-only

---

## Heegner-point known-log reservoir on the rational model

**Disposition:** KILLED batch 1 (E5): E/Q rank 0, trivial torsion; rational known-log reservoir empty.

*id:* `w3-imaginary-quadratic-ii-1` · *angle:* `w3-imaginary-quadratic-ii` · *from:* mythos-5-1 (wave wave3) · *judge:* 5/5-ish (novelty 3, crazy 1, same_old 0, solid 1)

(a) The benchmark curve is y² = x³−3x+21 over Q, Δ = −2⁴·3³·19·23, conductor N = 2ᵃ·3·19·23. For imaginary quadratic K′ satisfying the Heegner hypothesis for N with p split, the Heegner point y_{K′} ∈ E(K′) has ĥ(y_{K′}) = c·L′(E/K′,1)/√|D′| (Gross–Zagier); if rank E(Q) = 1 with generator g, y_{K′} = ±m_{K′}g + T with m_{K′}² read off the L-value. Reducing mod p gives points m_{K′}·ḡ with known log — a reservoir indexed by discriminants. Replaces: the factor base.

(b) One-off: rank + generator (mwrank) ≈ 10⁹ ns. Per entry: modular parametrization at τ_{D′} with ~N·prec q-terms ≈ 10⁵–10⁶ ns. Online: n/R probes × 2.2 µs. At R = 4.6·10⁴ it has MITM shape with setup ≈ 10³× costlier. Constant-factor, negative sign, unless reservoir membership has an algebraic predicate (none known).

(c) Sage/PARI: conductor, rank, g; 32 Heegner discriminants |D′| < 10⁴, reduce, verify ±m·ḡ + T̄; record ns/entry. Gate: rank = 1 AND cost/entry ≤ 2.2 µs.

(d) Rank 0 (torsion reservoir), rank ≥ 2 (m undetermined), or cost/entry > 2.2 µs: the reservoir is a subset of {m·ḡ}, already priced at one op per entry by generic MITM.

**Experiment.** Sage/PARI (≤1 h): minimal model, conductor N (Tate at 2), rank via mwrank with 2-descent certificate, generator g, torsion. Enumerate fundamental D′<0, |D′|<10^4, all primes of N split, (D′/p)=1; for 32 of them compute E.heegner_point(D′) at ≥60 digits, recognize ±m·g+T, reduce mod p, verify log=±m·log ḡ. Log ns/entry and indices m.

**Measurable gates.**
- rank E(Q)=1 with certified generator g
- ≥30/32 Heegner points recognized as ±m·g+T with m² matching the Gross–Zagier prediction L′(E/K′,1)√|D′|/ĥ(g) up to Manin/Tamagawa constants
- wall-clock per reservoir entry ≤2.2 µs, i.e. at most one generic group operation

**Kill.** rank 0 (torsion reservoir), rank ≥2 (m undetermined per D′), or ns/entry >2.2·10^3 — expected, since a modular parametrization at height N costs ≥10^5 ns. Then the reservoir is a sparse subset of {m·ḡ} priced ≥1 op/entry, no better than generic MITM. Close.

**What a proof will require.** Needed statement: a predicate deciding Q∈{m_{D′}ḡ} costing o(1) group op per excluded D′. Obligations: (i) rank 1 and Heegner-index formula — Gross–Zagier/Kolyvagin, theorems; (ii) m_{D′} from L′-values — Waldspurger, provable-with-effort; (iii) the membership predicate — m_{D′} are coefficients of a half-integral-weight form with no group-structure predicate. (iii) hardest, likely false.

**Proof status.** heuristic-plus-experiment-only

---

## Additive Z/n subquotient of Cl(Z + n²O) as transfer target

**Disposition:** KILLED batch 1 (E2): Cl(Z+n^2 O) = 23192*(n-1); the Z/n subquotient is absent.

*id:* `w3-imaginary-quadratic-ii-3` · *angle:* `w3-imaginary-quadratic-ii` · *from:* mythos-5-1 (wave wave3) · *judge:* 5/5-ish (novelty 3, crazy 1, same_old 0, solid 1)

(a) For O_{n²} = Z + n²O, 1 → (O/n²)*/((Z/n²)*·O*) → Cl(O_{n²}) → Cl(O) → 1, and (1+nO)/(1+n²O) mod (1+nZ)/(1+n²Z) ≅ (O/n)/(Z/n) ≅ Z/n since (n) = (π−1)(π̄−1). E(F_p) = E[π−1] ≅ O/(π−1) ≅ Z/n. Lead: a natural O-equivariant map E(F_p) → Cl(O_{n²}) (point ↦ ideal class) landing in this subquotient, where the log is explicit; the ambient class group (≈ 6·10⁴·n·(n−1) ≈ 10²³) has L(1/2) DLP. Replaces: the whole group representation.

(b) If the map existed: one ideal reduction of norm ~n² ≈ 10⁴ ns per point, exponent-level (polynomial). Obstruction: Hom_O(O/(π−1), O/(π−1)) = O/(π−1); every O-hom is a scalar, so its value is a scalar multiple of the log.

(c) PARI quadclassunit for h(O_K), confirm the exact sequence numerically for the prime n (half day); write out the rigidity lemma; enumerate candidate correspondences (kernel ↔ ideal: ideals of norm n are only (π−1),(π̄−1), E(F_p) has no proper subgroups). Gate: a computable correspondence not factoring through O-scalars.

(d) Rigidity lemma holds ⇒ closed by theorem.

**Experiment.** In PARI: t=p+1-#E, D=t^2-4p, O=End(E); quadclassunit on D, then on D*f^2 for small split f and f=n, checking h(O_f)=h(O)*f*prod(1-(D/l)/l)/[O*:O_f*] and the Z/n subquotient order. Enumerate Hom_O(O/(pi-1),(O/n)/(Z/n)) explicitly as a Z/n-module; log class numbers, Hom generators, timings. Budget: half day.

**Measurable gates.**
- Class-number formula and exact sequence confirmed for f in {small split primes, n}: counts match exactly
- Hom_O computed with #Hom = n and a single generator (scalar structure confirmed)
- At least one explicit candidate map P->ideal class evaluated in <10^4 ns and shown non-O-equivariant or non-computable without log

**Kill.** Rigidity verified numerically and algebraically: every O-equivariant map E(F_p)->Z/n subquotient is c*log for c in Z/n (#Hom = n, cyclic), so evaluating it costs a DLP; no candidate correspondence survives enumeration. Closed by theorem.

**What a proof will require.** Statement: Hom_O(O/(pi-1), M) is cyclic of order dividing n for M=(O/n)/(Z/n), hence any O-equivariant map is a scalar multiple of log. Obligations: (i) E(F_p)~O/(pi-1) as O-modules (Lenstra 1996); (ii) elementary Hom computation over O/n; (iii) show any natural, Frobenius-compatible map is O-equivariant (hardest, but standard functoriality).

**Proof status.** provable-now

---

## Cl(O)-Fourier correlation of the torsor orbit of a point

*id:* `w3-imaginary-quadratic-ii-4` · *angle:* `w3-imaginary-quadratic-ii` · *from:* mythos-5-1 (wave wave3) · *judge:* 5/5-ish (novelty 3, crazy 1, same_old 0, solid 1)

(a) For P ∈ E(F_p) the orbit a ↦ x(φ_a(P)) is a function F_P on Cl(O) (abelian, FFT-able). Scalars commute with isogenies, so F_{kP}(a) = x(k·φ_a(P)): the pair (F_P, F_{kP}) is the same DLP replicated over ≈ 6·10⁴ coordinate systems. Lead: a Cl(O)-Fourier statistic ⟨F̂_P, F̂_{kP}⟩ with k-dependence. Replaces: the relation walk (torsor walk instead of ρ-walk).

(b) Per point h isogeny evaluations ≈ 6·10⁴·20 µs ≈ 1.2 s — exceeds the 111 ms frontier by 10×; any subgroup subset of size 2¹⁰ costs ≈ 20 ms/point. Exponent-level only if the statistic has non-generic advantage; otherwise it is a generic walk with a worse constant.

(c) Subgroup ⟨[l₇]⟩ ⊂ Cl(O) of size ≤ 2¹⁰; for 64 known (P, kP) pairs compute both orbits, FFT, test whether correlation separates the true k from 63 wrong k′. Gate: > 3σ advantage over 64 trials.

(d) No advantage: by Weil-bound equidistribution of x on each E_a the orbit coordinates are fresh encodings, and the generic Ω(√n) bound applies — closed.

**Experiment.** Take smallest split prime l with [l] of order <=2^10 in Cl(O) (PARI quadclassunit/qfbpowraw), precompute the l-isogeny chain via modular polynomials. For 64 random (P,kP) with known k, compute F_P, F_{kP} over H=<[l]>, FFT, statistic S(k')=<F̂_{k'P},F̂_{kP}> for true k and 63 random wrong k'. Log orbits, coefficients, ranks, wall-clock. Budget: ~2 hours.

**Measurable gates.**
- True k ranks first among 64 candidates in >=20 of 64 trials (binomial p<10^-3, >3σ above 1/64 chance)
- Mean rank of true k < 25 (uniform expectation 32.5, σ~2.3)
- Per-point orbit cost <=20 ms and any statistic computable without enumerating candidate k' orbits

**Kill.** Mean rank of true k within 2σ of 32.5 (i.e. in [27.9,37.1]) and first-place count <=4/64; or separation exists only by computing F_{k'P} per candidate, making cost >= sqrt(n)*20 µs, i.e. a generic walk with worse constant.

**What a proof will require.** Statement: for a in H, (x(phi_a(P)))_a and (x(phi_a(kP)))_a have Fourier cross-correlation statistically independent of k, deviation O(|H|^{-1/2}). Obligations: (i) Weil/Bombieri character-sum bound for x on each E_a (standard); (ii) joint equidistribution across non-isomorphic isogenous curves (hardest, needs cross-curve exponential-sum independence); (iii) reduction to generic-group lower bound.

**Proof status.** heuristic-plus-experiment-only

---

## Eichler–Shimura level search with the j-trace relation

*id:* `rad-modular-cover-transfer-rad-m51-1` · *angle:* `rad-modular-cover-transfer-rad-m51` · *from:* mythos-5-1 (wave wave2) · *judge:* 4/5-ish (novelty 2, crazy 1, same_old 0, solid 1)

(a) E/F_p is an isogeny factor of J_0(N)⊗F_p iff a rational weight-2 newform of level N (p∤N) has a_p = t = p+1−n = −3989. For the modular parametrization φ: X_0(N)→E (reduced mod p) and the forgetful map j: X_0(N)→X(1)=P^1, the pushforward of a fiber is constant because Pic^0(P^1)=0: Σ_{x∈j^{-1}(c)} φ(x) = K_φ for every c∈F_p, after replacing Galois-conjugate orbits by traces. This is an (N+1)-term relation source indexed by moduli data (E_c, cyclic C), not by x-smoothness — a candidate "coordinate-to-witness source outside 2ST". (Shimura-curve/Jacquet–Langlands variants are the same mechanism with worse models.)

(b) Per relation: (N+1) evaluations of φ, each ≥ deg φ ≳ N^{7/6} field multiplications (Watkins bound), on a model of genus ≈N/12. Sato–Tate density at a_p/2√p = −0.043 gives P(a_p=−3989) ≈ 0.636/92682 ≈ 6.9·10^{-6} per isogeny class; expected minimal level is N ≈ 10^5 (≈15 hits among the 2.16·10^6 LMFDB classes to 5·10^5), so one relation costs ≳10^5·10^6 = 10^{11} mults ≈ 100 s versus 65 µs per pair-walk relation, with summands outside any chosen base. Exponent-level in N, no constant-factor path.

(c) Download Cremona/LMFDB classes to 5·10^5; pari `ellap` at p for each (≈0.5 ms → ≈20 min); record every class with good reduction and a_p = −3989, with its minimal N. Gate: a hit with N ≤ 300 (genus ≤ 25, model writable, φ-evaluation ≤ 10^6 mults/relation). Expected hits at N ≤ 300: ≈0.01.

(d) Kill if no hit with N ≤ 300, or if the hit's relation cost (N+1)·deg φ exceeds 10^6 mults.

**Experiment.** (1) Download Cremona/LMFDB elliptic curve isogeny classes with conductor N <= 5e5 (~2.16e6 classes, one representative each); (2) for each class with p = 2^31-1 not dividing N, compute a_p with pari ellap at p (~0.5 ms each, ~20-40 min single core); log every class with a_p = -3989, its minimal conductor N, and the j-invariant mod p; (3) as an independent sanity check of the mechanism, take a known small-level curve (e.g. 11a1, N = 11, X_0(11) is itself elliptic) reduced mod a small prime q, enumerate j^{-1}(c) on X_0(11)(F_q-bar) for 100 values of c via Phi_11(c,Y), push forward through phi (here the identity on the genus-1 model) with Galois traces, and verify the sum is constant K_phi for all c; (4) for any hit with N <= 300, estimate deg phi from LMFDB modular degree and record genus of X_0(N). Budget: 1-2 h total.

**Measurable gates.**
- at least one class with good reduction at p, a_p = -3989, and minimal level N <= 300 (expected count ~0.01)
- for that hit, (N+1) x deg phi <= 10^6 field multiplications per relation (modular degree from LMFDB)
- sanity check at N = 11: pushforward sum constant over 100/100 fibers (validates the Pic^0(P^1) = 0 relation mechanism)
- hit count at N <= 5e5 consistent with Sato-Tate prediction 6.9e-6 x 2.16e6 ~ 15 (sanity of the density model, within factor 3)

**Kill.** No class with a_p = -3989 and good reduction at N <= 300 (expected), or the minimal hit has (N+1) x deg phi > 10^6 multiplications per relation. Note: by Watkins deg phi >= c N^{7/6}, so (N+1) deg phi > 10^6 already for N > ~120 even at the lower bound; a hit with 120 < N <= 300 is also killed by the cost gate.

**What a proof will require.** Statement to move forward: (A) there exists a rational newform of level N <= 300 with a_p = -3989 at p = 2^31-1 whose associated curve is F_p-isogenous to E; (B) for the modular parametrization phi: X_0(N) -> E mod p and j: X_0(N) -> P^1, sum over x in j^{-1}(c) of phi(x) = K_phi independent of c, so each c yields a relation among N+1 points indexed by (E_c, cyclic C); (C) a relation costs <= 10^6 mults. (B) is provable-now: j^*(c) - j^*(c') is principal on X_0(N) because Pic^0(P^1) = 0, and phi_* of a principal divisor is zero in Pic^0(E) = E, hence phi_*(j^*(c)) is constant; Galois descent via traces gives F_p-rational statements. Obligations: (B1) pushforward on Pic and compatibility with Abel-Jacobi (standard); (B2) reduction mod p of phi and good reduction of X_0(N) at p (Igusa, p not dividing N); (B3) Watkins lower bound deg phi >> N^{7/6} (proven by Watkins) giving the cost floor; (A) is an existence question with no tool: a_p is determined by the isogeny class, the Sato-Tate heuristic gives probability ~7e-6 per class and ~0.01 for N <= 300; it cannot be proven, only searched. Hardest: (A) - essentially a random event; and even if it occurred, (B3) shows the per-relation cost is >= 10^5 x deg phi >= 10^11 mults at the expected N ~ 10^5, so the route is exponent-level negative in N.

**Proof status.** heuristic-plus-experiment-only

---

## Hecke-eigen rows through the modular parametrization φ: X_0(N) → E

*id:* `rad-modular-cover-transfer-rad-m52-1` · *angle:* `rad-modular-cover-transfer-rad-m52` · *from:* mythos-5-2 (wave wave2) · *judge:* 4/5-ish (novelty 3, crazy 1, same_old 0, solid 0)

(a) E/Q (Δ = −2⁴·3³·19·23, additive at 2 and 3, multiplicative at 19, 23) has a modular parametrization φ: X_0(N) → E, reducing mod p. For ℓ ∤ pN the identity φ_*T_ℓ = a_ℓ φ_* on J_0(N) gives, for every x = (E′,C) ∈ X_0(N)(F_p) with its ℓ+1 ℓ-isogenous level-N structures y_i, the row Σ_i φ(y_i) = a_ℓ φ(x) — a linear relation produced without any membership probe. It would replace the relation walk; the factor base becomes the φ-image of one ℓ-volcano component of X_0(N)(F_p) (size ≈ h(End E)·deg-of-level-structure fibre), on which the square system (a_ℓ I − A_ℓ)L = 0 is forced once a_ℓ is not an eigenvalue of the adjacency A_ℓ mod n. The group actually indexed is J_0(N)(F_p), |J_0(N)(F_p)| ≈ p^g.

(b) Price: N ≥ 2²·3²·437 = 15,732, so g = g(X_0(N)) ≈ Nψ(N)/(12N) ≳ 2,800. Evaluating φ over F_p means forming (x)−(∞) in J_0(N)(F_p) on a genus-g model and projecting to the a_ℓ-eigenline: ≥ g^{2.4} ≈ 2×10⁸ field ops ≈ 1 s per point; the rational-function alternative costs m_E (modular degree) multiplications per point. Row cost ≥ (ℓ+2) s vs the incumbent 855 trials × ≈35 ns ≈ 30 µs per hit. Exponent-level in form (rows without probes), but the per-row constant is ≥10⁴× the budget, and descent into the volcano base is unchanged (still the 67 ms stage). Stage rows: build/relations → 0 probes, V evaluations at ≥1 s; descent unchanged.

(c) PARI, <10 min: `ellglobalred` (exact N, f₂, f₃), genus formula, `ellmoddegree` (m_E), `ellap` for ℓ = 5, 7, 11; `qfbclassno` of disc(End E) for the component size V. Gate: m_E·5 ns·(ℓ+2) ≤ 30 µs (i.e. m_E ≤ 850) *and* g ≤ 12 (any genus admitting a sub-µs Jacobian op) *and* V ≤ 2·1536.

(d) Kill: m_E > 850 or g > 12 (expected: g ≈ 2,800, m_E ≳ 10⁵). Closed as priced, not as unexplored.

**Experiment.** PARI/GP, < 10 min: E = ellinit([0,0,0,-3,21]); ellglobalred to get the exact conductor N and Kodaira data (f_2, f_3, and multiplicative at 19, 23); genus of X_0(N) by the formula g = 1 + mu/12 - nu_2/4 - nu_3/3 - nu_inf/2 (mu = N prod(1+1/l)); ellmoddegree(E) for m_E (if it exceeds 30 min at this N, bound it below via the known inequality m_E >= N^{7/6 - eps} / c, record the lower bound); ellap(E, l) for l = 5, 7, 11 and check a_l mod n is not an eigenvalue of the l-isogeny adjacency operator on the relevant volcano component (compute the component of the isogeny class of E over F_p containing E: orders between Z[pi] and O_K, sizes h(O') via qfbclassno, times the number of F_p-rational level-N structures on each, giving V). Log: N, g, m_E (or its lower bound), a_5, a_7, a_11, V, and the implied cost per row = max(m_E * 5 ns, g^2.4 * 5 ns) * (l + 2).

**Measurable gates.**
- m_E <= 850 (so a rational-function evaluation of phi at 5 ns/mult over l + 2 = 7 points fits the 30 us per-hit budget)
- g <= 12 (any genus admitting a sub-microsecond Jacobian operation over F_p)
- V <= 2 * 1536 = 3072 (factor base size comparable to the incumbent)
- a_l mod n not an eigenvalue of A_l for l in {5, 7, 11} (system is square and forced)

**Kill.** m_E > 850 or g > 12; expected N >= 2^2 * 3^2 * 437 = 15,732, g ~ 2,000-3,000, m_E >= 10^5, i.e. per-row cost >= 10^4 times the 30 us budget. Closed as priced.

**What a proof will require.** Theorem to prove (positive identity, for the record): for l not dividing pN and any non-cuspidal x = (E', C) in X_0(N)(F_p) with the l + 1 l-isogenous level structures y_i, sum_i phi(y_i) = a_l phi(x) in E(F_p), and the resulting linear system over the volcano component V is of full rank when a_l mod n is not an eigenvalue of the adjacency operator A_l. Theorem to prove (cost, what blocks progress): any F_p-rational evaluation of phi on X_0(N)(F_p) requires either arithmetic in a genus-g Jacobian or evaluation of a rational map of degree m_E, with g and m_E as computed. Obligations: (1) Hecke equivariance phi_* T_l = a_l phi_* on J_0(N) and its reduction mod p (Eichler-Shimura, Mazur-Ribet; proven). (2) Rank of (a_l I - A_l) mod n (finite computation on V). (3) Genus formula for X_0(N) (Shimura; proven). (4) Lower bound on the cost of evaluating phi: this is an algebraic-complexity lower bound and is NOT provable with current tools; only the absence of any known sub-m_E method (no q-expansion over F_p, no small model) can be stated. Hardest: obligation (4); to move forward one would need an explicit model of phi mod p of complexity far below m_E, which the modular degree makes implausible.

**Proof status.** heuristic-plus-experiment-only

---

## Jacquet–Langlands/Shimura-curve parametrization with quaternionic Hecke orbits

*id:* `rad-modular-cover-transfer-rad-m52-2` · *angle:* `rad-modular-cover-transfer-rad-m52` · *from:* mythos-5-2 (wave wave2) · *judge:* 4/5-ish (novelty 2, crazy 1, same_old 0, solid 1)

(a) E is multiplicative at 19 and 23, so with D = 437 (indefinite B_D) there is X^D_0(M) → E, M = N/437 ≥ 36, cusp-free (no torsion correction in the Hecke row). CM points of X^D_0(M) are optimal embeddings O_c ↪ Eichler order O(D,M); the T_ℓ-orbit of the point attached to End(E) = O_c is computable purely by ideal arithmetic in O(D,M) (Brandt-type), i.e. the *orbit structure* of lead 1's base needs no curve model. The rows are the same Hecke rows; the group indexed is J(X^D_0(M))(F_p), order ≈ p^{g_D}.

(b) g_D ≈ φ(D)ψ(M)/12 = 396·ψ(M)/12 ≥ 396·72/12 = 2,376. Orbit computation: ~ℓ·h(O_c) quaternion ideal ops ≈ µs each — cheap — but the map to E(F_p) still requires a Jacobian evaluation at ≥ g_D^{2.4} ≈ 10⁸ ops ≈ 1 s per point (no q-expansion, no p-adic uniformization since p ∤ D). Constant-factor catastrophe of the same order as lead 1.

(c) PARI `alginit` for B_437, construct O(D,M), enumerate optimal embeddings of O_c, compute one T_5-orbit and its size V_D (≤ 2 h); compute g_D exactly. Measurement: V_D and g_D. Gate: g_D ≤ 12 and V_D ≤ 3,072.

(d) Kill: g_D > 12 (expected ≈ 2,400). The quaternionic bookkeeping survives only as a labelling of a base that cannot be evaluated.

**Experiment.** PARI/GP, <= 2 h: (1) construct B_437 via alginit(nfinit(y), [a, b]) with Hilbert symbols chosen so that the ramification set is exactly {19, 23} (verify with algramifiedplaces); (2) take a maximal order and build an Eichler order O(437, M) of level M = N/437 (N from ellglobalred of the previous lead) as the intersection of two maximal orders at the primes dividing M, or via a local basis change; (3) compute g_D exactly by Shimizu's formula g = 1 + phi(437) psi(M)/12 - e_2/4 - e_3/3 with e_2, e_3 from the embedding numbers of Z[i], Z[omega] into O(437, M); (4) compute h(O_c) for O_c = End(E) (discriminant D = -8574022467 or its relevant order) and the optimal-embedding count of O_c into O(437, M) via Eichler's formula (h(O_c) times local factors); (5) compute one T_5-orbit of the CM point attached to O_c by ideal arithmetic (left ideals of norm 5 in O(437, M), classes modulo the embedding) and record its size V_D and the time per ideal operation. Log: N, M, g_D, e_2, e_3, embedding count, V_D, us per ideal op.

**Measurable gates.**
- g_D <= 12
- V_D <= 3,072
- ideal-arithmetic orbit computation <= 10 us per step (bookkeeping is cheap, which is expected)
- existence of an evaluation of the Shimura-curve parametrization X^D_0(M)(F_p) -> E(F_p) costing <= 1 us per point (none known; recorded as not met unless exhibited)

**Kill.** g_D > 12; expected g_D ~ 2,300-2,400 by phi(437) psi(M)/12 = 396 psi(M)/12 >= 2,376. The quaternionic orbit labelling survives only as bookkeeping on a base whose points cannot be mapped to E(F_p) at usable cost.

**What a proof will require.** Theorem to prove (identity): with D = 437 and M = N/437, there is a nonconstant map X^D_0(M) -> E defined over Q (Jacquet-Langlands plus Ribet/Zhang) such that for l not dividing pNM the Hecke rows sum_i phi_D(y_i) = a_l phi_D(x) hold on X^D_0(M)(F_p), and CM points attached to O_c correspond to optimal embeddings O_c -> O(437, M) with T_l-orbits computable by ideal arithmetic. Theorem to prove (cost): g(X^D_0(M)) >= 2,300 and every known representation of phi_D over F_p (no cusps hence no q-expansions; Cerednik-Drinfeld uniformization unavailable since p does not divide D) requires genus-g_D Jacobian arithmetic per evaluation. Obligations: (1) Jacquet-Langlands correspondence and existence of the Shimura-curve parametrization (proven). (2) Shimizu genus formula and Eichler embedding numbers (proven, computable). (3) CM points and Hecke orbits via optimal embeddings (Eichler, Vigneras; proven). (4) A lower bound on evaluation cost of phi_D mod p: not provable; only the absence of models (no q-expansion, no p-adic uniformization at this p) can be stated. Hardest: obligation (4), identical in kind to the X_0(N) case; nothing in the quaternionic side changes the per-point evaluation cost.

**Proof status.** heuristic-plus-experiment-only

---

## Difference-Galois certificate for the stride walk (free-relation question, answered)

*id:* `rad-difference-algebra-models-rad-m52-1` · *angle:* `rad-difference-algebra-models-rad-m52` · *from:* mythos-5-2 (wave wave2) · *judge:* 4/5-ish (novelty 3, crazy 0, same_old 0, solid 1)

**(a) Mechanism.** The only walk maps that are operators on the coordinate algebra F_p[E] are algebraic self-maps P ↦ αP + T (α ∈ End(E), T ∈ E(F_p)); the hash-partitioned r-adding walk is not an endomorphism of any ring, so no difference structure attaches to it. For the stride walk τ_A: P ↦ P + A the difference field (F_p(E), τ_A) has constant field (π−1)^*F_p(E) (Lang isogeny: E/E(F_p) ≅ E via π−1), difference-Galois group E(F_p), and every τ_A-invariant evaluates to the constant x(O) on F_p-points. By one-basedness of E (Hrushovski–Pillay; ACFA modular case) every definable relation among iterates P, P+A, P+2A, … is a Boolean combination of cosets, i.e. the group-law correspondences already known by construction. Consequence: no "relation without probes" exists; the angle's central hope is a theorem, not an experiment.

**(b) Cost.** Zero take on the ledger (relation walk 72,704 trials ≈ 5.2 ms stays; pair-graph build 41–46 ms and descent 67–69 ms untouched). Constant-factor class: none; exponent-level: none. Value is closure only.

**(c) Experiment (≈ 10 min).** Sample 400 random P ∈ E(F_p); for k ∈ {1,2,3,5,8,13,21,32} form the 400×25 matrix of monomials x(P)^i·x(P+kA)^j, 0 ≤ i,j ≤ 4, and compute its nullity over F_p. The translation correspondence is an irreducible bidegree-(2,2) curve ≅ E, so the ideal in the ≤(4,4) box is exactly the 9-dimensional span of its multiples. Gate: nullity = 9 for every k. Repeat with triples (x(P), x(P+kA), x(P+ℓA)) in the ≤(2,2,2) box: nullity must equal the dimension predicted by the two pairwise correspondences (compute by eliminating the common point). Also verify x((π−1)P) = x(O) identically on 10⁴ F_p-points (trivial, but it is the stated degeneracy).

**(d) Kill.** Any k or triple with nullity above prediction reopens the angle as a structured source; nullity exactly as predicted closes it. Expected outcome: closed.

**Experiment.** Fix A as a random point of E(F_p) (log its scalar) and sample 400 random P. For each k in {1,2,3,5,8,13,21,32}: build the 400 x 25 matrix with entries x(P)^i x(P+kA)^j, 0 <= i,j <= 4, and compute its rank over F_p by Gaussian elimination at 100, 200 and 400 samples; prediction: rank 16 = h^0(E, O(4,4)|_C) (degree-16 bundle on the genus-1 correspondence curve C_k), nullity 9. For the 8 index pairs (k,l) in {(1,2),(1,3),(2,5),(3,8),(5,13),(8,21),(13,32),(1,32)}: build the 400 x 27 matrix of x(P)^i x(P+kA)^j x(P+lA)^m, 0 <= i,j,m <= 2; prediction: rank 12 (degree-12 bundle O(2,2,2) on E), nullity 15, valid since kA, lA, (k-l)A are never 2-torsion (n odd). Also run the same 400 x 25 matrix on 400 consecutive pairs (P, next(P)) of the hash-partitioned r-adding walk (prediction: rank 25, nullity 0), and assert (pi - 1)P = O (x-coordinates rational) on 10^4 random points as the stated Lang-pullback degeneracy. Log all ranks. Runtime ~10 min.

**Measurable gates.**
- pair nullity = 9 for all 8 values of k at 400 samples, unchanged from 200 samples
- triple nullity = 15 for all 8 index pairs
- r-adding walk nullity = 0
- (pi - 1)P = O on all 10^4 points

**Kill.** Any k with pair nullity > 9, any (k,l) with triple nullity > 15, or r-adding nullity > 0 at 400 samples with rank already stable at 200: this reopens the angle as a structured source and the extra null vector must be extracted as an explicit polynomial and priced. Nullities exactly as predicted close the angle (expected outcome).

**What a proof will require.** Theorem: for E/F_p with #E(F_p) = n prime (hence odd) and kA not in E[2], the Zariski closure of {(x(P), x(P+kA)) : P in E(F_p)} in P^1 x P^1 is the irreducible bidegree-(2,2) curve C_k, birational to E, and the ideal of C_k in bidegree (a,b), a,b >= 1, has codimension 2a + 2b; likewise the closure of {(x(P), x(P+kA), x(P+lA))} in (P^1)^3 has ideal of codimension 2a + 2b + 2c in multidegree (a,b,c). Consequently every polynomial relation among iterates of the stride walk is generated by the translation correspondences. Obligations: (1) the map E -> C_k, P -> (x(P), x(P+kA)), is generically injective: a fiber identifies P with -P only if x(-P+kA) = x(P+kA), i.e. 2P = -kA or 2kA = O, finitely many P; so C_k is irreducible of bidegree (2,2) and geometric genus 1; (2) Riemann-Roch on E for the restriction of O(a,b) (degree 2a + 2b >= 1) gives h^0 = 2a + 2b and the ideal dimension (a+1)(b+1) - 2a - 2b; (3) 400 sample points impose independent conditions on H^0 because only 16 (resp. 12) generic points are needed and n = 2.1e9 points are available (no Lang-Weil needed). Tools: Riemann-Roch on genus-1 curves, elementary linear algebra. The model-theoretic layer (one-basedness, difference Galois group E(F_p), Lang isogeny) adds no content at k = 1 because F_p is finite and Frobenius is the identity on all rational data; the honest theorem is the classical algebraic one above. Hardest obligation: none mathematically; the claim 'no relation without probes' as a statement about algorithms is not theorem-shaped (it concerns a model of computation, not a variety) and should be recorded as a scope note.

**Proof status.** provable-now

---

## Hecke-expander multi-view walk on the ordinary isogeny class

*id:* `w3-rh-ii-3` · *angle:* `w3-rh-ii` · *from:* mythos-5-2 (wave wave3) · *judge:* 4/5-ish (novelty 2, crazy 1, same_old 0, solid 1)

(a) $t=-3989$, $\mathrm{disc}\,\mathbb Z[\pi]=t^2-4p=-8574022467$, $h\approx3\cdot10^4$. Under GRH for Hecke L-functions of $K=\mathbb Q(\pi)$ the horizontal $\ell$-isogeny graphs ($\ell$ split, $\ell\le 7$) are expanders with nontrivial eigenvalues $\le2\sqrt\ell/(\ell+1)+o(1)$ and Bach's primes $\le12\log^2|D|\approx6200$ generate $\mathrm{Cl}$. Push each target $T$ along a non-backtracking chain of $k=12$ small isogenies to $h'$ curves $E_i$, each with its own interval base $F_i$ and $F_i{+}F_i$ hash; a 3-term relation on any view pulls back via the known chain degree $\prod\ell_i$, inverted mod $n$. Replaces: the single-curve relation walk.

(b) Vélu 3-isogeny evaluation ≈ 40 mults ≈ 200 ns; chain 2.4 μs; probe 31 μs per view; expected cost to first 3-term hit $\approx 33\,\mu s/0.245\approx135\,\mu s$ if views are independent, versus the pipeline's charged 4-term fallback cost $R$ per target. Setup: $h'=8$ curves × 0.1 s. Constant-factor.

(c) Build 8 curves via Vélu chains; for 10⁴ targets measure 3-term coverage over views, pairwise correlation of hit indicators, and pull-back cost. Gate: coverage ≥80% at 8 views (independence), and $135\,\mu s<R$.

(d) Kill if hit indicators across views correlate ≥0.2 (chain too short to mix; GRH expansion not realized at $k=12$) or $R<135\,\mu s$.

**Experiment.** Build 8 curves via non-backtracking Velu chains of 12 split-ell isogenies (ell in {3,5,7}); build interval base F_i and F_i+F_i hash per curve. For 10^4 targets log per-view 3-term hit bit, pairwise Pearson correlation, chain+probe ns, pull-back correctness (verify log mod n), and measured pipeline fallback cost R. Budget 2 h.

**Measurable gates.**
- 3-term coverage over 8 views >= 80% (independent prediction 1-(0.755)^8 = 89%)
- all 28 pairwise hit correlations < 0.1
- mean cost to first hit < R with 95% CI
- pull-back log verified correct on 100% of hits

**Kill.** Any pairwise hit-indicator correlation >= 0.2, or measured R < 135 us, or coverage < 70% at 8 views.

**What a proof will require.** Statement: for chains of length k in the class-group Cayley graph, 3-term membership events on distinct views are asymptotically independent. Obligations: (i) expansion of horizontal graphs (Jao-Miller-Venkatesan under GRH) — carries mixing of curve choice; (ii) independence of x-coordinate interval membership across isogenous curves — no tool; isogenies preserve group structure so hits may correlate structurally. (ii) is hardest and likely false in general.

**Proof status.** heuristic-plus-experiment-only

---

## Talagrand-T₂ transport lower bound on relation-source alpha (exponent-level, structural; names which group representations can escape alpha = 1/2)

*id:* `w3-information-geometry-5` · *angle:* `w3-information-geometry` · *from:* mythos-5-2 (wave wave3) · *judge:* 4/5-ish (novelty 2, crazy 1, same_old 0, solid 1)

(a) For any candidate source that is a Markov chain on G with r bounded generators, the Cayley graph's log-Sobolev constant ρ gives W₂(μ_t,U)² ≤ 2 Ent(μ_t‖U)/ρ, and a Fano argument shows producing a hit into a set of density B/n requires Ent ≥ log(n/B) − o(1) per hit; combined, ops/relation ≥ (n/B)·(1−o(1)), forcing alpha ≥ 1/2 for every word-metric-local source. Hence any sub-1/2 source must be non-local in the word metric — i.e. a representation in which the base is a small-diameter ball — a sharp filter on all future leads.
(b) Pure lower bound; no charged row. Numerical row: log-Sobolev constants of r-adding walks on Z/n′ for n′ ∈ {10³,10⁴,10⁵,10⁶} via power iteration, ≈10⁸ ops ≈ 1 s each.
(c) Verify T₂ tightness: measured ops/relation vs the bound over four decades of n′. Gate: ratio within factor 3 and non-increasing with n′.
(d) Kill if slack grows with n′ (bound vacuous at p = 2³¹).

**Experiment.** For n'∈{10^3,10^4,10^5,10^6}, r∈{4,16,64} random generators: sparse power iteration for spectral gap λ (≤10^{10} ops, seconds), Diaconis–Saloff-Coste bound ρ ≥ λ(1−2/n')/log(n'−1), resulting T₂ ops/relation bound. Run the actual r-adding source from uniform starts into a hit set of density B'/n', B'=√n', 10^5 hits each. Log mean steps/hit, bound, ratio, λ versus n'.

**Measurable gates.**
- Measured steps/hit within factor 3 of the T₂ bound at every n' and the ratio non-increasing in n'
- Bound restated for the true hit set (decomposable points, density ≈ B'^m/(m!n')) still exceeds 1 op per relation
- ρ scales as a constant or log^{-1}n', not as n'^{-2/(r-1)}

**Kill.** Ratio exceeds 3 at n'=10^6 or grows across decades, or ρ ∝ n'^{-c} with c>0 (Dou–Hildebrand mixing ~n'^{2/(r−1)}): T₂ bound vacuous at p=2^31; lead yields no exponent constraint.

**What a proof will require.** Statement: any chain X_t = X_0 + w_t with X_0 uniform and start-independent steps hits a density-δ set at rate exactly δ per step — provable now by translation invariance, no LSI or Fano needed; adaptive-start sources are not covered. This gives only ops/relation ≥ 1/δ with δ = B^m/(m!n) = Θ(1), so α ≥ 1/2 does not follow; the binding term is per-test decomposition cost.

**Proof status.** provable-now

---

## Z/p²-torsion-section packed second chart

*id:* `w3-smoothness-iii-1` · *angle:* `w3-smoothness-iii` · *from:* mythos-5-1 (wave wave3) · *judge:* 4/5-ish (novelty 3, crazy 1, same_old 0, solid 0)

**(a) Mechanism.** Let Ẽ: y² = x³ − 3x + 21 over Z/p². Since gcd(n,p)=1, Ẽ(Z/p²) ≅ Z/p × Z/n and reduction restricts to a canonical isomorphism s: E(F_p) → Ẽ(Z/p²)[n], s(P) = [p·(p⁻¹ mod n)]·P̃ for any lift P̃ — no canonical lift, no Frobenius lift, no modular polynomial. Define the p-adic second digit D(P) := (x(s(P)) − x(P))/p ∈ F_p; D is not a homomorphism but s is, so along any relation walk s(W + P_j) = s(W) ⊕ s(P_j) is one group operation mod p² and yields x(W+P_j) and D(W+P_j) simultaneously. Smooth set: S = {x ∈ I} ∪ {D ∈ J}, |I| = |J| = B/2, replacing the group representation (F_p-affine → Z/p²-affine, same unknown count B).

**(b) Cost at p = 2^31.** p² = 2^62 − 2^32 + 1 is one machine word with a two-fold Mersenne-type reduction; inversion mod p² = inversion mod p + one Newton step.

| stage | count | ns each | ms |
|---|---|---|---|
| s(P_i) for base, batched 31-bit scalar mults mod p² | 1536 × ~46 adds | ≤ 80 (batched inversions) | ≤ 5.7 |
| walk/probe step mod p² | same count as now | ≈ 1.4× current ≈ 56 vs 40 | ×1.4 |
| chart test (two compares) | per step | 1 | ~0 |
| relation density | 2× | — | stage ×0.5 |

Net relation stage ×0.70 on ≈80 ms → ≈56 ms; setup +6 ms; total 111 → ≈93 ms (ratio ≈0.55). Constant-factor only; α unchanged.

**(c) First experiment (≤1 day).** (i) Verify s is a well-defined homomorphism on 10⁴ random pairs (compare s(P)+s(Q) with s(P+Q)). (ii) Microbenchmark affine add mod p² vs mod p, 10⁷ reps; record ns. (iii) On the 1024-corpus plus 10⁶ walk points, tabulate the joint histogram of (x ∈ I, D ∈ J); compute hit rates. Gate: add-ratio ≤ 1.6 AND #hits(S) ≥ 1.85 × #hits(x-chart) AND χ² of D against uniform on 64 bins has p-value > 0.01.

**(d) Kill.** Add-ratio > 1.6, or D-hits correlated with x-hits (joint hit rate < 1.85×), or linear-algebra stage grows by more than the relation-stage saving (count nonzeros per row before/after).

**Experiment.** Implement Z/p^2 arithmetic with p^2 = 2^62 - 2^32 + 1 in one 64-bit word (128-bit product, fold 2^62 -> 2^32 - 1 twice), inversion = inverse mod p + one Newton step u <- u(2 - a u) mod p^2, batched inversions of width 64 exactly as in the production walk. (i) For 10^4 random pairs (P,Q) compute lifts, s(P) = [e]P~ with e = p*(p^-1 mod n) (62-bit scalar, ~62 doublings + ~31 adds), check s(P) reduces to P, [n]s(P) = O, and s(P)+s(Q) = s(P+Q). (ii) Microbenchmark 10^7 affine adds mod p vs mod p^2 in the batched-inversion setting; log ns/add, ratio. (iii) On the 1024-target corpus plus 10^6 walk points log (x mod p, D = (x(s(P)) - x)/p); chi^2 of D on 64 and 1024 bins; joint histogram of (x in I, D in J) for |I| = |J| = 768 and the control x-chart |I| = 1536. The decisive log is hits per probe divided by number of distinct smooth elements hit (unknown count), for S versus the control at equal unknown count, plus nonzeros per relation row. Budget: 3 h single core.

**Measurable gates.**
- add ratio mod p^2 / mod p <= 1.6 (predicted 1.4-1.9)
- chi^2 p-value of D vs uniform > 0.01 on both binnings and |{P: D(P) in J}| = (n/p)|J| within 3%
- hits per probe per unknown for S >= 1.85 x that of the x-chart at equal unknown count (note: by the counting identity hits/probe = |S|/n and unknowns = |S|/2 this is predicted to fail at ratio 1.00)
- nonzeros per relation row unchanged within 5%

**Kill.** hits per probe per unknown for S within 1.10x of the x-chart at equal unknown count (the counting prediction), or add ratio > 1.6; either kills, and the first is expected: with |I| = |J| = B/2 the hit probability is B/p, identical to the x-chart with |I| = B, so the lead is a 1.4x per-step slowdown with no density gain, i.e. a B-sweep point dominated by the closed sweep.

**What a proof will require.** Positive facts: (T1) E~(Z/p^2) = Z/p x Z/n with the formal group E^(pZ/p^2) = Z/p as kernel of reduction, hence s is a well-defined homomorphic section (Silverman IV.3, VII.2; provable now). Negative theorem (the one that matters): (T2) for any sign-symmetric chart S subset of E(F_p) tested by one group operation per probe, the walk relation stage has expected cost c_probe * n/|S| per relation and needs |S|/2 + O(1) relations, so total relation cost c_probe * n/2 + O(c_probe n/|S|) is independent of S; only c_probe can change, and here c_probe grows by the add ratio. Obligations: standard coupon/Poisson analysis of hitting times (provable now). The only escape is a chart with internal algebraic structure allowing non-probe (decomposition) relations; D cannot supply it since x(s(P)) is a rational function of x(P) of degree e^2 ~ 2^124. Hardest obligation: none open; the lead closes by T2.

**Proof status.** provable-now

---

## Additive-energy / BSG certificate of the pair-key set

*id:* `math-additive-combinatorics-m51-1` · *angle:* `math-additive-combinatorics-m51` · *from:* mythos-5-1 (wave wave1) · *judge:* 3/5-ish (novelty 2, crazy 0, same_old 0, solid 1)

(a) Let S ⊂ F_p be the x-key set of the pair graph (|S| ≈ 1.155 M after same-anchor pruning) and S_log = ±(L+L) ⊂ Z/n its log image (|S_log| ≈ 2.31 M), L = ∪_a α_a·[1,32]. The additive energy E(S) = #{s₁+s₂ = s₃+s₄} measures whether any sub-table has small doubling; by Balog–Szemerédi–Gowers plus Freiman in F_p (no proper subgroups), E(S) ≥ K·|S|³/p with K ≫ 1 forces a subset S' with |S'| ≳ |S|/K^C contained in a short generalized AP — i.e. a key set admitting O(1) arithmetic membership (no hash, no 41–46 ms build) and a packing-type gain (Lead 3). E(S) ≈ |S|³/p certifies the converse: no additive structure theorem can beat the coupon model on this table. For S_log the only built-in excess is the per-anchor-pair GAP {tα_a+uα_b}, which contributes relative energy ≈ 1/1128² ≈ 10⁻⁶ — predicted invisible.

(b) Measurement only, zero speedup; constant-factor at best downstream. Rows: sample 10⁷ triples (s₁,s₂,s₃) ∈ S³, test s₁+s₂−s₃ ∈ S on the existing table: 10⁷ probes × ~70 ns ≈ 0.7 s; same in Z/n with a 256 MB bitmap of S_log. Random prediction: hit fraction = |S|/p = 5.4×10⁻⁴ (x-space), |S_log|/n = 1.08×10⁻³ (log-space), ≈5 400 / 10 800 hits, relative sd 1.4 % / 1.0 %.

(c) Local, < 10 min. Measure the ratio ρ = (hit fraction)/(|S|/p) in both spaces. Gate to keep the angle open: ρ > 1 + 5σ (≥ 1.07 in x-space). Secondary: histogram of difference multiplicities |S ∩ (S+r)| for 10⁴ random r must be Poisson(|S|²/p ≈ 622) / Poisson(2 485) in log-space.

(d) Kill: ρ ∈ [1−5σ, 1+5σ] in both spaces, and no multiplicity beyond mean + 6 sd. That closes every BSG/Freiman/small-doubling route on this base and tables Leads 2–3's ceilings at their random values.

**Experiment.** Single C/Python run, < 10 min on one core: (1) load the pruned pair-key table S (|S| = 1,155,xxx x-keys, exact count logged) and build the log image S_log = +-(L+L) mod n as a 2^31-bit bitmap (256 MB); (2) draw 10^7 uniform triples (s1,s2,s3) from S and from S_log with fixed seed, count hits h_x = #{s1+s2-s3 in S} (hash probes, ~70 ns each, ~0.7 s) and h_log = #{s1+s2-s3 in S_log} (bitmap, ~10 ns each); log h, |S|, |S_log|, rho_x = h_x/(10^7*|S|/p), rho_log = h_log/(10^7*|S_log|/n) with binomial sigma; (3) for 10^4 random r in each space compute c(r) = |S cap (S+r)| exactly (10^4 x 1.16M lookups ~ 2-3 min), log mean, sd, max, and the full histogram against Poisson(622) / Poisson(2485); (4) repeat (2)-(3) with a second seed; (5) separately compute the exact energy of the 1,128 per-anchor-pair sub-GAPs {t*alpha_a + u*alpha_b : 1<=t,u<=32} in Z/n as a control that the predicted 1e-6 relative excess is reproduced by the code. Budget: < 30 min wall, < 1 GB RAM.

**Measurable gates.**
- rho_x >= 1.07 (1 + 5 sigma at 5,400 expected hits) on both seeds
- rho_log >= 1.05 (1 + 5 sigma at 10,800 expected hits) on both seeds
- at least one r in 10^4 with c(r) >= 772 in x-space (mean + 6 sd) or >= 2,785 in log-space, with the same r reproducing on seed 2
- control: per-anchor-pair GAP energy excess computed exactly equals the analytic 1/1128^2 prediction to within 10 %

**Kill.** rho_x in [0.93, 1.07] and rho_log in [0.95, 1.05] on both seeds, and max_r c(r) <= 772 (x) / <= 2,785 (log) over 10^4 random r, and histogram chi-square vs Poisson p-value > 0.01: then E(S) = |S|^3/p (1 +- 0.07) and BSG/Freiman yield no subset of size >= |S|/K^C with K > 1.07, closing every small-doubling route on this base; Leads 2 and 3 ceilings are then tabled at their random values (max |S^(r)| ~ sqrt|S|, off-peak deficit ~ 0.1 %).

**What a proof will require.** Statement: Let L = union_{a=1..48} alpha_a*[1,32] subset Z/n with alpha_a generic, S_log = +-(L+L), S = x(S_log) subset F_p. Then E(S_log) = |S_log|^3/n * (1 + 1/1128^2 + O(1/|S_log|)) and E(S) = |S|^3/p * (1 + o(1)). Obligations: (O1) exact combinatorial energy of a union of 1,128 two-dimensional GAPs with 32x32 side in Z/n: reduces to counting 4-term relations among the alpha_a with coefficients bounded by 64, i.e. to the absence of small integer relations sum c_a alpha_a = 0 mod n with |c_a| <= 128 and support <= 8; this is a finite Diophantine check carried by LLL on the lattice of relations (provable-now, and verifiable mechanically for the given alpha_a). (O2) transfer to x-space: E(S) counts solutions of x(P1)+x(P2) = x(P3)+x(P4) with P_i in S_log; the needed cancellation is in sums sum_{P in GAP} psi(r x(P)) over GAPs of 1,024 multiples of a point, far below the sqrt(p) ~ 46,000 Polya-Vinogradov range; Kohel-Shparlinski / Banks-Friedlander-Garaev-Shparlinski bilinear bounds give error terms ~|S|^2 sqrt(p) ~ 6e16, which exceed the main term 7e14. Hardest obligation: O2; no existing tool gives E(S) = (1+o(1))|S|^3/p for sets of this size on a curve; it is an equidistribution-of-short-multiplier-sums statement beyond current character-sum technology. O1 alone yields the log-space half of the theorem and the exact 1e-6 GAP term.

**Proof status.** heuristic-plus-experiment-only

---

## Spectral (Weil-type) uniformity bound for structured probe sequences

*id:* `math-additive-combinatorics-m51-2` · *angle:* `math-additive-combinatorics-m51` · *from:* mythos-5-1 (wave wave1) · *judge:* 3/5-ish (novelty 2, crazy 0, same_old 0, solid 1)

(a) Any probe schedule whose x-values form a structured set T (AP, Bohr set, dilate) hits S with count |S||T|/p + ε, |ε| ≤ (1/p)·max_{r≠0}|Ŝ(r)|·Σ_r|T̂(r)|; for T an AP, Σ|T̂|/p ≈ log p ≈ 21. For X = x(E(F_p)) itself, Weil gives |X̂(r)| ≤ 2√p, but S is a pseudo-random subset of X with no a-priori bound, so max|Ŝ(r)| must be measured. Random-like value is ≈ √|S| ≈ 1 075; a value ≫ 10⁴ at some r would mean S correlates with an AP of difference r⁻¹, i.e. an AP-ordered probe sequence (cheap: one field addition per step, no curve arithmetic) would over-hit.

(b) Measurement only. 2¹² sampled frequencies × 1.155 M terms = 4.7×10⁹ sincos evaluations ≈ 20 ns each ≈ 95 s single core. The certificate is binding only for |T| ≳ p·max|Ŝ|·21/|S| ≈ 4×10⁷ probes — larger than one descent (≈ 930 probes/target × 1024 ≈ 10⁶), so it bounds relation-stage schedules, not per-target descent; stated honestly as a weak certificate.

(c) Compute max_{r∈sample}|Ŝ(r)| and the L⁴ mean (which must agree with Lead 1's energy via Parseval: Σ|Ŝ|⁴ = p·E(S)). Gate: max > 10·√|S| at some r, reproducible on a second random sample containing r and its small multiples.

(d) Kill: max over 2¹² frequencies < 5·√|S| and Parseval consistency with Lead 1 within 3 %. Then no AP/Bohr-structured probe order gains more than 1 + O(10⁻³) over uniform.

**Experiment.** One C program, < 5 min: (1) load S (1.155 M x-keys as uint32); (2) for a sample R of 4,096 frequencies = 2,048 uniform r in [1,p-1] plus 2,048 structured r (r = alpha_a^{-1}*d mod p for d in [1,16] and the 2^j, j<=30), evaluate S^(r) = sum_{s in S} exp(2*pi*i*r*s/p) exactly in double with Kahan summation using a 2^16-entry sincos table and r*s mod p via 64-bit multiply (4.7e9 terms, ~100 s); (3) log |S^(r)| per r, max, mean, the L4 mean p*(1/|R|)sum|S^(r)|^4 and compare with p*E(S) from Lead 1 via Parseval; (4) for the top-5 r, recompute |S^(k r)| for k = 1..8 and on a fresh 2,048-frequency sample containing them; (5) compute the implied over-hit bound for an AP probe schedule of length |T| in {10^6, 4e7}: |eps| <= (1/p)*max|S^|*21*|T|.

**Measurable gates.**
- max_{r in R} |S^(r)| >= 10*sqrt|S| = 1.07e4 at some r, with |S^(k r)| >= 5*sqrt|S| for at least 2 of k = 2..8 and reproducing on the second sample
- Parseval: sampled L4 mean agrees with p*E(S) from Lead 1 within 3 % (otherwise the spectrum code is wrong)
- implied over-hit for a |T| = 10^6 AP schedule >= 1 % of |S||T|/p

**Kill.** max_{r in R} |S^(r)| < 5*sqrt|S| = 5.4e3 over all 4,096 frequencies and Parseval consistency within 3 %: then any AP/Bohr/dilate probe order of length |T| <= 4e7 hits S within (1 + 1e-3) of uniform, and the certificate is binding for relation-stage schedules only (descent uses ~10^6 probes, where the bound is vacuous at |eps| <= 21*max|S^|*|T|/p ~ 50 hits).

**What a proof will require.** Statement: for all r != 0, |S^(r)| <= C sqrt(|S| log p) with C = O(1), where S = x(+-(L+L)). Obligations: (O1) the transfer inequality |#(S cap T) - |S||T|/p| <= (1/p) max|S^| sum|T^| and sum_r|T^(r)| <= p log p for an AP T (provable-now, standard). (O2) the spectral bound itself: S^(r) = sum over 1,128 anchor pairs of sum_{t,u<=32} psi(r x(t alpha_a P + u alpha_b P)); each inner sum has 1,024 terms, the Weil/Bombieri bound for exponential sums over E is ~2 sqrt(p) ~ 9.2e4 per sum, larger than the trivial bound 1,024, so no existing character-sum tool gives anything below the trivial |S^(r)| <= |S|. Hardest obligation: O2 is a short-sum equidistribution statement for multiples of a point in an interval of length 32, open in general (the best known results, Shparlinski-type, need interval length >> p^{1/2+eps}). The honest provable output is only O1 plus a measured constant; the lead can only be a conditional certificate.

**Proof status.** heuristic-plus-experiment-only

---

## Weil-degree obstruction for algebraic x-prefilters (sub-Bezout decomposer)

*id:* `math-character-sums-spectral-m52-4` · *angle:* `math-character-sums-spectral-m52` · *from:* mythos-5-2 (wave wave1) · *judge:* 3/5-ish (novelty 2, crazy 0, same_old 0, solid 1)

(a) Let S ⊂ F_p be any set cut out by a polynomial condition of degree d (f(x)=0, χ(f(x))=1, f(x) in a subgroup). Weil/Deligne give |\hat1_S(k)| ≤ d√p for k ≠ 0, so the correlation with X(L) = x(F+F) ⊂ F_p is ⟨1_S,1_{X(L)}⟩ ≤ |S||X(L)|/p + d·√|X(L)|·‖\hat1_{X(L)}‖_∞/√(p·|X(L)|)·… ; if X(L) is Fourier-flat (‖\hat1_{X(L)}‖_∞ ≈ C√|X(L)| log p), then any degree-d filter capturing a fraction θ of X(L) needs |S| ≥ θp − C·d√|X(L)|·log p, i.e. density ≈ θ for d ≪ √|X(L)|/C ≈ 1000. No cheap algebraic predicate can replace the table probe.

(b) Sampled spectrum: 2,000 random k plus the 2^j-structured k, each an exact sum over |X(L)| ≈ 1.16e6 terms → 2.3e9 Montgomery mults ≈ 10 s. Exponent-level as a negative certificate (it bounds every coordinate-only decomposer of degree < 10³).

(c) Measure M = max|\hat1_{X(L)}(k)| over the sample; gate: M ≤ 4√|X(L)|·√(ln 2000) ≈ 1.2e4. Then state the lemma with the measured C.

(d) If M ≥ 10⁵ at some k, X(L) has real additive structure in F_p; identify the frequency and build the implied low-degree filter — that would be a genuine coordinate-to-witness source.

**Experiment.** < 5 min, one core: X(L) = x(F + F) is the same 1.16 M-element set as Lead 1's S; reuse the Lead 2 spectrum code if available, else compute 1^_X(k) exactly for 2,000 uniform k plus the structured k = 2^j (j <= 30) and k = alpha_a^{-1} mod p, with double-precision Kahan sums (2.3e9 terms, ~10-20 s); log |1^_X(k)| per k, M = max, the mean of |1^_X|^2 (must equal |X| - |X|^2/p on average) and the L4 mean vs p*E(S) from Lead 1; then, as an honest check of the certificate's inequality, compute for d = 1 the exact correlation of X with the quadratic-residue set S_chi = {x : chi(x - c) = 1} for 20 random c (bitmap, 20 x 1.16 M probes) and compare with |S_chi||X|/p; log the empirical deviation versus the deviation the lemma would predict from M.

**Measurable gates.**
- M <= 4 sqrt|X| sqrt(ln 2000) = 1.2e4 over the sample (Fourier-flat at the random-set level)
- L2 and L4 sampled means consistent with |X| and p*E(S) from Lead 1 within 3 %
- empirical deviation of <1_{S_chi}, 1_X> from |S_chi||X|/p over 20 c is <= 3 sqrt(|X|/2) ~ 2.3e3 (random-set behaviour of a degree-1 character filter)

**Kill.** M >= 10^5 at some k reproducible on a second sample and on 2k, 3k: X(L) then has genuine additive structure at frequency k, the negative certificate is dead and the lead flips into a positive source (build the AP/Bohr filter at difference k^{-1} and measure its capture rate); secondary kill of the certificate as stated: the measured character-filter deviation exceeds what the lemma predicts from M, showing the inequality is not the right tool.

**What a proof will require.** Statement (target): for every S subset F_p cut out by a polynomial condition of degree d (zero set, chi(f(x)) = 1, or f(x) in a proper subgroup), |<1_S, 1_X> - |S||X|/p| <= c d sqrt(|X| log p), where X = x(F + F). Obligations: (O1) the Weil/Deligne bound |1^_S(k)| <= d sqrt(p) for k != 0 for such S (provable-now). (O2) the transfer: <1_S,1_X> - |S||X|/p = (1/p) sum_{k != 0} 1^_S(k) conj(1^_X(k)); bounding this by (1/p) * d sqrt(p) * sum_k |1^_X(k)| and then sum_k|1^_X(k)| <= p sqrt|X| by Cauchy-Schwarz gives error d sqrt(p |X|) ~ d * 5e7, larger than |X| itself; using the measured flatness ||1^_X||_inf <= 1.2e4 instead gives (1/p)||1^_X||_inf sum_k |1^_S(k)| <= 1.2e4 sqrt|S|, also larger than |X|. So the inequality as written does not close even for d = 1, regardless of what is measured: ||.||_inf flatness does not control the L1 norm. (O3) what would close it: the correlation counts points P in F + F with f(x(P)) = 0 (or chi(f(x(P))) = 1), i.e. a character sum over 1,128 GAPs of 1,024 multiples each; a bound of o(1,024) per GAP for sums of length 32 x 32 is the same open short-sum problem as Lead 2 O2. Hardest: O3 (open); the provable output is only the Weil bound O1 and the heuristic 'random-set' lemma conditional on an unproven L1/L-infinity flatness of 1^_X. The exponent-level negative must be stated as conditional on the measured flatness plus a random-model hypothesis for X.

**Proof status.** heuristic-plus-experiment-only

---

## Rational-curve rigidity on S_m (Kummer lift)

*id:* `math-summation-variety-geometry-m52-1` · *angle:* `math-summation-variety-geometry-m52` · *from:* mythos-5-1 (wave wave1) · *judge:* 3/5-ish (novelty 2, crazy 0, same_old 0, solid 1)

(a) S_m is birational to E^{m-1}/⟨−1⟩ via (P_1,…,P_{m-1}) ↦ (x(P_1),…,x(P_{m-1}),x(−ΣP_i)). A rational curve R ⊂ S_m lifts to a curve of geometric genus ≤ 1 in E^{m-1}; abelian varieties contain no rational curves, so the lift is a translate of a 1-dimensional abelian subvariety, i.e. R = image of P ↦ (α_1P+T_1,…) with α_i ∈ End(E). On E(F_p) every endomorphism acts as an integer (Frobenius is the identity there), so every F_p-point of every rational curve on S_m is a scalar-orbit relation. Hence "parametrizable loci with provable yield" ⊆ anchor/stride compression; no other one-parameter family exists.

(b) Zero charged rows; exponent-level closure of the parametrization half of the angle. The only priced object is the kill experiment (≈1 h CPU).

(c) Surrogate p' = 10007 on the same equation (verify nonsingular, ordinary). Solve S_3(x, R(x), R'(x)) ≡ 0 for rational R, R' of degree ≤ 2 (10 unknowns, Gröbner/Singular). Gate: the solution set is exactly the graphs x(P) ↦ x(±P+T), T ∈ E[2](F_{p'}) (count = 2·|E[2](F_{p'})| up to symmetry).

(d) Any solution not of End-graph form kills the theorem and reopens parametrized families; otherwise the family claim is closed.

**Experiment.** Surrogate primes: p' = 10007 and the first prime p'' > 10^4 for which x^3 - 3x + 21 has a root (so E[2](F_{p''}) != O; log it). In PARI verify for both: discriminant nonzero, a_{p'} != 0 mod p' (ordinary), #E, E[2] and j. Form the Semaev polynomial S_3 (bidegree (2,2,2)). Unknowns: R = (a0 + a1 x + a2 x^2)/(b0 + b1 x + b2 x^2), R' = (c0 + c1 x + c2 x^2)/(d0 + d1 x + d2 x^2); clear denominators in S_3(x, R(x), R'(x)) and set every x-coefficient to zero: <= 25 bihomogeneous equations in 12 unknowns over F_{p'}. Solve in Singular via Sage (primary decomposition of the solution scheme, projective in (a:b) and in (c:d)), tracking the degenerate loci (identically-zero denominators, S_3 vanishing identically). Predicted End-graph solutions: {R, R'} = {x(T) constant, x(P+T) as a degree-2 rational function of x(P)} for T in E[2](F_{p'}) (T = O gives {infinity, x}), plus the swap; count = 2|E[2](F_{p'})| up to swap, no positive-dimensional component. Log every component, its dimension, its parametrization degree, and whether its lift to E x E is of the form P -> (eps_1 P + T_1, eps_2 P + T_2) with eps_i in {0,+-1}. If Groebner stalls, fall back to brute force over the 10^4 + 1 candidate constants plus linear algebra in the remaining unknowns. Runtime <= 1 h for both primes.

**Measurable gates.**
- solution set exactly the End-graph list for both primes (component count 2|E[2](F_{p'})| up to swap, no positive-dimensional component)
- every solution lifts to P -> (eps_1 P + T_1, eps_2 P + T_2) with eps_i in {0,+-1}

**Kill.** A solution (R,R') with non-constant R whose lift to E x E is not of the form (+-P + T_1, +-P + T_2) kills the rigidity theorem as stated and reopens parametrized families. This is an expected possibility, not a surprise: whenever E x E over F_{p'} contains a genus-2 curve C with Jac(C) ~ E x E (Frey-Kani gluing along E[2]) on which -1 induces the hyperelliptic involution, C/iota = P^1 maps into S_3 with coordinate degree 2. Any such solution must then be priced: its F_p-points are relations among three uncontrolled points (expected base relations <= B^3/p^2 per point), so killing the theorem does not revive the angle.

**What a proof will require.** Theorem (corrected statement): every rational curve R in S_m over F_p lifts through the finite quotient E^{m-1} -> E^{m-1}/<-1> to a curve R~ with R~/<-1> = R, and either R~ is a translate of a one-dimensional abelian subvariety (then R is an End-graph P -> (alpha_i P + T_i), and on E(F_p) every alpha_i acts as an integer since the Z[pi]-module E(F_p) has pi = 1) or R~ is a hyperelliptic curve of genus g >= 2 in E^{m-1} on which -1 restricts to the hyperelliptic involution. The lead's claim that only the first case occurs is false in general: Kani's theory of (n,n)-split Jacobians and Frey-Kani gluing produce genus-2 curves in E x E for ordinary E whenever E[n] admits an anti-isometry not induced by End(E). Obligations: (1) S_m birational to E^{m-1}/<-1> (Semaev, Diem; known); (2) the lifting dichotomy via Riemann-Hurwitz for the degree-2 map R~ -> R and the absence of rational curves on abelian varieties (provable-now); (3) classification of hyperelliptic curves in E^{m-1} with involution -1: for m - 1 = 2 this is Kani's split-Jacobian theory, provable-with-effort over F_p (rationality of the gluing data must be tracked); for m - 1 >= 3 it is open; (4) ledger statement: F_p-points of a second-case curve are ~p relations among m points with no base compression, expected base relations <= B^m/p^{m-1} per curve (Lang-Weil plus a random-base model), so they leave the charged rows unchanged. Tools: Kani, Frey-Kani, Lang-Weil, Riemann-Hurwitz. Hardest obligation: (3) for m >= 4; the ledger conclusion (4) does not need it.

**Proof status.** provable-with-effort

---

## Elliptic-normal-curve incidence model of the m-sum decomposer

*id:* `math-summation-variety-geometry-m52-2` · *angle:* `math-summation-variety-geometry-m52` · *from:* mythos-5-1 (wave wave1) · *judge:* 3/5-ish (novelty 2, crazy 0, same_old 0, solid 1)

(a) Under L(mO), E embeds as a degree-m normal curve in P^{m-1} (m=3: Weierstrass cubic; m=4: quartic in P^3) and P_1+…+P_m = O ⟺ the m points lie on a hyperplane. Q = P_1+P_2+P_3 ⟺ −Q, P_1, P_2, P_3 coplanar; projecting from −Q sends the base X to B points of P^2(F_p) and the decomposition becomes "three collinear points". S_4 is the Norm of this 4×4 determinant over sign patterns, so the decomposer is exactly a 3-collinearity search, a 3SUM-type problem with no known o(B^2) algorithm over F_p.

(b) Exponent-level identification, no constant win: 3-collinear via line hashing costs B^2/2 = 1.18×10^6 Plücker lines per target ≈ 12 ms/target ≫ 67 µs/target frontier descent. Predicate row: a 3×3 determinant (≈12 mul, ~50 ns) replaces S_4 evaluation (~hundreds of mul) wherever a tableless 4-point test is evaluated.

(c) Implement the coplanarity predicate, verify it reproduces the frontier's 1024 verified witnesses (0 mismatches), and time determinant vs monomial S_4 on 10^7 random quadruples. Gate: ≥5× predicate speedup and 100% agreement.

(d) Kill if agreement < 100% (sign handling wrong) or if no charged row evaluates a 4-point predicate; the exponent statement survives regardless and names the missing capability precisely: a sub-quadratic 3-collinear detector in P^2(F_p).

**Experiment.** Embed E by L(4O) = span(1, x, y, x^2) into P^3, v(P) = (1 : x : y : x^2). Predicate D(Q; P_1,P_2,P_3) = det[v(-Q); v(P_1); v(P_2); v(P_3)] (expand along the constant column: 3 3x3 minors, ~12 mulmods). Verify: (a) D = 0 on all 1024 frontier verified witnesses Q = P_1 + P_2 + P_3 (0 mismatches); (b) D = 0 on 10^5 random true decompositions (random P_i, Q by the group law); (c) false positives on 10^7 random quadruples (expected 10^7/p ~ 0.005: D = 0 only when the fourth intersection of the plane with E is -Q); (d) sign test: on 10^5 quadruples with exactly one P_i replaced by -P_i, the sign-blind S_4(x(Q), x(P_1), x(P_2), x(P_3)) stays 0 while D != 0, and conversely every S_4 = 0 quadruple has some sign pattern with D = 0. Time D versus monomial-form S_4 on 10^7 random quadruples (pinned core, ns each). Grep the charged ledger (pair-graph build 41-46 ms, descent 67-69 ms) for rows that evaluate a 4-point predicate and log their evaluation count per solve. Runtime < 1 h.

**Measurable gates.**
- 0 mismatches on the 1024 witnesses and on 10^5 group-law decompositions
- <= 2 false positives on 10^7 random quadruples
- D >= 5x faster than S_4 per evaluation (expected 20-50 ns vs hundreds of mulmods)
- >= 10^5 charged 4-point predicate evaluations per solve (otherwise the saving is < 5 ms and the row is 0)

**Kill.** Any mismatch (sign handling wrong), or fewer than 10^5 charged 4-point evaluations per solve (constant-factor saving below 5 ms of 170.113 ms). The exponent statement survives either way: the 3-sum decomposer is a 3-collinearity search in P^2(F_p) with no known o(B^2) algorithm, and no experiment here can supply one; it is recorded as the named missing capability.

**What a proof will require.** Theorem: (i) for P_1,...,P_m in E, P_1 + ... + P_m = O iff their images under |mO| lie on a hyperplane of P^{m-1} (a hyperplane section is the divisor of some g in L(mO), whose zeros sum to O; converse from dim L(mO - sum P_i) = 1 when sum P_i = O); (ii) S_m(x_1,...,x_m) = c * prod over sign patterns modulo global sign (2^{m-1} factors) of det(v(eps_1 P_1), ..., v(eps_m P_m)), as polynomials in F_p[x_1,...,x_m], by comparing degrees (both have degree 2^{m-2} in each x_i) and zero sets; (iii) for Q not in +-X +- X, Q = P_1 + P_2 + P_3 with P_i in X iff the projections of the three points from -Q are collinear in P^2(F_p), with distinct projected points. Obligations: (i) provable-now (classical Riemann-Roch/Abel); (ii) provable-with-effort (irreducibility and multiplicity bookkeeping for Semaev's polynomial; m = 3, 4 checkable symbolically in Sage in minutes); (iii) provable-now. The statement that no o(B^2) collinear-triple detector over F_p exists is not a theorem (3SUM-hardness is conjectural and stated over Z; over F_p the best known is B^2/polylog), so the exponent-level negative is a recorded open obstruction, the hardest and unprovable-now obligation.

**Proof status.** provable-with-effort

---

## Unirationality of the symmetric variety W_m and the universal-pencil theorem

*id:* `math-summation-variety-geometry-m52-3` · *angle:* `math-summation-variety-geometry-m52` · *from:* mythos-5-1 (wave wave1) · *judge:* 3/5-ish (novelty 2, crazy 0, same_old 0, solid 1)

(a) Let W_m ⊂ P^m be the image of S_m under elementary symmetric functions. W_m is the image of P(L(mO)) ≅ P^{m-1} under g ↦ Norm_{E/P^1}(g), so W_m is unirational of parametrization degree 2 (g and g∘[−1]), while S_3 is K3 and S_m (m≥4) has ample canonical class Σ(2^{m-2}−2)H_i, hence not unirational. Consequence: any F_p-rational linear family of relations must be a pencil g_0+tg_1 in L(mO); a pencil with m−2 prescribed base-point zeros is forced to be {(Q, −T−Q)} — exactly a 2-sum lookup. The pair table is the universal pencil.

(b) Generic pencils admit a t-sieve: Norm(g_0+tg_1) is quadratic in t, so each b ∈ X yields two roots t_b (one sqrt ≈ 1 µs); bucketing t-values, an m-fold collision is a relation. Provable yield per pencil B^m/(m!·p^{m-1}): m=3 ⇒ 2.6×10^{-4} relations per 1.5 ms pencil, i.e. 85 hits ≈ 500 s versus the frontier's ~5 ms relation walk. Exponent-level negative (cost per relation B·p^{m-2}/B^{m}·p ≫ p).

(c) Run 2000 random pencils in L(3O) (≈3 s), count 3-fold t-collisions among genuine (QR-filtered, see #6) points. Gate for survival: observed yield ≥ 100× the Lang–Weil prediction, which only an X-adapted pencil could produce.

(d) Kill if yield is within 3× of prediction; the theorem then records that every linear family reduces to the pair table.

**Experiment.** L(3O) = span(1, x, y). For 2000 random pencils g_t = g_0 + t g_1 (g_0, g_1 random in L(3O), 6 coefficients): for each base x-value b in X (1536) solve Norm(g_t)(b) = g_t(b, y_b) g_t(b, -y_b) = 0, a quadratic in t (one square root by x^{(p+1)/4}, ~0.1 us), recording for each root which sign of y_b is the zero. Bucket the <= 3072 roots per pencil by t; a bucket with >= 3 entries is a candidate relation P_1 + P_2 + P_3 = O among signed base points (verify by the group law); a bucket with exactly 2 entries is a 2-fold coincidence whose third zero is uncontrolled (calibration: expected C(3072,2)/p ~ 2.2e-3 per pencil, ~4.5 +- 2.1 over 2000 pencils). Expected 3-fold yield per pencil is C(3072,3)/p^2 ~ 1e-9, equivalently (#3-term relations inside the signed base)/p with that number ~ (2B)^3/(6p) ~ 2; the lead's 2.6e-4 corresponds to 2-fold coincidences and is corrected here. Log per pencil: ms, root count, 2-fold and 3-fold counts, verified relations. Independently compute the exact number of 3-term relations inside the signed base by a B^2 pair scan (1.2e6 sums with lookup in X, ~0.1 s), which is the quantity the pencil sieve samples at rate 1/p per pencil. Runtime ~1 min.

**Measurable gates.**
- >= 1 verified 3-fold collision among 2000 pencils (null probability ~2e-6; only an X-adapted pencil could produce it)
- 2-fold collision count in [1, 14] (calibration; outside this band the implementation or the model is wrong, not the lead)
- <= 1.5 ms per pencil

**Kill.** 0 verified 3-fold collisions with the 2-fold count inside the calibration band, and the pair scan showing <= 5 three-term relations inside the signed base (so the sieve needs ~p/5 pencils ~ 1.8e5 s to find any): exponent-level dead; the theorem then records that every linear family in L(3O) reduces to the pair table.

**What a proof will require.** Theorem (universal pencil): (a) W_m is the image of P(L(mO)) = P^{m-1} under g -> coefficients of Norm_{E/P^1}(g), a quadratic map with generic fiber {g, g∘[-1]}, so W_m is unirational of degree 2; (b) for ordinary E and m >= 3, S_m is not unirational: S_m is birational to E^{m-1}/<-1>, whose quotient singularities are canonical for m - 1 >= 2 (Reid-Tai age (m-1)/2 >= 1), so a resolution has Kodaira dimension 0, and Kummer-type quotients of ordinary abelian varieties are not (even inseparably) unirational; (c) a pencil in L(mO) all of whose members vanish at fixed Q_1..Q_{m-2} equals L(mO - sum Q_i), of dimension 2 by Riemann-Roch, and its residual zero pairs are exactly {(Q, -T - Q)}, T = sum Q_i: the pair table; (d) averaged over all pencils in L(mO), the expected number of parameters t with all m zeros of g_0 + t g_1 in the signed base equals (#m-term relations inside the signed base)/p^{m-2}, by double counting lines in P^{m-1} through a given point. Obligations: (a) provable-now (multiplicativity of the norm, degree count); (b) provable-with-effort: the lead's 'ample canonical class' argument applies only to a smooth model while S_m is singular, so the correct route is Reid-Tai plus the ordinary/supersingular dichotomy for unirationality in characteristic p (Shioda, Katsura for Kummer surfaces; for dimension >= 3 a separate argument via nonvanishing pluricanonical forms on the resolution and the fact that inseparable unirationality forces supersingularity of the abelian factor); (c) provable-now; (d) provable-now. Tools: Riemann-Roch on E, Reid-Tai criterion, Shioda-Katsura. Hardest obligation: (b) for m >= 4 in characteristic p; it is not needed for the ledger conclusion, which follows from (c) + (d).

**Proof status.** provable-with-effort

---

## O-smooth scalars: class-group relations as an endomorphism source

*id:* `rad-imaginary-quadratic-deep-rad-m51-2` · *angle:* `rad-imaginary-quadratic-deep-rad-m51` · *from:* mythos-5-1 (wave wave2) · *judge:* 3/5-ish (novelty 2, crazy 0, same_old 0, solid 1)

(a) A new smoothness notion on Z/n: k is "O-smooth" if k ≡ a+b with (a+bπ) a product of O-primes of norm ≤ L. Relations among O-primes (the class-group relation matrix, subexponential to find) then give, for free, scalars k and explicit isogeny chains E → E_{𝔭₁} → … → E realising [k]. This targets the missing "non-scalar-sign endomorphism action": the chain is a genuinely non-scalar *route* to [k].

(b) Constant-factor at best. Rows: relation matrix over 3·10⁴-class group ≈ 10⁵ ideal reductions ≈ 50 ms setup; per realised scalar ≈ Σeᵢ·10ℓᵢ ns. Since 2 is inert and 3 lies in the conductor, the cheapest usable primes are ℓ ≥ 5 (split, λ²−tλ+p ≡ 0 mod ℓ), so each step costs ≥ 50 ns ≈ one affine doubling; ≥ log₅(2.4·10⁸) ≈ 12 steps minimum.

(c) Experiment (≤ 1 day): compute 10³ principal relations ∏𝔭ᵢ^{eᵢ} = (αⱼ) with ℓᵢ ≤ 50; tabulate (cost_ns, |a+b mod n|). Measurement: minimum cost over the table for scalars with |k| > 2²⁰ versus 46-op scalar multiplication. Gate: median chain cost < 1.5 µs.

(d) Kill: the action on E(F_p) ≅ O/(π−1) of *every* endomorphism is the scalar a+b (π ≡ 1), so the source can never produce a non-scalar action; it is admissible only as a cheaper scalar multiplier. Floor from N(α) ≥ 2.4·10⁸ ⇒ cost ≥ 12 Vélu steps ≥ 600 ns; if the measured median is above the scalar-multiplication cost, close.

**Experiment.** PARI: factor 10^3 random principal ideals of O over split primes 5≤ℓ≤50, log (a,b,e_i); precompute Kohel kernel polynomials for those ℓ (F_p-rational, degree (ℓ-1)/2); time each Vélu chain applied to 10^4 random points vs 46-op double-and-add of the same k=a+b mod n. Budget: 4 h setup, 2 h timing.

**Measurable gates.**
- median chain cost < 1.5 µs for |k|>2^20 (vs ≈2.8 µs scalar mult at 60 ns/op)
- chain output equals [a+b mod n]R on 10^4/10^4 points
- ≥10% of the 10^3 scalars have chain length ≤ 12 steps

**Kill.** median chain cost ≥ 2.8 µs (scalar-mult cost), or no scalar with |k|>2^20 below 2 µs; also the theorem that every α∈O acts as a+b on E(F_p) (π=1) closes the non-scalar-action claim regardless of timing. Constant-factor only.

**What a proof will require.** Statement: for α=a+bπ∈End(E), α|E(F_p)=[a+b]. Obligations: (1) π acts trivially on F_p-points (definition), (2) End(E)=O acts through O/(π-1)≅Z/n (Lenstra/Kohel), (3) cost lower bound Σ3ℓ_i muls ≥ 12·15 muls from N(α)≥n. All carried by standard CM theory; hardest is only the constant-factor timing, not any proof.

**Proof status.** provable-now

---

## Modular-level "witness recovery" through Hecke-fiber rationality (the only survivable sub-route of #1)

*id:* `rad-modular-cover-transfer-rad-m51-4` · *angle:* `rad-modular-cover-transfer-rad-m51` · *from:* mythos-5-1 (wave wave2) · *judge:* 3/5-ish (novelty 2, crazy 0, same_old 0, solid 1)

(a) If a level N ≤ 300 exists (lead 1 gate), relation terms are rational only when Frobenius fixes the cyclic N-subgroup of E_c, i.e. the characteristic polynomial of Frobenius on E_c[N] has an F_N-root — the Hecke-fiber rationality condition. A target Q ∈ E(F_p) acquires a witness only if Q = Tr φ(x) for some rational x; so the route is target-conditioned exactly through the solvability of Φ_N(c, ·)=0 over F_p, replacing the membership probe by a modular-polynomial root test.

(b) Root test of Φ_N(c,Y) costs O(N²) mults ≈ 10^5·0.5 ns = 50 µs at N=300 versus the 72 ns probe; the density of usable c is ≈ 2/N, and inverting Q ↦ x needs the fiber of φ (degree ≈ N^{7/6} ≈ 800 roots over F_p of a univariate system). Per-target cost ≥ 50 µs·N·800 ≈ 12 s versus 67 µs frontier descent. Constant-factor negative by ≥10^5 even if #1 survives.

(c) Conditional on #1's gate: Sage, ≤1 day, N from the hit; compute Φ_N mod p (pari `polmodular`), sample 10^4 c, measure root-test ns and the number of c with rational fibers; measure one φ-fiber inversion. Gate: per-target cost ≤ 67 µs.

(d) Kill if #1 kills, or if measured per-target cost exceeds the descent's 67 µs (predicted margin 10^5).

**Why not five.** Weil restriction from F_{p^k}: with Frobenius idempotents, relations among x ∈ F_p points of E(F_{p^k}) are relations on E ∪ E^t pushed by Tr, identical to the closed twist/F_{p²} guard and the p^{2−2/k} extension-embedding kill; no mechanism evades those reasons. Drinfeld modular curves parametrize rank-2 Drinfeld F_q[T]-modules, and E(F_p) ≅ Z/n (n ≠ p) carries no F_p[T]-module structure: the route is empty, not merely expensive. The angle's structural content is the one-field obstruction (leads 2–3): without a second field there is neither a trace to populate a cover nor a Jacobian of matching size, so every transfer either re-enters rr or indexes p^g.

**Experiment.** Conditional on lead 4 producing N <= 300 (otherwise run the unconditional cost part at N in {101, 211, 293} as calibration): Sage/PARI <= 1 day: (1) compute Phi_N mod p via polmodular (for N = 300 the polynomial has ~(N+1)^2/2 coefficients, ~45 k entries mod p, fits in memory); (2) sample 10^4 random c in F_p, for each run the F_p-root test of Phi_N(c, Y) (gcd with Y^p - Y, cost measured in ns), log the number of F_p-roots and the fraction of c with >= 1 root; compare to the Frobenius-eigenvalue prediction: c usable iff X^2 - t_c X + p has a root mod N; (3) for one usable c construct the fiber phi^{-1}(Q) on the model of X_0(N) (for N <= 300 use the canonical/plane model from Sage's modular curve machinery or a Galbraith-style model), measure the wall time of one phi-fiber inversion (univariate system of degree deg phi); (4) compute per-target cost = root-test ns x (expected number of c to try = N/2) x fiber-inversion ns. Log all three numbers.

**Measurable gates.**
- measured per-target cost (root test x N/2 trials + one fiber inversion) <= 67 µs
- root test of Phi_N(c, Y) mod p <= 100 ns (would need to be ~500x below the O(N^2) prediction of 50 µs)
- fraction of c with an F_p-rational fiber >= 2/N within 20% (validates the Hecke-fiber rationality criterion; a mismatch indicates a modelling error, not an opening)
- fiber inversion <= 1 µs

**Kill.** Lead 4 killed (no N <= 300), or measured per-target cost > 67 µs (prediction: >= 50 µs x 150 x fiber ~ 12 s, margin 10^5), or root test > 1 µs. Any of these closes the sub-route.

**What a proof will require.** Statement to move forward: for the parametrization phi: X_0(N) -> E mod p, a point Q in E(F_p) admits an F_p-rational witness x with Tr phi(x) = Q for a positive proportion of Q, and both the rationality test and the fiber inversion run in total < 67 µs. Provable parts: (i) Hecke-fiber rationality criterion: a point of X_0(N)(F_p) over j = c exists iff E_c has an F_p-rational cyclic N-subgroup iff (for N prime) the characteristic polynomial X^2 - t_c X + p of Frobenius on E_c[N] has a root in F_N - provable-now from the moduli interpretation and Frobenius eigenspace decomposition; (ii) root-test lower bound: deciding whether Phi_N(c, Y) has an F_p-root requires Omega(N) operations on a degree-(N+1) polynomial and the standard gcd(Y^p - Y, Phi_N(c, Y)) costs O(N^2) with log p; a lower bound below O(N log p) would need new algebra - but even O(N) at 0.5 ns = 150 ns x N/2 trials already exceeds the probe budget; (iii) fiber inversion cost: finding all F_p-roots of a degree deg phi >= N^{7/6} system costs >= deg phi field ops (Watkins + root finding), so per-target cost >= N^{7/6} x 0.5 ns alone is ~400 ns at N = 300, and the trial multiplicity N/2 x root-test dominates. Hardest: (ii) lower bound is only provable in restricted models; the kill does not need it since measured costs suffice. Positive direction has no supporting tool.

**Proof status.** provable-now

---

## Global Mordell–Weil height smoothness (collapse certificate)

**Disposition:** KILLED batch 1 (E5): rank 0 kills the Mordell-Weil height smoothness premise.

*id:* `rad-novel-smoothness-rad-m51-1` · *angle:* `rad-novel-smoothness-rad-m51` · *from:* mythos-5-1 (wave wave2) · *judge:* 3/5-ish (novelty 2, crazy 0, same_old 0, solid 1)

(a) Lift the benchmark model to E/Q: y² = x³ − 3x + 21 (Δ = −16·11799 ≠ 0). Reduction E(Q) → E(F_p) is a homomorphism, so S_H = red{P : ĥ(P) ≤ H} has logs spanning only r = rank E(Q) unknowns (replacing the 49 anchor logs); |S_H| ~ ω_r H^{r/2}/√Reg. Mechanism as stated: "small Néron–Tate height" is the smoothness predicate.

(b) Collapse lemma: since reduction is a homomorphism, S_H mod p = {Σ e_i Ḡ_i : e in the Reg-ellipsoid} is computable entirely in E(F_p) and is exactly an r-dimensional coefficient box over r unknown-log points — the global height plays no role; the set is a member of the closed anchor×stride box family (single-anchor ceiling, scalar-class anchors, interval base). Rows: box build 2^21 × ~35 ns ≈ 73 ms (vs pair-graph 41–46 ms); relation stage shrinks to (r+1)·900 trials ≈ 0.3 ms (saves ≤ 5 ms); descent unchanged (density = |box|/n, same 1/900). Net: constant-factor, negative at r ≤ 48; no exponent change.

(c) Experiment (≤ 15 min, PARI): `ellrank`/`ellanalyticrank` for E/Q; reduce the generators mod p; check that the box over Ḡ_i reproduces 10⁴ sampled red(P), ĥ(P) ≤ H. Measurement: r and the collapse identity. Gate: none can open the lead — the output is only the record of r.

(d) Kill: proved by (b); the experiment is a certificate, not a search.

**Experiment.** PARI/GP <= 15 min: (1) E/Q: y^2 = x^3 - 3x + 21, compute conductor, torsion (elltors), analytic rank (ellanalyticrank) and ellrank with generators G_1..G_r (if ellrank is inconclusive, record the bounds); (2) reduce G_i mod p to G_i-bar in E(F_p), compute their logs with respect to the benchmark generator using the existing solver (r logs); (3) sample 10^4 points P = sum e_i G_i + T with e in the Regulator-ellipsoid of height H (choose H so that ~10^4 points exist), compute red(P) directly by reducing the rational coordinates mod p, and check red(P) = sum e_i G_i-bar + T-bar in E(F_p) for all 10^4; (4) record r, Reg, |S_H|, and the ledger projection: box build 2^21 x 35 ns and relation stage (r+1) x 900 trials. No search is involved; output is the certificate (r, collapse identity holds).

**Measurable gates.**
- none opens the lead; ledger entries: r = rank E(Q) recorded (expected r <= 3); collapse identity red(P) = sum e_i G_i-bar + T-bar holds for 10^4/10^4 sampled P
- projected box build 2^21 x ~35 ns ~ 73 ms >= 41 ms pair-graph build, confirming constant-factor negative
- descent density |box|/n equals 1/900 at box size 2^21 (same as pair table), confirming no density change

**Kill.** Already killed by the collapse lemma (reduction is a homomorphism). The experiment is a certificate: any violation of the collapse identity on even one sampled point would indicate an implementation error, not an opening. If r were >= 49 the box would still be the closed anchor-box family, only with more anchors; no threshold reopens.

**What a proof will require.** Theorem (collapse): let E/Q have Mordell-Weil group Z^r x T and reduction map red: E(Q) -> E(F_p) at a prime of good reduction; then for every H, S_H = red{P : h-hat(P) <= H} = {sum e_i red(G_i) + red(t) : e in Z^r in the ellipsoid e^T Reg e <= H, t in T}, i.e. an r-dimensional coefficient box over the r unknown-log points red(G_i) plus torsion, computable entirely inside E(F_p); and |S_H| ~ omega_r H^{r/2} / sqrt(Reg). Obligations: (1) red is a group homomorphism on E(Q) (good reduction, Néron model) - standard; (2) h-hat is a positive definite quadratic form on E(Q)/T with Gram matrix Reg - Néron-Tate theory; (3) lattice point count in an ellipsoid - Gauss circle/ellipsoid asymptotics; (4) identification of S_H with a member of the closed anchor x stride box family in the ledger - definitional. Hardest: nothing; computing r itself (ellrank may be inconclusive without a 2-descent certificate) is the only possible gap, and it does not affect the collapse statement, which holds for any set of generators.

**Proof status.** provable-now

---

## Power-residue smoothness via the smooth unit group p−1

*id:* `rad-novel-smoothness-rad-m52-3` · *angle:* `rad-novel-smoothness-rad-m52` · *from:* mythos-5-2 (wave wave2) · *judge:* 3/5-ish (novelty 2, crazy 0, same_old 0, solid 1)

(a) p−1 = 2·3²·7·11·31·151·331, so the multiplicative log L: F_p^* → Z/(p−1) costs O(Σ√ℓ) ≈ 300 ns by Pohlig–Hellman — another non-residue representation of F_p. Smoothness: P is ℓ-smooth if x(P) is an ℓ-th power, ℓ ∈ {331, 151, 31·11, …}, i.e. L(x(P)) ≡ 0 mod ℓ; composite ℓ gives a graded notion (smoothness level = gcd(L(x), p−1)).

(b) Density 1/ℓ; ℓ = 331 → 1/331. Test x^{(p−1)/331} = 1: ~23 squarings + 11 mults ≈ 34 F_p mults ≈ 70 ns at the Mersenne-fold rate. I(S) = 1 unless some endomorphism acts on x by an ℓ-th root of unity; j(E) = 1728·(−108)/11799 ∉ {0, 1728}, so Aut = ±1 and no such action exists. Priced as in #1: ≈ 250 s relation row. Exponent-level loss.

(c) Experiment (1 h): verify j and Aut by PARI; compute L(x(P)) mod 331·151 for the 1,536 base points and the 85 hit points; test whether hits are enriched in any residue class (χ² over 49,981 classes, Bonferroni). Gate: enrichment with p-value < 10⁻⁶ (would indicate hidden multiplicative structure in pair sums).

(d) Kill: χ² consistent with uniform → no multiplicative structure; closed by #1.

**Experiment.** In PARI: compute j(E) = 1728*4*(-3)^3/(4*(-3)^3 + 27*21^2) mod p, confirm j not in {0,1728} (so Aut(E) = +-1), confirm #E(F_p) = n = 2147487637 (ellcard) and gcd(n, p-1) = 1 (n - (p-1) = 3991 = 13*307, neither divides p-1 = 2*3^2*7*11*31*151*331). Implement L_ell(x) = log of x^{(p-1)/ell} in the order-ell subgroup by a baby-step table of ell entries for ell in {331, 151, 31, 11, 7, 9, 2} (~1 us per element). Part 1: compute L_331 and L_151 of x(P) for the 1536 base points and the 85 hit points; chi-square over 331 classes (expected 4.9 per class), over 151 classes, and (underpowered, record anyway) over the 49981 product classes with Monte-Carlo multinomial p-values. Part 2 (decisive): from 10^8 random scalar points select those with x(P) a 331-th power (~3e5), form 10^6 random pairs (P,Q) among them, count pairs with x(P+Q) a 331-th power (independent expectation 10^6/331 = 3021, sd 55); repeat for ell = 151 and for the graded notion gcd(L(x), p-1) >= 331. Log counts, chi-square statistics, p-values, and ns per 331-residue test (x^{(p-1)/331}: ~34 mulmods). Runtime < 1 h.

**Measurable gates.**
- Part 1: chi-square p-value < 1e-6 after Bonferroni over the three class systems
- Part 2: conditional count of x(P+Q) in (F_p^*)^331 >= 6040 of 10^6 (2x the independent expectation), or the analogous 2x enrichment for ell = 151
- ell = 331 residue test <= 100 ns per evaluation

**Kill.** Part 2 conditional counts within 3 sd of independence (in [2856, 3186] for ell = 331, [6420, 6826] for ell = 151) and Part 1 p-values > 1e-3: no multiplicative structure in pair sums, I(S) = 1, relation row ~250 s versus 5.2 ms; closed as an exponent-level loss under the law in #1.

**What a proof will require.** Theorem: for ell | p-1, ell >= 3, let S_ell = {P in E(F_p) : x(P) in (F_p^*)^ell}; then #S_ell = p/ell + O(sqrt p) and #{(P,Q) : P, Q, P+Q in S_ell} = p^2/ell^3 + O(p^{3/2}) with an absolute constant (<= 6), so the conditional density of P+Q in S_ell given P,Q in S_ell is 1/ell + O(ell^2 p^{-1/2}). Obligations: (1) expand the indicator of (F_p^*)^ell as (1/ell) sum of multiplicative characters of order dividing ell; (2) for a nontrivial character on x(P+Q), fix Q and bound the sum over P of chi(x(P)^u x(P+Q)^w) by the Weil-Bombieri bound (2g-2 + #supp) sqrt(p) <= 6 sqrt(p), valid because div(x) = (T_1) + (T_2) - 2(O) has multiplicities in {1,-2} so x(P)^u x(P+Q)^w is not an ell-th power for ell >= 3 (supports disjoint for all but finitely many Q); (3) terms with trivial character on P+Q factor into one-variable sums each O(sqrt p); (4) Aut(E) = +-1 from j not in {0,1728}, and Hom(F_p^*, E(F_p)) = 0 from gcd(n, p-1) = 1, so neither an endomorphic action by roots of unity nor a transfer homomorphism exists. Tools: Weil/Bombieri character-sum bound on curves, finite checks in PARI. Hardest obligation: none beyond bookkeeping, but the error term is only below the main term when ell^3 < sqrt(p)/6, i.e. ell <= 19 at p = 2^31 - 1; for ell = 151 and 331 the theorem is asymptotic in p and the joint independence at this p is certified only by Part 2 of the experiment.

**Proof status.** provable-with-effort

---

## Membership as factorization: batched gcd against the pair-table locator polynomial

*id:* `rad-novel-field-representation-rad-m51-1` · *angle:* `rad-novel-field-representation-rad-m51` · *from:* mythos-5-1 (wave wave1) · *judge:* 3/5-ish (novelty 2, crazy 0, same_old 0, solid 1)

(a) Represent the pair-table key set T ⊂ F_p by its locator polynomial F_T(X)=∏_{t∈T}(X−t), deg F_T = |T| ≈ 1.2·10^6. A probe value x is in T iff (X−x) | F_T, so a whole block of N descent probes {x_1..x_N} is tested at once by gcd(F_T, ∏(X−x_i)), i.e. by multipoint evaluation of F_T on the product tree of the block. This replaces the per-probe hash lookup with a single algebraic object and is the literal "polynomial-ring picture where membership is factorization" over F_p.

(b) Stage rows at p=2^31−1: product tree of T once: ~|T|·log²|T|·c ≈ 1.2M·441·3 ≈ 1.6·10^9 mulmod ≈ 3.2 s (2 ns/mulmod Mersenne fold). Per descent block of N = 2^20 probes (≈ the whole 1024-target stream of ~0.92M probes at ~900 probes/target): multipoint evaluation ≈ N·log²N·c ≈ 1.3·10^9 mulmod ≈ 2.6 s, versus the current 0.92M·4.24 ns ≈ 3.9 ms of hash probes inside the 67 ms descent. Constant-factor only; exponent untouched (same |T|, same hit rate). Paper price: ≥600× too slow unless an O(N log N)-with-small-constant evaluation at degree 2^20 exists in F_{2^31−1} (NTT-friendly: p−1 = 2·3²·7·11·31·151·331 has no large power of 2, so no radix-2 NTT — only a 31·151·331-point mixed-radix transform; this is the actual question).

(c) Experiment (≤ 4 h): implement mixed-radix NTT of length 31·151·331 = 1 549 261 ≥ |T| over F_p (roots exist since these primes divide p−1), build F_T's product tree, evaluate at 2^20 points; measure ns per evaluated point, every row counted. Gate: ≤ 60 ns/point (so that the whole descent probe stream costs ≤ 55 ms, below the current 67 ms descent, after also deleting the walk's hash table, prefetch and 4.24 ns probe).

(d) Kill: measured ns/point > 60, or product-tree build > 40 ms (it would then exceed the pair-graph build it must sit beside). Predicted outcome: kill by ~10²–10³; the value is converting "polynomial membership" from folklore to a measured negative with the mixed-radix constant known.

**Experiment.** Implement in C (single core, no cloud) fast multipoint evaluation of the locator polynomial F_T over F_p, p = 2^31-1, with T the actual pair-table key set (|T| ~= 1.18e6, dumped from the pipeline). Polynomial multiplication: since p-1 has no 2-power factor, use the practical route — coefficients lifted to Z, multiplied by 3-prime radix-2 NTT (primes 2013265921, 1811939329, 469762049; products have coefficients < 2^21 * p^2 < 2^83 < product of the three primes), CRT back, reduce mod p. Build the subproduct tree of T (log ms), build the subproduct tree of a block of N = 2^20 probe x-values taken from the recorded descent stream (the walk x(Q + rG), r stepping, is non-adaptive: run all 1024 targets for a fixed 1024 steps, test post hoc, take the first hit per target; targets needing >1024 steps go to a second block — log the fraction), compute F_T mod (block product), descend the remainder tree, log ns per evaluated point (total block time / 2^20), peak memory (two trees of ~2^21 coefficients x 21 levels x 4 bytes ~= 176 MB each), and the fraction of probes correctly classified against the hash table (must be 100%). Secondary, only if time permits (<= 2 h): a mixed-radix NTT of length 31*151*331 = 1,549,411 (the lead's 1,549,261 is an arithmetic slip) using naive DFTs for the prime factors (cost N*(31+151+331) ~= 8e8 mulmod ~= 1.6 s per transform, so expect it to be slower than the 3-prime route; Rader for 31/151/331 is the only way to fix that and is out of budget). Total budget <= 6 h.

**Measurable gates.**
- Amortized cost <= 60 ns per evaluated point for the 2^20-point block (so the 0.92M-probe descent stream costs <= 55 ms, below the current 67 ms descent row)
- Subproduct tree of T built in <= 40 ms (it must sit beside the pair-graph build in the charged budget)
- Correctness: 100% agreement with the hash-table membership on all 2^20 probes, and the fraction of targets unresolved in one 1024-step block <= 35% (otherwise the non-adaptive batching needs a second full-cost block)

**Kill.** Measured ns/point > 60 or F_T tree build > 40 ms. Prediction: 1500-5000 ns/point (FLINT/NTL-class multipoint evaluation at degree 2^20 over a 31-bit prime runs 1.5-5 s) and tree build ~2-4 s, i.e. kill by 25-80x on the evaluation and ~100x on the build; the recorded value is the measured constant of the 3-prime (and, if done, the 31*151*331 mixed-radix) multiplication in F_{2^31-1}.

**What a proof will require.** Statement 1 (correctness, trivial): for T subset F_p and F_T = prod_{t in T}(X - t), x in T iff F_T(x) = 0 iff (X - x) | F_T; a block of N probes is classified by the N values F_T(x_i), computable in O(M(max(N,|T|)) log) field operations by the remainder tree (Borodin-Moenck), where M is polynomial multiplication cost; over F_p with p = 2^31-1, M(N) via 3-prime CRT NTT is 9 radix-2 transforms of length 2^{ceil(log2 2N)} plus O(N) CRT work. Obligations: (1) Borodin-Moenck correctness — textbook; (2) CRT lifting bound N p^2 < product of moduli — arithmetic; (3) existence of an O(N log N) evaluation with constant small enough to reach 60 ns/point: no known algorithm (best is O(N log^2 N) generically; Kedlaya-Umans O(N^{1+o(1)}) has a hopeless constant), and the only lower-bound tool, Strassen's degree bound, gives Omega(N log N) in the algebraic model, far below the measured constant, so the negative cannot be proven — only measured. Hardest obligation: (3), which is not a proof obligation but a statement of absence of a tool.

**Proof status.** provable-now

---

## Zech/index coordinates: F_p^* ≅ Z/2×Z/9×Z/7×Z/11×Z/31×Z/151×Z/331 as the key space

*id:* `rad-novel-field-representation-rad-m51-2` · *angle:* `rad-novel-field-representation-rad-m51` · *from:* mythos-5-1 (wave wave1) · *judge:* 3/5-ish (novelty 2, crazy 0, same_old 0, solid 1)

(a) Because p−1 = 2·3²·7·11·31·151·331 is 331-smooth, ind: F_p^* → Z/(p−1) is cheap (seven projections x^{(p−1)/ℓ} plus lookup), so every x-coordinate has a canonical additive representation ind(x) = (e_2, e_9, e_7, e_11, e_31, e_151, e_331). The novel smoothness candidate that is *not* a multiplicative coset (closed) is a *sparsity* condition on the index vector: x is index-sparse if all but one CRT component vanish, |S_idx| = 2+9+7+11+31+151+331−7 = 535 x-values, i.e. S_idx = ∪_ℓ μ_ℓ, the union of the small roots-of-unity groups. This base is closed under multiplication, which the curve law does not respect; its only possible lever is that membership x ∈ μ_ℓ is x^ℓ = 1, a ≤9-mulmod test with no table and no cache line.

(b) Rows: membership test ≈ 7 short exponentiations ≈ 60 mulmod ≈ 120 ns (vs 4.24 ns hash) — slower per probe, but the pair graph on S_idx (|T| ≈ 535²/2 ≈ 1.4·10^5) is table-free only on the *base* side; the pair table T itself still needs a hash. Net: hit rate falls 8.6× (|T| 1.2M → 0.14M) with no probe saving. Constant-factor negative on paper.

(c) Experiment (≤ 1 h, pari/gp): count points of E with x ∈ ∪μ_ℓ (expected ≈ 267), build their pair graph, measure rank over the 267 unknowns from 10^6 random pair trials. Gate: rank-full at ≤ 72 704 trials *and* a descent hit rate ≥ 1/900 per probe on 32 targets.

(d) Kill: either gate fails (hit rate predicted ≈ 1/7700). Predicted kill; it certifies that index-sparsity, the one F_p^* structure Mersenne-31 makes free, does not couple to E's law.

**Experiment.** In pari/gp (or C for the probe loop): (1) enumerate S_idx = union of mu_l for l in {2,9,7,11,31,151,331} as roots of x^l = 1 (union size 536: 542 total minus 6 repeats of 1; the lead's 535 is off by one); for each x test x^3-3x+21 for being a square, giving the base points +-P (expected ~268 x-values, 536 points, 268 unknowns up to sign); (2) build the signed pair table T_idx = {x(P_i +- P_j)} (~= 268^2 ~= 7e4 distinct unsigned-pair keys, ~1.4e5 counting both signs as the lead does) in a hash; (3) count base-internal relations P_i +- P_j = +-P_k (expected 268^2/2 * 268/(p/2) ~= 0.009); (4) run 10^7 walk steps x(tG) for random t (batched affine adds, ~40 ns/step, 0.4 s) and record hits into T_idx (expected rate 1.4e5/1.07e9 ~= 1/7700, so ~1300 hits, 3% relative precision) and also hits into S_idx itself (rate ~268/1.07e9, ~2.5 hits); continue to 2.5e6 relations-worth of trials if the hit rate is above 1/900, else stop at 10^7 steps and report the rank growth curve of the relation matrix over the 268 unknowns (rank after 72,704 trials and after 10^7); (5) time the table-free membership test x in union mu_l (seven short exponentiations, expected ~60 mulmod ~= 120 ns) and the 32-target descent hit rate. Log: |S_idx|, #base points, |T_idx|, base-internal relation count, hits per 10^7 steps, rank at 72,704 and at 10^7 trials, ns per membership test. Budget <= 1 h.

**Measurable gates.**
- Descent/walk hit rate into T_idx >= 1/900 per probe (prediction 1/7700, i.e. 8.6x short)
- Relation matrix over the 268 unknowns reaches full rank (267, after fixing one log) within 72,704 trials (prediction: ~9 relations at that point; full rank needs ~2.1e6 trials)
- Base-internal relation count P_i +- P_j = +-P_k >= 5 (prediction 0.009) — the only outcome that would indicate multiplicative structure coupling to the curve law

**Kill.** Hit rate < 1/900 per probe (predicted 1/7700) or rank < 267 at 72,704 trials; predicted kill on both. Secondary kill of any residual hope: base-internal relations <= 1 and S_idx-hits per 10^7 steps within 3 sigma of 2.5.

**What a proof will require.** Statement: for H = union of the subgroups mu_l of F_p^*, |H| = 536, and X_H = H intersect x(E(F_p)), the number of relations #{(x1,x2,x3) in X_H^3 : S_3(x1,x2,x3) = 0} is |X_H|^3/p + O(error), and the walk hit rate into {x(P+-Q): x(P),x(Q) in X_H} is |T_idx|/(p/2) (1 + o(1)). Obligations: (1) point-count on the summation surface restricted to a product of multiplicative subgroups — multiplicative character sums on the surface S_3 = 0 (Bombieri/Deligne-type bounds) give error O(p^{1/2} polylog p) per coordinate, which is vacuous here since the main term |X_H|^3/p ~= 0.018 while the error term is ~10^4: the 'no coupling' is heuristic at this size and cannot be made rigorous by Weil bounds; (2) hit-rate statement: for the walk x(tG) with t uniform, exact equidistribution of x(tG) over x(E(F_p)) is immediate (t ranges over all of Z/n), so the hit rate is exactly |T_idx intersect x(E)|/(n/2) up to the +-sign counting — provable now; (3) any claim that multiplicative structure in H cannot produce excess S_3 zeros for small H would need a structural theorem on when x(P+Q) lies in a multiplicative subgroup, i.e. on the intersection of the subgroup-defined curve with the summation surface, where the only tools (Lang-type / unlikely intersections over finite fields) do not give counts. Hardest: (1)/(3); only (2) is a theorem, and it is the trivial part.

**Proof status.** heuristic-plus-experiment-only

---

## Code-defined terminal base with rotation-invariant witness recovery

*id:* `rad-novel-field-representation-rad-m52-2` · *angle:* `rad-novel-field-representation-rad-m52` · *from:* mythos-5-2 (wave wave2) · *judge:* 3/5-ish (novelty 2, crazy 0, same_old 0, solid 1)

**(a)** Take π = membership in a cyclic F_2-code C ⊂ F_2^31 of dimension k (base size 2^k), closed under ×2 (bit rotation). Mechanism: a descent walk terminates at x(Q + rG) ∈ C with a register-only test (syndrome: ≤ 2 table lookups of 2^16 entries, or 3 AND+popcount), and the hit point's log is resolved not by solving 2^k unknowns but by a *second, short* descent of the hit into the anchor base — the two-tier descent trades one long walk (≈ 910 steps to the 1.18 M pair table) for a short walk to a 2^k-set plus a resolution walk that is shared across targets landing in the same C-coset under rotation (rotation of x is *not* a group symmetry, so the sharing is only of cache/prefetch locality, not of logs — this is the honest limit).

**(b)** Descent row at k = 21 (δ = 2^{-10}): expected 1024 steps vs 910 now — no step saving; the saving is probe cost (4.24 ns memory probe → ≈ 0.5 ns register) on 1024·1024 probes ≈ 4 ms, minus the resolution tier: each distinct hit needs its own 910-step walk into the pair table, i.e. +65 µs/target unless hits coincide. Net: −4 ms + (number of distinct hits)·65 µs. For 1024 targets with distinct hits the row grows by ≈ 60 ms. Constant-factor, and negative unless hit coincidence is ≥ 94 %.

**(c)** Experiment (≤ 2 h): run 1024 descents into C at k = 21, 19, 17 on the existing kernel with the memory probe replaced by the syndrome test; record per-target steps and distinct-hit count. Gate: (distinct hits)·65 µs + measured row < 67 ms, i.e. distinct hits ≤ 60.

**(d)** Kill: distinct hits > 60 at every k, or syndrome-probe row not < 63 ms. (Prediction: kills, because coincidence rate ≈ 1024²/2^{k+1} < 1 % at k = 17; this lead exists to measure the coincidence rate, which is the only quantity a non-algebraic terminal base can win on.)

**Experiment.** On the existing descent kernel, replace the pair-table hash probe by a syndrome test for a cyclic code C of length 31 and dimension k (parity-check via two 2^16-entry syndrome tables, or 10 AND+popcount against generator rows); cyclic dimensions available are k in {21, 20, 16, 15} (k = 19, 17 are not cyclic — if used, take linear subcodes, which forfeits rotation locality but still measures coincidence). Run 1024 target descents (the standard target set) at k = 21 (delta = 2^-10, expected 1024 steps/target), k = 20 (2^-11, 2048 steps) and k = 16 (2^-15, 32768 steps; ~1.3 s of kernel time at 40 ns/step — only for the coincidence curve). For each target log: steps to first x in C, the hit x, the hit point H = Q + rG; then compute the number of distinct hit x-values (and distinct hit rotation-classes) across the 1024 targets, the tier-1 row wall ms (charged), and the tier-2 cost = (distinct hits) x (measured ms of one 910-step resolution walk of H into the 1.18M pair table, ~65 us). Also record the memory-probe-free kernel ns/step to confirm the 4.24 -> ~0.5 ns probe saving actually materializes in wall time (it may not: the walk step is dominated by the ~40 ns affine add, so the probe may be hidden behind it already). Budget <= 2 h including the k = 16 run.

**Measurable gates.**
- Distinct hits <= 60 among 1024 targets at some k (so that tier-2 adds <= 3.9 ms)
- Tier-1 syndrome-probe row (1024 targets) < 63 ms at that k, and tier-1 + (distinct hits) x 65 us < 67 ms, the current descent row
- Measured per-step saving from removing the memory probe >= 3 ns/step (if the probe was already latency-hidden the saving is ~0 and the lead has no upside at all)

**Kill.** Distinct hits > 60 at every k (prediction: expected coincidences C(1024,2)/|C intersect x(E)| = 5.2e5/2^20 ~= 0.5 at k = 21, ~1 at k = 20, ~8 at k = 16, so distinct hits ~1016-1024, i.e. tier-2 ~66 ms and total ~108 ms > 67 ms), or tier-1 row >= 63 ms, or measured per-step saving < 1 ns. Predicted kill with the coincidence rate recorded as the quantity of record.

**What a proof will require.** Statement: let the 1024 terminal points H_1..H_N be the first x(Q_i + rG) in C along independent walks; in the random-walk model (each step independent uniform on E(F_p)) the terminal x-values are i.i.d. uniform on C intersect x(E(F_p)), of size M ~= 2^{k-1}, so E[#distinct] = M(1 - (1-1/M)^N) = N - N(N-1)/(2M) + O(N^3/M^2), i.e. the resolution tier costs (N - N^2/2M) x c_resolve, which exceeds the tier-1 probe saving of N x 1024 x 3.7 ns whenever M > N^2 c_resolve/(2 (N c_resolve - 3.8 ms)) ~ 2^10, i.e. for every k >= 12. Obligations: (1) birthday/occupancy bound — elementary, provable now; (2) uniformity of terminal points for the actual deterministic walk x(Q + rG), r = 1,2,...: the sequence Q + rG, r <= 1024, hits C according to the equidistribution of the 31-bit word of x along an arithmetic progression on E, which is exactly the kind of non-algebraic statement Lead 4 cannot prove; the random model is the standard heuristic and the experiment measures its validity; (3) rotation-class sharing giving only cache locality, never log sharing — immediate, since x -> 2x mod p (rotation) is not an endomorphism of E. Hardest: (2), but the conclusion (kill) holds under the heuristic model with margin 16x, so no proof is needed to retire the lead.

**Proof status.** provable-now

---

## ℓ-isogeny Hecke-sphere relation walk

*id:* `w3-quaternion-ii-2` · *angle:* `w3-quaternion-ii` · *from:* mythos-5-1 (wave wave3) · *judge:* 3/5-ish (novelty 2, crazy 0, same_old 0, solid 1)

(a) Replace the pseudo-random step R ← R + a_iP + b_iQ (2 scalar mults ≈ 5 µs) by R ← φ̂_𝔩∘φ_𝔩'(R), a composite of two degree-ℓ horizontal isogenies E→E_𝔩→E (split ℓ ∈ {3,5,7,11,13}), which multiplies the log by the known scalar deg = ℓ·ℓ' only when the loop closes trivially, and otherwise lands on E_{𝔩𝔩'^{-1}}; smoothness is tested on the landing curve. The Brandt matrix B(ℓ) on Z[Cl] is Ramanujan (Eichler/Deligne), giving a *proven* mixing bound for the walk.
(b) Step cost: Vélu degree-ℓ on y² = x³+ax+b with precomputed kernel: ≈ 6ℓ muls ≈ 30ℓ ns → 100–400 ns vs 5 µs; constant-factor ≈ 12–50× on the walk-step row (walk row currently ≈ 22 ms of the 111 ms). Not exponent-level.
(c) Precompute kernel polynomials for the 10 split primes ≤ 40 (SEA-style, Kohel-Elkies, < 1 h). Run 10⁶ steps, record landing-curve hit rate against the base, chi-square the distribution over Cl vs the Brandt-matrix prediction (B(ℓ)^k applied to δ_E). Gate: hit rate within 5% of B/p per curve, walk-stage time ≤ 5 ms on the 1024-corpus.
(d) Kill if relation yield per step is correlated across steps (autocorrelation > 0.05 at lag ≤ 10) or if the Cl-distribution deviates from the Brandt prediction at p < 10⁻³.

**Experiment.** Precompute kernel polynomials via Φ_ℓ roots for split ℓ≤40 on E and on the 10^3 nearest Cl-classes (≈10^4 Kohel computations, 2 h). Run 10^6 Hecke steps choosing ℓ by hash(x); log step ns, landing class, small-x hits; chi-square landing distribution vs B(ℓ)^k δ_E; autocorrelation of hit indicator at lags 1–10. Budget: 6 h.

**Measurable gates.**
- step cost ≤ 400 ns measured (vs ≈5 µs for two scalar mults)
- hit rate per landing curve within 5% of B/p
- chi-square vs Brandt prediction p ≥ 10^-3
- walk-stage ≤ 5 ms on 1024-corpus with hB-unknown bookkeeping included

**Kill.** Hit-indicator autocorrelation > 0.05 at lag ≤ 10; Cl-distribution deviates from Brandt at p < 10^-3; or kernel-polynomial cache for visited classes exceeds 1 day to build (walk mixes over h≈3·10^4 curves, so relations require Lead 2's hB unknowns — if Lead 2 is killed this is too). Constant-factor.

**What a proof will require.** Statement: the walk on Cl via T_𝔩 mixes in O(log h) steps and preserves log relative to transported bases. Obligations: (1) Brandt/Hecke eigenvalue bound |λ|≤2√ℓ (Eichler–Deligne, proven), (2) ψ-equivariance of logs (isogenies are homomorphisms, trivial), (3) relation yield on landing curves is independent of history (hardest, heuristic as in all walks).

**Proof status.** provable-with-effort

---

## Ramified-prime embedding spectrum for the avatar choice

*id:* `w3-quaternion-ii-6` · *angle:* `w3-quaternion-ii` · *from:* mythos-5-1 (wave wave3) · *judge:* 3/5-ish (novelty 2, crazy 0, same_old 0, solid 1)

(a) The kept avatar uses q inert in K = Q(π); take instead q | D (q = 3 or a prime factor of 952669163), ramified in K, where Z[π] embeds optimally into Eichler orders of level 3 in B_{q,∞} with local embedding number 1 (not 2), so Eichler’s trace formula gives Σ_O m(Z[π],O) = h exactly and the embedding spectrum is a single Cl-orbit. Replaces the transfer-curve choice inside the descent: the eigenline is forced, not searched.
(b) Rows: Brandt matrices of level 3q with q ≈ 10⁴–10⁵ (dim ≈ q/4 ≈ 2.5·10⁴), one eigenvector solve mod n ≈ (2.5·10⁴)²·10 ns ≈ 6 s one-off; transfer per target = one Vélu chain ≈ 3 µs. Constant-factor on the descent row.
(c) Factor 952669163 (seconds), compute embedding numbers for q = 3 and the smallest ramified q via Eichler’s formula and by brute force on the Brandt module (Magma-free: Sage/PARI, < 1 day), check Σ m = h. Gate: equality holds and the mod-n eigenline has multiplicity 1.
(d) Kill if multiplicity > 1 (no forced line) or if 952669163 is prime and q = 3 gives level-3·3 degeneracy (Z[π] non-maximal at 3 blocks the optimal embedding).

**Experiment.** Factor 952669163 (PARI); record d_K, conductor f=3 of Z[pi], Kronecker symbols at 3 (note d_K = 1 mod 3, so 3 splits) and at each q|D. For q=3 and the smallest ramified q with q/4<=3*10^4: Hijikata local embedding numbers, Eichler sum, Brandt matrices of level 3q in Sage, brute-force optimal-embedding count, characteristic polynomial mod n, K-eigenline multiplicity. Budget 1 day.

**Measurable gates.**
- Eichler/Hijikata prediction equals the brute-force sum of m(Z[pi],O) exactly, with product of local numbers = 1
- Mod-n eigenspace of the K-line has dimension 1 for >=3 Hecke operators T_l, l coprime to 3qn
- Forced-line transfer reproduces the generic baseline on 1024/1024 targets with descent row <= current cost

**Kill.** 952669163 has no prime factor <= 1.2*10^5 (Brandt dimension > 3*10^4, solve infeasible), or product of local embedding numbers != 1 (spectrum not one Cl-orbit), or K-eigenline multiplicity > 1 mod n.

**What a proof will require.** Statement: for q|D ramified in K, q coprime to f=3, optimal embeddings of Z[pi] into level-3 Eichler orders of B_{q,inf} form one Cl(Z[pi])-torsor and span a unique Hecke eigenline. Obligations: local embedding numbers (Hijikata, provable-now; the split-3 conductor-3 case is the delicate one); Eichler trace formula (classical); mod-n simplicity of the eigenvalue (hardest, only computationally verifiable).

**Proof status.** provable-with-effort

---

## Sixth-moment spectral selection of interval bases

*id:* `w3-rh-ii-1` · *angle:* `w3-rh-ii` · *from:* mythos-5-2 (wave wave3) · *judge:* 3/5-ish (novelty 2, crazy 0, same_old 0, solid 1)

(a) Identify E(F_p)≅Z/n via the public generator; the additive spectrum $\hat 1_F(j)=\sum_{P\in F}e(j\log P/n)$ controls the unordered 3-representation count $r_3(T)$ (mean $B^3/6n\approx0.28$) through $\sum_T r_3(T)^2=n^{-1}\sum_j|\hat 1_F(j)|^6$ (minus diagonal). Kohel–Shparlinski/Weil gives $|\hat 1_F(j)|\ll p^{1/2}\log p$ a priori; a random set gives $\approx\sqrt B$ and 3-coverage $|F{+}F{+}F|/n\approx1-e^{-0.28}=24.5\%$, while a near-$B_3$ (triple-Sidon) set reaches $28\%$. Select among unions of $x$-intervals the base minimizing the sixth moment. Replaces: the factor base (selection criterion; membership stays an interval test).

(b) Offline: log table of $E(F_p)$, $n$ adds × 60 ns ≈ 130 s, 8 GB. Spectrum per candidate: sampled $10^6$ frequencies × B = 1.5·10⁹ MACs ≈ 2 s. Online: unchanged (3-term via B probes into the 1.18·10⁶-entry F+F hash, 1536×20 ns = 31 μs). Constant-factor, ceiling 28/24.5 = 1.14 on 3-term coverage.

(c) For 20 interval-type candidates: exact 3-coverage on 10⁴ random T (0.3 s each) and sampled sixth moment. Gate: some candidate ≥26% coverage and Spearman(sixth moment, coverage) ≥ 0.7.

(d) Kill if all candidates lie within ±0.5% of 24.5%: interval bases are spectrally random, no selection leverage.

**Experiment.** Compute logs of all points with x in 20 candidate interval-unions (~3*10^4 points) by BSGS with a 2^16 baby table (~4 ms each, 2 min). Per candidate: build the L+L hash, test 10^5 uniform t in Z/n for t in L+L+L (3 s), estimate the sixth spectral moment on 10^6 sampled frequencies (5 s). Log coverage with binomial error, moment, Spearman. Budget 1 h.

**Measurable gates.**
- Some candidate coverage >= 26.0% at 10^5 samples (binomial sd 0.14%)
- Spearman(sixth moment, coverage) >= 0.7 across the 20 candidates
- Sampled sixth moment reproducible to <= 2% between two independent 10^6-frequency samples

**Kill.** All 20 coverages within 24.5% +/- 0.5% (3.5 sd at 10^5 samples) or Spearman < 0.3: interval bases are spectrally random and selection has no leverage; ceiling is 1.14x on the decomposition row anyway.

**What a proof will require.** Statement: an x-interval union F has sixth spectral moment below the random value by a factor (1-delta), hence 3-coverage above 24.5%. Obligations: (i) moment identity with r_3 (trivial); (ii) non-random cancellation in sums over x-intervals of length ~B << p^(1/2) of e(j log P_x / n). Kohel-Shparlinski/Weil give only p^(1/2) log p, vacuous here; short-interval bounds below p^(1/2) are open. Hardest: (ii), no available tool.

**Proof status.** heuristic-plus-experiment-only

---

## Katz–Sarnak monodromy of the completed-sum sheaf

*id:* `w3-rh-ii-2` · *angle:* `w3-rh-ii` · *from:* mythos-5-2 (wave wave3) · *judge:* 3/5-ish (novelty 2, crazy 0, same_old 0, solid 1)

(a) Completing the incomplete sum over $x\in[1,X]$ writes $\hat 1_F(j)=p^{-1}\sum_a\widehat{[1,X]}(a)K_j(a)$ with $K_j(a)=\sum_{P\in E(F_p)}\psi_j(P)e(a\,x(P)/p)$, the Frobenius trace of a rank-2/4 ℓ-adic sheaf on $\mathbb A^1_a$ (elliptic Kloosterman type). With big geometric monodromy, Katz–Sarnak equidistribution of the angles across $a$ predicts the law of $\hat 1_F(j)$ for every interval length $X$ analytically. Replaces: the membership-probe parameter choice (interval length/shape), i.e. the closed empirical B-sweep by an analytic one.

(b) One trace: $2^{31}$ table lookups + cos ≈ 4 s (lead-1 table). 2,000 $(j,a)$ pairs ≈ 2.2 h. Constant-factor.

(c) Three $j$, 600 random $a$ each: fit normalized traces to Sato–Tate/USp; nearest-neighbour spacing of sorted angles vs Poisson; predict $\mathrm{Var}_j\hat 1_F(j)$ for $X\in\{2^{12},2^{16},2^{20}\}$ and compare with direct measurement. Gate: predicted/measured within 10% at all three $X$.

(d) Kill if monodromy is finite or reducible (discretely valued traces, Poisson spacing): no analytic prediction exists.

**Experiment.** Tabulate x(P), psi_j(P) over E(F_p) (2^31 entries) once; for 3 characters j and 600 uniform a each compute K_j(a)=sum psi_j(P)e(a x(P)/p) (4 s each, ~2.2 h). Log real/imag trace, normalized angle, deduced Var_j(hat1_F(j)) for X=2^12,2^16,2^20, plus directly measured variance over 10^4 random j. Budget 4 h.

**Measurable gates.**
- KS distance of normalized traces to Sato-Tate (rank 2) or USp(4) trace law < 0.05 at 600 samples
- first four moments match predicted group moments within 10%
- NN spacing of sorted angles has variance < 0.4 (non-Poisson)
- predicted/measured Var within 10% at all three X

**Kill.** Traces concentrated on <50 distinct values, or NN spacing variance > 0.8 (Poisson), or predicted/measured variance off by >25% at any X.

**What a proof will require.** Statement: the ell-adic sheaf F_j = FT_psi(x_* psi_j) on A^1 is geometrically irreducible, pure of weight 1, with geometric monodromy SL_2 or Sp_4. Obligations: (i) local monodromy at infinity via Katz's Fourier transform theory and Laumon's stationary phase; (ii) Deligne equidistribution gives the a-average. Hardest: ruling out finite/orthogonal monodromy for the rank-4 case when psi_j is nontrivial.

**Proof status.** provable-with-effort

---

## Prime-multiplier orbit with a Dirichlet zero-density tail certificate

*id:* `w3-rh-ii-5` · *angle:* `w3-rh-ii` · *from:* mythos-5-2 (wave wave3) · *judge:* 3/5-ish (novelty 2, crazy 0, same_old 0, solid 1)

(a) For $T$ lacking a 3-term relation, replace $T$ by $\ell T$ for successive primes $\ell$. Expanding $1_H$ ($H=F{+}F{+}F$, density $\delta$) in multiplicative characters of $(\mathbb Z/n)^*$, the hit count $\sum_{\ell\le L}1_H(\ell\log T)$ is governed by $\sum_{\ell\le L}\chi(\ell)$, hence by zeros of $L(s,\chi)$, $\chi$ mod $n$; Montgomery's zero-density estimate over the family $\{\chi \bmod n\}$ bounds the number of targets whose first $L$ prime images all miss $H$ — a worst-case tail certificate for the 1024/1024 verification, unavailable for random $T+rG$. Replaces: the relation walk's randomizer.

(b) $\ell T$, $\ell\le50$: ≤7 group ops ≈ 0.4 μs; probe 31 μs; expected $1/\delta\approx4.1$ probes. Constant-factor on the tail.

(c) For 10⁴ targets compare probes-to-first-hit under prime orbit vs $T+rG$; sample $10^6$ multiplicative characters (Pohlig–Hellman logs in $(\mathbb Z/n)^*$, $n-1=4\cdot3\cdot7\cdot m$) for $\max_\chi|\hat 1_F(\chi)|/\sqrt B$. Gate: 99th-percentile probes under prime orbit ≤0.8× random, or a multiplicative coefficient ≥$3\sqrt{B\log n}$.

(d) Kill if tails agree within 3% and the multiplicative spectrum is Gaussian-flat.

**Experiment.** For 10^4 random targets record probes-to-first-3-term-hit under ell*T (ell<=50 prime, in order) versus T+rG (r uniform), logging full histograms. Separately compute Pohlig-Hellman logs of F in (Z/n)^* (n-1=4*3*7*m), evaluate 10^6 random multiplicative characters of 1_F, log max|hat1_F(chi)|/sqrt(B). Budget 3 h.

**Measurable gates.**
- 99th-percentile probes under prime orbit <= 0.8x random orbit (both >= 10^4 samples)
- some multiplicative coefficient >= 3 sqrt(B log n) ~ 650
- mean probes within 10% of 1/delta = 4.1 for both orbits (sanity)

**Kill.** 99th-percentile tails agree within 3% and max multiplicative coefficient < 2.5 sqrt(B log n) with empirical distribution matching complex Gaussian of variance B.

**What a proof will require.** Statement: #{T : 1_H(ell T)=0 for all primes ell<=L} <= n * exp(-c delta L/log L). Obligations: (i) expand 1_H in characters mod n; (ii) bound sum_chi |hat1_H(chi)|^2 |sum_{ell<=L} chi(ell)|^2 via large sieve / Montgomery zero-density; (iii) main term from trivial character. Hardest: at L=15 primes every zero-density estimate is vacuous; the certificate only bites for L >> log^2 n.

**Proof status.** heuristic-plus-experiment-only

---

## Katz convolution spectrum of the factor-base skyscraper δ_F

*id:* `w3-homological-sheaf-1` · *angle:* `w3-homological-sheaf` · *from:* mythos-5-2 (wave wave3) · *judge:* 3/5-ish (novelty 2, crazy 1, same_old 0, solid 0)

(a) In D^b_c(E) the relation count is a convolution: #{m-term decompositions of R} = δ_F^{*m}(R) = Rσ_*(δ_F^{⊠m})(R), σ: E^m → E. Convolution is diagonalised by characters χ of E(F_p) ≅ Z/n, and Katz's Tannakian theory for convolution on E says the moments M_{2m} = (1/n)Σ_χ|δ̂_F(χ)|^{2m} are governed by the Tannakian group G_F of δ_F: G_F large ⇒ Gaussian moments ⇒ Poisson decomposition counts (α_F = 1/2 provably for this base family); G_F finite/small ⇒ concentrated spectrum ⇒ counts structured, a non-Poisson relation source. Replaces: the relation walk's target-ordering and abort rule, and supplies the exponent diagnostic the program lacks.

(b) Benchmark logs are public, so δ̂_F(χ_j) = Σ_{P∈F} ζ_n^{j·log P} is computable without any walk. Stage rows: sparse spectrum, 2^17 random j × 1536 × 3 ns (table lookup of ζ^{j·log}) ≈ 0.6 s; full exact spectrum via length-n NTT modulo q ≡ 1 (mod n): 2^31·31 butterflies × 1.2 ns ≈ 80 s, 17 GB RAM, giving δ_F^{*3}(R) for all R at once (certificate, not pipeline cost). Constant-factor unless moments deviate; exponent-level only if deviation is a power of p.

(c) Compute M_4/B^2, M_6/B^3, M_8/B^4 from the sparse spectrum for the current base and 20 rerandomised bases; Gaussian prediction 2, 6, 24 with σ ≈ (2^{17})^{-1/2}·√(m!). Gate: some base family with |M_{2m}/B^m − m!| > 5σ, and the NTT-exact fraction of 3-undecomposable targets differs from e^{-B^3/n} by > 10%.

(d) Kill if all tested bases are within 5σ of Gaussian moments and the exact undecomposable fraction matches Poisson within 10%: convolution structure is generic, α_F ≥ 1/2 is certified, lead closed.

**Experiment.** Load benchmark logs of the 1536 base points. Sparse spectrum: 2^17 random j, table-lookup Σζ_n^{j·log P}, 0.6 s per base, 21 bases (current plus 20 x-rerandomised). Exact δ_F^{*3}: enumerate B^3/6 unordered log-triples into an n-bit bitmap (268 MB, ~20 s) instead of the 17 GB NTT. Log M_4/B^2, M_6/B^3, M_8/B^4, undecomposable fraction, multiplicity histogram.

**Measurable gates.**
- Some base family has |M_{2m}/B^m − m!| > 5σ with σ = sqrt(Var(|δ̂|^{2m}/B^m))/2^{8.5}, e.g. σ_4 ≈ 0.012
- Exact 3-undecomposable fraction differs from e^{−B^3/(6n)} ≈ 0.755 (correct symmetric normalisation, not e^{−B^3/n}) by > 10%
- Deviation reproduces across the rerandomised bases of that family, not a single outlier

**Kill.** All 21 bases within 5σ of m! for m=2,3,4 and exact undecomposable fraction within 10% of 0.755: convolution spectrum is generic, Poisson counts certified, α_F ≥ 1/2 stands; lead closed as a one-off certificate (constant-factor at most).

**What a proof will require.** Statement: for x-interval bases M_{2m} = m!B^m(1+o(1)) and δ_F^{*3} vanishes on e^{−λ}n(1+o(1)) points, λ=B^3/6n. Obligations: (i) M_2=B, Parseval, trivial; (ii) additive energy of {log P : x(P)<B'} generic — equidistribution of logs on an x-interval, no tool, hardest; (iii) Poisson counts from moments by Cauchy–Schwarz/second moment, standard. Katz Tannakian moments need Frobenius over F_{p^k}, k→∞, not one field.

**Proof status.** heuristic-plus-experiment-only

---

## W₂-optimal quantizer factor base (replaces the factor base)

*id:* `w3-information-geometry-6` · *angle:* `w3-information-geometry` · *from:* mythos-5-2 (wave wave3) · *judge:* 3/5-ish (novelty 2, crazy 0, same_old 0, solid 1)

(a) Choose the base F (|F|=B) to minimize W₂(U, Σ_f w_f δ_f) under the ground cost d(P,f) = minimal decomposition weight joining P to f (the summation-polynomial geometry), i.e. a Lloyd/k-means quantizer of uniform measure on E(F_p). The current interval base x < B′ is the quantizer for the trivial metric; under the decomposition metric the optimum is a union of arithmetic progressions in x, maximizing the measure of the hit set ∪ Voronoi cells of radius k.
(b) Offline Lloyd row: 10⁶ sampled points × 20 iterations × ≈200 ns ≈ 4 s. Online: membership by hash of a structured set, ≤20 ns/probe as now. Gain: decomposition probability c·B^k/(k! n) with larger c. Constant-factor unless c grows with p (then re-examine alpha).
(c) Equal-B comparison, 10⁵ candidates each: interval base vs quantizer base decomposition success. Gate: ≥15% improvement and membership probe ≤20 ns.
(d) Kill if improvement < 5% or quantizer degenerates to an interval.

**Experiment.** Four bases, B=1536: x-interval, Lloyd quantizer under |x−x'| (AP of step p/B, 4 s), random x-set, and a group-Sidon-like set built from benchmark logs (unrealisable, upper bound only). For each: exact 3-decomposable fraction via B^3/6 log-triple bitmap (~20 s), 10^5 random targets through the existing S_4 solver (minutes), membership probe timing. Log fractions, additive energy M_4, ns/probe.

**Measurable gates.**
- Quantizer base ≥ 15% more solver successes than the interval at equal B, confirmed by the exact decomposable fraction (not solver noise)
- Membership probe ≤ 20 ns
- Quantizer beats a random x-set of equal B by ≥ 5%, showing x-structure matters rather than resampling

**Kill.** Improvement < 5% over the interval, or quantizer success equals the random x-set within 2%, or Lloyd degenerates to an interval/AP: the provable density cap C(B+2,3)/n ≈ 0.281 versus Poisson 0.245 limits any base to ≤ 15%; close as constant-factor.

**What a proof will require.** Statement: 3-decomposable density equals |F+F+F|/n exactly and is ≤ C(B+2,3)/n ≈ 0.281 (provable now; Poisson base gives 0.245, so gain ≤ 15%). Lower bound |3F| ≥ B^6/M_6 by Cauchy–Schwarz. Linking x-structure of X to group additive energy of F requires equidistribution of logs on structured x-sets — unavailable, hardest, and unlikely to be exploitable. Gain is constant-factor by construction.

**Proof status.** provable-now

---

## T_ℓ-orbit factor base over the ring-class torsor

*id:* `w3-imaginary-quadratic-ii-2` · *angle:* `w3-imaginary-quadratic-ii` · *from:* mythos-5-1 (wave wave3) · *judge:* 3/5-ish (novelty 2, crazy 0, same_old 0, solid 1)

(a) The F_p-curves with CM by O form a Cl(O)-torsor of ≈ 6·10⁴ curves, all of order n, connected by horizontal ℓ-isogenies for split ℓ. Define F = ⋃_a φ̂_a(F_a) ⊂ E, F_a = {x ≤ B on E_a}, over Vélu-reachable classes a ∈ A; membership probe on E: ∃a with x(φ_a(Q)) ≤ B. Relations on E_a pull back via φ̂_a with log_E φ̂_a(F) = N(a)·log_{E_a}(F). Replaces: membership probe and factor base.

(b) Per probe |A| isogeny evaluations ≈ |A|·(ℓ+1)·2.2 µs ≈ 10–30 µs for ℓ ∈ {7,11,13}; hit probability |A|B/p instead of B/p; unknowns |A|B. Constant-factor at best. Structural risk: decomposition sums with mixed a_i do not close (summands on different curves); single-a relations decouple into |A| independent instances; coupling only through coincidences φ_{ba⁻¹}(F) ∈ F_b, each of probability B/p.

(c) (i) Split ψ_3 over F_p: four rational roots ⇒ π ≡ −1 on E[3] ⇒ End(E) = O_K, else Z[π]. (ii) Build 16 crater curves by Vélu (ℓ = 7, 11, 13 split ideals), bases of 1536 points each, count cross-curve coincidences (Poisson expectation 120·1536²/p ≈ 0.13), measure relation yield per curve. Gate: ≥ 10 coincidences or inter-curve yield spread > 10%.

(d) Coincidences ≈ Poisson and yields equal within noise ⇒ instances decoupled ⇒ closed.

**Experiment.** (≤4 h) t=p+1−n=−3989, t²−4p=−9·952669163; test ψ_3 (degree 4) for four F_p-roots to decide End(E)=O_K vs Z[π]. For split ℓ∈{7,11,13} (Kronecker check), build 16 crater curves by Vélu with compatible generators G_a=φ_a(G); enumerate x≤1536 bases on each; count triples (a,b,P) with φ_{ba^{−1}}(P)∈F_b; run S_3/S_4 per curve on 10^3 probes. Log coincidences, per-curve yields, ns/isogeny evaluation.

**Measurable gates.**
- cross-curve coincidences ≥10 against Poisson expectation 120·1536²/p≈0.13
- per-curve relation-yield spread >10% beyond 1/√N sampling noise
- 16-curve membership probe costs <16× one base probe via a shared x-coordinate recurrence

**Kill.** Coincidences ≤2 and per-curve yields equal within 2σ: the |A| instances are decoupled because summation polynomials never mix summands from distinct curves, so total work is |A| independent copies with no gain. Also kill if ℓ-isogeny evaluation exceeds 30 µs per probe. Close.

**What a proof will require.** Negative statement, provable-now: relations from S_{m+1} on E_a involve only F_a summands, so the relation matrix is block-diagonal up to coincidence rows; expected coincidences |A|²B²/p≪1 follows from Weil-bound equidistribution of x(φ(P)) (provable-with-effort). A positive result would need coupling density ≫B/p, contradicting block structure; the decoupling obligation is already carried.

**Proof status.** provable-now

---

## Covering-sequence descent via the autocorrelation c(r) = |S ∩ (S−r)|

*id:* `math-character-sums-spectral-m51-2` · *angle:* `math-character-sums-spectral-m51` · *from:* mythos-5-1 (wave wave1) · *judge:* 2/5-ish (novelty 2, crazy -1, same_old 0, solid 1)

(a) With S known after the relation stage, the mean first-hit time over a uniform target is E[τ] = (1/n)Σ_x min{k : x + r_k ∈ S}; it is minimised when the translates S − r_k overlap least, with absolute floor n/(2|S|) (disjoint translates), i.e. a hard 2× cap on descent probes. Overlap of two translates is c(r_j − r_k) = Σ_χ |1̂_S(χ)|² χ(r_j − r_k); the mean over r is |S|²/n ≈ 622, and since F is a union of 48 APs the only peaks are at r ∈ (F−F)∪(F−F)+(F−F) (≈ 3·10³ residues with c up to ≈ 1.1·10⁶), so the deficit elsewhere is Σ(peak excess)/n ≈ 1.5·10⁹/2.1·10⁹ ≈ 0.1 % — predicted negligible.
(b) Constant-factor, capped at 2× on the 68 ms descent row; predicted take ≤ 0.1 % × 68 ms ≈ 0.07 ms. Precomputed-offset table is already in the ledger, so a chosen sequence costs 0 extra ns/probe.
(c) Hash S (1.16 M residues mod n). Compute c(r) exactly for 4,096 random r and the 3,024 structured r = dα_a, dα_a ± eα_b (4,096 × 1.16 M lookups ≈ 1 min). Greedily build a 2,048-term sequence whose pairwise differences avoid peaks and sit at the lowest observed c. Replay E[τ] in log space on the 1,024 targets (exact, < 1 s) for greedy vs random offsets. Gate: ≥ 5 % reduction in mean τ (≥ 3.4 ms).
(d) Kill: reduction < 2 %, or the empirical deficit of c(r) below 622 off the peak set is < 1 % (the Fourier prediction).

**Experiment.** < 10 min, one core: (1) build the hash/bitmap of S_log (1.16 M residues mod n); (2) compute c(r) = |S_log cap (S_log - r)| exactly for 4,096 uniform r and for the 3,024 structured r in {d alpha_a, d alpha_a +- e alpha_b : |d|,|e| <= 32} (~7,100 x 1.16 M lookups, ~1 min), log mean, sd, min, and the off-peak deficit delta = 622 - mean_{off-peak} c(r); (3) verify sum over all computed c(r) is consistent with the exact identity sum_{r} c(r) = |S_log|^2 by computing c(r) on the full peak set plus extrapolating the off-peak mean; (4) greedily build a 2,048-term offset sequence r_1..r_2048 from the 4,096 sampled r choosing each r_k to minimise sum_{j<k} c(r_k - r_j) (looked up or computed on demand), rejecting any difference in the peak set; (5) replay the exact first-hit time tau(x) = min{k : x + r_k in S_log} on the 1,024 descent targets for the greedy sequence and for 100 random sequences (each replay < 1 s), log mean tau, its sd across random seeds, and the implied ms at the measured 68 ms / (mean random tau) per-probe cost.

**Measurable gates.**
- mean tau(greedy) <= 0.95 * mean tau(random), i.e. >= 3.4 ms on the 68 ms descent row, exceeding 3 sd of the random-sequence spread
- off-peak empirical deficit delta/622 >= 1 % on 4,096 random r
- peak values: max c(r) on the structured set >= 10^5 (confirms the GAP structure is where the autocorrelation mass sits)

**Kill.** mean tau reduction < 2 % (< 1.4 ms, inside the random-seed spread) or off-peak deficit delta/622 < 1 %, matching the Fourier prediction of 0.1 %: then the covering-sequence take is bounded by 0.07 ms and the lead is closed; the 2x absolute cap stands as a theorem regardless.

**What a proof will require.** Statement: (A) for any offset sequence, E_x[tau] >= n/(2|S|) - O(1); (B) for S = S_log a union of 1,128 32x32 GAPs with generic alpha_a, for every sequence avoiding the peak set P = (F-F) cup ((F-F)+(F-F)), E[tau] >= E[tau_random]*(1 - sum_{r in P}(c(r) - |S|^2/n)/(n|S|)) = E[tau_random](1 - O(10^-3)). Obligations: (O1) the disjoint-translate floor via inclusion-exclusion on Pr(x + r_1..r_k notin S) (provable-now, elementary). (O2) exact identity sum_r c(r) = |S|^2 and the Fourier expansion c(r) = (1/n) sum_chi |1^_S(chi)|^2 chi(r) (provable-now). (O3) localisation of autocorrelation excess to P: c(r) - |S|^2/n for r notin P is bounded by the number of 4-term relations t alpha_a + u alpha_b - t' alpha_c - u' alpha_d = r with small coefficients, which for generic alpha_a is O(1) per r; generic-ness is the same finite LLL check as Lead 1 O1 (provable-now given the specific alpha_a). Hardest: none is open; the only effort is bookkeeping the GAP intersection counts exactly. This is a provable negative with an explicit ceiling.

**Proof status.** provable-now

---

## Néron–Severi closure: every F_p-rational curve class on S_3 = Kum(E×E) is a scalar identity

*id:* `math-summation-variety-geometry-m51-1` · *angle:* `math-summation-variety-geometry-m51` · *from:* mythos-5-1 (wave wave1) · *judge:* 2/5-ish (novelty 2, crazy -1, same_old 0, solid 1)

(a) S_3 is the 16-nodal Kummer quartic of E×E (nodes = images of E[2]×E[2]; 15 of 16 lie over F_{p^3} since x³−3x+21 has no F_p-root, #E = n prime). By Tate, F_p-rational divisor classes on E×E correspond to End_{F_p}(E) = O ⊂ Q(π), so every F_p-rational curve of elliptic lift type on S_3 is the Kummer image of a translate of a graph Γ_α, α = (a+bπ)/c ∈ O. On E(F_p), π = 1, hence α acts as the scalar (a+b)c⁻¹ mod n. Consequence: an F_p-point of such a curve is a triple (x(P), x(αP), x((α+1)P)) with all three points scalar multiples of one P — on the anchor×stride base these are identities among multiples of one anchor and contribute rank 0 to the 49-unknown system; and no non-scalar endomorphism action on E(F_p) exists at all (closes the "cheap non-scalar-sign endomorphism" capability by theorem for ordinary E).

(b) Zero compute; it is a closure, not a speedup. Row: "Rational-curve relations: 0 rank, 0 ns."

(c) PARI, < 1 s: t = p+1−n = −3989 (ordinary, t ≢ 0 mod p); factor Δ = t²−4p = −8,574,022,467 to get the conductor of Z[π] and the candidate orders O; factormod of the 2-, 3-, 4-division polynomials to confirm no rational node/trope except ∞. Then 1,024 group ops: for 10 random (a,b), check (a+bπ)Q = (a+b)Q on the corpus. Gate: both hold.

(d) Killed if E is supersingular (t ≡ 0 mod p; false here) or if some F_p-rational curve on S_3 has a lift of genus ≥ 2 whose F_p-points include triples from distinct anchors — i.e., exactly a Galois-stable (2,2)-glue, which is the cover-decomposition angle's measured negative; this lead adds that nothing else is possible.

**Experiment.** PARI/GP script, < 1 min: (1) E = ellinit([-3,21], p); confirm #E = n = 2147487637 prime, t = p+1-n = -3989, t mod p != 0 (ordinary); (2) factor Delta = t^2 - 4p = -8,574,022,467, compute the conductor f of Z[pi] in O_K, list the orders between Z[pi] and O_K, and determine End_{F_p}(E) by the standard kernel test (check whether (pi - 1)/l acts on E[l] for each prime l | f); (3) factormod of the 2-, 3-, 4-division polynomials over F_p: log the degrees of irreducible factors (expect no linear factor, so no F_p-rational 2-, 3-, 4-torsion, hence no rational node or trope of Kum(E x E) except the one over O x O); (4) 1,024 group operations: for 10 random (a,b) with |a|,|b| < 2^20 and 10 corpus points Q, check (a + b pi)(Q) computed via Frobenius = (a+b) Q and log equality; (5) record the ledger row 'Rational-curve relations: rank 0, 0 ns'.

**Measurable gates.**
- t != 0 mod p and n prime (ordinary, cyclic group), logged
- no linear factor in the 2-,3-,4-division polynomials mod p (0 F_p-rational nodes/tropes beyond infinity)
- 100/100 scalar-action checks (a + b pi)Q = (a+b)Q pass
- End_{F_p}(E) identified as a specific order O with its conductor logged

**Kill.** E supersingular (t = 0 mod p) or any F_p-rational nontrivial 2-,3-,4-torsion found, or a scalar-action check failing (would indicate an arithmetic bug, not mathematics). Additionally the lead is reduced to 'nothing beyond Weil' if a genus >= 2 F_p-rational curve on S_3 is exhibited whose F_p-points contain >= 10x the Weil-expected number of triples from the anchor-pair base: there is no mechanism for that and the lead predicts it does not occur.

**What a proof will require.** Statement: Let E/F_p be ordinary with #E(F_p) = n prime, S_3 = Kum(E x E). (1) The Galois-invariant Neron-Severi group NS(E x E)^{Gal} has rank 2 + rank_Z End_{F_p}(E) = 4, generated by the fibre classes and graphs of alpha in O = End_{F_p}(E). (2) Every F_p-rational irreducible curve C on S_3 whose preimage in E x E is of genus 1 is the Kummer image of a translate of a graph Gamma_alpha, alpha in O, and alpha acts on E(F_p) as the scalar (a+b)c^{-1} mod n since pi fixes E(F_p) pointwise. (3) Every other F_p-rational curve of genus g on S_3 of degree d has at most p + 1 + 2 g sqrt(p) rational points, so sampling along it yields hit density <= |S|/p (1 + O(g/sqrt p)). Obligations: (O1) Tate's theorem for abelian surfaces over F_p giving NS^{Gal} tensor Q = fixed part of End(E x E) tensor Q = M_2(End_{F_p}(E) tensor Q) restricted to symmetric elements (provable-now: Tate 1966). (O2) Poincare reducibility: abelian subvarieties of E x E are graphs/kernels of endomorphisms, translates of which are exactly the genus-1 curves (provable-now). (O3) descent through the Kummer map: a rational curve on S_3 lifts to a Galois-stable curve on E x E (possibly reducible into two conjugate components; the conjugate pair is still of the stated form) (provable-now, standard). (O4) Weil bound for (3) (provable-now). Hardest: O3's reducible-lift case, where the lift is two Gal(F_{p^2}/F_p)-conjugate genus-1 curves not individually rational; one must show their union's F_p-points are still single-anchor triples, which follows because F_p-points of the union lie on the intersection of the two conjugates, a finite set of size <= d^2.

**Proof status.** provable-now

---

## Frame-matroid rank of the gain graph (exact, elimination-free rank certificate)

*id:* `math-random-matrix-rank-m51-1` · *angle:* `math-random-matrix-rank-m51` · *from:* mythos-5-1 (wave wave1) · *judge:* 2/5-ish (novelty 2, crazy -1, same_old 0, solid 1)

(a) Every hit row is `s·α_a + s'·α_b ≡ ±r (mod n)` (support 2; support 1 when a=b). View the relation set as a gain graph on the 49 unknown vertices with edge gain `g = ∓s'/s ∈ F_n^*`. By Zaslavsky's frame-matroid theorem, `rank(M) = 49 − b`, where `b` = number of *balanced* components (every cycle has gain product 1; trees and isolated vertices are balanced). This is exact — no Cohen–Lenstra/Wood probability enters, because the coefficients are small integers, not random: a cycle is dependent iff `∏ s_i ≡ ∏ s'_i`, i.e. equality of small integer products, which is a combinatorial event, not a `1/n` event.

(b) Replaces the per-hit elimination monitor (≤ 49² mulmod ≈ 2,400 × 4 ns ≈ 10 µs/hit, ≤ 0.85 ms over 85 hits) with gain-union-find (85 finds, ≈ 2 µs) and the final 49³/3 ≈ 39k-mulmod solve (≈ 0.16 ms) with potential propagation along a spanning forest (49 field divisions, ≈ 5 µs). Stage rows: Relations/rank-monitor −0.8 ms, Solve −0.15 ms. Constant-factor, ceiling ≈ 1 ms (0.9 %).

(c) Replay the saved 85-hit log. At each of the 85 prefixes compute (i) elimination rank, (ii) `49 − b` from gain-union-find; across 1,000 reseeded walks count disagreements and balanced non-tree cycles. Gate: zero disagreements, and the measured elimination monitor row ≥ 0.5 ms (otherwise the take is below the landing threshold).

(d) Kill if any prefix disagrees (would mean the row model is not support-2 gain form — e.g. undetected same-anchor collapse) or if the elimination row is already < 0.3 ms.

**Experiment.** Replay harness, < 30 min: (1) load the saved 85-hit log (rows s*alpha_a + s'*alpha_b = +-r mod n, including the support-1 same-anchor rows); (2) at each of the 85 prefixes compute rank_elim over F_n by incremental Gaussian elimination on the 49-column system and rank_gain = 49 - b via gain-union-find (each vertex stores a potential phi, edge (a,b,g) merges or, if already connected, tests phi_a * g = phi_b; support-1 rows mark the component unbalanced); (3) repeat over 1,000 reseeded relation walks (hits regenerated from the existing relation code), logging disagreements, number of balanced non-tree cycles, cycle lengths of all dependent cycles, and whether each dependency is an integer identity prod s_i = prod s'_i or only a mod-n coincidence; (4) with rdtsc, measure the per-hit elimination monitor cost and the final solve on the production path (10 runs, median), and the gain-union-find plus potential-propagation solve; log all four in ns and the stage rows Relations/rank-monitor and Solve.

**Measurable gates.**
- 0 disagreements between rank_elim and 49 - b across 85 x 1,000 prefixes
- every dependent cycle observed is an integer product identity (cycle length <= 6 so 32^6 < n) or is logged as a mod-n coincidence with count <= 1 per 1,000 walks
- measured elimination monitor row >= 0.5 ms and solve row >= 0.1 ms, so the replacement take is >= 0.6 ms (>= 0.35 % of 170.113 ms)
- gain-union-find + potential solve measured <= 0.01 ms

**Kill.** any prefix with rank_elim != 49 - b (row model is not support-<=2 gain form, e.g. undetected same-anchor collapse or sign bug), or measured elimination monitor row < 0.3 ms (take below the 0.3 ms landing threshold).

**What a proof will require.** Statement: Let M be the m x 49 matrix over F_n whose rows have support <= 2 with entries s, s' in [1,32] (and sign). Let Gamma be the gain graph with vertex set the 49 unknowns, an edge a-b with gain g = -(s'/s) for each support-2 row and a half-edge at a for each support-1 row. Then rank_{F_n}(M) = 49 - b(Gamma), b = number of balanced components (no half-edge, all cycle gain products = 1). Obligations: (O1) representability of the frame (bias) matroid of a gain graph over the multiplicative group of a field by exactly such matrices: Zaslavsky, Biased graphs II (1991), Theorem 2.1 / the standard incidence-matrix representation (provable-now by citation); half-edges correspond to rows of support 1 and make the component unbalanced (same reference). (O2) the matroid rank formula rank = |V| - b (same reference). (O3) the solve: on an unbalanced component the potentials are determined uniquely by propagating along a spanning tree and fixing the scale from one unbalanced cycle or half-edge; 49 divisions suffice (elementary). Hardest: none; the only honest caveat is that cycle dependence is 'prod s_i = prod s'_i mod n', which coincides with the integer identity only for cycles of length <= 6 (32^6 < n); longer cycles can be dependent with probability ~1/n, so the 'no 1/n event' claim must be stated as 'no 1/n event for cycles of length <= 6'.

**Proof status.** provable-now

---

## Sum-product expansion kills doubling-closed cheap-membership bases

*id:* `math-additive-combinatorics-m52-5` · *angle:* `math-additive-combinatorics-m52` · *from:* mythos-5-2 (wave wave1) · *judge:* 2/5-ish (novelty 2, crazy -1, same_old 0, solid 1)

(a) A base closed under P ↦ 2P would let a hit on x(2^k R) be charged to R, shortening walks. Bourgain's polynomial sum-product theorem says for the degree-4 doubling map f, |f(A)+f(A)| ≥ |A|^{1+δ} whenever |A+A| ≤ |A|^{1+ε}, so no set with cheap additive membership (interval, GAP) is even approximately f-stable: |f(I) ∩ I| ≈ |I|²/p.
(b) Zero cost; closes a base family before construction. Constant-factor at best if it had lived.
(c) For the x-interval base of size 1536 and sizes 2^k·1536 up to 2^16, count |f(I)∩I| and |f(I)∩(I+I)| (hash, < 1 s). Gate for life: count ≥ 10·|I|²/p at any size.
(d) Kill: counts match |I|²/p within Poisson noise.

**Experiment.** < 10 min, one core, < 300 MB: for k = 0..16 let I_k = {x in [x0, x0 + 1536*2^k) : x^3 - 3x + 21 is a square mod p} (the x-interval base and its dilates; log |I_k| ~ 768*2^k), f(x) = x(2P) = (x^4 + 6x^2 - 168x + 9)/(4(x^3 - 3x + 21)) with the a = -3, b = 21 constants; store I_k in a 2^31-bit bitmap; count N1_k = |f(I_k) cap I_k| and N2_k = |f(I_k) cap (I_k + I_k)| (I_k + I_k is an interval of double length, membership by range test plus square test); log N1_k, N2_k, the Poisson predictions |I_k|^2/p and |I_k|*|I_k+I_k|/p with sqrt-sd, and the ratio; also log the exact values at the production size k = 0 (prediction 2.7e-4, so N1_0 should be 0).

**Measurable gates.**
- some k with N1_k >= 10 * |I_k|^2/p and N1_k >= 50 (so the excess is not Poisson noise), or N2_k >= 10 * |I_k||I_k+I_k|/p with N2_k >= 50
- the excess reproduces when the interval origin x0 is shifted (3 origins)

**Kill.** for every k with predicted count >= 10, |N1_k - |I_k|^2/p| <= 3 sqrt(|I_k|^2/p) and likewise for N2_k, and N1_k <= 3 for all k with prediction < 1: then no interval/GAP-membership base is even approximately stable under doubling, and the doubling-closed cheap-membership base family is closed.

**What a proof will require.** Statement: for an interval I of length H in F_p and f the degree-4 doubling map, |f(I) cap I| = H^2/p + O(sqrt(p) log^2 p) for all H, and |f(I) cap I| <= H^{1/2 + o(1)} for H <= p^{1/4} (hence o(H) throughout the range H <= p^{3/4 - eps} after interpolation). Obligations: (O1) for large H: completing the sums, #{x in I: f(x) in I} = (1/p^2) sum_{a,b} I^(a) I^(b) sum_x psi(a x + b f(x)); the inner sum is a Weil sum of a rational function of degree <= 5, bounded by (deg)*sqrt(p) (Weil, Bombieri 1966, provable-now), giving the H^2/p + O(sqrt(p) log^2 p) asymptotic, nontrivial for H >> p^{3/4} log p (i.e. k >= 15 at p = 2^31 - 1). (O2) for small H: points of the degree-5 plane curve y*4(x^3-3x+21) = x^4+6x^2-168x+9 in an H x H box; Bombieri-Pila / Cilleruelo-Garaev-type small-box bounds give H^{1/2+o(1)} for H <= p^{1/4} (provable-now by citation). (O3) the intermediate range p^{1/4} < H < p^{3/4}: results of Chang-Cilleruelo-Garaev-Hernandez-Shparlinski-Zumalacarregui (2014) give O(H^{1 - c} ) with explicit c for curves in small boxes; adapting them to this specific degree-5 curve is the effort. Hardest: O3; note Bourgain's sum-product theorem is not the right tool at these sizes (it requires |A| in a polynomial range of p and gives only |A|^{1+delta} growth, weaker than what O1-O3 provide); the lead's conclusion is right but its cited mechanism should be replaced by Weil plus small-box counting.

**Proof status.** provable-with-effort

---

## Freiman-type density theorem: geometry contributes only the twist factor

*id:* `math-summation-variety-geometry-m52-4` · *angle:* `math-summation-variety-geometry-m52` · *from:* mythos-5-1 (wave wave1) · *judge:* 2/5-ish (novelty 2, crazy -1, same_old 0, solid 1)

(a) |X^m ∩ S_m(F_p)| for X = x(Y) equals the number of solutions to ±y_1 ± … ± y_m = 0 in Z/n with y_i ∈ log Y, divided by 2^{m-1} — a pure additive-combinatorics quantity; S_m's geometry enters only via the twist stratum (#6). By Balog–Szemerédi–Gowers/Freiman in Z/n, a base whose relation count exceeds K·B^m/(m!n) has a subset of density ≥ K^{-O(1)} inside a generalized arithmetic progression of bounded rank, i.e. inside an anchor×stride base. The frontier base is the Freiman-extremal object; the Ω(p^{2/3}) floor cannot be sharpened or evaded by base geometry, only by a non-enumerative primitive (#2).

(b) Zero charged rows; theorem-level. Experiment: 6×10^8 triples × ~15 mul ≈ 10 s.

(c) Enumerate all 3-subsets of the frontier base, test the quadric-cone form of W_3 (#6), classify each relation as structural (implied by the anchor/stride identities) or accidental. Gate: accidental count ≤ 3 (prediction B^3/(6n) ≈ 0.28); additive energy of log X within 1% of the 48×32-AP closed form.

(d) Kill (and reopen base geometry) if accidental relations ≥ 10 or if any size-1536 X with energy within 2× of random exhibits ≥ 10× the predicted triple count.

**Experiment.** Take the frontier base Y (1536 points, symmetric, anchor x stride 48x32 GAP in logs), X = x(Y). (1) Verify the counting identity directly: for all C(1536,3) = 6.03e8 unordered triples {x1,x2,x3} evaluate S_3 via the quadric-cone form (x1-x2)^2 x3^2 - 2((x1+x2)(x1x2+a)+2b)x3 + (x1x2-a)^2 - 4b(x1+x2) with a=-3, b=21 (about 15 mulmod, ~30 ns/triple, ~20 s single-thread); log every zero. (2) Independently compute N_sol = #{(y1,y2,y3,eps) in (log Y)^3 x {+-1}^3 : sum eps_i y_i = 0 mod n} by hashing the 1536^2 signed pair sums and probing (2.4e6 ops), and the additive energy E(log Y) = #{a+b=c+d} by sorting pair sums (2.4e6 log 2.4e6 ops). (3) Classify each S_3 zero as structural (its (eps, index) solution lies in the anchor/stride relation lattice: eps-combination of stride multiples equal to 0 in Z^2 before reduction mod n, i.e. an identity of the GAP) or accidental (requires reduction mod n). (4) Repeat (2)-(3) on 20 random symmetric 1536-sets and on 20 random 2-dimensional symmetric GAPs of the same shape with random anchors/strides, to get the accidental-count distribution; log for each: #zeros, #structural, #accidental, N_sol/2, E(log Y), and whether #zeros = N_sol/2 exactly. Correction to the lead's arithmetic: the generic multiplicity is 2 (global sign), not 2^{m-1}, so the predicted accidental count for a random base is 4*C(1536,3)/n ~= 1.12, not 0.28; both are tiny, the gate below is set against the corrected Poisson(1.12). Budget: < 2 h total including the random-base replicates.

**Measurable gates.**
- Identity gate: #{S_3 zeros on X^3} equals exactly N_sol/2 (signed 3-sum solutions over global sign) on the frontier base and on all 40 control bases, with every zero accounted for by a sign pattern; no zero without a sign-pattern witness
- Accidental count on the frontier base <= 3 (Poisson mean 1.12 after the sign correction; P(>=4) = 2.6%)
- E(log Y) within 1% of the exact energy of the symmetric GAP +-(a + i s1 + j s2), 0<=i<48, 0<=j<32, computed directly by enumeration (reference order of magnitude: product of 1-D box energies (2*48^3+48)/3 * (2*32^3+32)/3 = 1.61e9 before symmetrization), confirming log Y is the GAP it is claimed to be
- Random-base control: mean accidental count over 20 random symmetric sets within 1.12 +- 0.6 (2 sigma of a Poisson mean of 20 samples), so that structural vs accidental is a sharp dichotomy

**Kill.** Any S_3 zero on X^3 with no signed-sum witness (identity false; would mean a y=0 or twist-type stratum contributes at #E=n prime, which should be impossible since n = p+1+3989 is prime and E has no 2-torsion), or accidental count >= 10 on the frontier base (P < 1e-6 under Poisson(1.12)), or any symmetric 1536-set with energy within 2x of the random value B^2 = 2.36e6 exhibiting >= 10 S_3 zeros (10x the random prediction) — either reopens base geometry as a relation source.

**What a proof will require.** Theorem A (counting identity): Let E/F_p have #E(F_p) = n prime, Y subset E(F_p) with Y = -Y, X = x(Y), m >= 3. Then #{(x_1..x_m) in X^m : S_m(x_1..x_m) = 0} = (1/2) #{(y_1..y_m) in (log Y)^m, eps in {+-1}^m : sum eps_i y_i = 0 in Z/n} - D, where D counts tuples admitting two sign patterns inequivalent under global sign (each such tuple has a vanishing proper sub-sum). Obligations: (A1) S_m(x(P_1),..,x(P_m)) = 0 iff some choice of signs gives sum +-P_i = 0 — this is Semaev's theorem (2004) and carries directly; (A2) multiplicity bookkeeping of sign patterns — elementary; (A3) absence of twist/y=0 strata — follows from n prime (no 2-torsion) and X subset x(E(F_p)). Theorem B (structure): if N_3(X) >= K B^2 (equivalently #{a+b=c} >= K|A|^2 for A = log Y) then by Cauchy-Schwarz E(A) >= K^2 |A|^3, and Balog-Szemeredi-Gowers plus Green-Ruzsa (Freiman in Z/n, n prime) give A' subset A, |A'| >= K^{-O(1)}|A|, inside a GAP of rank O(K^{-O(1)}) hmm rank bounded by a function of K only, size <= K^{O(1)}|A|; Sanders' quasi-polynomial version sharpens the density loss to exp(-log^{O(1)}(1/K)). Obligations: (B1) BSG in Z/n — standard; (B2) Green-Ruzsa — standard; (B3) converting 'subset of a GAP' into 'anchor x stride base is extremal for pipeline yield' is NOT a theorem: it is an optimization over GAPs of bounded rank, and the exponents in B are unexplicit, so for K growing with B the rank bound degenerates. Claim C (the Omega(p^{2/3}) floor cannot be evaded by base geometry) does not follow from A+B: the floor is an enumeration-cost statement about S_m degree and B^m/n yield, and A+B only say that excess yield forces additive structure; C remains a heuristic. Hardest obligation: B3/C, i.e. any statement with explicit constants linking the GAP structure to the summation-polynomial cost model.

**Proof status.** provable-with-effort

---

## Ore-ring representation F_{p²}{τ} ≅ M_2(F_p) — priced to kill

**Disposition:** KILLED batch 1 (E8): span dimension 1, killed exactly as priced.

*id:* `rad-difference-algebra-models-rad-m51-3` · *angle:* `rad-difference-algebra-models-rad-m51` · *from:* mythos-5-1 (wave wave2) · *judge:* 2/5-ish (novelty 2, crazy -1, same_old 0, solid 1)

(a) The twisted polynomial ring F_{p²}{τ}, τ = p-Frobenius, τ² = 1, is the split cyclic algebra ≅ M_2(F_p): a non-residue-class representation of F_p as scalar matrices. Membership x ∈ x(FB) would be replaced by a τ-linear kernel test L_FB(x) = 0 with L_FB a linearized polynomial. But kernels of linearized polynomials are F_p-subspaces of F_{p²}; the F_p-span of x(FB) ⊂ F_p is F_p itself, so the minimal L vanishing on FB is X^p − X, whose kernel has size p, not 1536.

(b) Cost: replacement probe would be one τ-evaluation (~2 F_{p²} mults ≈ 10 ns) versus the 4.24 ns table probe, with selectivity 1 instead of 1536/p. Negative on both axes; 0 ns of pipeline work.

(c) 10-second script: compute the F_p-dimension of span{x(P) : P ∈ FB} and the degree of the minimal linearized polynomial vanishing on it. Gate (for survival): dimension 0 < d ≪ 31, which is impossible since any nonzero x already spans F_p.

(d) Kill: span = F_p (certain). Recorded so that τ-linear / additive-polynomial "smoothness" over the prime field is not re-proposed: every additive structure on F_p is trivial, and the only nontrivial τ-action lives on E(F_{p^k}) \ E(F_p), which the extension-embedding closure already prices out.

## Why there is no fourth or fifth lead

The angle's objects — ACFA, binding groups, σ-dimension polynomials, Ritt–Raudenbush, Hrushovski's difference-Galois algorithm — all act on the σ-*moving* part of a difference field. Our group is E^σ, the σ-constants: on it Frobenius is the identity on points, every translation is an automorphism of degree-2 pullback, and the pseudofinite dichotomy (Hrushovski: field-like / modular / trivial) lands the walk's coincidence structure in the field-like case with no modular (group-like) component that could carry probe-free relations. Binding groups of the descent fibers {r : x(T − rG) ∈ FB} are internal to the fixed field and hence trivial; σ-linear recurrences on E(F_p) ≅ Z/n are commutative scalars because the group is cyclic of prime order; the only non-algebraic ingredient, the hash, is definable in (Z,+,<,bits), not in the field, so no difference-algebraic structure theorem reaches it. Leads 1–3 are therefore certificates that convert this paper closure into measured closure for ≤ 2 minutes of local compute. Nothing in this angle replaces the factor base, the walk, the probe, the descent, or the group representation; I would not spend a stage row on it beyond the certificates above.

**Experiment.** 10-second PARI/GP script: (1) build FB (B = 1536 points) by the production rule; (2) compute the F_p-dimension of span{x(P) : P in FB} inside F_p (it is 1 the moment any x(P) is nonzero); (3) compute the minimal p-linearized polynomial L over F_{p^2} vanishing on the F_p-span of x(FB), via the subspace polynomial prod_{v in V}(X - v), and record its tau-degree; (4) microbenchmark one tau-evaluation of a degree-1 linearized polynomial in F_{p^2} (two F_{p^2} multiplications) against the existing 4.24 ns table probe, 10^7 iterations each. Log: dimension d, tau-degree of L, kernel size, ns/eval for both probes, selectivity (kernel size)/p. Budget: under 1 minute total.

**Measurable gates.**
- survival gate (expected to fail): 0 < d < 1, i.e. a proper nonzero F_p-subspace of F_p containing x(FB), which does not exist
- kernel of the minimal L vanishing on x(FB) has size <= 2B = 3072 (expected: size p)
- tau-evaluation cost <= 4.24 ns (expected: ~10 ns)

**Kill.** d = 1 (span{x(FB)} = F_p) and minimal L = X^p - X with kernel of size p = 2^31 - 1 (selectivity 1 instead of 1536/p); this is certain. Record the measured ns/eval so additive/linearized-polynomial smoothness over the prime field is not re-proposed.

**What a proof will require.** Theorem: for any nonempty S subset of F_p containing a nonzero element, the smallest F_p-subspace of F_{p^2} containing S is F_p, and the unique monic p-linearized polynomial of least tau-degree vanishing on S whose root set is F_p-linear is X^p - X; hence any tau-linear membership test for S accepts all of F_p. Obligations: (1) F_p is one-dimensional over F_p (trivial). (2) Roots of a p-linearized polynomial over F_{p^2} form an F_p-subspace, and the subspace polynomial of V has degree |V| (Ore 1933, Lidl-Niederreiter Thm 3.50). (3) Identification F_{p^2}{tau} = M_2(F_p) with F_p as scalars (standard split cyclic algebra). Hardest obligation: none; every step is textbook.

**Proof status.** provable-now

---

## QM-unit (Fuchsian) walk on E×E — the one non-commutative action that reaches points

*id:* `rad-quaternion-higher-structure-rad-m52-1` · *angle:* `rad-quaternion-higher-structure-rad-m52` · *from:* mythos-5-2 (wave wave2) · *judge:* 2/5-ish (novelty 2, crazy -1, same_old 0, solid 1)

**(a)** Since Z[π] ⊂ O_K with K = Q(√D), D = t²−4p = −8 574 022 467 (t = −3989), any indefinite quaternion algebra B/Q split by K (every ramified prime of B non-split in K) embeds in M₂(K) ⊂ End(E×E). A maximal order O ⊂ B then acts on E(F_p)² ≅ Z[π]/(π−1)² = (Z/n)² through the reduction O → M₂(Z/n), π ↦ 1, and by strong approximation O¹ surjects onto SL₂(Z/n). Units of small height act as (P,Q) ↦ (aP+bQ, cP+dQ) with det 1: a non-scalar, non-sign endomorphism action with trivially verified witness (the matrix itself), replacing the relation walk's step function by a non-commutative one.

**(b)** Stage row "relation walk": incumbent 72 704 trials × ≈72 ns. A unit with |a|,|b|,|c|,|d| ≤ 8 costs ≈12 affine ops ≈ 9 mults each (batched inverse) ≈ 330 ns/step, i.e. 4.6× per trial. Hit probability per probe is a function of B alone (measured), so the only lever is rank-per-hit: incumbent 49/85 = 0.58, ceiling 1.0 ⇒ at most 1.73× fewer trials. Constant-factor, bounded 1.73× gain against 4.6× cost. Units with entries in {0,±1} ([[1,1],[0,1]], [[0,−1],[1,0]]) reproduce exactly the pair-graph/signed-pair steps already measured.

**(c)** Half day: pick the least discriminant B admissible by (D/2),(D/3),(D/5) (pari `kronecker`); enumerate 64 units of O¹ with coordinates ≤ 8 in a Z-basis of O; reduce to SL₂(Z/n) via the explicit B ⊗ K ≅ M₂(K); run 72 704 steps of the unit walk on pairs from the 48×32 base, probing the first coordinate in the existing pair table. Measure: ns/step, hits, rank per hit, trials to rank 49. Gate: trials-to-rank-49 ≤ 15 800 (= 72 704/4.6).

**(d)** Kill if rank-per-hit ≤ 1.0 (forced) or ns/step ≥ 150 — i.e. the gate is arithmetically unreachable; the run converts a paper bound into a measured negative and closes non-commutative actions on E^m.

**Experiment.** Half day in PARI/GP plus a C microbenchmark. (1) Verify t = p + 1 - n = -3989 and D = t^2 - 4p = -8574022467; factor D, get the conductor f and D_K. (2) Choose the smallest discriminant quaternion algebra B/Q whose ramified primes are all non-split in K (kronecker(D, l) != 1 for l in {2,3,5,7,11,13}), with an even number of ramified primes; build it with alginit, take a maximal order via algmaximalorder-style construction, enumerate all units of reduced norm 1 with coordinates |c_i| <= 8 in a Z-basis (bounded enumeration, expect a few hundred; keep 64 of smallest height). (3) Fix an explicit splitting B tensor K = M_2(K) (algsplittingmatrix with K adjoined) and reduce entries through O_K -> O_K/(pi - 1) = Z/n to get 64 matrices in SL_2(Z/n); check det = 1 mod n and that the group they generate is all of SL_2(Z/n) (test on random vectors / order statistics). (4) C: run 72,704 steps of the unit walk on pairs from the 48 x 32 base (step = apply a unit chosen by hash to (P,Q) in E(F_p)^2, with batched inversion), probing x of the first coordinate in the existing pair table; log ns/step, hits, rank of the accumulated relation matrix per hit, trials to reach rank 49, and the empirical hit rate against 2B/p. Also run the same harness with the two {0,+-1} units to confirm it reproduces the measured pair-graph/signed-pair numbers.

**Measurable gates.**
- ns/step <= 150
- trials-to-rank-49 <= 15,800 (= 72,704/4.6, the break-even against the 4.6x step cost)
- rank-per-hit >= 0.9 over the first 60 hits
- empirical hits/trial within 3 sigma of 2B/p (walk is equidistributed; otherwise the measurement is invalid)

**Kill.** rank-per-hit <= 1.0 is forced (one row per hit), so trials-to-rank-49 >= 49 * p/(2B) ~ 34,000 in expectation and the 15,800 gate is arithmetically unreachable; the run also kills if measured ns/step >= 150. Expected: ns/step ~ 330, trials-to-rank-49 ~ 42,000, so the lead closes as a measured constant-factor negative on non-commutative actions on E^m.

**What a proof will require.** Theorem to prove: for any step rule on E(F_p)^2 given by elements of SL_2(Z/n) (in particular images of O^1 under strong approximation) with the x-probe applied to one coordinate, (i) the expected number of trials to collect 49 independent relations is >= 49 * p/(2B) * (1 - o(1)), and (ii) each step costs at least two scalar multiplications by integers of absolute value up to 8 on E(F_p), i.e. >= 2 * (3 doublings + ~2 additions) affine ops. Obligations: (1) strong approximation: O^1 -> SL_2(Z/n) is surjective (Eichler/Kneser, proven). (2) Equidistribution of the walk: the Cayley graph of SL_2(Z/n) on a generic finite generating set is an expander (Bourgain-Gamburd 2008), hence hit probability per trial is 2B/p + exponentially small error after O(log n) burn-in. (3) rank per hit <= 1 (trivial: each hit contributes one row). (4) Lower bound on group operations per unit application: elementary count once the unit is fixed; a true lower bound over all addition chains is only needed up to constants. Hardest: making the Bourgain-Gamburd spectral gap explicit (numerical constant) for the specific 64 generators; without it the trial count bound is only asymptotic, which is enough for the negative but not for an exact constant.

**Proof status.** provable-with-effort

---

## Gross–Lucianovic ternary-form membership probe

*id:* `w3-quaternion-ii-4` · *angle:* `w3-quaternion-ii` · *from:* mythos-5-1 (wave wave3) · *judge:* 2/5-ish (novelty 2, crazy -1, same_old 0, solid 1)

(a) Maximal orders O ⊂ B_{q,∞} (q small, class number 1: q ∈ {2,3,5,7,13}) correspond to ternary quadratic forms T_O = nrd|_{O⁰}; optimal embeddings of imaginary quadratic orders Z[√−m] ↔ primitive representations T_O(v) = m. Index the factor base not by x but by the 3-vector v ∈ Z³ with T_O(v) = m(x) for a cheap injective map x ↦ m(x) = x + c; membership becomes a Fincke–Pohst short-vector search in a fixed 3-dim lattice (≈ 20 ns) replacing a hash/bitmap probe (≈ 50–100 ns with cache misses).
(b) Rows: per probe 1 reduction + ≤ 8 lattice candidates ≈ 20–40 ns; constant-factor ≤ 3× on the probe row. Not exponent-level.
(c) Build T_O for q = 2 (Hurwitz order), tabulate representation numbers r(m) for m ≤ 2·10⁵ (1 h), choose the 1536 x-values whose m(x) has r(m) = 24 exactly (unique up to units) and measure probe time on 10⁷ random x. Gate: ≤ 40 ns/probe with 0 false positives on the published corpus.
(d) Kill if a uniqueness-r(m) base of size 1536 is not reachable within m ≤ 10⁶, or if probe time ≥ the current bitmap-free hash probe.

**Experiment.** Tabulate r(m) for m<=10^6 on the trace-zero Hurwitz ternary form by direct enumeration; take the first 1536 m with r(m)=r_min (single unit orbit), base={m_i-c}. Implement the Fincke-Pohst probe with precomputed Cholesky data; time 10^7 random x plus all base x against an L1-resident 1536-entry open-addressing hash. Log ns/probe, candidates/probe, false positives/negatives. Budget 2 h.

**Measurable gates.**
- >=1536 values m<=10^6 with r(m)=r_min (orbit-unique representation)
- mean probe <=40 ns and <=8 enumerated candidates at the 99th percentile
- 0 false positives and 0 false negatives over 10^7 random x and all 1536 base x
- >=1.5x faster than the L1-resident 1536-entry hash probe (expected 8-12 ns), not merely the 256 MB bitmap

**Kill.** Fewer than 1536 orbit-unique m below 10^6, or mean probe time >= the L1-resident hash probe, or any false positive; the 50-100 ns bitmap comparison does not count as support.

**What a proof will require.** Statement: x in F iff r_T(x+c)=r_min, decided exactly by bounded enumeration. Obligations: (i) Fincke-Pohst completeness for a fixed positive-definite ternary form (standard); (ii) exactness of r(m) via Gauss/Siegel three-squares class-number formula or finite enumeration; (iii) injectivity of x->x+c (trivial). Nothing hard; the speed claim is purely empirical and constant-factor.

**Proof status.** provable-now

---

## Beurling–Selberg weighted base with a Weil-certified coverage threshold

*id:* `w3-rh-ii-6` · *angle:* `w3-rh-ii` · *from:* mythos-5-2 (wave wave3) · *judge:* 2/5-ish (novelty 2, crazy -1, same_old 0, solid 1)

(a) Replace $1_{[1,X]}$ by a Beurling–Selberg minorant $w$ with $\hat w$ supported on $|a|\le K$; then $\hat w_F(j)$ is a sum of $2K{+}1$ complete sums $K_j(a)$, each Weil-bounded by $r\sqrt p$, giving the *unconditional* $\min_T r_3^w(T)\ge B_w^3/n-(2K{+}1)r\sqrt p\,B_w$. Nonvacuous iff $B_w\gtrsim p^{3/4}$: certified coverage sits above the generic exponent. Replaces: the probe's sharp acceptance by weights, and the empirical coverage test by a certificate.

(b) Weights: free at probe time; certificate arithmetic: zero. Exponent-level statement (negative): certified coverage threshold exponent 3/4.

(c) Measure actual $\max_j|\hat w_F(j)|$ (lead-1 sampler, 2 s) for sharp vs smoothed edges at $X$ fixed; Gate: smoothing lowers the sup by ≥20% (Erdős–Turán edge tails removed) and raises the fraction of targets with $r_4\ge1$ measurably.

(d) Kill, by arithmetic, as a certificate at $B=1536\ll p^{3/4}\approx10^7$; kill as a constant-factor device if the sup drops <20%.

**Experiment.** Fix X=1536. Build Beurling-Selberg minorants w_K for K in {4,16,64}; with the lead-1 sampler compute sup_j |hat w_F(j)| and sup_j |hat 1_F(j)| over 10^4 random j (2 s each). Then over 10^4 targets count fraction with r_4 >= 1 under sharp vs weighted acceptance. Log sups, K, sum of weights B_w, fractions. Budget 30 min.

**Measurable gates.**
- sup_j |hat w_F(j)| / sup_j |hat 1_F(j)| <= 0.8 for some K <= 64
- fraction of targets with r_4 >= 1 rises by >= 2 percentage points (3 sigma at 10^4)
- B_w >= 0.9 B (minorant mass loss bounded)

**Kill.** Certificate: B^3/n - (2K+1) r sqrt(p) B < 0 at B=1536 for every K >= 1 (true: 1536^2 ~ 2^21 << r sqrt(p) n ~ 2^47) — killed as certificate. Constant-factor: sup drop < 20% at all K.

**What a proof will require.** Statement: min_T r_3^w(T) >= B_w^3/n - (2K+1) r sqrt(p) B_w. Obligations: (i) Selberg minorant with hat w supported in [-K,K] — classical; (ii) Weil/Deligne bound |K_j(a)| <= r sqrt(p) for the elliptic Kloosterman sum — Katz; (iii) triangle inequality. All carried now; the result is provable but vacuous below B ~ p^(3/4). No proof route for the constant-factor claim.

**Proof status.** provable-now

---

## Sup-spectrum (Chung) coverage certificate for the k-fold sumset

*id:* `w3-operator-spectral-1` · *angle:* `w3-operator-spectral` · *from:* mythos-5-1 (wave wave3) · *judge:* 2/5-ish (novelty 2, crazy -1, same_old 0, solid 1)

(a) The convolution operator C_F f = 1_F * f on ℓ²(E(F_p)) ≅ ℓ²(Z/n) is diagonalised by the characters χ_a(P) = e^{2πi a·log P / n}, eigenvalues λ_a = Σ_{P∈F} χ_a(P). Since F = −F, all λ_a are real, and Chung's inequality gives, for every target T, r_k(T) ≥ B^k/n − λ_*^{k−2} B with λ_* = max_{a≠0}|λ_a|. This replaces the empirical "1024/1024 verified" coverage stage by a one-shot analytic certificate over all n targets, and simultaneously tests whether the x-interval base has any additive structure in the group (λ_* far from the Gaussian prediction √B·√(2 ln n) ≈ 39.2 × 6.56 ≈ 257).

(b) Stage rows: character sampling S = 2^16 random a; per a, 1536 multiplications a·ℓ_P mod n (logs are public benchmark data) + 1536 table-cosines ≈ 2 ns each → 2.0 × 10^8 ns ≈ 0.2 s one-time, off the per-target pipeline. Extreme-value extrapolation of λ_* from the sampled tail: 10^4 ns. Constant-factor (removes the verification stage only; the certificate is non-vacuous at k ≥ 10 for a generic base since λ_*^{k−2}B < B^k/n ⇔ λ_* < B^{(k−1)/(k−2)} n^{−1/(k−2)} ≈ 263 at k = 10).

(c) Experiment (≈1 min local): compute λ_a for 2^16 sampled a; fit a Gaussian with variance B to the empirical distribution; report λ̂_* and the K–S distance. Gate: λ̂_* ∉ [220, 300] — i.e. either anomalously flat (<200: base is spectrally designed, k-sum coverage certifiable at k ≤ 8) or anomalously peaked (>400: a hidden arithmetic progression in logs, exploitable as a smaller-k relation source).

(d) Kill: λ̂_* ∈ [220, 300] and K–S < 0.02. The interval base is spectrally generic; the certificate exists only at k ≥ 10, which no pipeline stage uses; close.

**Experiment.** Load the 1536 public logs ℓ_P; draw 2^16 uniform a∈[1,n−1]; compute λ_a=Σ_P cos(2πaℓ_P/n). Log histogram, λ̂_*=max|λ_a|, K–S distance to N(0,1536), Gumbel-extrapolated max over all n−1 characters, k_min=min{k: λ̂_*^{k−2}B<B^k/n}. Then run the exact sweep over every a by complex recurrence (3.3·10^12 mult-adds, multithreaded, ≈3 h) so λ_* is computed, not estimated.

**Measurable gates.**
- λ̂_*<200 or λ̂_*>400 on the 2^16 sample, confirmed by the exact all-a sweep
- K–S distance ≥0.02 against N(0,1536): visible non-Gaussian structure in {λ_a}
- if λ̂_*<200: certificate λ_*^{k−2}B<B^k/n non-vacuous at some k≤8
- if λ̂_*>400: the maximizing a exhibits ≥10 weight-2/3 relations above Poisson expectation

**Kill.** λ̂_* ∈ [220,300] with K–S <0.02, confirmed by exact sweep: base is spectrally generic, certificate non-vacuous only at k≥10 (at k=4, λ_*^2B≈10^8 ≫ B^4/n≈2600), which no stage uses; k=3,4 coverage stays empirical. Constant-factor lead, close.

**What a proof will require.** Statement: max_{a≠0}|λ_a|≤300 for this F, hence r_k(T)≥B^k/n−λ_*^{k−2}B for all T, k≥10. Obligations: (i) Chung's inequality — Fourier inversion on Z/n, known; (ii) the λ_* bound — finite exact sweep over all n−1 characters suffices for this instance. Hardest, not required here: p-uniform λ_* bound for x-interval bases (Bombieri–Vinogradov-type equidistribution of logs, open).

**Proof status.** provable-now

---

## Fredholm determinant / Ihara-type zeta of the factor-base Cayley graph as a relation-yield predictor

*id:* `w3-operator-spectral-4` · *angle:* `w3-operator-spectral` · *from:* mythos-5-1 (wave wave3) · *judge:* 2/5-ish (novelty 2, crazy -1, same_old 0, solid 1)

(a) Define ζ_F(z) = det(1 − z·C_F)^{−1} = Π_a (1 − zλ_a)^{−1}; its logarithmic derivative has Taylor coefficients Σ_a λ_a^m = n·Z_m (closed walks = all-weight zero-sum counts), and its radius of convergence is 1/B. The *second* singularity, at 1/λ_*, controls the sub-exponential correction to the number of weight-m zero sums and hence to the yield of m-summand decompositions: r_m(T) = B^m/n · (1 + O((λ_*/B)^{m−1})). This gives an exact, operator-level prediction of the relation yield at every (B, m) from one spectral sample, replacing further empirical B-sweeps (already closed as experiments) by a computed curve.

(b) Stage rows: reuse the 2^16-character sample (0.2 s); evaluating ζ_F's first 12 log-derivative coefficients: 2^16 × 12 × 2 ns = 1.6 ms. Constant-factor (it prices variants without running them); no per-target cost.

(c) Experiment (≈2 h): predict the 3- and 4-summand yields for B ∈ {512, 1024, 1536, 2048} from the spectral sample; measure actual yields with the existing S_3/S_4 stage on 10^4 probes each. Gate: predicted/measured within 3% at all eight points, and the predicted optimum B* for total charged time differs from 1536 by more than 10%.

(d) Kill: predictions agree with the Poisson model B^m/(m!·n) to within 1% everywhere (i.e. (λ_*/B)^{m−1} < 0.03, which the Gaussian λ_* ≈ 257 already implies at m ≥ 3), or the predicted B* is within 10% of 1536. Then ζ_F adds nothing beyond the Poisson heuristic; close.

## Why only four

The remaining operator-spectral candidates collapse on inspection and are recorded as pre-killed rather than padded: (i) the crossed product C(Z/n) ⋊ Z with τ(K_0) ∋ log T/n — the Rieffel-type projection is the orbit-segment projection, constructing it costs n/2 group operations ≈ 1.07 × 10^9 × 50 ns = 54 s ≈ 480× baseline; (ii) Lattès/Koopman transfer operators of x ↦ x([2]P) or of any endomorphism: since n is prime and odd, every endomorphism is a bijection on E(F_p), so the transfer operator is a permutation and its spectrum is the trivial cos(2πa·2^j/n); (iii) the p-adic continued-fraction/Mayer route: the only canonical lift of x ∈ F_p is the Teichmüller lift, whose second digit is the Fermat quotient, a multiplicative homomorphism of F_p^* with no relation to the group law — it reproduces the closed rational a/b and lifting negatives; (iv) Weil/Lefschetz index certificates for the box-restricted summation variety: the error term 2√p log p ≈ 2 × 10^6 exceeds B = 1536 by three orders, vacuous at this p; (v) the Toeplitz index (winding number of a ↦ λ_a) is identically 0 for F = −F.

**Experiment.** First record the identity Σ_T r_m(T)=B^m exactly, so ζ_F corrects no mean yield; its content is the second moment Σ_T r_m(T)²=n^{−1}Σ_a λ_a^{2m}. From the 2^16 sample predict mean and variance of per-target m-summand counts, m∈{3,4}, B∈{512,1024,1536,2048}; measure with the existing S_3/S_4 stage on 10^4 probes each (≤2 h). Log predicted/measured mean, variance/mean ratio, charged-time B*.

**Measurable gates.**
- measured mean yield within 3% of B^m/(m!n) at all eight points (sanity; carries no spectral content)
- measured variance/mean ratio of distinct-summand counts deviates from 1 by >5% somewhere AND matches the spectral second-moment prediction within 3%
- spectrally derived charged-time optimum B* outside [1382,1690]

**Kill.** Variance/mean within 5% of 1 (Poisson) at every (B,m) and B* within 10% of 1536. Expected: with λ_*≈√(2B ln n) the pointwise bound λ_*^{m−1}B exceeds B^m/n by factor n(λ_*/B)^{m−1}≫1, so ζ_F reprices nothing beyond Poisson. Close.

**What a proof will require.** Provable-now: trace formula r_m(T)=n^{−1}Σ_a λ_a^m χ_a(−T), giving Σ_T r_m=B^m and Σ_T r_m²=n^{−1}Σλ_a^{2m}. The lead's claimed mean correction (1+O((λ_*/B)^{m−1})) is false; Chung's pointwise bound is vacuous for m≤9. Moving forward needs pointwise r_3,r_4 control beyond Fourier methods — no existing tool; hardest and likely unattainable.

**Proof status.** provable-now
