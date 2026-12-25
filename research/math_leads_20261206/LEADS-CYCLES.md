# math_leads — cycle angles: Neron-Severi, K3, distributions (2026-12-07 21:19 UTC)

Three operator-directed angles (Neron-Severi group; K3 surfaces; Costa-style
distributions in arithmetic geometry), generated on mythos-5-2, judged on
mythos-5-1: 18 leads, 4 keeps. Notable cross-validation: two angles
independently predicted rho_{F_p}(Kum(E x E)) = 10 with d_X = D_K (the
Lefschetz/Tate check was judged a sanity drop but remains the cheapest next
experiment). Proposals only [pcc:unverified]; no speed claim.

---

## Kummer structures and Fourier–Mukai partners (Shioda–Mitani / HLOY)

*id:* `k3-surfaces-5` - *judge:* 4 (novelty 2, crazy 1, same_old 0, solid 1)

(a) T(Kum) = T(E×E)(2), where T(E×E) is the principal form of discriminant D. FM partners are indexed by the genus of this form (2^{μ(D)−1} genera, μ = #prime factors of D), and Kummer structures Kum(E×E) ≅ Kum(E×E_J) arise from classes J with J² = 1 (Shioda–Mitani: E_I × E_J ≅ E × E_{IJ}). A derived equivalence is a Hodge isometry on T realized by a moduli space of sheaves, never a point-level map; point-level transport between partners exists only through isogenies E → E_J of degree N(J).
(b) Walking the single-cycle crater to a partner costs Vélu at the smallest split prime ℓ_min ≈ O(ℓ_min²) field ops per step; reaching a 2-torsion class costs ≥ 11596/2 steps ≈ 5800·ℓ²·3 ns; the induced correspondence on E has degree N(J) ≥ 2.14·10⁹.
(c) Factor D; compute μ, number of genera, Cl[2] (cyclic ⇒ ≤ 2 since 11596 = 4·2899, so exactly one non-trivial Kummer structure), smallest split ℓ, and the minimal norm of ideals in the non-trivial square class.
(d) Kill if no partner is connected by a correspondence of degree < 2¹⁰ (certain: all norms ≥ p/4 up to the crater distance).

**Experiment.** Factor t²−4p=−8574022467=9·D_K; verify 3 inert in O_K (conductor 3). Compute μ(D_K), genera 2^{μ−1}; Cl[2]≅Z/2 forces D_K=−qr; minimal norm in the order-2 class from its reduced ambiguous form (q,q,c); smallest split ℓ; Vélu cost of the 5798-step walk to the antipodal curve E_J.
**Gates.** exactly two genera, hence one nontrivial Kummer structure Kum(E_J×E_J) | order-2 class contains an ideal of norm <2^10 (iff min(q,r)<1024) | some E→E_J→E composite not in O_K (impossible since End(E)=O_K)
**Kill.** Kill regardless of degree: every E→E_J→E composite is in O_K and acts as a scalar on cyclic E(F_p); a cheap partner only reproduces the ordinary q-isogeny of lead 2. The stated 'norms ≥ p/4' kill is false when D_K has a prime factor <1024, but harmless.
**Proof requirements.** Shioda–Mitani E_I×E_J≅E×E_{IJ}; T(Kum)=T(E×E)(2); FM partners indexed by the genus (HLOY). Derived equivalences induce no point-level maps (moduli-of-sheaves kernels), so transport is only via isogenies of degree N(J). Scalar action: End(E)⊗Z/n→End(E(F_p))=Z/n.
**Proof status.** provable-now

---

## Crater cycles as cheap non-scalar endomorphisms

*id:* `neron-severi-4` - *judge:* 3 (novelty 2, crazy 0, same_old 0, solid 1)

(a) Cl(O_K) is cyclic of order 11596 = 2²·13·223. A split prime ℓ whose ideal class has order d gives a non-backtracking cycle of d rational ℓ-isogenies returning to E, i.e. α ∈ O_K∖Z with N(α) = ℓ^d, evaluable in ~6dℓ mults rather than ~10⁵ for √Vélu at the minimal degree. Constraint ℓ^d ≥ 238167291 plus d | 11596 leaves (d,ℓ) ∈ {(13, 5..13), (26, 3..), (52, 3)}; (d,2) is excluded by trivial 2-torsion.

(b) If found: ℓ=5,d=13 costs ~390 mults ≈ 1 scalar mult; ℓ=3,d=26 ≈ 470. Use: 2-dimensional GLV decomposition k = k₁+k₂λ_α with |k_i| ≈ 2¹⁶, saving ≈ 30–40% on the scalar-multiplication-bound stages (descent/linear-algebra verification), ≤1.5× constant, nothing on rho or relation generation.

(c) For ℓ ∈ {3,5,7,11,13,17,19,23} split in K: compute ord([𝔩]) in Cl via the Hecke action (modular polynomial walk on the crater, ≤11596 steps × Φ_ℓ root-finding ≈ seconds each). Measurement: the table (ℓ, d, 6dℓ). Gate: some d | 11596 with 6dℓ ≤ 800 mults.

(d) Kill if no ℓ ≤ 23 has order in {13, 26, 52}; prior probability ≈ 8 × 64/11596 ≈ 4%.

**Experiment.** Compute Cl(O_K) for D_K=(t²−4p)/9=−952669163 (9 | t²−4p, so conductor 3) via PARI quadclassunit; for each split ℓ≤23 get ord([𝔩]) by qfbpow (milliseconds). For any d∈{13,26,52}: realize the cycle by d Vélu ℓ-steps, confirm return to j(E) and trace of the composite; benchmark 2-GLV with λ_α against double-and-add on 10⁴ scalars.
**Gates.** some split ℓ≤23 with ord([𝔩])∈{13,26,52} and 6dℓ≤800 | Vélu chain returns to E; composite has N=ℓ^d and trace predicted by 𝔩^d=(α) | GLV decomposition with |k_i|≤2^17 and ≥25% measured saving on descent/verification stages
**Kill.** No split ℓ≤23 has class order in {13,26,52} (prior ≈4%); or realized chain costs >2 scalar mults; or GLV saving <15%. Rho and relation generation are untouched either way.
**Proof requirements.** Class orders are exact finite computations (certify h unconditionally via bnfcertify or explicit qfbpow identities). The chain equals [α] up to automorphism by CM theory (Deuring lifting, 𝔩^d principal). GLV saving is empirical; the 30–40% figure needs the measured constant and the two-dimensional lattice reduction bound.
**Proof status.** provable-now

---

## Hecke intersection matrices on E_i × E_j: minimal-degree transport

*id:* `neron-severi-5` - *judge:* 3 (novelty 2, crazy 0, same_old 0, solid 1)

(a) NS(E_i×E_j) ≅ Z² ⊕ Hom(E_i,E_j), a rank-2 lattice isometric to the fractional ideal 𝔞_j𝔞_i⁻¹ with norm form; its minimum is the cheapest isogeny between crater curves, i.e. the first coefficient a of the reduced form of that class. The Hecke class T_ℓ is the sum of ℓ+1 graphs and the full intersection matrix over the crater is the Gram matrix of this "class-group distance".

(b) Reduced forms of discriminant D ≈ −8.6×10⁹ have a ≤ √(|D|/3) ≈ 5.4×10⁴ with median ~10⁴, so a random crater pair needs a ~10⁴-degree isogeny (~6×10⁴ mults); only ℓ-neighbour hops are cheap. Transporting a factor base to E_j and back costs ≥ 12ℓ per point and relations pull back as φ̂-images: no new relations, pure overhead.

(c) Compute the 11596 reduced forms (PARI, seconds), histogram of a, and the Gram matrix for a 50-curve ℓ-ball around E. Measurement: fraction of crater pairs with a ≤ 100. Gate: a sub-ball of ≥ 1000 curves mutually connected by degree ≤ 100 (would allow a cheap "multi-curve" factor base).

(d) Kill if that fraction is < 1% (expected ≈ 100/5.4×10⁴ ≈ 0.2%).

**Experiment.** List all 11596 reduced forms of D_K=−952669163 (bounds shrink: a≤√(|D_K|/3)≈1.8·10⁴); histogram first coefficients. For a 50-curve ℓ_min-ball, Gram matrix G_ij = minimum of the reduced form of 𝔞_j𝔞_i^{-1}. Build graph with edge iff G_ij≤100, find maximal cliques; verify one edge by an explicit Elkies/Vélu isogeny of that degree.
**Gates.** fraction of classes with minimum ≤100 is ≥1% (prediction 1–2%, borderline) | a clique of ≥1000 crater curves pairwise joined by degree ≤100 | transport plus pullback cost per relation below 12ℓ_min mults
**Kill.** Clique gate fails (certain: if S is the set of classes with minimum ≤100, any set with all pairwise quotients in S has size ≤|S|+1≲250); or histogram fraction <1%.
**Proof requirements.** Hom(E_i,E_j) ≅ 𝔞_j𝔞_i^{-1} with degree = norm is standard, so NS minimum is the class minimum. #{classes with a≤A} ≤ Σ_{a≤A} #{b: b²≡D mod 4a} is elementary. Clique bound is pigeonhole. Pulled-back relations are relations under φ̂φ=[deg φ], so no new relations arise.
**Proof status.** provable-now

---

## Genus-2 curves on Kum and (n,n)-gluings (Frey–Kani)

*id:* `k3-surfaces-6` - *judge:* 3 (novelty 2, crazy 0, same_old 0, solid 1)

(a) A genus-2 C with Jac(C) ≅ E×E arises from an anti-isometry ψ: E[n] → E[n] not induced by O_K/n. For n = 2: O_K/2 = F₄ (2 inert), the three transpositions in GL₂(F₂) qualify, but none commutes with Frobenius (order 3), so the three (2,2)-curves are conjugate over F_{p³} — no F_p-rational (2,2)-split C. Any E ← C → E correspondence composes to an element of O_K, hence an integer on E(F_p) (the measured scalar identity).
(b) Over F_{p³}: 93-bit arithmetic, ≈30× slower per op, and relations drawn from E(F_{p³}) do not project to F_p points — exponent-level loss. (3,3) and (5,5) over F_p: cost of the check is one division-polynomial factorization (degree 4, resp. 12).
(c) Factor ψ₃, ψ₅ over F_p to get Frobenius on E[3], E[5]; compute (O_K/3)^*, (O_K/5)^* (3,5 split or inert from χ_D) and count Frobenius-commuting anti-isometries outside them; for each rational C found, compute the induced element of O_K.
(d) Kill if every rational (n,n)-curve (n ≤ 7) induces an integer on E(F_p) — predicted by (a).

**Experiment.** Factor ψ₃, ψ₅, ψ₇ over F_p; obtain Frobenius matrices π_n on E[n] from the root fields. Enumerate M∈GL₂(F_n) with det M=−1, πM=Mπ, M∉(O_K/n)^* (note 3 | [O_K:Z[π]], so π₃ may be scalar and many M commute). For each M build C by Kani gluing and compute both E→Jac(C)→E composites as elements of O_K.
**Gates.** count of Frobenius-commuting non-O_K anti-isometries for n∈{3,5,7} | a rational C whose induced correspondence is a non-integer α∈O_K with N(α)=n² (impossible: non-integer norms ≥|D_K|/4≈2.4·10⁸) | any induced map acting non-scalarly on E(F_p)
**Kill.** Kill now: End(E)=O_K and E(F_p) cyclic of prime order n ⇒ every E→C→E correspondence is an endomorphism acting as an integer mod n; N(α)=n²≤49 forces α=±n. Existence of rational (3,3)-curves (likely, since π₃ commutes with everything if scalar) does not revive the lead.
**Proof requirements.** Frey–Kani: Jac(C)≅E×E with (n,n)-polarization ↔ anti-isometry E[n]→E[n] not induced by an isogeny, plus Kani's non-degeneracy criterion. Rationality ⇔ Galois equivariance of ψ. Scalar statement from End(E)→End(E(F_p))=Z/n. Norm bound: non-integer α∈O_K has N(α)≥|D_K|/4.
**Proof status.** provable-now
