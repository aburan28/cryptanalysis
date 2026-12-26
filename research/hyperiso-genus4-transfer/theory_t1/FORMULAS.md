# FORMULAS.md — (2,2,2,2)-isogeny walks in the level‑2 theta model (genus 4)

Written 2026‑11‑29 for a SageMath implementation of a (2,2,2,2)-isogeny walk between 4‑dimensional
ppavs over F_q (q odd), starting from a hyperelliptic genus‑4 Jacobian, in level‑2 theta coordinates.

**Tags.** `[V]` = verified‑from‑source‑text (quoted from a PDF downloaded and converted in this directory:
`hps.txt`, `lehavi.txt`, `dartois.txt`, `cosset_robert_niveau.txt`, `guardia_0610315.txt`,
`vincent_1603.03832.txt`). `[W]` = verified from a web page / README / search snippet (no PDF).
`[D]` = derived here (own construction or numerical check; scripts in this directory). `[R]` = recalled,
uncertain. `[N]` = not obtained — stated explicitly rather than guessed.

**Files here.** PDFs + `pdftotext -layout` outputs of: Hanselman–Pieper–Schiavone (HPS) arXiv:2402.03160v4
(3 Jun 2026, the expanded version); Lehavi arXiv:1001.1237v4; Dartois arXiv:2407.15492v2 (= ePrint 2024/1180,
J. Algebra 683 (2025)); Cosset–Robert (author's version of Math. Comp. 84 (2015) 1953–1975); Guàrdia
arXiv:math/0610315; Balakrishnan–Ionica–Lauter–Vincent arXiv:1603.03832v2. Scripts (own, numerically verified
constructions): `find_basis.py`, `dictionary_g4.py`, `count_lagrangians.py`, `igusa_choices.py`,
`thomae_check_g4.py`, `thomae_check_genus.py`.

---

## 0. Corrections to the premises of the request (read first)

1. **Number of kernels.** The number of maximal isotropic subgroups (Lagrangians) of (Z/2)^{2g} is
   ∏_{i=1}^{g}(2^i+1): 3, 15, 135, **2295** for g = 1,2,3,4. So in dimension 4 there are **2295**
   (2,2,2,2)-isogeny kernels, not 135 (135 is the dimension‑3 count). Verified by exhaustive enumeration
   (`count_lagrangians.py`: 2295 Lagrangians among the 200 787 four‑dimensional subspaces of F_2^8). `[D]`
   "2^g × (#kernels)" = 16·2295 = 36 720 if one counts (kernel, compatible codomain theta structure) pairs.
2. **What the Hadamard transform of the squares gives.** It gives the *dual* theta null point of the
   codomain, equivalently the *squares* of the codomain null point: (H b)_χ² = (H a²)_χ. The codomain
   null point b itself needs 2^g − 1 = 15 square roots with constrained signs (Dartois, Prop. 15 and
   Remark 18) unless 8‑torsion points above a kernel basis are known. The formula
   "b_ε = 2^{-g/2} Σ_δ (−1)^{ε·δ} a_δ²" is not correct as a formula for the level‑2 null point of the
   codomain; it is (up to the irrelevant projective scalar 2^{−g/2}) the formula for the **dual** null
   point U_ε = Σ_δ (−1)^{ε·δ} a_δ². See §2.2. `[V]`
3. **Attributions.** ePrint 2024/1180 / arXiv:2407.15492 is **P. Dartois alone**, "Fast computation of
   2‑isogenies in dimension 4 and cryptographic applications" (J. Algebra 683, Dec. 2025). The paper
   "An Algorithmic Approach to (2,2)‑isogenies in the Theta Model …" is **Dartois–Maino–Pope–Robert**,
   ASIACRYPT 2024 (ePrint 2023/1747) and is about **dimension 2**. `[W]` Poor's relevant works are
   "The hyperelliptic locus", Duke Math. J. 76 (1994) 809–884 and "Schottky's form and the hyperelliptic
   locus", Proc. AMS 124 (1996) 1987–1991 `[W]`; I found **no** work titled "The Schottky form in genus 4"
   (thesis or paper) by Poor — `[N]`.
4. **Schottky form.** All sources give J as a degree‑16 polynomial in the **136 even theta constants**
   (Schottky / Igusa). I found no source listing J directly as a polynomial in the 16 first‑kind
   constants; the standard route is duplication formulas (§3.3). `[N]` for the explicit 16‑variable polynomial.
5. **Roots in Thomae.** For g ≥ 2 the classical formula is for the **fourth power**; the 16 level‑2
   constants of a hyperelliptic Jacobian over F_q are *not* F_q‑rational in general: generically they live
   over F_{q^2} (q ≡ 3 mod 4) or F_{q^4} (q ≡ 1 mod 4) (§1.4). `[D]`

---

## 1. Thomae / Mumford formulas for a hyperelliptic Jacobian (g = 4)

### 1.1 The 2‑torsion dictionary (Mumford–Poor)

`[V]` Balakrishnan–Ionica–Lauter–Vincent, arXiv:1603.03832, §3–4 (exposition of Mumford, Tata II, and
Poor, Duke 1994).

* Curve `y² = f(x)`, `f` of degree `2g+1`, branch points `P_1,…,P_{2g+1},P_∞`; `B = {1,…,2g+1,∞}`.
* `G_B := {S ⊆ B : #S ≡ 0 (mod 2)}/{S ∼ S^c}` is a group under symmetric difference `∘`, of order
  `2^{2g}`, so `G_B ≅ (Z/2Z)^{2g}` (Def. preceding 3.1). To `S` even one associates the 2‑torsion point
  `e_S = Σ_{i∈S} P_i − (#S) P_∞` (eq. (2)); `AJ(e_S) = (η_S)_2 + Z (η_S)_1` defines a map `η ∈ Ξ_g`.
* **Definition 3.3 (following Poor).** `Ξ_g` = maps `η : P(B) → ½Z^{2g}` with (1) `η({∞}) = 0`;
  (2) `η(S) = Σ_{i∈S} η({i})`; (3) `η(S) = η(S^c)` and `G_B ≅ ½Z^{2g}/Z^{2g}` is a group isomorphism;
  (4) `e_2(η(S_1),η(S_2)) = (−1)^{#(S_1∩S_2)}` for even `S_i` (with `e_2(ξ,ζ) = exp(4πi ξᵗJζ)`);
  (5) there is `U_η ⊂ B`, `#U_η ≡ g+1 (mod 4)`, with `e_*(η(S)) = (−1)^{(g+1−#(S∘U_η))/2}` for even `S`
  (`e_*(ξ) = exp(4πi ξ_1ᵗξ_2)`). Remark: `U_η = {i ∈ B∖{∞} : e_*(η({i})) = −1} ∪ {∞}`.
* **Proposition 3.5 (Poor, Lemma 1.4.13).** Any tuple `α_1,…,α_{2g+1} ∈ ½Z^{2g}/Z^{2g}` that spans,
  sums to 0 and satisfies `e_2(α_i,α_j) = −1` for `i ≠ j` ("asygetic basis") gives a class of maps in
  `Ξ_g` via `η_i ≡ α_i`, `η_S = Σ_{i∈S} η_i`; this is a bijection.
* **Proposition 3.8 (Igusa, Theta functions Ch. V §6).** `Sp_{2g}(Z)/Γ_2` acts freely and transitively
  on the classes in `Ξ_g`. (So a labeling of the branch points + a symplectic basis = a level‑2 structure;
  any symplectic isomorphism `G_B ≅ F_2^{2g}` is a valid `η`.) `[D]` I checked that the symplectic
  isomorphism of §1.3 below satisfies property (5) for all 511 even subsets (`dictionary_g4.py`).
* **Theorem 4.2 (Poor, Main Theorem 2.6.1; "Mumford–Poor vanishing criterion").** For symplectically
  irreducible `Z ∈ H_g` and `η ∈ Ξ_g`: `Z` is the period matrix of a hyperelliptic Jacobian with `η`
  associated to it **iff** for all even `S ⊆ B`:
  `ϑ[η_S](Z) = 0 ⟺ #(S ∘ U_η) ≠ g+1`.
  (For g = 3 Igusa: exactly one even theta constant vanishes — Thm 5.1.) `[V]`
  `[D]` Census for g = 4 with the `η` of §1.3: 126 even subsets with `#(S∘U) = 5` (non‑vanishing even
  characteristics), **10** even with `#(S∘U) ≠ 5` (the vanishing even theta nulls of a hyperelliptic
  genus‑4 Jacobian), 120 odd. 126 = C(10,5)/2 = number of 5+5 partitions. `[D]`

### 1.2 Thomae's formula — exact statements

* **(M) Mumford, Tata Lectures on Theta II, Ch. III, Theorem 8.1** as quoted in Vincent et al., **Theorem 4.4**:
  "Let `Z` satisfy the Vanishing Criterion for a map `η ∈ Ξ_g`. Then for all sets `S ⊆ B − {∞}`, `#S` even,
  and with notation as above [`a_i = x(P_i)`, `i = 1..2g+1`, finite], there is a constant `c` independent of
  `S` such that

  `ϑ[η_S](Z)^4 = 0` if `#(S ∘ U_η) ≠ g+1`;
  `ϑ[η_S](Z)^4 = c · (−1)^{#(S∩U_η)} · ∏_{i∈S∘U_η, j∈B−S∘U_η−{∞}} (a_i − a_j)^{−1}` if `#(S ∘ U_η) = g+1`.

  (product over all 5·4 = 20 pairs `(i,j)` with `i` in the partition set `T = S∘U_η` and `j` in its
  finite complement). Period matrix normalized by `∫_{A_i} ω_j = δ_ij`." `[V]`
* **(G) Guàrdia, arXiv:math/0610315, Theorem 4.2** ("standard Thomae's formula", attributed to Thomae
  1870 p. 222 and Fay): curve `Y² = f(X) = ∏(X−α_i)` (degree 2g+2), basis `ω_j = x^j dx/y`, period matrix
  `(Ω_1, Ω_2)`, `Z = Ω_1^{-1}Ω_2`, `J(C) = C^g/(1_g | Z)`, `Π` the normalized degree `g−1` Abel–Jacobi map.
  "Fix a partition `{W_1,…,W_{g+1}} ∪ {W'_1,…,W'_{g+1}}` of the Weierstrass points and the even 2‑torsion
  point `w_e = Π(W_1 + … + W_{g+1} − 2W)`. Define `G_{w_e,1}(X) = ∏_{i=1}^{g+1}(X−α_i)`,
  `G_{w_e,2} = f/G_{w_e,1}`. Then

  `θ[w_e](Z) = (2π)^{−g/2} · √(det Ω_1) · (Δ(G_{w_e,1}) · Δ(G_{w_e,2}))^{1/8}`,

  `Δ(·)` = discriminant of the polynomial." I.e. `θ^4 = ±(2π)^{−2g} det(Ω_1)^2 · V(T)·V(T^c)` with
  `V(T) = ∏_{i<j∈T}(α_i−α_j)` (factors involving ∞ dropped). `[V]`
* **(E) Eilers, arXiv:1707.08855, Theorem 2.3 (First Thomae theorem)**: `θ[ε(I_0)] = ε (det A / (2^g π^g))^{1/2}
  ∇(I_0)^{1/4}`, `ε^8 = 1`, `I_0 ∪ J_0` a partition of the finite branch points, `A` the first‑half period
  matrix; "to find ε … the quickest way … is to compute the θ‑constants at very low precision." `[W]`
* `[D]` Consistency of (M) and (G): `V(T)·V(T^c)·∏_{i∈T, j∈T^c}(a_i−a_j) = ± ∏_{i<j ≤ 2g+1}(a_i−a_j)`
  (every pair of finite branch points occurs once), so the two forms differ by the common factor
  `±√Δ(f)`, absorbed in `c`.

So, projectively: **the fourth power of every non‑vanishing even theta constant is, up to a common
constant and an explicit sign (−1)^{#(S∩U_η)}, the product over the 20 cross‑differences of a 5+5
partition of the 10 branch points** (equivalently the product of the two Vandermondes). The 120 odd
constants vanish identically; the 10 remaining even ones vanish on the hyperelliptic locus.

### 1.3 A concrete level‑2 structure for g = 4 (`[D]`, own construction, verified numerically)

Basis of `G_B` (`B = {1,…,9,∞}`), for any g: `q_i = {2i−1, 2i}` and `p_i = {1,2,…,2i−1, 2g+1}` (i = 1..g).
Pairing `e_2(S,T) = (−1)^{#(S∩T)}`; verified: `e_2(p_i,q_k) = −1` iff `k = i`, `= +1` otherwise,
`e_2(p_i,p_j) = e_2(q_i,q_j) = +1`; the map `S ↦ (x;y)`, `S = Σ x_k q_k + Σ y_k p_k`, is a symplectic
isomorphism `G_B ≅ F_2^g ⊕ F_2^g` with `e_2(S,T) = (−1)^{x·y' + y·x'}` (`find_basis.py`). For g = 4
(`dictionary_g4.py`):

* `U_η = {1, 3, 5, 7, ∞}`.
* The 16 first‑kind characteristics `[ε/2; 0]` (second half 0) correspond to
  `S(ε) = ∪_{k : ε_k = 1} {2k−1, 2k}`; all 16 have `#(S(ε) ∘ U_η) = 5`, hence **none of the 16 first‑kind
  constants vanishes** for a hyperelliptic Jacobian in this structure, and `#(S(ε)∩U_η) = wt(ε)`.
* Partition `T(ε) = S(ε) ∘ U_η`, finite part `T(ε)∖{∞} = {2k−1 if ε_k = 0, 2k if ε_k = 1 : k = 1..4}`.

**Resulting formula for the 16 level‑2 constants** `a_ε := ϑ[ε/2; 0]` (combining (M) with this `η`):

`a_ε^4 = c · (−1)^{wt(ε)} · D_ε^{−1}`, `D_ε = ∏_{i∈T_ε, j∈{1..9}∖T_ε} (b_i − b_j)`, `T_ε = {2k−1 if ε_k=0 else 2k}`,

with `b_1,…,b_9` the finite roots of `f` (degree 9, `∞` the tenth branch point), `c` independent of `ε`.
Equivalent form (G): `a_ε^4 = c'·V(T_ε)·V(T_ε^c)` (up to sign), where `V(S) = ∏_{i<j, i,j∈S}(b_i−b_j)` is the
Vandermonde of the finite points of `S`, `T_ε` as above and `T_ε^c = ({1..9}∖T_ε)`; the two forms differ by
the common factor `±∏_{i<j≤9}(b_i−b_j)`. `[D]`
Examples: `ε = 0000 ↦ T = {1,3,5,7,∞}`, `e_1 ↦ {2,3,5,7,∞}`, `e_2 ↦ {1,4,5,7,∞}`, `1111 ↦ {2,4,6,8,∞}`.

The 10 vanishing even 2‑torsion points in this structure (subsets of `{1..9}` and coordinates `(x;y)`):
`{2,4,6,9}(1010;1110)`, `{2,4,6,7,8,9}(1011;1110)`, `{2,4,5,6,8,9}(1001;1101)`, `{2,4,8,9}(1011;1101)`,
`{2,6,8,9}(1001;1011)`, `{2,3,4,6,8,9}(1101;1011)`, `{1,2,4,6,8,9}(0101;0111)`, `{4,6,8,9}(1101;0111)`,
`{1,3,5,7}(1010;1111)`, `{2,4,6,8}(0101;1111)` (`dictionary_g4.py`). `[D]`

### 1.4 Which roots, which signs

* **Fourth roots.** `a_ε = c^{1/4}·ζ_ε·(−1)^{wt(ε)/…}D_ε^{−1/4}`: each of the 16 values is a fourth root
  (ζ_ε ∈ μ_4); only the projective point `(a_ε) ∈ P^15` matters, so fix `a_0` and take the 15 ratios
  `(±D_0/D_ε)^{1/4}`. `[D]`
* **Signs.** The 16 signs/4th‑roots‑of‑unity are *not* free: the correct ones are determined by Riemann's
  addition/duplication identities among the theta constants. For genus 2, Cosset–Robert §5.1 give the
  explicit recipe: "Thomae's formulae [31, III.8] give relations between the roots of f and the fourth power
  of the theta constants … With the possible use of an element of Γ′(2)/Γ′(2,4) we can take the square roots
  of the following quotients in an arbitrary way: (Θ_1/Θ_0)^4, (Θ_2/Θ_0)^4, (Θ_4/Θ_0)^4, (Θ_8/Θ_0)^4.
  The other squares … are given by the formulae … to get the variety A in level 4 we can take arbitrary
  square roots of each quotient." `[V]` HPS's repository has `signs.m`: "uses Riemann's formula to correct
  the signs of the thetas that has been lost due to taking squares of thetas." `[W]`
  For genus 4 I did **not** obtain an explicit sign recipe. `[N]` Eilers' suggestion is numerical. `[W]`
* **Field of definition** `[D]`. The classes of `(−1)^{wt ε} D_ε` in `F_q^*/(F_q^*)^2` are generically
  distinct (`thomae_check_g4.py`, `thomae_check_genus.py`, primes ≡ 1 mod 4; same for g = 2, 3).
  Consequently: for `q ≡ 3 (mod 4)` the null point lies in `P^15(F_{q^2})` (every element of `F_q^*` is a
  fourth power in `F_{q^2}`); for `q ≡ 1 (mod 4)` generically in `P^15(F_{q^4})`, and it is in
  `P^15(F_{q^2})` only if all 16 classes agree (not generic). This matches the principle "the theta null
  point is rational when the 2n‑torsion is" (Cosset–Robert §5.5, `[V]`) and "When 2|δ, Θ_L is only
  determined up to signs" (Dartois §2.5 `[V]`), and the level‑2 structure being determined by a symplectic
  basis of `A[4]` (Dartois Thm 5.(ii) `[V]`). Note Cosset–Robert §5.4 claim "extension field of degree at
  most 2 if n = 2 or 4 if n = 4" for genus 2 `[V]` — my check shows this is not true for the hyperelliptic
  (Thomae) level‑2 structure when `q ≡ 1 (mod 4)`; their statement presumably refers to their Rosenhain
  normalization `[R]`.
* **Caveat on arithmetic in level 2.** Cosset–Robert §3: "When the level n is 2, then the embedding of the
  Kummer variety … is projectively normal if and only if the even theta constants … are not zero …
  This condition excludes Jacobians of hyperelliptic curves of genus g ≥ 3, we thus have to work with
  n = 4 to treat them." `[V]` (The vanishing ones are the 10 third‑kind characteristics above; the 16
  coordinates themselves are non‑zero.) `[D]`

### 1.5 Related sources not consulted

Grant 1990, van Wamelen (Cosset–Robert cite "P. Van Wamelen, Equations for the Jacobian of a hyperelliptic
curve, AMS 350 (1999) 3083–3106" for the Mumford↔theta maps `[V]`), Gaudry, Lachaud–Ritzenthaler: `[N]`.

### 1.6 Going back to a hyperelliptic model from theta constants (useful if a walk lands on one)

* **Takase (Vincent et al. Thm 4.5)**: for any decomposition `B−{∞} = V ⊔ W ⊔ {k,l,m}`, `#V = #W = g−1`,
  `(a_k−a_l)/(a_k−a_m) = ε(k,l,m)·(ϑ[U_η∘(V∪{k,l})]·ϑ[U_η∘(W∪{k,l})] / ϑ[U_η∘(V∪{k,m})]·ϑ[U_η∘(W∪{k,m})])²`
  with `ε = 1` if `k<l,m` or `l,m<k`, `−1` if `l<k<m` or `m<k<l`. `[V]`
* HPS repository: `rosenhain.m` "Compute the Rosenhain invariants of a genus 4 curve from the squares of
  its theta constants", `igusa_quartic.m` (genus 2 from fourth powers). `[W]` Cosset–Robert §5.2 give
  the genus‑2 formula `λ = Θ_0²Θ_8²/(Θ_4²Θ_12²)` etc. `[V]`

---

## 2. The (2,…,2)-isogeny formula in level 2 (any g; g = 4)

All `[V]` from Dartois, arXiv:2407.15492v2, unless stated. Notation: `k` algebraically closed of char ≠ 2;
`(A,L_0)`, `(B,M_0)` ppavs; `L = L_0²`, `M = M_0²` totally symmetric of type `δ = (2,…,2)`; symmetric theta
structure `Θ_L`; theta coordinates `(θ_i^L(x))_{i∈(Z/2Z)^g}`, null point `(θ_i^L(0))_i` — "the theta null
point" (§2.5). `⟨i|j⟩ = Σ_l i_l j_l`. `H` = Hadamard operator `(Hx)_i = Σ_j (−1)^{⟨i|j⟩} x_j`, `S` =
componentwise square, `⋆` componentwise product (Notation 14); `H∘H = 2^g id`. `U_χ(x) := H((θ_i(x))_i)_χ`.

### 2.1 Structure theorems used

* **Theta structure** (§2.3): isomorphism `Θ_L : H(δ) → G(L)` of extensions `1→k*→·→K(L)→1`; level‑2 means
  `2^g` coordinates; "We work on the Kummer variety so points are represented up to sign."
* **Theorem 3 (Mumford [29, Thm 4 p. 302]; Robert [34, Thm 3.6.4])**: for compatible `Θ_L, Θ_M` and
  `σ : K^{⊥,1}/K_1 → Z_1(δ^M)`, `f^* θ_i^M = λ Σ_{j ∈ Θ_L(σ^{-1}({i}))} θ_j^L`. "When `K ⊆ K_2(Θ_L)` there
  is always only one index j in the sum … When `K ⊄ K_2(Θ_L)`, we may compute a change of theta coordinates
  (Section 3)."
* **Theorem 5** (Mumford [29, Remarks 1–4 pp. 317–319]): every symmetric theta structure `Θ_{L²}` on `G(L²)`
  induces a unique compatible symmetric `Θ_L`; it depends only on the symplectic isomorphism
  `Θ_{L²} : Z(2δ) ≅ K(L²)`; every symmetric `Θ_L` arises this way. (For level 2: `K(L²) = A[4]`, so a level‑2
  structure is a symplectic basis of `A[4]` modulo the sign automorphisms.)
* **Theorem 6 (Robert [34, Thm 4.4.3])** addition/duplication: `θ_{(i+j)/2}(x+y)θ_{(i−j)/2}(x−y) =
  λ_1 Σ_χ U_{χ,i}(x)U_{χ,j}(y)` (Eq. 9) and `U_{χ,i}(x)U_{χ,j}(y) = λ_2 Σ_t χ(t) θ_{(i+j+tδ)/2}(x+y)
  θ_{(i−j+tδ)/2}(x−y)` (Eq. 10), `U_{χ,i} := Σ_t χ(t) θ_{i+tδ}`.

### 2.2 The level‑2 isogeny (kernel `K = K_2(Θ_L)`)

Set‑up §4.2: `K = ker f = K_2(Θ_L)`, basis `(T_1..T_g)`, and a symplectic basis `B'' = (S''_1..S''_g,
T''_1..T''_g)` of `K(L^4) = A[8]` with `[4]T''_l = T_l`, `ẽ_4(S''_l,T''_m) = ζ_4^{δ_{lm}}` (`ζ_4² = −1`).

* **Lemma 13.** `f^* θ_i^M = (θ^L_{2i})²` for all `i ∈ (Z/2Z)^g` (for the induced `Θ_M`).
* **Proposition 15 (= [12, Eq. (3)], DAMP ASIACRYPT 2024; proofs of formulas from Robert's note [41, Ch. 7])**.
  For `x ∈ A(k)`, up to a projective constant:
  **(20)** `H((θ_i^M(f(x)))_i) ⋆ H((θ_i^M(0_B))_i) = H ∘ S((θ_i^L(x))_i)`,
  i.e. `Σ_i χ(i) U^M_χ(f(x)) · U^M_χ(0_B) = Σ_i χ(i) θ^L_i(x)²` for every character χ.
  * Evaluation (Algorithm 1): `C_χ ← 1/U^M_χ(0_B)`; `Z ← H∘S(θ^L(x))`; `Y ← C⋆Z`; return `H(Y)`
    (requires all `U^M_χ(0_B) ≠ 0`; vanishing case = gluing, §4.3, Eqs. (23)–(25), Algorithm 5).
  * `x = 0`: **`(H b)_χ² = (H a²)_χ`**, `a = θ^L(0_A)`, `b = θ^M(0_B)`. Hence the Hadamard transform of the
    squares of the *domain* null point equals the *squares* of the Hadamard transform of the *codomain* null
    point; `(U^M_χ(0_B))_χ = H(a²)` is the **dual theta null point** of `B`, and
    `b = 2^{−g} H(ε ⋆ √(H(a²)))` with `ε ∈ {±1}^{2^g}`. `[D]`
  * Remark 18 (codomain without 8‑torsion): "we can compute the codomain theta null point `(θ_i^M(0_B))_i`
    with `2^g − 1` square root computations and choices of signs (projectively) … all sign choices may not be
    valid … we can make at least `g(g+1)/2` arbitrary sign choices among `2^g − 1` … In dimension g = 2 …
    all `g(g+1)/2 = 3 = 2^g − 1` arbitrary sign choices are valid. … In dimension g = 3, only 6 among 7 sign
    choices determine the last one with an explicit formula [23]. In dimension g ≥ 4, we have no such explicit
    formulas so the theta null point is harder to guess." The sign changes come from `M = [[I_g,0],[β,I_g]] ∈
    Sp_{2g}(Z/4Z)` (β symmetric), giving `θ'_i = ζ^{−⟨i|βi⟩} θ_i^M`, `ζ² = −1` — **this is where the
    "quadratic forms on (Z/2Z)^g" appear** (`Q_β(i) = ⟨i|βi⟩`, `g(g+1)/2 = 10` free values for g = 4).
  * Codomain with 8‑torsion (Lemma 16, Eqs. (21)–(22), Algorithms 2–4): from the theta coordinates of
    `T''_1,..,T''_g` one gets `U^M_{χχ_l}(0_B)/U^M_χ(0_B) = H∘S(θ^L(T''_l))_{χχ_l} / H∘S(θ^L(T''_l))_χ` and fills a
    tree of characters; no square roots.
* **Dual isogeny (Lemma 22).** `f̌ : (B,M²) → (A,L)`, `ker f̌ = K_1(Θ_M)`, and
  `(θ^L_i(f̌(y)))_i ⋆ (θ^L_i(0_A))_i = H∘S((U^M_χ(y))_χ)`.

**Which kernel.** In Dartois's convention the Hadamard formula is for `K = K_2(Θ_L)`, the Lagrangian of
2‑torsion points *carrying the coordinate characteristics* (from Eq. (4): `θ_i(x) = χ(i+j)^{−1}θ_{i+j}(0)`
for `x = Θ_L(1,j,χ)`). `[D]` Genus 1 sanity check: coordinates `(θ_3,θ_4) = ([0;0],[0;½])`, formula
`θ_3(2τ)² = (θ_3²+θ_4²)/2`, `θ_4(2τ)² = (θ_3²−θ_4²)/2`, kernel `⟨½⟩ = [0;½]`. If your coordinates are the
first‑kind constants `[ε/2;0]` (as in §1), the Hadamard kernel is the first‑kind Lagrangian, i.e. with the
dictionary of §1.3: `K = ⟨[P_{2k−1}+P_{2k}−2P_∞] : k=1..4⟩`. `[D]`

**Other kernels.** For `K ⊄ K_2(Θ_L)` one first changes the theta structure:

* **Theorem 12 (Change of theta coordinates).** For `ψ ∈ Aut^0_{k*}(H(2δ))` with matrix `M = [[A,C],[B,D]]`
  in the ζ‑canonical symplectic basis (ζ a primitive `2d_g`‑th = 8th root of unity),
  `θ'_i = λ Σ_{j} ζ^{⟨i|j⟩ − ⟨Ai+Cj+2i_0 | Bi+Dj⟩} θ_{Ai+Cj+i_0}`, with `i_0` any index such that
  `Σ_j ζ^{−⟨Cj+2i_0|Dj⟩} θ^L_{i_0+Cj} ≠ 0`. (Already known to Igusa [18, Thm V.2] and Cosset [9, Prop. 3.1.24]
  in the analytic setting.) Symplecticity of `M` over `Z/d_g`: Lemma 11.
* §4.1: "By Theorem 5.(ii), `Θ_{L_1}` is completely determined by a symplectic basis `B` of `A[4]`. We compute
  a symplectic matrix `M ∈ Sp_{2g}(Z/4Z)` mapping `B` to a symplectic basis `C := (S'_1,…,S'_g,T'_1,…,T'_g)`
  of `A[4]` such that `(T'_1,…,T'_g)` is a basis of `[2^{e}]K''`." After the first isogeny the compatible
  structure on the codomain is fixed by `([2]f(S''_l), f(T''_l))` and no change is needed for the next step.
  `[D]` Consequently the 2295 kernels are indexed by the `Sp_8(Z/4)`‑orbit of symplectic bases of `A[4]`
  modulo the stabilizer of `K_2` (reducing to `Sp_8(F_2)` / parabolic, of size 2295); the "sign patterns /
  quadratic forms" `Q_β` above generate the free sign ambiguity, and the `2^g = 16` choices of lifts
  `T''_l` (`T''_l` or `T''_l + T'_l`) give the 16 compatible codomain structures. (Dartois does not enumerate
  kernels; this indexing is my reading. `[R]`)
* Odd ℓ (for comparison): Cosset–Robert **Theorem 1.1**: for `ℓ` prime to `n`, `K ⊂ A[ℓ]` maximal isotropic,
  the isogeny costs `O(ℓ^{rg/2})` operations in `k'` (r = 2 if ℓ ≡ 1 mod 4 else 4); the formula is their
  Prop. 4.1 / eq. (5)–(6) (sums over `K^r`). `[V]`

### 2.3 Rationality over F_q

* Dartois §4.5: "in practice, the base field k that we use is not algebraically closed. All operations take
  place in the field of definition of torsion points used to compute isogenies (that we also denote by k)." `[V]`
* Cosset–Robert §5.4–5.5: "an abelian variety of level n associated to a given curve cannot be defined on
  the same field as the curve. If the base field is k, we will denote k'' the extension where the theta null
  point of level n lives. … if one is interested in computing all the isogenous curves, he must compute the
  possible kernels of the isogeny as a rational subgroup of Jac(C) and not as rational subgroup of A …
  k'' is the field of definition of the theta null point of level n of A. Since the theta null point is
  rational when the 2n‑torsion is, the degree of this extension is bounded by a function of n. For instance,
  over a finite field it is bounded by `(2n)^{2g}`." `[V]`
* `[D]` Consequence of `(Hb)² = H(a²)` for F_q‑rationality: if `a ∈ P^15(F_q)` then `U = H(a²) ∈ F_q^{16}`
  and `(Hb)_χ² = U_χ`, so `b` is F_q‑rational (up to scalar) **iff** the 16 coordinates of `U = H(a²)` lie in
  one square class of `F_q^*` **and** a consistent sign vector ε exists (see Remark 18: in dim 4 the signs
  are not all free, so "square class" is necessary, not sufficient). If the classes differ, `b` is defined
  over `F_{q^2}` with Galois acting by a scalar (a twisted level structure); the ppav itself is still
  F_q‑rational iff the kernel is Galois‑stable (choose kernels as F_q‑rational subgroups of `A[2]`/
  `Jac(C)[2]`, e.g. even subsets of rational branch points). Any Schottky test is projective and can be run
  over `F_{q^2}`. Dartois's formula-based algorithms are over the field of the torsion points, so for a walk
  starting from the hyperelliptic curve expect to work in `F_{q^2}` or `F_{q^4}` (§1.4).

### 2.4 Cost per isogeny (Dartois Table 1, dim g = 4; M, S, I, a = mul, square, inversion, add in k)

| Algorithm | Precomp. | Main |
|---|---|---|
| Doubling (Alg. 8) | `I + 93M + 16S + 128a` | `32M + 32S + 128a` |
| Generic codomain (Alg. 4, needs 8‑torsion) | — | `≤ I + 59M + 1024S + 256a` |
| Generic evaluation (Alg. 1) | `I + 45M` | `16M + 16S + 128a` |
| Gluing evaluation (Alg. 5, #L = 2) | `≤ I + 45M` | `≤ I + 39M + 48S + 256a` |

General g: codomain `≤ I + (2^{g+2}−5)M + g·4^g S + g·2^{2g} a`; Hadamard transform `g·2^g a` (recursive,
App. D.2). Benchmarks (Python/Sage, Table 3): `2^e`‑isogeny chains in dim 4 take 7–64 ms for e = 16..128.
`[V]`

---

## 3. The Schottky test in genus 4

### 3.1 Igusa's form `[W]` (Chua–Kummer–Sturmfels, Math. Comp. 88 (2019), arXiv:1707.08520, Thm 2.1)

Azygetic triple: odd `m_1,m_2,m_3 ∈ (Z/2Z)^8` with `e(m_1)e(m_2)e(m_3)e(m_1+m_2+m_3) = −1`,
`e(m) = (−1)^{(m')ᵗm''}`; `N` a rank‑3 subgroup with all elements of `(m_1+N)∪(m_2+N)∪(m_3+N)` even;
`π_i = ∏_{m∈m_i+N} θ[m](τ,0)` (products of 8 even constants). **Theorem 2.1 (Igusa [16])**: the function

`π_1² + π_2² + π_3² − 2π_1π_2 − 2π_1π_3 − 2π_2π_3`

"is independent of the choices above. It vanishes if and only if τ lies in the closure of the Schottky
locus J_4." Degree 16 in the theta constants; "unique only modulo the ideal that defines the embedding of
the moduli space A_4 in the P^15 of theta constants." Explicit choice used by CKS (4×2 matrices whose row i is `(m'_i, m''_i)`;
read here as `(m';m'')` with coordinate 1 written leftmost): `m_1 = (1010;1010)`, `m_2 = (0001;1000)`,
`m_3 = (0011;1011)`; `n_1 = (0001;1110)`, `n_2 = (0011;0001)`, `n_3 = (0010;1011)`. `[D]` Verified numerically (`igusa_choices.py`): azygetic, three disjoint
cosets of 8 even characteristics each; only two of the 24 are first‑kind (`[1011;0000]`, `[0001;0000]`).
The 24 characteristics (as `(m';m'')`, coordinate 1 leftmost):
π_1: `[1000;0001] [1000;0101] [1001;1011] [1001;1111] [1010;1010] [1010;1110] [1011;0000] [1011;0100]`
π_2: `[0000;0010] [0000;0110] [0001;1000] [0001;1100] [0010;1001] [0010;1101] [0011;0011] [0011;0111]`
π_3: `[0000;1010] [0000;1110] [0001;0000] [0001;0100] [0010;0001] [0010;0101] [0011;1011] [0011;1111]`.
HPS's `magma/schottky.m` uses the identical form and characteristics, written as 8‑vectors
`(m'_1..m'_4,m''_1..m''_4)`: `m_1 = ½(1,0,1,0,1,0,1,0)`, `m_2 = ½(0,0,0,1,1,0,0,0)`,
`m_3 = ½(0,0,1,1,1,0,1,1)`, `N = ⟨n_1,n_2,n_3⟩`, `n_1 = ½(0,0,0,1,1,1,1,0)`, `n_2 = ½(0,0,1,1,0,0,0,1)`,
`n_3 = ½(0,0,1,0,1,0,1,1)`; `Schottky := pi1^2 + pi2^2 + pi3^2 − 2*(pi1*pi2 + pi2*pi3 + pi1*pi3)`. `[W]`

### 3.2 Schottky's original form `[W]` (Grushevsky, "The Schottky problem", MSRI Publ. 59 (2012), Thm 3.8)

"For genus g define the Igusa modular form `F_g(τ) := 2^g Σ_{m∈A[2]} θ_m^{16}(τ) − (Σ_{m∈A[2]} θ_m^8(τ))^2`
… rewritten in terms of theta constants of the second order using Riemann's bilinear addition formula …
the defining equation for `Th(A_4(2,4)) ⊂ Th(J_4)` for g = 4." (`A[2]` = the 136 even characteristics;
Grushevsky's slides: "Σ θ_m^{16} = θ_{D_16^+}, Σ θ_m^8 = θ_{E_8}".) Farkas–Grushevsky–Salvati Manni,
AG&T 8 (2021), eq. (3.5): `SJ_η(r_1−r_2+r_3) = R_1² + R_2² + R_3² − 2R_1R_2 − 2R_1R_3 − 2R_2R_3 = 0`,
"a degree 16 polynomial in theta constants of the genus 4 Jacobian", obtained from the genus‑3 Riemann quartic
relation `r_1 − r_2 + r_3 = 0` via the Schottky–Jung proportionality
`θ[ε δ](Prym)² = ±c·θ[Σε_i, ε_1..ε_{g−1}, 0, δ](J)·θ[Σε_i, ε_1..ε_{g−1}, 1, 1+δ](J)` (eq. (3.4)); "proven
by Igusa [Igu81] and Freitag [Fre83] to generate I_{J_4}". HPS (intro): "a 4‑dimensional (indecomposable)
p.p.a.v. is the Jacobian of a smooth curve if and only if the Schottky modular form vanishes
[FR70, Ch. 5][Igu81][Fre83]"; the closure of the Jacobian locus contains the products. `[V]`

### 3.3 Evaluating J from the 16 level‑2 coordinates

* HPS §1.3: compute the theta constants "by first employing the duplication formula to reduce to
  calculating the `2^g = 16` fundamental theta constants `ϑ[δ 0]`". `[V]` HPS's input is "the theta
  constants … considered as a point in `P^135_k`" (Algorithm 3.1, v2–v3). `[W]`
* Cosset–Robert §5 give the two level‑2 / level‑(2,2) duplication identities they use
  (`Θ_i := Θ_i(0)`, characteristics `a,b ∈ ½Z²/Z²`):
  `4Θ[a b](z,Ω)² = Σ_{β} (−1)^{4aᵗβ} Θ[(b+β)/2, 0](z, Ω/2)·Θ[b/2, β](0, Ω/2)` and
  `Θ[0 b/2](z,Ω/2)·Θ[0 0](0,Ω/2) = Σ_{α} Θ[α/2, b](z,Ω)²` ("the theta functions of level (2,2) are
  evaluated at z and not at 2z"). `[V]`
* `[D]/[R]` Riemann's addition formula with characteristics `θ[m_1](z)θ[m_2](z) = 2^{−g} Σ_n (phase)
  θ[m_1+m_2+n](2z)θ[m_1−m_2+n](0)` (n over ½Z^{2g}/Z^{2g}) shows that the *squares* of all 136 even constants
  are explicit signed Hadamard transforms of the 16·17/2 products `a_α a_{α'}`; since both Schottky's and
  Igusa's forms are polynomials in these squares (`θ^8 = (θ²)^4`, `θ^16 = (θ²)^8`; π_i² likewise), J is a
  polynomial in the 16 `a_ε`. The exact phases and the resulting monomial list: `[N]`.
* HPS Remark 4.4 on the sign choice in the Schottky–Jung square roots: "for this one can use the discussion
  following [Gla80, Theorem 3.1] where Glass makes use of the quartic Riemann theta formulas to find a
  correct choice of signs. At this point, the assumption that the ϑ^C are the theta constants of a genus 4
  curve is used. Indeed, the latter implies that the Schottky modular form vanishes." `[V]` So HPS's own
  pipeline needs the Schottky property *before* fixing signs — evaluate J via §3.1–3.3 (squares only) first.
* Hyperelliptic start: the Mumford–Poor vanishing pattern (10 vanishing even constants, §1.1/1.3) itself
  characterizes the hyperelliptic locus (Grushevsky survey Thm 3.12 (Mumford, Poor)). `[W]`

---

## 4. Reconstructing a genus‑4 curve (canonical `(2,3)`‑intersection in P³) from theta constants

### 4.1 Hanselman–Pieper–Schiavone, arXiv:2402.03160v4 (all `[V]`)

**Theorem 4.2.** "Let C be a generic genus 4 curve over an algebraically closed field k of characteristic 0 or
of characteristic p with p large enough. The explicit formulas above give the equations of C as an
intersection of a quadric and a Cayley cubic starting from the theta constants. They use only the following
algebraic operations: Elementary arithmetic, taking square roots, and solving linear systems of equations."
(Non‑hyperelliptic C; the vanishing‑theta‑null (cone) case is handled by Remark 4.5.)

Overview 4.1 (steps):
1. Choose `η ∈ Jac(C)[2]`; pick a 2‑level structure with `η = ½[0 0 0 0; 1 0 0 0]`.
2. Tritangent planes `H_i, H'_i` from Eq. (3.1)/(4.1):
   `H_i : (D(χ_i,ξ_2,ξ_3,ξ_4)/D(ξ_5,ξ_2,ξ_3,ξ_4)) x_0 + (D(ξ_1,χ_i,ξ_3,ξ_4)/D(ξ_1,ξ_5,ξ_3,ξ_4)) x_1 +
   (D(ξ_1,ξ_2,χ_i,ξ_4)/D(ξ_1,ξ_2,ξ_5,ξ_4)) x_2 + (D(ξ_1,ξ_2,ξ_3,χ_i)/D(ξ_1,ξ_2,ξ_3,ξ_5)) x_3 = 0`,
   where `D(m_1..m_4)(τ) = π^{−g} det(∂θ[m_i]/∂z_j)(0,τ)` (Def. 2.14) and the odd characteristics
   `ξ_1..ξ_5, χ_1..χ_10, χ'_i = χ_i + η` are listed in Lemma 3.1 (azygetic, essentially independent).
3. Genus‑3 Prym `X` (plane quartic) via Schottky–Jung: `ϑ^X[δ ε] = √(ϑ^C[0 0 δ ε]·ϑ^C[0 1 δ ε])` ([FR70, Thm 1]).
4. 10 bitangents `ℓ_i` of `X` by Aronhold–Weber (Thm 2.1, eq. (2.2): Weber moduli `a^i_{jk}` as products of
   four theta constants; Thm 2.2: `4y_0u_0y_1u_1 = (y_0u_0+y_1u_1+y_2u_2)²`; eq. (2.4); eq. (4.4)).
5. Solve the homogeneous linear system from `φ(H_iH'_i) = λ_i ℓ_i²` (Thm 2.10, Milne's bijection; matrices
   `H^□`, `L`, `ker(L diag(n_k))`, eqs. after (4.4)).
6. Matrix `M_φ` of Lehavi's map `φ : V_{C,η} → S²H⁰(Ω_C(η))` (dim `V_{C,η} = 7`, `ker φ = ⟨Q⟩`).
7. `Q := Σ_{i≤7} v_i H_iH'_i`, `v` generating `ker M_φ` — the quadric.
8. `W_η` via Lemma 3.8: `Q' = (Q_1^{−1}+Q_2^{−1})^{−1}` (cofactor/"dual quadric" operation).
9. `ψ` = right inverse of `φ` with image `W_η`: `M_ψ = [[M_φ,0],[q^ᵗH^□,0]]^{−1}·[[I_6,0],[0,1×6]]`.
10. `d := M_ψ (H_1H'_1 … H_7H'_7)ᵗ`, `Δ := [[d_1,d_2,d_3],[d_2,d_4,d_5],[d_3,d_5,d_6]]`, `G = det Δ`
    (degree 6, `V(G) = 2Γ_η`, Prop. 3.7), cubic `Γ_η = √G`; output `Q ∩ Γ_η = C`.

Key facts used: Fay's generalized Jacobi derivative identity (Thm 2.15): `D(m_1..m_g) = Σ_N ± ∏_{i=1}^{g+2}
ϑ[n_i](0,τ)`, N such that `M∪N` is a special fundamental system (2 terms for g = 4; explicit e.g.
`D(ξ_5,ξ_2,ξ_3,ξ_4) = −ϑ_{215}ϑ_{125}ϑ_{213}ϑ_{126}ϑ_{236}ϑ_{111} + ϑ_{85}ϑ_{255}ϑ_{87}ϑ_{252}ϑ_{110}ϑ_{237}`,
eq. (4.2)); indexing `i = 2(ε_3+2ε_2+4ε_1+8ε_0) + 2^5(δ_3+2δ_2+4δ_1+8δ_0)`. Catanese's theorem (Thm 2.5):
`η ↦ Γ_η` bijects `Jac(C)[2]∖{0}` with irreducible cubic symmetroids containing C; the Prym canonical image is
a nodal plane sextic (six nodes = pairwise intersections of four lines).

**Required extra data / caveats.**
* All 136 even theta constants with correct relative signs (full level‑2 structure), not only 16 numbers
  (see §3.3); square roots in step 3 with signs "that has to be made correctly" via Glass's quartic
  Riemann formulas (Remark 4.4) — "When the theta constants are given in an exact field, then taking square
  roots might lead to an auxiliary field extension. This field extension only appears in intermediate steps.
  The final result … consists of equations defined over the same field as the theta constants."
* Genericity (Remark 4.6): three failure modes (division by zero in step 2; `H_iH'_i` not generating
  `V_{C,η}`; λ_i not unique); "if the reconstruction fails … one can choose a different 2‑torsion point η and
  try again. As there are 255 possibilities … we conjecture that for every non‑hyperelliptic genus 4 curve
  over a field of characteristic ≠ 2 there exists a two‑torsion point η … such that our reconstruction method
  works." Verified on an example over `F_37` (Example 5.1, files `Finite-Field-example.m`,
  `construct-Finite-Field-example.m`) that the open locus meets the cone locus, all symmetroid degenerations
  and the bielliptic locus.
* Vanishing theta null (cone) case (Remark 4.5): "Our method still works … Replace the 28 bitangent lines by
  the 28 lines through pairs of ramification points" (X hyperelliptic).
* Finite fields (§5): "Over finite fields our method can be used to recover equations of genus 4 curves from
  the knowledge of the algebraic theta constants. These are defined over a field extension of manageable size
  as the degree of this extension can be bounded using the fact that extensions of finite fields have cyclic
  Galois group." A rational model over F_q additionally needs the Galois action (cocycle) on the level‑2
  structure to descend the PGL₄‑coordinates (over Q they use a big period matrix; the finite‑field example is
  constructed with known equations). `[D]` For a walk you must track the Galois action on the 16 coordinates
  (the "twisted" structure of §2.3) to get an F_q‑model.

### 4.2 Lehavi, IMRN 2015, arXiv:1001.1237 (all `[V]`)

Theorem 1: for generic C and all `α ∈ Jac(C)[2]∖{0}`, `span({q_{θ,θ+α}}) = PV_{C,α}` and
`∩_α PV_{C,α} = {[Q_C]}` (quadric from 255 Steiner systems, linear algebra only). Theorem 2 (with
Wirtinger's theorem): the four hyperplanes through triplets of nodes of the Cayley cubic `W_{C,α}` are the
intersection of `P((V_C^*/((V_C/V_{C,α})^*∧(V_C/V_{C,α})^*))^*)` with the 2nd Veronese of `|K_C|` in `PV_C`,
each with multiplicity 2; `C = Q_C ∩ W_{C,α}`. HPS §1.3: "Lehavi's paper contains an error, and if one tries
to fix it, one is required to solve this non‑linear system for all the 255 non‑zero two torsion points
[ÇKRS19, §5.2]." (Çelik–Kulkarni–Ren–Sayyary Namin, J. Algebra 538 (2019) implemented tritangents.) Kempf's
method (CKS Prop. 2.4: tangent cone `f_2, f_3` of θ at the singular point) is numerical only. `[W]`

### 4.3 Porting estimate `[D]` (estimate, from the two READMEs `[W]`)

* `JHanselman/reconstructing-g4` (Magma): `reconstruction.m` (main algorithm), `azygetic.m`, `signs.m`,
  `igusa_quartic.m`, `rosenhain.m`, `gluingfuncs.m` (maximal isotropic subgroups of F_2^4, gluing),
  `schottky.m` (24 products + Igusa's form), `examples/paper-examples/Finite-Field-example.m` (over F_37).
  Analytic files (`theta.m`, `fast_theta.m`, `FlintWrapper.m`, `good-coordinates.m`, FLINT `acb_theta`) are
  only needed for period matrices and can be skipped for an exact walk. The algebraic core is linear algebra
  over a field + multivariate polynomial arithmetic: direct to port to SageMath (`MatrixSpace`, polynomial
  rings, `kernel`, `det`). Rough size: core ≈ 0.5–1.5 k lines of Magma; a careful port with the F_37
  example as regression test: ≈ 3–5 working days. The pieces that must be written from scratch for a walk:
  (i) duplication formulas giving the 136 even constants (squares) from the 16 coordinates, (ii) sign fixing
  by Riemann quartic identities (HPS `signs.m` + Glass), (iii) Galois descent of the PGL₄‑frame for an
  F_q‑model, (iv) hyperelliptic (cone) branch via Takase/`rosenhain.m`.
* `Pierrick-Dartois/Theta_dim4` is **already SageMath** (≥ 10.0): `pkg/basis_change` (level‑2 structure
  changes in dim 2 and 4), `pkg/isogenies` (2‑isogenies and chains in dim 4), `pkg/isogenies_dim2`
  (DAMP code), `pkg/theta_structures` (level‑2 models in dim 1, 2, 4 and translations). "This library is
  experimental"; it targets elliptic products (Kani), so a Jacobian walk needs: Thomae input (§1), enumeration
  of the 2295 kernels via `Sp_8(Z/4)` basis changes, and rationality handling (§2.3). Apache‑2.0.

---

## 5. Reference status

| Source | Status |
|---|---|
| Dartois, arXiv:2407.15492v2 / ePrint 2024/1180 / J. Algebra 683 (2025) | downloaded (`dartois.txt`) `[V]` |
| Cosset–Robert, Math. Comp. 84 (2015) 1953–1975 (author PDF; ePrint 2011/143 blocked by Cloudflare) | downloaded `[V]` |
| HPS, arXiv:2402.03160v4 | downloaded `[V]`; README + `schottky.m` `[W]` |
| Lehavi, arXiv:1001.1237v4 (IMRN 2015) | downloaded `[V]` |
| Guàrdia, arXiv:math/0610315 | downloaded `[V]` |
| Balakrishnan–Ionica–Lauter–Vincent, arXiv:1603.03832v2 (Mumford III.8.1, Poor, Takase, Igusa) | downloaded `[V]` |
| Chua–Kummer–Sturmfels, arXiv:1707.08520v2 (Igusa's form + explicit characteristics) | HTML `[W]`; verified numerically `[D]` |
| Grushevsky survey (MSRI 59) Thm 3.8; Farkas–Grushevsky–Salvati Manni (AG&T 2021) eq. (3.4)–(3.5) | search snippets `[W]` |
| Eilers, arXiv:1707.08855 Thm 2.3 | search snippet `[W]` |
| Mumford, Tata II (Ch. III Thm 8.1; Ch. V basis); Poor, Duke 1994; Takase 1996; Igusa 1981; Fay 1979; Glass 1980; Weber/Aronhold (Fiorentino 2016; Dolgachev Thm 6.1.7–6.1.9) | not consulted directly `[N]` |
| Robert's note [41, Ch. 7]; Cosset's thesis; Robert's thesis; Dartois thesis; DAMP ePrint 2023/1747 | not consulted `[N]` (ePrint blocked) |
| Grant 1990; Gaudry; van Wamelen 1999; Lachaud–Ritzenthaler | not consulted `[N]` |
| Explicit J as a polynomial in the 16 first‑kind constants; explicit genus‑4 Thomae sign recipe; DAMP/dim‑4 enumeration of the 2295 kernels | not obtained `[N]` |

---

## 5. CORRECTIONS AND VALIDATION RESULTS (main session, 2026-11-29; see ../RESEARCH_NOTE.md Sec. 21 and ../impl_m3/)

1. Sec. 3.1: the m_i are EVEN characteristics, not odd. Checked digit-by-digit against the arXiv HTML
   of 1707.08520: the hypotheses of Thm 2.1 are only that {m1,m2,m3} is azygetic and the three cosets
   consist of even elements (our transcription of the m_i and n_i is correct).
2. Sec. 3.3, the `[D]/[R]` claim that "the squares of all 136 even constants are explicit signed
   Hadamard transforms of the 16*17/2 products a_alpha a_alpha'" is REFUTED numerically
   (impl_m3/dup_fit2.py): with 200 random tau and 136 unknowns per target the linear system has
   residual 8e-2 (an exact identity would give ~1e-13; a solvable underdetermined version memorizes
   and fails to generalize, error 5.2). There is NO universal linear formula
   theta[m]^2 = sum c_{m,alpha,alpha'} a_alpha a_alpha' in the 16 first-kind constants.
   Consequence: the 136 cannot be obtained from the 16 at the same period by a linear duplication;
   the route is the level-(2,2)-vs-Omega/2 halving displays of Sec. 3.3's second quote (Cosset-Robert
   Sec. 5), i.e. a LEVEL-4 pipeline, exactly as Cosset-Robert state ("for arithmetic reasons we use
   n = 4"). My direct attempts to read those displays from the pdftotext failed (they are written in
   Dupont's level-4 NUMBERING, whose appendix table is needed); naive readings of both displays fail
   numerically (2e-2 .. 7e2). Extracting the appendix numbering table from
   cosset_robert_niveau.pdf and translating the two displays is the remaining formula task.
3. VALIDATED over C (impl_m3/): the Schottky-Igusa evaluation (vanishes on the CKS Example 2.2
   Jacobian period matrix to input precision; vanishes on all block-diagonal period matrices -
   products of elliptic/low-genus ppavs are in closure(J_4) and are NOT negative controls; nonzero on
   generic indecomposables); the Mumford-Poor pattern (exactly 10 of 136 even constants vanish) on two
   independent hyperelliptic genus-4 Jacobians; and the Sec. 1.3 Thomae dictionary (the 16 fourth
   powers c(-1)^{wt eps}/D_eps match the period-matrix theta constants of the same Jacobian up to one
   common scale, unique anchor, 15/15 ratios to 1e-11, replicated on a second curve, wrong-branch-point
   controls 0/15 x12). The eps <-> characteristic correspondence was recovered by subset matching
   (thomae_match.py) - the level-2 structure alignment is computable in practice.

## 6. UPDATE (main session, later): the halving/quartering displays DERIVED and VALIDATED

Item 2 of Sec. 5 above (duplication refuted) was first established with a buggy non-symmetric random
sampler and has been REdone with symmetric period matrices: it STANDS (no same-period linear formula).
More importantly, the two Cosset-Robert Sec. 5 displays are now derived cleanly and validated
(../impl_m3/quartering2.py, ../RESEARCH_NOTE.md Sec. 21(c)):

  (D2)  Theta[0; b/4](0|Om/4) = sum_al Theta[al/2; b/2](0|Om)                [b in (Z/4)^4 lifted]
  (D1)  Theta[al/2; b/2](0|Om) = (1/16) sum_be (-1)^{al.be} Theta[0; (b+2be)/4](0|Om/4)

with the meaning: Q[b] = Theta[0; b/4](0|Om/4) is the LEVEL-4 NULL POINT of the abelian variety with
period matrix Om (sections of L^4), and (D1) gives the 136 even constants (needed for Igusa's J) as a
fixed signed linear Hadamard transform of it - validated to 5e-14 (genus 4) and 1e-16 (genus 1), and
end-to-end on the CKS Example 2.2 Jacobian (J from the level-4 null point alone = direct evaluation,
3.8e-06 both, limited by the published matrix's 5 decimals). This closes the "exact phases [N]" gap of
Sec. 3.3 and fixes the walk design at level 4 throughout.

## 7. UPDATE (main session): Sec. 2 validated over C; the analytic model of the (2,...,2)-isogeny

The standard-kernel (2,...,2)-isogeny is analytically PERIOD HALVING: A = C^g/(Z+Omega Z) ->
A/K = C^g/(Z + (Omega/2)Z) with doubled Riemann form E' = 2E and symplectic basis {a_i/2, b_i};
a general kernel K = gamma<standard> gives codomain period gamma.(Omega/2). With a = level-2 null
point at Omega and b = level-2 null point at Omega/2, the relation

   (H a)_chi^2 = (H b^2)_chi     (H = Hadamard, H_{chi,eps} = (-1)^{chi.eps})

holds to 1.5e-16..2.9e-16 on random period matrices (../impl_m3/isogeny_diag2.py) - this is
Prop. 15/Eq. (20) at x = 0 with conventions pinned (domain side, plain Hadamard, bit i = coordinate i).
So: b_eps^2 = (1/16) sum_chi (-1)^{chi.eps}(H a)_chi^2, then 16 square roots with constrained signs.
A null-point-only level-4 analogue between the level-4 null points at Omega/4 and Omega/8 does NOT
exist in DFT-Hadamard form (searched, fails); the level-4 step needs the kernel points' theta
coordinates via C-R Prop 4.1/Alg 4.3 (extracted; stated for ODD l - for l = 2 at level 4 use
Dartois' zeta_8 machinery). See ../RESEARCH_NOTE.md Sec. 21(d)-(e).

## 8. UPDATE (main session): generalized Thomae for genus 4 VALIDATED

Guardia Thm 4.2 gives ALL even constants of a hyperelliptic genus-4 Jacobian: for each 5+5 partition
S (4 finite + infinity vs 5 finite) of the branch points, theta[w_e]^4 = +-c*V(S)V(S^c) (V =
Vandermonde of the finite points per side, c common); 126 nonzero + 10 identically vanishing.
Validated by multiset matching against period-matrix theta constants on two curves (spread 1e-9,
precision-limited; wrong exponent fails with spread 3.5e4). This supersedes the "only the 16
first-kind constants are explicit" limitation of Sec. 1: the STARTING level-4 null point of the walk
needs only per-characteristic signs. See ../RESEARCH_NOTE.md Sec. 21(g), ../impl_m3/guardia_check*.py.
